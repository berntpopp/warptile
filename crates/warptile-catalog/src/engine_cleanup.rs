//! Removing outdated files: objects, catalog pages and manifest snapshots that a newer state of the
//! store replaced.
//!
//! No commit deletes what it replaces, because another process may have opened the store just before
//! and still read it. Whether one does is known only to the caller, who may have a lock for it:
//!
//! - if no other process uses the store ([`CleanupScope::exclusive`]), everything goes that the
//!   current state does not refer to;
//! - otherwise what was current within [`EngineConfig::gc_grace`](crate::EngineConfig::gc_grace)
//!   stays, and so do younger objects, which a writer may have uploaded for a commit to come.
//!
//! Nothing refers to what is deleted, so a crash leaves the rest to the next cleanup. Snapshots keep
//! their object, whose existence fences off writers, and lose their content only.

use std::collections::{BTreeMap, BTreeSet};

use object_store::path::Path;
use warptile_core::{CoreError, SnapshotSeq};

use crate::engine::{DATA_PREFIX, WarptileEngine};
use crate::engine_gc::{DATA_KINDS, list_all, page_keys};
use crate::engine_rebase::collect_referenced_keys;
use crate::frame::{MAX_CONCURRENT_IO, delete_objects, len_u64, run_bounded};
use crate::local_files;
use crate::manifest::{ManifestSnapshot, PartitionPointers};
use crate::manifest_manager::{now_epoch_ms, retired_size};
use crate::memwal::ShardedMemWal;
use crate::pack_files::{PackOwners, PackUse};
use crate::partitions::CatalogPartitions;

/// Namespaces of the catalog pages (including V9 `dir/` and `meta/`).
const PAGE_KINDS: [&str; 8] = [
    "cs/", "subj/", "pack/", "tile/", "vec/", "ann/", "dir/", "meta/",
];

/// What a cleanup may do.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CleanupScope {
    /// No other process reads or changes the store, or has opened it.
    pub exclusive: bool,
    /// Only count.
    pub dry_run: bool,
}

/// A number of files and their total size.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FileCount {
    /// Number of files.
    pub files: u64,
    /// Sum of their sizes.
    pub bytes: u64,
}

impl FileCount {
    const fn add(&mut self, bytes: u64) {
        self.files = self.files.saturating_add(1);
        self.bytes = self.bytes.saturating_add(bytes);
    }
}

/// What a cleanup found.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CleanupReport {
    /// Outdated files that were deleted, or would be, by kind: `tiles`, `pages`, `snapshots`, …
    pub removed: BTreeMap<&'static str, FileCount>,
    /// Outdated files that stay for now, because another process may still need them.
    pub waiting: FileCount,
    /// Files that the store needs.
    pub live: FileCount,
}

impl CleanupReport {
    /// Total of [`Self::removed`].
    #[must_use]
    pub fn total(&self) -> FileCount {
        let mut out = FileCount::default();
        for of_kind in self.removed.values() {
            out.files = out.files.saturating_add(of_kind.files);
            out.bytes = out.bytes.saturating_add(of_kind.bytes);
        }
        out
    }
}

/// A stored file.
#[derive(Debug, Clone)]
pub(crate) struct StoredFile {
    pub(crate) path: String,
    pub(crate) bytes: u64,
    /// Time of the last change in Unix epoch milliseconds.
    pub(crate) changed_ms: u64,
}

/// Paths that must stay.
#[derive(Default)]
struct Needed {
    /// What the current state refers to.
    current: BTreeSet<String>,
    /// What snapshots refer to that were replaced a short time ago.
    recent: BTreeSet<String>,
    /// These snapshots.
    snapshots: BTreeSet<SnapshotSeq>,
    /// Pages of packs of these snapshots. The packs in them are not in the other fields.
    recent_packs: BTreeMap<u64, BTreeSet<String>>,
}

impl Needed {
    fn user(&self, file: StoredFile) -> (StoredFile, PackUse) {
        let user = if self.current.contains(&file.path) {
            PackUse::Current
        } else if self.recent.contains(&file.path) {
            PackUse::Recent
        } else {
            PackUse::Nobody
        };
        (file, user)
    }
}

impl WarptileEngine {
    /// Deletes every outdated file of the store, whoever left it behind. This lists the whole store.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if a bulk session is open, and storage and decoding errors. A
    /// cleanup that failed or was interrupted can be repeated.
    pub async fn clean_up(&self, scope: CleanupScope) -> Result<CleanupReport, CoreError> {
        self.ensure_no_bulk_session()?;
        // List before loading the manifest: whatever is committed in between is seen as needed.
        let files = self.list_by_kind().await?;
        let mut latest = self
            .manifests
            .load_latest()
            .await?
            .ok_or_else(|| CoreError::NotFound("manifest disappeared".to_owned()))?;
        latest.partitions =
            crate::engine_recover::resolve_snapshot_pointers(&self.manifests, &latest).await?;
        let grace = u64::try_from(self.config.gc_grace.as_millis()).unwrap_or(u64::MAX);
        let cutoff = if scope.exclusive {
            u64::MAX
        } else {
            now_epoch_ms().saturating_sub(grace)
        };
        let needed = self.needed(&latest, cutoff).await?;

        let mut report = CleanupReport::default();
        let mut doomed = Vec::new();
        for (kind, files) in files {
            let files = if kind == "packs" {
                let owners = PackOwners {
                    latest: &latest,
                    recent: &needed.recent_packs,
                };
                self.users_of_packs(files, &owners).await?
            } else {
                files.into_iter().map(|f| needed.user(f)).collect()
            };
            for (file, user) in files {
                if user == PackUse::Current {
                    report.live.add(file.bytes);
                } else if file.changed_ms < cutoff && user == PackUse::Nobody {
                    report.removed.entry(kind).or_default().add(file.bytes);
                    doomed.push(file.path);
                } else {
                    report.waiting.add(file.bytes);
                }
            }
        }
        let mut retired = Vec::new();
        for (seq, file) in self.list_snapshots().await? {
            if seq >= latest.seq || file.bytes <= retired_size() {
                report.live.add(file.bytes);
            } else if needed.snapshots.contains(&seq) {
                report.waiting.add(file.bytes);
            } else {
                let removed = report.removed.entry("snapshots").or_default();
                removed.add(file.bytes);
                retired.push(seq);
            }
        }
        if !scope.dry_run {
            self.retire_snapshots(retired).await?;
            self.delete_files(doomed).await?;
            if scope.exclusive
                && let Some(root) = self.manifests.kv().local_root_of(&self.store)
            {
                local_files::remove_empty_directories(root).await?;
            }
        }
        Ok(report)
    }

    /// Deletes what the commits of this engine made outdated, without looking for anything else. No
    /// other process may read or change the store. Returns the number of files.
    ///
    /// # Errors
    /// Returns storage errors, after which [`Self::clean_up`] finds what is left.
    pub async fn clean_up_superseded(&mut self) -> Result<u64, CoreError> {
        self.ensure_no_bulk_session()?;
        let mut needed = BTreeSet::new();
        self.collect_own(&mut needed);
        for snap in [&*self.committed, &self.staged] {
            if snap.directory.is_some() || snap.meta_catalog.is_some() {
                let v9 = self.collect_v9_live_keys(snap).await?;
                let kv = self.manifests.kv();
                needed.extend(v9.iter().map(|key| kv.first_object(key).to_string()));
            }
        }
        let objects = std::mem::take(&mut self.writer.superseded);
        let pages = std::mem::take(&mut self.writer.superseded_pages);
        let kv = self.manifests.kv();
        let pages = pages.iter().map(|key| kv.first_object(key).to_string());
        let doomed: Vec<String> = objects
            .into_iter()
            .chain(pages)
            .filter(|path| !needed.contains(path) && !self.uses_pack(path))
            .collect();
        self.partitions.ensure_read()?;
        let count = len_u64(doomed.len(), "outdated files")?;
        let snapshots = std::mem::take(&mut self.writer.superseded_snapshots);
        self.retire_snapshots(snapshots).await?;
        self.delete_files(doomed).await?;
        Ok(count)
    }

    /// Paths that the state of this engine refers to, committed or not, without packs.
    fn collect_own(&self, out: &mut BTreeSet<String>) {
        collect_referenced_keys(&self.committed, &self.committed_partitions, out);
        collect_referenced_keys(&self.staged, &self.partitions, out);
        self.collect_pages(&self.committed.partitions, out);
        self.collect_pages(&self.staged.partitions, out);
    }

    fn collect_pages(&self, pages: &PartitionPointers, out: &mut BTreeSet<String>) {
        let kv = self.manifests.kv();
        let pages = page_keys(pages).into_iter();
        out.extend(pages.map(|key| kv.first_object(key).to_string()));
    }

    /// Everything that `latest`, this engine, the log, or a snapshot refers to that was the current
    /// one after `cutoff`.
    async fn needed(&self, latest: &ManifestSnapshot, cutoff: u64) -> Result<Needed, CoreError> {
        let mut out = Needed::default();
        self.collect_own(&mut out.current);
        for snap in [&*self.committed, &self.staged] {
            if snap.directory.is_some() || snap.meta_catalog.is_some() {
                let v9 = self.collect_v9_live_keys(snap).await?;
                let kv = self.manifests.kv();
                out.current
                    .extend(v9.iter().map(|key| kv.first_object(key).to_string()));
            }
        }
        let mut read = BTreeSet::new();
        self.collect_snapshot(latest, &mut read, &mut out.current)
            .await?;
        let (lsn, floor) = (latest.last_lsn, latest.wal_floor_epoch);
        let known = &out.current;
        let tail =
            ShardedMemWal::discover_tail(&self.store, DATA_PREFIX, lsn, floor, known).await?;
        out.current
            .extend(tail.into_iter().map(|(segment, _)| segment.object_key));

        // A snapshot was the current one until its successor was created.
        let mut replaced_ms = latest.created_at_epoch_ms;
        let mut seq = latest.seq;
        while replaced_ms >= cutoff && seq.0 > 0 {
            seq = SnapshotSeq(seq.0.saturating_sub(1));
            let mut older = match self.manifests.load(seq).await {
                Ok(older) => older,
                // Whoever removed this one knew that nobody had an older state open.
                Err(CoreError::NotFound(_)) => break,
                Err(e) => return Err(e),
            };
            replaced_ms = older.created_at_epoch_ms;
            out.snapshots.insert(seq);
            let mut paths = BTreeSet::new();
            older.partitions =
                match crate::engine_recover::resolve_snapshot_pointers(&self.manifests, &older)
                    .await
                {
                    Ok(ptrs) => ptrs,
                    // An erasure removed its directory shards, so nobody can open it.
                    Err(CoreError::NotFound(_)) => continue,
                    Err(e) => return Err(e),
                };
            match self.collect_snapshot(&older, &mut read, &mut paths).await {
                Ok(()) => {
                    out.recent.append(&mut paths);
                    for (page, key) in &older.partitions.pack {
                        let keys = out.recent_packs.entry(*page).or_default();
                        keys.insert(key.clone());
                    }
                }
                // An erasure removed its pages, so nobody can open it.
                Err(CoreError::NotFound(_)) => {}
                Err(e) => return Err(e),
            }
        }
        Ok(out)
    }

    /// Adds what `snapshot` refers to, without packs. Pages in `read` were followed before.
    async fn collect_snapshot(
        &self,
        snapshot: &ManifestSnapshot,
        read: &mut BTreeSet<String>,
        out: &mut BTreeSet<String>,
    ) -> Result<(), CoreError> {
        let resolved =
            crate::engine_recover::resolve_snapshot_pointers(&self.manifests, snapshot).await?;
        self.collect_pages(&resolved, out);
        if snapshot.directory.is_some() || snapshot.meta_catalog.is_some() {
            let v9 = self.collect_v9_live_keys(snapshot).await?;
            let kv = self.manifests.kv();
            out.extend(v9.iter().map(|key| kv.first_object(key).to_string()));
        }
        let mut pages = resolved.without_people();
        pages.tile.retain(|_, key| !read.contains(key));
        pages.vec.retain(|_, key| !read.contains(key));
        pages.vectors.retain(|_, key| !read.contains(key));
        pages.ann.retain(|_, key| !read.contains(key));
        pages.tiles.retain(|_, key| !read.contains(key));
        pages.annotations.retain(|_, key| !read.contains(key));
        let parts = CatalogPartitions::load(&self.manifests, &pages).await?;
        collect_referenced_keys(snapshot, &parts, out);
        read.extend(page_keys(&pages).into_iter().map(str::to_owned));
        Ok(())
    }

    async fn list_by_kind(&self) -> Result<Vec<(&'static str, Vec<StoredFile>)>, CoreError> {
        let mut out = Vec::new();
        for kind in DATA_KINDS {
            let root = Path::from(format!("{DATA_PREFIX}/{kind}"));
            out.push((kind, self.list_files(root).await?));
        }
        let mut pages = Vec::new();
        for kind in PAGE_KINDS {
            let prefix = self.manifests.prefixed_key(kind);
            let root = self.manifests.kv().directory(&prefix);
            pages.append(&mut self.list_files(root).await?);
        }
        out.push(("pages", pages));
        // The snapshots themselves are not deleted, but uploads that a crash interrupted are.
        let mut uploads = self.list_files(self.manifests.snapshots_root()).await?;
        uploads.retain(|file| file.path.contains('#'));
        out.push(("snapshots", uploads));
        Ok(out)
    }

    async fn list_snapshots(&self) -> Result<Vec<(SnapshotSeq, StoredFile)>, CoreError> {
        let mut out = Vec::new();
        let files = self.list_files(self.manifests.snapshots_root()).await?;
        let files = files.into_iter().map(|file| (file.path.clone(), file));
        let mut files: BTreeMap<String, StoredFile> = files.collect();
        for seq in self.manifests.list_snapshots().await? {
            let path = self.manifests.snapshot_object(seq);
            if let Some(file) = files.remove(path.as_ref()) {
                out.push((seq, file));
            }
        }
        Ok(out)
    }

    pub(crate) async fn list_files(&self, root: Path) -> Result<Vec<StoredFile>, CoreError> {
        if let Some(local) = self.manifests.kv().local_root_of(&self.store) {
            return local_files::list(local, root).await;
        }
        let listed = list_all(&self.store, &root).await?.into_iter();
        let files = listed.map(|meta| StoredFile {
            path: meta.location.to_string(),
            bytes: meta.size,
            changed_ms: u64::try_from(meta.last_modified.timestamp_millis()).unwrap_or(0),
        });
        Ok(files.collect())
    }

    /// Deletes objects of the store and returns how many of them there were.
    pub(crate) async fn delete_files(&self, doomed: Vec<String>) -> Result<u64, CoreError> {
        if let Some(root) = self.manifests.kv().local_root_of(&self.store) {
            return local_files::delete(root, doomed).await;
        }
        let doomed = doomed.iter().map(|path| Path::from(path.as_str()));
        delete_objects(&self.store, doomed).await
    }

    async fn retire_snapshots(&self, outdated: Vec<SnapshotSeq>) -> Result<(), CoreError> {
        let manifests = &self.manifests;
        run_bounded(outdated, MAX_CONCURRENT_IO, |seq| manifests.retire(seq))
            .await
            .map(|_| ())
    }
}
