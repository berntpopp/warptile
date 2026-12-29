//! Garbage collection of unreferenced objects on [`WarptileEngine`].

use std::collections::{BTreeMap, BTreeSet};
use std::time::Duration;

use object_store::path::Path;
use object_store::{ObjectMeta, ObjectStoreExt as _};
use warptile_core::{CoreError, SnapshotSeq};

use crate::engine::{DATA_PREFIX, WarptileEngine};
use crate::engine_rebase::collect_referenced_keys;
use crate::frame::{MAX_CONCURRENT_IO, delete_objects, run_bounded, store_err};
use crate::kv::ObjectStoreCatalogKv;
use crate::manifest::PartitionPointers;
use crate::manifest_manager::now_epoch_ms;
use crate::memwal::ShardedMemWal;
use crate::memwal_segment::{is_segment_key, segment_epoch};
use crate::pack_files::{PackOwners, PackUse};
use crate::partitions::CatalogPartitions;

/// Default minimum age before an object this engine did not supersede may be deleted.
pub const DEFAULT_GC_GRACE: Duration = Duration::from_hours(24);

pub(crate) const DATA_KINDS: [&str; 7] = [
    "tiles",
    "summaries",
    "columns",
    "annotations",
    "vectors",
    "wal",
    "packs",
];

impl WarptileEngine {
    /// Deletes unreferenced objects under `data/`.
    ///
    /// An unreferenced object may still be read by a concurrent reader on an older snapshot or
    /// belong to another writer's commit in progress. Superseded and old-generation objects are
    /// deleted only once older than `EngineConfig::gc_grace` (or immediately when `gc_grace` is
    /// zero), along with unreferenced WAL segments whose epoch is fenced off.
    ///
    /// Returns the number of deleted objects.
    ///
    /// # Errors
    /// Returns object-store listing or deletion errors.
    pub async fn gc_unreferenced_objects(&self) -> Result<u64, CoreError> {
        self.collect_garbage(self.config.gc_grace).await
    }

    pub(crate) async fn collect_garbage(&self, grace: Duration) -> Result<u64, CoreError> {
        // List before loading the manifest: whatever is committed in between is seen as live.
        let (mut objects, mut packs) = (Vec::new(), Vec::new());
        for kind in DATA_KINDS {
            let root = Path::from(format!("{DATA_PREFIX}/{kind}"));
            let files = self.list_files(root).await?;
            let list = if kind == "packs" {
                &mut packs
            } else {
                &mut objects
            };
            list.extend(files);
        }

        let mut live = BTreeSet::new();
        collect_referenced_keys(&self.committed, &self.committed_partitions, &mut live);
        collect_referenced_keys(&self.staged, &self.partitions, &mut live);
        let mut latest = self
            .manifests
            .load_latest()
            .await?
            .ok_or_else(|| CoreError::NotFound("manifest disappeared".to_owned()))?;
        latest.partitions =
            crate::engine_recover::resolve_snapshot_pointers(&self.manifests, &latest).await?;
        let pages = latest.partitions.without_people();
        let latest_parts = CatalogPartitions::load(&self.manifests, &pages).await?;
        collect_referenced_keys(&latest, &latest_parts, &mut live);
        let tail = ShardedMemWal::discover_tail(
            &self.store,
            DATA_PREFIX,
            latest.last_lsn,
            latest.wal_floor_epoch,
            &live,
        )
        .await?;
        live.extend(tail.into_iter().map(|(seg, _)| seg.object_key));

        let grace_ms = u64::try_from(grace.as_millis()).unwrap_or(u64::MAX);
        let cutoff = now_epoch_ms().saturating_sub(grace_ms);
        let mut recent_packs: BTreeMap<u64, BTreeSet<String>> = BTreeMap::new();
        if !grace.is_zero() {
            let mut read_pages: BTreeSet<String> =
                page_keys(&pages).into_iter().map(str::to_owned).collect();
            let mut replaced_ms = latest.created_at_epoch_ms;
            let mut seq = latest.seq;
            while replaced_ms >= cutoff && seq.0 > 0 {
                seq = SnapshotSeq(seq.0.saturating_sub(1));
                let mut older = match self.manifests.load(seq).await {
                    Ok(older) => older,
                    Err(CoreError::NotFound(_)) => break,
                    Err(e) => return Err(e),
                };
                replaced_ms = older.created_at_epoch_ms;
                older.partitions =
                    match crate::engine_recover::resolve_snapshot_pointers(&self.manifests, &older)
                        .await
                    {
                        Ok(ptrs) => ptrs,
                        // An erasure purged this snapshot's L1 directory shards; nobody can open it.
                        Err(CoreError::NotFound(_)) => continue,
                        Err(e) => return Err(e),
                    };
                let mut older_pages = older.partitions.without_people();
                older_pages.tile.retain(|_, key| !read_pages.contains(key));
                older_pages.vec.retain(|_, key| !read_pages.contains(key));
                older_pages
                    .vectors
                    .retain(|_, key| !read_pages.contains(key));
                older_pages.ann.retain(|_, key| !read_pages.contains(key));
                older_pages.tiles.retain(|_, key| !read_pages.contains(key));
                older_pages
                    .annotations
                    .retain(|_, key| !read_pages.contains(key));
                match CatalogPartitions::load(&self.manifests, &older_pages).await {
                    Ok(parts) => {
                        collect_referenced_keys(&older, &parts, &mut live);
                        read_pages.extend(page_keys(&older_pages).into_iter().map(str::to_owned));
                        for (page, key) in &older.partitions.pack {
                            recent_packs.entry(*page).or_default().insert(key.clone());
                        }
                    }
                    Err(CoreError::NotFound(_)) => {}
                    Err(e) => return Err(e),
                }
            }
        }
        let owners = PackOwners {
            latest: &latest,
            recent: &recent_packs,
        };
        let packs = self.users_of_packs(packs, &owners).await?.into_iter();
        let packs = packs.filter(|(_, user)| *user == PackUse::Nobody);
        objects.retain(|file| !live.contains(&file.path));
        objects.extend(packs.map(|(file, _)| file));
        let doomed = objects.into_iter().filter(|file| {
            let key = file.path.as_str();
            let past_grace = grace.is_zero() || file.changed_ms < cutoff;
            past_grace
                || (is_segment_key(key)
                    && segment_epoch(key).is_some_and(|e| e < latest.wal_floor_epoch))
        });
        self.delete_files(doomed.map(|file| file.path).collect())
            .await
    }

    /// Fails unless every key exists. Guards a commit against objects that another engine's
    /// garbage collection removed while the commit was being prepared.
    pub(crate) async fn verify_objects_exist<'a>(
        &self,
        keys: impl IntoIterator<Item = &'a String>,
    ) -> Result<(), CoreError> {
        run_bounded(keys, MAX_CONCURRENT_IO, |key| async move {
            match self.store.head(&Path::from(key.as_str())).await {
                Ok(_) => Ok(()),
                Err(object_store::Error::NotFound { .. }) => Err(CoreError::NotFound(format!(
                    "object {key} disappeared before its commit; nothing was committed"
                ))),
                Err(e) => Err(store_err(&e)),
            }
        })
        .await?;
        Ok(())
    }

    /// Deletes every catalog page that the current snapshot does not reference. Older snapshots
    /// can then no longer be loaded, which is the point after a GDPR shred: their pages still
    /// describe the erased subject.
    pub(crate) async fn purge_catalog_history(&self) -> Result<u64, CoreError> {
        let kv: &ObjectStoreCatalogKv = self.manifests.kv();
        let mut live: BTreeSet<String> = page_keys(&self.committed.partitions)
            .into_iter()
            .map(str::to_owned)
            .collect();
        live.extend(self.collect_v9_live_keys(&self.committed).await?);
        let mut doomed = Vec::new();
        for namespace in [
            "cs/", "subj/", "pack/", "tile/", "vec/", "ann/", "dir/", "meta/",
        ] {
            let prefix = self.manifests.prefixed_key(namespace);
            for (key, meta) in kv.list_objects(&prefix).await? {
                if !live.contains(key.as_str()) {
                    doomed.push(meta.location);
                }
            }
        }
        delete_objects(&self.store, doomed).await
    }
}

/// Keys of all catalog pages that `ptrs` refers to.
pub(crate) fn page_keys(ptrs: &PartitionPointers) -> BTreeSet<&str> {
    ptrs.cs
        .values()
        .chain(ptrs.callsets.values())
        .chain(ptrs.subjects.values())
        .chain(ptrs.subj.values())
        .chain(ptrs.pack.values())
        .chain(ptrs.tile.values())
        .chain(ptrs.vec.values())
        .chain(ptrs.vectors.values())
        .chain(ptrs.ann.values())
        .chain(ptrs.tiles.values())
        .chain(ptrs.annotations.values())
        .map(String::as_str)
        .collect()
}

/// Every object below `root`.
pub(crate) async fn list_all(
    store: &std::sync::Arc<dyn object_store::ObjectStore>,
    root: &Path,
) -> Result<Vec<ObjectMeta>, CoreError> {
    let mut out = Vec::new();
    let mut dirs = vec![root.clone()];
    while let Some(dir) = dirs.pop() {
        match store.list_with_delimiter(Some(&dir)).await {
            Ok(listing) => {
                dirs.extend(listing.common_prefixes);
                out.extend(listing.objects);
            }
            Err(object_store::Error::NotFound { .. }) => {}
            Err(e) => return Err(store_err(&e)),
        }
    }
    Ok(out)
}
