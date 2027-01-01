//! The site index of a [`StoreMeta`]: the alleles that the files of the current callsets name.
//!
//! A command that adds or removes a few alleles does not load the others. It notes what changes, and
//! saving decodes and writes the windows concerned only.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::ErrorKind;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, PoisonError};

use sha2::{Digest as _, Sha256};
use warptile_capsule::WarpCapsuleData;
use warptile_catalog::frame::{decode_frame, encode_frame};
use warptile_catalog::{ManifestSnapshot, WarptileEngine, allele_list_digest};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AlleleUid, CoreError, WindowId, crash_point};
use warptile_io::CohortVariantSite;

use super::{
    ALLELES_WMETA_FILE, LEGACY_ALLELES_JSON_FILE, StoreMeta, read_text, remove_file_if_exists,
};
use crate::store_lock::{META_DIR, atomic_write_bytes, sync_dir};
use crate::store_meta_bin::{
    decode_alleles_wmeta, encode_alleles_wmeta, extract_cohort_site, record_is_indexable,
    sort_and_dedup_sites,
};
use crate::store_sites::{self, RegionSites, SiteBlock, SiteFile, sites_of};

const PENDING_SITES_FILE: &str = "pending_sites.wmeta";
const MAGIC_PENDING_SITES: [u8; 8] = *b"WPST\x02\x00\x00\x00";

/// Staged sites awaiting catalog commit, bound to the pre-commit snapshot's data state so
/// header-only writer-claim snapshots (`ensure_writer`) never satisfy the commit check early.
pub(crate) struct PendingSites {
    pub(crate) before_seq: u64,
    pub(crate) before_data_digest: [u8; 32],
    pub(crate) sites: Vec<CohortVariantSite>,
}

impl PendingSites {
    /// Returns `true` only when `snapshot` is strictly newer than the pre-commit snapshot AND its
    /// data state (`last_lsn`, `counts`, `partitions`) changed.
    pub(crate) fn is_committed_in(&self, snapshot: &ManifestSnapshot) -> Result<bool, CoreError> {
        Ok(snapshot.seq.0 > self.before_seq && self.has_data_changes(snapshot)?)
    }

    /// Returns `true` when `snapshot`'s data state (`last_lsn`, `counts`, `partitions`) differs
    /// from the pre-commit snapshot (e.g., durable WAL entries replayed into `staged_snapshot()`
    /// before `flush()`). Header-only writer-claim snapshots (`ensure_writer`) return `false`.
    pub(crate) fn has_data_changes(&self, snapshot: &ManifestSnapshot) -> Result<bool, CoreError> {
        Ok(snapshot_data_digest(snapshot)? != self.before_data_digest)
    }
}

fn snapshot_data_digest(snapshot: &ManifestSnapshot) -> Result<[u8; 32], CoreError> {
    let payload = serde_json::to_vec(&(&snapshot.last_lsn, &snapshot.counts, &snapshot.partitions))
        .map_err(|e| CoreError::Codec(format!("encode snapshot data digest: {e}")))?;
    Ok(Sha256::digest(&payload).into())
}

/// Where newly indexed sites awaiting commit are stored (avoids cloning full `SiteIndex`, #69).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
enum StagedSource {
    #[default]
    Inline,
    Added,
    Sites,
}

/// The sites on disk and what changes in them.
#[derive(Debug, Clone, Default)]
pub(super) struct SiteIndex {
    /// Whether `sites` are all sites, with every change. Otherwise it is empty.
    is_loaded: bool,
    /// Sorted by `(contig, pos_0based, allele_uid)`.
    sites: Vec<CohortVariantSite>,
    /// Sorted sites that join those on disk, unless all are loaded.
    added: Vec<CohortVariantSite>,
    /// Newly indexed sites awaiting commit when `is_loaded` already held prior sites.
    staged: Vec<CohortVariantSite>,
    /// Tracks whether pending sites can be borrowed directly from `added` or `sites` without clone.
    staged_source: StagedSource,
    /// Alleles that leave those on disk, unless all are loaded.
    removed: BTreeSet<AlleleUid>,
    /// Windows whose sites were changed and saved.
    changed: BTreeSet<WindowId>,
    only_adds: bool,
}

/// See [`StoreMeta::window_alleles`].
pub struct WindowAlleles<'a> {
    loaded: &'a [CohortVariantSite],
    file: Option<Mutex<SiteFile>>,
}

impl WindowAlleles<'_> {
    fn block(file: &Mutex<SiteFile>, window: WindowId) -> Result<Option<SiteBlock>, CoreError> {
        let block = {
            let mut file = file.lock().unwrap_or_else(PoisonError::into_inner);
            file.window(window)?
        };
        block.map(|(bytes, entry)| bytes.unpack(&entry)).transpose()
    }

    /// The sites of `window` with their alleles.
    ///
    /// # Errors
    /// Same as [`Self::of`].
    pub fn labels_of(&self, window: WindowId) -> Result<SiteBlock, CoreError> {
        let block = match &self.file {
            Some(file) => Self::block(file, window)?,
            None => None,
        };
        block.map_or_else(|| SiteBlock::from_sites(sites_of(self.loaded, window)), Ok)
    }

    /// Alleles of `window`, by position and identifier.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors, and checksum or decoding errors.
    pub fn of(&self, window: WindowId) -> Result<Vec<AlleleUid>, CoreError> {
        let Some(file) = &self.file else {
            let sites = sites_of(self.loaded, window).iter();
            return Ok(sites.map(|s| s.allele_uid).collect());
        };
        Self::block(file, window)?.map_or_else(|| Ok(Vec::new()), |block| block.alleles())
    }

    /// [`allele_list_digest`] of [`Self::of`], which needs no identifiers.
    ///
    /// # Errors
    /// Same as [`Self::of`].
    pub fn digest_of(&self, window: WindowId) -> Result<[u8; 32], CoreError> {
        let block = match &self.file {
            Some(file) => Self::block(file, window)?,
            None => None,
        };
        Ok(match block {
            Some(block) => *block.digest(),
            None => allele_list_digest(sites_of(self.loaded, window).iter().map(|s| &s.allele_uid)),
        })
    }
}

impl StoreMeta {
    fn sites_path(&self) -> PathBuf {
        self.root.join(ALLELES_WMETA_FILE)
    }

    /// The sites on disk, for reading window by window; `None` without any or if their format must be
    /// read as a whole.
    fn open_sites(&self) -> Result<Option<SiteFile>, CoreError> {
        SiteFile::open(&self.sites_path())
    }

    /// Lazily loads all sites (falling back to legacy `alleles.json` for backward compatibility) if
    /// they have not been loaded yet.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt allele sidecar files.
    pub fn ensure_alleles_loaded(&mut self) -> Result<(), CoreError> {
        if self.index.is_loaded {
            return Ok(());
        }
        let mut sites = match self.open_sites()? {
            Some(mut file) => file.sites()?,
            None => read_older(
                &self.sites_path(),
                &self.root.join(LEGACY_ALLELES_JSON_FILE),
            )?,
        };
        let removed = std::mem::take(&mut self.index.removed);
        if !removed.is_empty() {
            sites.retain(|site| !removed.contains(&site.allele_uid));
        }
        self.index.sites = sites;
        self.index.is_loaded = true;
        let had_staged_added = std::mem::take(&mut self.index.staged_source) == StagedSource::Added;
        let added = std::mem::take(&mut self.index.added);
        if had_staged_added && !added.is_empty() {
            self.index_sites(added);
        } else if !added.is_empty() {
            self.index.sites.extend(added);
            sort_and_dedup_sites(&mut self.index.sites);
        }
        Ok(())
    }

    /// Loads all sites if their file has a format that must be read as a whole. Everything that
    /// changes sites needs this before.
    pub(super) fn load_older_sites(&mut self) -> Result<(), CoreError> {
        if self.open_sites()?.is_none() {
            self.ensure_alleles_loaded()?;
        }
        Ok(())
    }

    /// Writes the windows whose sites changed, or all if they are loaded.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on write failure.
    pub fn save_sites(&mut self) -> Result<(), CoreError> {
        let path = self.sites_path();
        if self.index.is_loaded {
            let all = store_sites::all_windows(&self.index.sites)?;
            store_sites::write(&path, None, &all)?;
            self.index.staged.clear();
            self.index.staged_source = StagedSource::Inline;
        } else {
            let mut stored = self.open_sites()?;
            let changes = match &mut stored {
                Some(file) => store_sites::edit(file, &self.index.added, &self.index.removed)?,
                None => return Err(CoreError::NotFound(path.display().to_string())),
            };
            store_sites::write(&path, stored, &changes)?;
            self.index.changed.extend(changes.into_keys());
            self.index.added.clear();
            self.index.staged.clear();
            self.index.staged_source = StagedSource::Inline;
            self.index.removed.clear();
        }
        if remove_file_if_exists(&self.root.join(LEGACY_ALLELES_JSON_FILE))? {
            sync_dir(&self.root)?;
        }
        Ok(())
    }

    /// Durably stages newly indexed sites to `pending_sites.wmeta` before a local catalog commit,
    /// leaving `alleles.wmeta` untouched while the commit runs so concurrent readers never see
    /// uncommitted `AC=0, AN=0` sites.
    ///
    /// # Errors
    /// Returns encoding or write errors.
    pub fn stage_pending_sites(&mut self, snapshot: &ManifestSnapshot) -> Result<(), CoreError> {
        let to_stage: &[CohortVariantSite] = match (self.index.is_loaded, self.index.staged_source)
        {
            (false, StagedSource::Added) => &self.index.added,
            (true, StagedSource::Sites) => &self.index.sites,
            _ => {
                if !self.index.staged.is_empty() {
                    sort_and_dedup_sites(&mut self.index.staged);
                }
                &self.index.staged
            }
        };
        if to_stage.is_empty() {
            return Ok(());
        }
        let mut w = WireWriter::new();
        w.write_u64(snapshot.seq.0);
        w.write_raw(&snapshot_data_digest(snapshot)?);
        w.write_raw(&encode_alleles_wmeta(to_stage)?);
        let bytes = encode_frame(MAGIC_PENDING_SITES, w.as_slice())?;
        atomic_write_bytes(&self.root.join(PENDING_SITES_FILE), &bytes)
    }

    /// Commits staged sites into `alleles.wmeta` after the catalog manifest has committed, then
    /// removes `pending_sites.wmeta`.
    ///
    /// # Errors
    /// Returns storage or encoding errors.
    pub fn commit_staged_sites(&mut self) -> Result<(), CoreError> {
        self.save_sites()?;
        clear_pending_sites_in(&self.root)
    }

    /// Overlays staged sites onto a reader's `StoreMeta` only when the snapshot already includes
    /// them (a real data commit after staging) or the log has live calls of them. Before the writer
    /// acknowledged any (including after `ensure_writer()`'s header-only claim commit), returns
    /// without touching `self` so no `AC=0, AN=0` sites leak.
    ///
    /// # Errors
    /// Returns read, decoding, or tile query errors.
    pub fn overlay_pending_sites(
        &mut self,
        state_root: &Path,
        engine: &WarptileEngine,
    ) -> Result<(), CoreError> {
        let Some(mut pending) = load_pending_sites(state_root)? else {
            return Ok(());
        };
        if pending.sites.is_empty() {
            return Ok(());
        }
        if !pending.is_committed_in(&engine.current_snapshot())? {
            // Calls that a running or crashed writer acknowledged are read already, so that their
            // alleles must be listed, whether the writer lives or not.
            if engine.staged_snapshot() == &*engine.current_snapshot() {
                return Ok(());
            }
            let uids: Vec<AlleleUid> = pending.sites.iter().map(|s| s.allele_uid).collect();
            let live = engine.alleles_with_live_calls(&uids, None)?;
            pending.sites.retain(|s| live.contains(&s.allele_uid));
            if pending.sites.is_empty() {
                return Ok(());
            }
        }
        self.ensure_alleles_loaded()?;
        self.index_sites(pending.sites);
        Ok(())
    }

    /// Records the non-reference variant sites of a single ingested capsule.
    pub fn index_capsule(&mut self, data: &WarpCapsuleData) {
        let mut seen = warptile_core::AlleleUidHashSet::default();
        let records = data.records.iter().filter(|r| record_is_indexable(r));
        let records = records.filter(|r| seen.insert(r.allele_uid));
        let sites = records.filter_map(extract_cohort_site).collect();
        self.index_sites(sites);
    }

    /// Merges the distinct sites found by an ingest. Of sites with the same allele, the one that the
    /// store lists stays.
    pub fn index_sites(&mut self, unique_sites: Vec<CohortVariantSite>) {
        if unique_sites.is_empty() {
            return;
        }
        let index = &mut self.index;
        let sites = if index.is_loaded {
            if index.sites.is_empty() && index.staged.is_empty() {
                index.staged_source = StagedSource::Sites;
            } else {
                if index.staged_source == StagedSource::Sites {
                    index.staged = index.sites.clone();
                    index.staged_source = StagedSource::Inline;
                }
                index.staged.extend(unique_sites.iter().cloned());
            }
            &mut index.sites
        } else {
            if !index.removed.is_empty() {
                for site in &unique_sites {
                    index.removed.remove(&site.allele_uid);
                }
            }
            index.staged_source = StagedSource::Added;
            &mut index.added
        };
        if sites.is_empty() {
            *sites = unique_sites;
        } else {
            sites.extend(unique_sites);
        }
        sort_and_dedup_sites(sites);
    }

    /// The listed sites of those of `alleles` that the store lists, in site order.
    fn listed_sites(
        &self,
        alleles: &BTreeSet<AlleleUid>,
    ) -> Result<Vec<CohortVariantSite>, CoreError> {
        let index = &self.index;
        let is_wanted = |site: &&CohortVariantSite| alleles.contains(&site.allele_uid);
        if index.is_loaded {
            return Ok(index.sites.iter().filter(is_wanted).cloned().collect());
        }
        let mut sites = match self.open_sites()? {
            Some(mut file) => store_sites::find(&mut file, alleles)?,
            None => Vec::new(),
        };
        sites.retain(|site| !index.removed.contains(&site.allele_uid));
        sites.extend(index.added.iter().filter(is_wanted).cloned());
        sort_and_dedup_sites(&mut sites);
        Ok(sites)
    }

    /// Those of `alleles` that the store lists, in site order.
    ///
    /// # Errors
    /// Returns read, checksum or decoding errors.
    pub fn listed_among(&self, alleles: &BTreeSet<AlleleUid>) -> Result<Vec<AlleleUid>, CoreError> {
        let sites = self.listed_sites(alleles)?;
        Ok(sites.into_iter().map(|site| site.allele_uid).collect())
    }

    /// All alleles that the store lists.
    ///
    /// # Errors
    /// Returns read, checksum or decoding errors.
    pub fn every_listed(&self) -> Result<BTreeSet<AlleleUid>, CoreError> {
        let index = &self.index;
        let mut out = BTreeSet::new();
        if !index.is_loaded
            && let Some(mut file) = self.open_sites()?
        {
            out.extend(file.alleles()?);
            out.retain(|uid| !index.removed.contains(uid));
        }
        let sites = index.sites.iter().chain(&index.added);
        out.extend(sites.map(|site| site.allele_uid));
        Ok(out)
    }

    /// Removes the alleles `gone` from the site index and returns their sites.
    ///
    /// # Errors
    /// Returns read, checksum or decoding errors.
    pub(crate) fn unlist(
        &mut self,
        gone: &BTreeSet<AlleleUid>,
    ) -> Result<Vec<CohortVariantSite>, CoreError> {
        let dropped = self.listed_sites(gone)?;
        let index = &mut self.index;
        let sites = if index.is_loaded {
            &mut index.sites
        } else {
            index.removed.extend(dropped.iter().map(|s| s.allele_uid));
            &mut index.added
        };
        if !dropped.is_empty() {
            sites.retain(|site| !gone.contains(&site.allele_uid));
            if !index.staged.is_empty() {
                index.staged.retain(|site| !gone.contains(&site.allele_uid));
            }
        }
        Ok(dropped)
    }

    /// Makes `sites`, which must be sorted, all that there are, without saving them.
    pub fn set_sites(&mut self, sites: Vec<CohortVariantSite>) {
        self.index = SiteIndex {
            is_loaded: true,
            sites,
            ..SiteIndex::default()
        };
    }

    /// Returns all sites in canonical `(contig, pos_0based, allele_uid)` sorted order.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] unless [`Self::ensure_alleles_loaded`] was called before.
    pub fn sorted_sites(&self) -> Result<&[CohortVariantSite], CoreError> {
        if self.index.is_loaded {
            return Ok(&self.index.sites);
        }
        Err(CoreError::Storage(
            "the list of alleles was not loaded".to_owned(),
        ))
    }

    /// Sites for reading window by window, as saved last. Stays on disk unless the sites are loaded
    /// already or the file has a format that must be read as a whole.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt allele sidecar files.
    pub fn region_sites(&mut self) -> Result<RegionSites<'_>, CoreError> {
        if !self.index.is_loaded
            && let Some(file) = self.open_sites()?
        {
            return Ok(RegionSites::File(file));
        }
        self.ensure_alleles_loaded()?;
        Ok(RegionSites::Loaded(&self.index.sites))
    }

    /// Reads the alleles of single windows, as saved last.
    ///
    /// # Errors
    /// Same as [`Self::region_sites`].
    pub fn window_alleles(&self) -> Result<WindowAlleles<'_>, CoreError> {
        let file = if self.index.is_loaded {
            None
        } else {
            self.open_sites()?
        };
        Ok(WindowAlleles {
            loaded: &self.index.sites,
            file: file.map(Mutex::new),
        })
    }

    /// Notes that the command only adds callsets. The summary of a window whose alleles stay the same
    /// and whose tiles are not written again is then not checked.
    pub const fn set_only_adds(&mut self) {
        self.index.only_adds = true;
    }

    /// See [`Self::set_only_adds`].
    #[must_use]
    pub const fn only_adds(&self) -> bool {
        self.index.only_adds
    }

    /// Whether the sites of `window` were changed and saved, or may have been.
    #[must_use]
    pub fn has_changed_sites(&self, window: WindowId) -> bool {
        self.index.is_loaded || self.index.changed.contains(&window)
    }
}

/// Reads `pending_sites.wmeta` if an interrupted local write staged new sites before crashing.
///
/// # Errors
/// Returns read or decoding errors.
pub(crate) fn load_pending_sites(state_root: &Path) -> Result<Option<PendingSites>, CoreError> {
    let path = state_root.join(META_DIR).join(PENDING_SITES_FILE);
    let bytes = match fs::read(&path) {
        Ok(bytes) => bytes,
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(CoreError::Storage(format!("read {}: {e}", path.display()))),
    };
    CoreError::reject_newer(MAGIC_PENDING_SITES, &bytes)?;
    let body = decode_frame(MAGIC_PENDING_SITES, &bytes)?;
    let mut cur = WireCursor::new(body);
    let before_seq = cur.read_u64()?;
    let before_data_digest = cur.read_array::<32>()?;
    let sites = decode_alleles_wmeta(cur.read_slice(cur.remaining())?)?;
    Ok(Some(PendingSites {
        before_seq,
        before_data_digest,
        sites,
    }))
}

/// Removes `pending_sites.wmeta` durably after recovery or commit.
///
/// # Errors
/// Returns removal errors.
pub(crate) fn clear_pending_sites(state_root: &Path) -> Result<(), CoreError> {
    clear_pending_sites_in(&state_root.join(META_DIR))
}

fn clear_pending_sites_in(meta_root: &Path) -> Result<(), CoreError> {
    let path = meta_root.join(PENDING_SITES_FILE);
    crash_point();
    match fs::remove_file(&path) {
        Ok(()) => sync_dir(meta_root),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(()),
        Err(e) => Err(CoreError::Storage(format!(
            "remove {}: {e}",
            path.display()
        ))),
    }
}

/// Reads the sites of a store of an older release.
fn read_older(path: &Path, legacy: &Path) -> Result<Vec<CohortVariantSite>, CoreError> {
    if path.exists() {
        let bytes = std::fs::read(path)
            .map_err(|e| CoreError::Storage(format!("read alleles.wmeta: {e}")))?;
        return decode_alleles_wmeta(&bytes);
    }
    if !legacy.exists() {
        return Ok(Vec::new());
    }
    let sites: BTreeMap<String, CohortVariantSite> = serde_json::from_str(&read_text(legacy)?)
        .map_err(|e| CoreError::Codec(format!("parse alleles.json: {e}")))?;
    let mut sites: Vec<CohortVariantSite> = sites.into_values().collect();
    sort_and_dedup_sites(&mut sites);
    Ok(sites)
}
