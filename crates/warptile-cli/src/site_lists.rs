//! Site lists under `<store>/warptile_meta/`, see [`warptile_io::SiteList`]: those of bulk loads in
//! `site_lists/`, and in `site_names/` those that the capsules of locus-only stores refer to.

use std::collections::BTreeSet;
use std::fs;
use std::io::ErrorKind;
use std::path::{Path, PathBuf};

use warptile_capsule::WarpCapsuleReader;
use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{
    AlleleUidHashSet, CallsetId, ContigId, CoordSystemDigest, CoreError, EnvelopeCryptor,
    crash_point,
};
use warptile_io::{CohortVariantSite, SiteList};

use crate::slot_capsule::{Lists, SlotCapsule};
use crate::store_lock::{atomic_write_bytes, sync_dir};
use crate::store_prune::is_set_aside;

pub(crate) const SITE_LISTS_DIR: &str = "site_lists";
pub(crate) const SITE_NAMES_DIR: &str = "site_names";
const EXTENSION: &str = "wslt";

/// Directory of the site lists of a store.
#[derive(Debug, Clone)]
pub struct SiteLists {
    meta_root: PathBuf,
    dir: PathBuf,
}

fn io_error(what: &str, path: &Path, e: &std::io::Error) -> CoreError {
    CoreError::Storage(format!("{what} {}: {e}", path.display()))
}

impl SiteLists {
    /// Site lists of the bulk loads under the metadata directory `meta_root`.
    pub fn new(meta_root: &Path) -> Self {
        Self {
            dir: meta_root.join(SITE_LISTS_DIR),
            meta_root: meta_root.to_path_buf(),
        }
    }

    /// Site lists of the capsules of a locus-only store.
    pub fn names(meta_root: &Path) -> Self {
        Self {
            dir: meta_root.join(SITE_NAMES_DIR),
            meta_root: meta_root.to_path_buf(),
        }
    }

    fn path(&self, list_id: u64) -> PathBuf {
        self.dir.join(format!("{list_id:016x}.{EXTENSION}"))
    }

    /// Identifiers of the lists, ascending.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the directory cannot be read.
    pub fn ids(&self) -> Result<Vec<u64>, CoreError> {
        let entries = match fs::read_dir(&self.dir) {
            Err(e) if e.kind() == ErrorKind::NotFound => return Ok(Vec::new()),
            entries => entries.map_err(|e| io_error("read", &self.dir, &e))?,
        };
        let mut ids = Vec::new();
        for entry in entries {
            let path = entry.map_err(|e| io_error("read", &self.dir, &e))?.path();
            if path.extension().is_some_and(|e| e == EXTENSION)
                && let Some(stem) = path.file_stem().and_then(|s| s.to_str())
                && let Ok(id) = u64::from_str_radix(stem, 16)
            {
                ids.push(id);
            }
        }
        ids.sort_unstable();
        Ok(ids)
    }

    /// Identifier for a new list. The store must be locked for writing.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the directory cannot be read.
    pub fn next_id(&self) -> Result<u64, CoreError> {
        Ok(self.ids()?.last().map_or(1, |id| id.saturating_add(1)))
    }

    /// Stores an encoded list, if the load made one.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on write failure or an error for damaged `bytes`.
    pub fn save(&self, bytes: Option<&[u8]>) -> Result<(), CoreError> {
        let Some(bytes) = bytes else {
            return Ok(());
        };
        atomic_write_bytes(&self.path(SiteList::open(bytes)?.list_id()), bytes)
    }

    /// Reads the encoded list `list_id`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if it is missing or unreadable.
    pub fn read(&self, list_id: u64) -> Result<Vec<u8>, CoreError> {
        let path = self.path(list_id);
        fs::read(&path).map_err(|e| io_error("read site list", &path, &e))
    }

    /// Every list with its identifier.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if one is unreadable.
    pub fn read_all(&self) -> Result<Vec<(u64, Vec<u8>)>, CoreError> {
        let lists = self.ids()?.into_iter();
        lists.map(|id| Ok((id, self.read(id)?))).collect()
    }

    /// Removes the list `list_id`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on failure.
    pub fn remove(&self, list_id: u64) -> Result<(), CoreError> {
        let path = self.path(list_id);
        crash_point();
        fs::remove_file(&path).map_err(|e| io_error("remove", &path, &e))?;
        sync_dir(&self.dir)
    }

    /// Sites at which the callsets call `*`, which may have no other carrier. All sites with `*` if
    /// a capsule cannot be read, for example because its subject was shredded before.
    ///
    /// # Errors
    /// Returns read or decoding errors of the lists.
    pub async fn star_sites(
        &self,
        engine: &WarptileEngine,
        cryptor: Option<&dyn EnvelopeCryptor>,
        callsets: &[CallsetId],
    ) -> Result<BTreeSet<(ContigId, u32)>, CoreError> {
        let mut sites = BTreeSet::new();
        for id in self.ids()? {
            let bytes = self.read(id)?;
            let list = SiteList::open(&bytes)?;
            for callset in callsets.iter().filter(|c| list.callsets().contains(c)) {
                let capsule = engine.read_callset_capsule(*callset).await;
                let data = capsule.and_then(|c| WarpCapsuleReader::open(&c, cryptor)?.read_all());
                sites.extend(list.star_sites(data.ok().as_ref())?);
            }
        }
        Ok(sites)
    }

    /// Erases `*` at those of the `sites` where no live callset calls it any more.
    ///
    /// # Errors
    /// Returns query, read, decoding, or write errors.
    pub async fn erase_stars(
        &self,
        engine: &WarptileEngine,
        mut sites: BTreeSet<(ContigId, u32)>,
    ) -> Result<(), CoreError> {
        for live in engine.sites_with_live_star_calls(&sites)? {
            sites.remove(&live);
        }
        self.erase(engine, &[], &sites).await
    }

    /// Alleles with bases that the lines of the list `id` name.
    ///
    /// # Errors
    /// Returns read and decoding errors.
    pub fn linear_sites(
        &self,
        id: u64,
        coord_system: CoordSystemDigest,
    ) -> Result<Vec<CohortVariantSite>, CoreError> {
        SiteList::open(&self.read(id)?)?.linear_sites(coord_system)
    }

    /// Erases alleles that no live callset carries. A list keeps those that a callset of its load
    /// needs that was set aside.
    ///
    /// # Errors
    /// Returns read, decoding, or write errors.
    pub async fn erase_alleles(
        &self,
        engine: &WarptileEngine,
        gone: &[CohortVariantSite],
    ) -> Result<(), CoreError> {
        self.erase(engine, gone, &BTreeSet::new()).await
    }

    async fn erase(
        &self,
        engine: &WarptileEngine,
        gone: &[CohortVariantSite],
        stars: &BTreeSet<(ContigId, u32)>,
    ) -> Result<(), CoreError> {
        if gone.is_empty() && stars.is_empty() {
            return Ok(());
        }
        let is_aside = |id: &&CallsetId| {
            let callset = engine.callset(**id);
            callset.is_some_and(|c| c.status.is_set_aside() && c.location.is_some())
        };
        let mut read = Lists::new(engine, Self::names(&self.meta_root));
        for id in self.ids()? {
            let bytes = self.read(id)?;
            let list = SiteList::open(&bytes)?;
            let mut stars = stars.clone();
            let mut needed = AlleleUidHashSet::default();
            if engine.storage_profile().is_locus_only() {
                // Capsules refer to lines, also those of callsets that are current again.
                for callset in list.callsets() {
                    if let Ok(capsule) = SlotCapsule::read(engine, &mut read, *callset).await {
                        needed.extend(capsule.alleles().iter().copied());
                    }
                }
            } else {
                for callset in list.callsets().iter().filter(is_aside) {
                    let cryptor = engine.cryptor().map(|c| &**c);
                    let capsule = engine.read_callset_capsule(*callset).await;
                    let data =
                        capsule.and_then(|c| WarpCapsuleReader::open(&c, cryptor)?.read_all());
                    // Without its key the callset is lost anyway, with or without the list.
                    let Ok(data) = data else { continue };
                    for site in list.star_sites(Some(&data))? {
                        stars.remove(&site);
                    }
                    needed.extend(data.records.iter().map(|r| r.allele_uid));
                }
            }
            engine.partitions().callsets.ensure_read()?;
            let gone = gone.iter().filter(|s| !needed.contains(&s.allele_uid));
            let gone: Vec<CohortVariantSite> = gone.cloned().collect();
            // Only capsules with genotypes have hom-ref runs over the lines.
            let keep_positions = !engine.storage_profile().is_locus_only();
            if let Some(kept) = list.without_alleles(&gone, &stars, keep_positions)? {
                self.save(Some(&kept))?;
            }
        }
        Ok(())
    }

    /// Removes the lists of loads that were interrupted before the store had their callsets, whose
    /// numbers are used again. Every command calls this before it stores new callsets, so that only the
    /// newest lists can be of this kind.
    ///
    /// # Errors
    /// Returns read, decoding, or removal errors.
    pub fn remove_interrupted(&self, engine: &WarptileEngine) -> Result<(), CoreError> {
        for id in self.ids()?.into_iter().rev() {
            let bytes = self.read(id)?;
            let list = SiteList::open(&bytes)?;
            if list.callsets().iter().any(|c| engine.callset(*c).is_some()) {
                break;
            }
            engine.partitions().callsets.ensure_read()?;
            self.remove(id)?;
        }
        Ok(())
    }

    /// Removes the lists that no stored callset refers to.
    ///
    /// # Errors
    /// Returns read, decoding, or removal errors.
    pub fn remove_unused(&self, engine: &WarptileEngine) -> Result<(), CoreError> {
        let shredded = &engine.staged_snapshot().shredded_subjects;
        let is_stored = |id: &CallsetId| {
            engine.callset(*id).is_some_and(|c| {
                (c.status == CallsetStatus::Active || is_set_aside(c.status, c.location.is_some()))
                    && !shredded.contains(&c.subject)
            })
        };
        let mut removed = false;
        for id in self.ids()? {
            let bytes = self.read(id)?;
            let list = SiteList::open(&bytes)?;
            if !list.callsets().iter().any(is_stored) {
                engine.partitions().callsets.ensure_read()?;
                let path = self.path(id);
                crash_point();
                fs::remove_file(&path).map_err(|e| io_error("remove", &path, &e))?;
                removed = true;
            }
        }
        if removed {
            sync_dir(&self.dir)?;
        }
        Ok(())
    }
}
