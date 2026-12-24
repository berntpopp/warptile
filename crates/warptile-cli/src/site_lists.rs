//! Site lists of bulk loads under `<store>/warptile_meta/site_lists/`, see [`warptile_io::SiteList`].

use std::collections::BTreeSet;
use std::fs;
use std::io::ErrorKind;
use std::path::{Path, PathBuf};

use warptile_capsule::WarpCapsuleReader;
use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{CallsetId, ContigId, CoreError, EnvelopeCryptor, crash_point};
use warptile_io::{CohortVariantSite, SiteList};

use crate::store_lock::{atomic_write_bytes, sync_dir};

const SITE_LISTS_DIR: &str = "site_lists";
const EXTENSION: &str = "wslt";

/// Directory of the site lists of a store.
pub struct SiteLists {
    dir: PathBuf,
}

fn io_error(what: &str, path: &Path, e: &std::io::Error) -> CoreError {
    CoreError::Storage(format!("{what} {}: {e}", path.display()))
}

impl SiteLists {
    /// Site lists under the metadata directory `meta_root`.
    pub fn new(meta_root: &Path) -> Self {
        Self {
            dir: meta_root.join(SITE_LISTS_DIR),
        }
    }

    fn path(&self, list_id: u64) -> PathBuf {
        self.dir.join(format!("{list_id:016x}.{EXTENSION}"))
    }

    fn ids(&self) -> Result<Vec<u64>, CoreError> {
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
    pub fn erase_stars(
        &self,
        engine: &WarptileEngine,
        mut sites: BTreeSet<(ContigId, u32)>,
    ) -> Result<(), CoreError> {
        for live in engine.sites_with_live_star_calls(&sites)? {
            sites.remove(&live);
        }
        self.erase(&[], &sites)
    }

    /// Erases alleles that no remaining subject carries.
    ///
    /// # Errors
    /// Returns read, decoding, or write errors.
    pub fn erase_alleles(&self, gone: &[CohortVariantSite]) -> Result<(), CoreError> {
        self.erase(gone, &BTreeSet::new())
    }

    fn erase(
        &self,
        gone: &[CohortVariantSite],
        stars: &BTreeSet<(ContigId, u32)>,
    ) -> Result<(), CoreError> {
        if gone.is_empty() && stars.is_empty() {
            return Ok(());
        }
        for id in self.ids()? {
            let bytes = self.read(id)?;
            if let Some(kept) = SiteList::open(&bytes)?.without_alleles(gone, stars)? {
                self.save(Some(&kept))?;
            }
        }
        Ok(())
    }

    /// Removes the lists that no active callset refers to.
    ///
    /// # Errors
    /// Returns read, decoding, or removal errors.
    pub fn remove_unused(&self, engine: &WarptileEngine) -> Result<(), CoreError> {
        let shredded = &engine.staged_snapshot().shredded_subjects;
        let active: BTreeSet<CallsetId> = engine
            .callsets()
            .filter(|(_, c)| c.status == CallsetStatus::Active && !shredded.contains(&c.subject))
            .map(|(id, _)| *id)
            .collect();
        let mut removed = false;
        for id in self.ids()? {
            if SiteList::open(&self.read(id)?)?
                .callsets()
                .is_disjoint(&active)
            {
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
