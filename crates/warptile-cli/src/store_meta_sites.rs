//! The site index of a [`StoreMeta`]: the alleles that the files of the current callsets name.
//!
//! A command that adds or removes a few alleles does not load the others. It notes what changes, and
//! saving decodes and writes the windows concerned only.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::{Mutex, PoisonError};

use warptile_capsule::WarpCapsuleData;
use warptile_catalog::allele_list_digest;
use warptile_core::{AlleleUid, ContigId, CoreError, WindowId};
use warptile_io::CohortVariantSite;

use super::{ALLELES_WMETA_FILE, LEGACY_ALLELES_JSON_FILE, StoreMeta, read_text};
use crate::store_meta_bin::{
    decode_alleles_wmeta, extract_cohort_site, record_is_indexable, sort_and_dedup_sites,
};
use crate::store_sites::{self, RegionSites, SiteFile, sites_of};

/// The sites on disk and what changes in them.
#[derive(Debug, Clone, Default)]
pub(super) struct SiteIndex {
    /// Whether `sites` are all sites, with every change. Otherwise it is empty.
    is_loaded: bool,
    /// Sorted by `(contig, pos_0based, allele_uid)`.
    sites: Vec<CohortVariantSite>,
    /// Sorted sites that join those on disk, unless all are loaded.
    added: Vec<CohortVariantSite>,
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
    fn block(
        file: &Mutex<SiteFile>,
        window: WindowId,
    ) -> Result<Option<store_sites::SiteBlock>, CoreError> {
        let block = {
            let mut file = file.lock().unwrap_or_else(PoisonError::into_inner);
            file.window(window)?
        };
        block.map(|(bytes, entry)| bytes.unpack(&entry)).transpose()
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
        let added = std::mem::take(&mut self.index.added);
        self.index_sites(added);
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
    pub(super) fn save_sites(&mut self) -> Result<(), CoreError> {
        let path = self.sites_path();
        if self.index.is_loaded {
            let all = store_sites::all_windows(&self.index.sites)?;
            return store_sites::write(&path, None, &all);
        }
        let mut stored = self.open_sites()?;
        let changes = match &mut stored {
            Some(file) => store_sites::edit(file, &self.index.added, &self.index.removed)?,
            None => return Err(CoreError::NotFound(path.display().to_string())),
        };
        store_sites::write(&path, stored, &changes)?;
        self.index.changed.extend(changes.into_keys());
        self.index.added.clear();
        self.index.removed.clear();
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
            &mut index.sites
        } else {
            if !index.removed.is_empty() {
                for site in &unique_sites {
                    index.removed.remove(&site.allele_uid);
                }
            }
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

    /// Returns all sites anchored at `(contig, pos_0based)` in `O(log M)` time.
    ///
    /// # Errors
    /// Same as [`Self::sorted_sites`].
    pub fn sites_at(
        &self,
        contig: ContigId,
        pos_0based: u32,
    ) -> Result<&[CohortVariantSite], CoreError> {
        let sites = self.sorted_sites()?;
        let place = (contig, pos_0based);
        let lo = sites.partition_point(|s| (s.contig, s.pos_0based) < place);
        let hi = sites.partition_point(|s| (s.contig, s.pos_0based) <= place);
        Ok(sites.get(lo..hi).unwrap_or_default())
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
