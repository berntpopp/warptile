//! Local sidecar metadata (`contigs.json`, `headers.whdr`, binary Zstd `alleles.wmeta`,
//! `samples.json`, and `.wtl.ann` windows) and GDPR subject sidecar scrubbing alongside a
//! [`warptile_catalog::WarptileEngine`] store directory.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, PoisonError};

use warptile_capsule::{HeaderTemplateStore, WarpCapsuleData};
use warptile_core::{AlleleUid, ConsequenceClass, ContigId, CoreError, SexKaryotype, WindowId};
use warptile_io::{CohortVariantSite, ContigRegistry};
use warptile_stripe::AlleleAnnotationTable;

use crate::import_log::ImportLog;
use crate::store_lock::{META_DIR, atomic_write_bytes, sync_dir};
pub use crate::store_lock::{open_keyring_for_read, open_keyring_for_write};
use crate::store_meta_bin::{
    decode_alleles_wmeta, encode_alleles_wmeta, extract_cohort_site, record_is_indexable,
    record_linear_key, sort_and_dedup_sites,
};

use crate::samples_json::{decode_samples_json, encode_samples_json};
use crate::site_lists::SiteLists;
use crate::store_sites::{self, RegionSites, SiteFile, sites_of};
use crate::subject_table::{SEX, sex_code};

pub(crate) const CONTIGS_FILE: &str = "contigs.json";
pub(crate) const HEADERS_FILE: &str = "headers.whdr";
pub(crate) const ALLELES_WMETA_FILE: &str = "alleles.wmeta";
pub(crate) const LEGACY_ALLELES_JSON_FILE: &str = "alleles.json";
const LEGACY_ALLELE_OWNERS_FILE: &str = "allele_owners.json";
pub(crate) const SAMPLES_FILE: &str = "samples.json";
pub(crate) const ANNOTATIONS_DIR: &str = "annotations";
pub(crate) const COVERAGE_DIR: &str = "coverage";
pub(crate) const REGIONS_DIR: &str = "regions";

/// Persisted sample entry for `.psam` and CLI display.
#[derive(Debug, Clone)]
pub struct SampleEntry {
    /// Subject identifier.
    pub subject_id: u64,
    /// Original sample name (or synthetic `S<id>`).
    pub sample_name: String,
    /// Registered sex karyotype.
    pub karyotype: SexKaryotype,
    /// Further columns of the sample table, such as `batch`.
    pub attributes: BTreeMap<String, String>,
}

impl SampleEntry {
    /// Value of a column of the sample table.
    #[must_use]
    pub fn attribute(&self, name: &str) -> Option<&str> {
        if name == SEX {
            return sex_code(self.karyotype);
        }
        self.attributes.get(name).map(String::as_str)
    }
}

/// See [`StoreMeta::window_alleles`].
pub struct WindowAlleles<'a> {
    loaded: &'a [CohortVariantSite],
    file: Option<Mutex<SiteFile>>,
}

impl WindowAlleles<'_> {
    /// Alleles of `window`, by position and identifier.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors, and checksum or decoding errors.
    pub fn of(&self, window: WindowId) -> Result<Vec<AlleleUid>, CoreError> {
        let Some(file) = &self.file else {
            let sites = sites_of(self.loaded, window).iter();
            return Ok(sites.map(|s| s.allele_uid).collect());
        };
        let block = {
            let mut file = file.lock().unwrap_or_else(PoisonError::into_inner);
            file.window(window)?
        };
        block.map_or_else(
            || Ok(Vec::new()),
            |(bytes, entry)| bytes.unpack(&entry)?.alleles(),
        )
    }
}

/// Sidecar metadata directory accompanying a local Warptile catalog store.
#[derive(Debug, Clone)]
pub struct StoreMeta {
    root: PathBuf,
    /// Bidirectional contig registry.
    pub contigs: ContigRegistry,
    /// SHA-256 deduplicated `VCF` header templates.
    pub headers: HeaderTemplateStore,
    /// Known linear/SV/repeat variant sites sorted and deduplicated by
    /// `(contig, pos_0based, allele_uid)` for `O(log M)` locus and range lookups.
    pub(crate) sites: Vec<CohortVariantSite>,
    /// Known subjects keyed by `GlobalSubjectId.0`.
    pub samples: BTreeMap<u64, SampleEntry>,
    headers_loaded: bool,
    alleles_loaded: bool,
    samples_loaded: bool,
    /// Sites to add to the file, sorted, while `sites` is not loaded.
    added_sites: Vec<CohortVariantSite>,
    /// Why the files with sample names cannot be used, if so.
    names_missing: Option<String>,
}

impl StoreMeta {
    /// Loads all sidecar metadata files from `store_dir` or initializes fresh defaults.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt sidecar files.
    pub fn load_or_init(store_dir: &Path) -> Result<Self, CoreError> {
        let mut meta = Self::load_for_adding(store_dir)?;
        meta.ensure_alleles_loaded()?;
        Ok(meta)
    }

    /// Loads everything but the sites, unless their file has an older format. Sites can be added
    /// and saved, everything else needs [`Self::ensure_alleles_loaded`].
    ///
    /// # Errors
    /// Same as [`Self::load_or_init`].
    pub fn load_for_adding(store_dir: &Path) -> Result<Self, CoreError> {
        let mut meta = Self::load_minimal(store_dir)?;
        meta.ensure_headers_loaded()?;
        meta.ensure_samples_loaded()?;
        if SiteFile::open(&meta.root.join(ALLELES_WMETA_FILE))?.is_none() {
            meta.ensure_alleles_loaded()?;
        }
        Ok(meta)
    }

    /// Loads ONLY `contigs.json` (`< 2 KiB`), deferring `headers.whdr`, `alleles.wmeta`, and
    /// `samples.json` until explicitly requested by a read command.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] if `contigs.json` is corrupt.
    pub fn load_minimal(store_dir: &Path) -> Result<Self, CoreError> {
        let root = store_dir.join(META_DIR);
        let contigs = if root.join(CONTIGS_FILE).exists() {
            let text = read_text(&root.join(CONTIGS_FILE))?;
            serde_json::from_str(&text)
                .map_err(|e| CoreError::Codec(format!("parse contigs.json: {e}")))?
        } else {
            ContigRegistry::grch38_default()
        };
        Ok(Self {
            root,
            contigs,
            headers: HeaderTemplateStore::new(),
            sites: Vec::new(),
            samples: BTreeMap::new(),
            headers_loaded: false,
            alleles_loaded: false,
            samples_loaded: false,
            added_sites: Vec::new(),
            names_missing: None,
        })
    }

    /// Refuses everything that needs the files with sample names, for the reason `missing`.
    pub fn set_names_missing(&mut self, missing: Option<String>) {
        self.names_missing = missing;
    }

    fn require_names(&self) -> Result<(), CoreError> {
        match &self.names_missing {
            Some(missing) => Err(CoreError::Storage(missing.clone())),
            None => Ok(()),
        }
    }

    /// Directory of the annotation layers.
    #[must_use]
    pub fn annotations_dir(&self) -> PathBuf {
        self.root.join(ANNOTATIONS_DIR)
    }

    /// Directory of the coverage of samples.
    #[must_use]
    pub fn coverage_dir(&self) -> PathBuf {
        self.root.join(COVERAGE_DIR)
    }

    /// Directory of the named region sets.
    #[must_use]
    pub fn regions_dir(&self) -> PathBuf {
        self.root.join(REGIONS_DIR)
    }

    /// Records of the input files.
    #[must_use]
    pub fn import_log(&self) -> ImportLog {
        ImportLog::new(&self.root, self.names_missing.clone())
    }

    /// Site lists of the bulk loads.
    #[must_use]
    pub fn site_lists(&self) -> SiteLists {
        SiteLists::new(&self.root)
    }

    /// Site lists of the capsules of a locus-only store.
    #[must_use]
    pub fn name_lists(&self) -> SiteLists {
        SiteLists::names(&self.root)
    }

    /// Lazily loads `headers.whdr` if it has not been loaded yet.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt header store files.
    pub fn ensure_headers_loaded(&mut self) -> Result<(), CoreError> {
        if self.headers_loaded {
            return Ok(());
        }
        self.require_names()?;
        let path = self.root.join(HEADERS_FILE);
        if path.exists() {
            let bytes = fs::read(&path)
                .map_err(|e| CoreError::Storage(format!("read headers.whdr: {e}")))?;
            self.headers = HeaderTemplateStore::wire_decode(&bytes)?;
        }
        self.headers_loaded = true;
        Ok(())
    }

    /// Lazily loads `alleles.wmeta` (falling back to legacy `alleles.json` for backward
    /// compatibility) if alleles have not been loaded yet.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt allele sidecar files.
    pub fn ensure_alleles_loaded(&mut self) -> Result<(), CoreError> {
        if self.alleles_loaded {
            return Ok(());
        }
        let wmeta_path = self.root.join(ALLELES_WMETA_FILE);
        let legacy_path = self.root.join(LEGACY_ALLELES_JSON_FILE);
        if wmeta_path.exists() {
            let bytes = fs::read(&wmeta_path)
                .map_err(|e| CoreError::Storage(format!("read alleles.wmeta: {e}")))?;
            self.sites = decode_alleles_wmeta(&bytes)?;
        } else if legacy_path.exists() {
            let text = read_text(&legacy_path)?;
            let legacy_map: BTreeMap<String, CohortVariantSite> = serde_json::from_str(&text)
                .map_err(|e| CoreError::Codec(format!("parse alleles.json: {e}")))?;
            let mut sites: Vec<CohortVariantSite> = legacy_map.into_values().collect();
            sort_and_dedup_sites(&mut sites);
            self.sites = sites;
        }
        self.alleles_loaded = true;
        let added = std::mem::take(&mut self.added_sites);
        self.index_sites(added);
        Ok(())
    }

    /// Lazily loads `samples.json` if it has not been loaded yet.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt `samples.json`.
    pub fn ensure_samples_loaded(&mut self) -> Result<(), CoreError> {
        if self.samples_loaded {
            return Ok(());
        }
        self.require_names()?;
        let path = self.root.join(SAMPLES_FILE);
        if path.exists() {
            let text = read_text(&path)?;
            self.samples = decode_samples_json(&text)?;
        }
        self.samples_loaded = true;
        Ok(())
    }

    /// Atomically persists all sidecar metadata files under `<store>/warptile_meta/` via
    /// [`tempfile::NamedTempFile`] + `sync_all` + `persist` + parent directory `fsync`.
    ///
    /// Writes compact Zstd-compressed `alleles.wmeta` and cleans up legacy bloated
    /// `alleles.json` and `allele_owners.json` files if present.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on serialization/write failures or
    /// if invoked on a partially loaded [`StoreMeta`].
    pub fn save(&self) -> Result<(), CoreError> {
        if !self.headers_loaded || !self.samples_loaded {
            return Err(CoreError::Storage(
                "refusing to save partially loaded StoreMeta".to_owned(),
            ));
        }
        fs::create_dir_all(&self.root)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", self.root.display())))?;

        let contigs_json = serde_json::to_string_pretty(&self.contigs)
            .map_err(|e| CoreError::Codec(format!("serialize contigs.json: {e}")))?;
        atomic_write_bytes(&self.root.join(CONTIGS_FILE), contigs_json.as_bytes())?;

        let hdr_bytes = self.headers.wire_encode()?;
        atomic_write_bytes(&self.root.join(HEADERS_FILE), &hdr_bytes)?;

        self.save_sites()?;

        self.save_samples()?;

        let removed_legacy_alleles =
            remove_file_if_exists(&self.root.join(LEGACY_ALLELES_JSON_FILE))?;
        let removed_legacy_owners =
            remove_file_if_exists(&self.root.join(LEGACY_ALLELE_OWNERS_FILE))?;
        if removed_legacy_alleles || removed_legacy_owners {
            sync_dir(&self.root)?;
        }
        Ok(())
    }

    fn save_sites(&self) -> Result<(), CoreError> {
        let path = self.root.join(ALLELES_WMETA_FILE);
        if self.alleles_loaded {
            return atomic_write_bytes(&path, &encode_alleles_wmeta(&self.sites)?);
        }
        if self.added_sites.is_empty() {
            return Ok(());
        }
        let stored =
            fs::read(&path).map_err(|e| CoreError::Storage(format!("read alleles.wmeta: {e}")))?;
        match store_sites::merge(&stored, &self.added_sites)? {
            Some(bytes) => atomic_write_bytes(&path, &bytes),
            None => Ok(()),
        }
    }

    /// Records the non-reference variant sites of a single ingested capsule.
    pub fn index_capsule(&mut self, data: &WarpCapsuleData) {
        let mut seen_new = warptile_core::AlleleUidHashSet::default();
        let mut new_sites = Vec::new();
        for rec in &data.records {
            if !record_is_indexable(rec) {
                continue;
            }
            if let Some((contig, pos_0based)) = record_linear_key(rec)
                && self
                    .sites
                    .binary_search_by(|s| {
                        s.contig
                            .cmp(&contig)
                            .then_with(|| s.pos_0based.cmp(&pos_0based))
                            .then_with(|| s.allele_uid.cmp(&rec.allele_uid))
                    })
                    .is_ok()
            {
                continue;
            }
            if !seen_new.insert(rec.allele_uid) {
                continue;
            }
            if let Some(site) = extract_cohort_site(rec) {
                new_sites.push(site);
            }
        }
        if !new_sites.is_empty() {
            self.sites.extend(new_sites);
            sort_and_dedup_sites(&mut self.sites);
        }
    }

    /// Merges the distinct sites found by an ingest.
    pub fn index_sites(&mut self, unique_sites: Vec<CohortVariantSite>) {
        if !self.alleles_loaded {
            self.added_sites.extend(unique_sites);
            sort_and_dedup_sites(&mut self.added_sites);
        } else if !unique_sites.is_empty() {
            if self.sites.is_empty() {
                self.sites = unique_sites;
            } else {
                self.sites.extend(unique_sites);
            }
            sort_and_dedup_sites(&mut self.sites);
        }
    }

    /// Those of `alleles` that the store lists, in site order.
    #[must_use]
    pub fn listed_among(&self, alleles: &BTreeSet<AlleleUid>) -> Vec<AlleleUid> {
        let uids = self.sites.iter().map(|site| site.allele_uid);
        uids.filter(|uid| alleles.contains(uid)).collect()
    }

    /// Returns the number of loaded variant sites.
    #[must_use]
    pub const fn allele_count(&self) -> usize {
        self.sites.len()
    }

    /// Returns all loaded sites in canonical `(contig, pos_0based, allele_uid)` sorted order.
    #[must_use]
    pub fn sorted_sites(&self) -> &[CohortVariantSite] {
        &self.sites
    }

    /// Returns all loaded sites anchored at `(contig, pos_0based)` in `O(log M)` time.
    #[must_use]
    pub fn sites_at(&self, contig: ContigId, pos_0based: u32) -> &[CohortVariantSite] {
        let lo = self
            .sites
            .partition_point(|s| (s.contig, s.pos_0based) < (contig, pos_0based));
        let hi = self
            .sites
            .partition_point(|s| (s.contig, s.pos_0based) <= (contig, pos_0based));
        self.sites.get(lo..hi).unwrap_or(&[])
    }

    /// Sites for reading window by window. Stays on disk unless the sites are loaded already or
    /// the file has a format that must be read as a whole.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt allele sidecar files.
    pub fn region_sites(&mut self) -> Result<RegionSites<'_>, CoreError> {
        if !self.alleles_loaded
            && let Some(file) = SiteFile::open(&self.root.join(ALLELES_WMETA_FILE))?
        {
            return Ok(RegionSites::File(file));
        }
        self.ensure_alleles_loaded()?;
        Ok(RegionSites::Loaded(&self.sites))
    }

    /// Reads the alleles of single windows, as saved last.
    ///
    /// # Errors
    /// Same as [`Self::region_sites`].
    pub fn window_alleles(&self) -> Result<WindowAlleles<'_>, CoreError> {
        let file = if self.alleles_loaded {
            None
        } else {
            SiteFile::open(&self.root.join(ALLELES_WMETA_FILE))?
        };
        Ok(WindowAlleles {
            loaded: &self.sites,
            file: file.map(Mutex::new),
        })
    }

    /// Whether sites of `window` were added to those on disk.
    #[must_use]
    pub fn has_added_sites(&self, window: WindowId) -> bool {
        self.alleles_loaded || !sites_of(&self.added_sites, window).is_empty()
    }

    /// Loads (or creates empty) the `.wtl.ann` [`AlleleAnnotationTable`] for `window`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on decode failure.
    pub fn load_annotation_table(
        &self,
        window: WindowId,
    ) -> Result<AlleleAnnotationTable, CoreError> {
        let path = self.annotation_path(window);
        if !path.exists() {
            return Ok(AlleleAnnotationTable::new(window));
        }
        let bytes = fs::read(&path)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
        AlleleAnnotationTable::decode(&bytes)
    }

    /// Atomically persists an [`AlleleAnnotationTable`] as a CRC32-verified `.wtl.ann` file.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::IntegerOverflow`] on write failure.
    pub fn save_annotation_table(&self, table: &AlleleAnnotationTable) -> Result<(), CoreError> {
        let path = self.annotation_path(table.window());
        let bytes = table.encode()?;
        atomic_write_bytes(&path, &bytes)
    }

    /// Loads all `.wtl.ann` tables and merges their allele consequences into a combined table
    /// for multi-window Arrow predicate pushdown.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on decode failure.
    pub fn load_merged_annotations(&self) -> Result<AlleleAnnotationTable, CoreError> {
        let mut merged = AlleleAnnotationTable::new(WindowId {
            contig: ContigId(0),
            window_idx: 0,
        });
        let dir = self.root.join(ANNOTATIONS_DIR);
        if !dir.exists() {
            return Ok(merged);
        }
        let entries = fs::read_dir(&dir)
            .map_err(|e| CoreError::Storage(format!("read_dir {}: {e}", dir.display())))?;
        for entry_res in entries {
            let entry =
                entry_res.map_err(|e| CoreError::Storage(format!("annotation dir entry: {e}")))?;
            let path = entry.path();
            if path.extension().and_then(|e| e.to_str()) != Some("ann") {
                continue;
            }
            let bytes = fs::read(&path)
                .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
            let table = AlleleAnnotationTable::decode(&bytes)?;
            for row_idx in 0..table.len() {
                let row_u32 = u32::try_from(row_idx).unwrap_or(u32::MAX);
                if let (Some(uid), Some(set)) =
                    (table.allele_uid(row_u32), table.consequences(row_u32))
                {
                    let classes: Vec<ConsequenceClass> = set.iter().collect();
                    merged.insert_allele(uid, &classes)?;
                }
            }
        }
        Ok(merged)
    }

    /// Updates a single `AlleleUid` in its window's `.wtl.ann` table and saves it atomically.
    ///
    /// # Errors
    /// Propagates load, insert, or save errors.
    pub fn annotate_allele_in_window(
        &self,
        window: WindowId,
        uid: AlleleUid,
        classes: &[ConsequenceClass],
    ) -> Result<u32, CoreError> {
        let mut table = self.load_annotation_table(window)?;
        let row = table.insert_allele(uid, classes)?;
        self.save_annotation_table(&table)?;
        Ok(row)
    }

    /// Records the name and karyotype of a subject.
    pub fn register_sample(&mut self, subject_id: u64, sample_name: &str, karyotype: SexKaryotype) {
        let resolved_name = if sample_name.is_empty() {
            format!("S{subject_id}")
        } else {
            sample_name.to_owned()
        };
        let known = self.samples.remove(&subject_id);
        self.samples.insert(
            subject_id,
            SampleEntry {
                subject_id,
                sample_name: resolved_name,
                karyotype,
                attributes: known.map(|entry| entry.attributes).unwrap_or_default(),
            },
        );
    }

    /// Names of all attributes, sorted.
    #[must_use]
    pub fn attribute_names(&self) -> BTreeSet<&str> {
        let names = self.samples.values().flat_map(|s| s.attributes.keys());
        names.map(String::as_str).collect()
    }

    /// Writes `samples.json` alone, after its contents were loaded.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if they were not loaded, or on write failures.
    pub fn save_samples(&self) -> Result<(), CoreError> {
        if !self.samples_loaded {
            return Err(CoreError::Storage("samples.json is not loaded".to_owned()));
        }
        let text = encode_samples_json(&self.samples)?;
        atomic_write_bytes(&self.root.join(SAMPLES_FILE), text.as_bytes())
    }

    pub(crate) fn annotation_path(&self, window: WindowId) -> PathBuf {
        self.root.join(ANNOTATIONS_DIR).join(format!(
            "c{:05}_w{:010}.wtl.ann",
            window.contig.0, window.window_idx
        ))
    }
}

fn read_text(path: &Path) -> Result<String, CoreError> {
    fs::read_to_string(path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))
}

fn remove_file_if_exists(path: &Path) -> Result<bool, CoreError> {
    match fs::remove_file(path) {
        Ok(()) => Ok(true),
        Err(err) if err.kind() == std::io::ErrorKind::NotFound => Ok(false),
        Err(err) => Err(CoreError::Storage(format!(
            "remove legacy {}: {err}",
            path.display()
        ))),
    }
}
