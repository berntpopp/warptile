//! Local sidecar metadata (`contigs.json`, `headers.whdr`, binary Zstd `alleles.wmeta`,
//! the [`SampleTable`], and `.wtl.ann` windows) and GDPR subject sidecar scrubbing alongside a
//! [`warptile_catalog::WarptileEngine`] store directory.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use warptile_capsule::HeaderTemplateStore;
use warptile_core::{AlleleUid, ConsequenceClass, ContigId, CoreError, SexKaryotype, WindowId};
use warptile_io::ContigRegistry;
use warptile_stripe::AlleleAnnotationTable;

use crate::import_log::ImportLog;
use crate::sample_table::SampleTable;
use crate::site_lists::SiteLists;
use crate::store_lock::{META_DIR, atomic_write_bytes, sync_dir};
pub use crate::store_lock::{open_keyring_for_read, open_keyring_for_write};
use crate::subject_table::{SEX, sex_code};

#[path = "store_meta_sites.rs"]
mod sites;
use sites::SiteIndex;

pub(crate) const CONTIGS_FILE: &str = "contigs.json";
pub(crate) const HEADERS_FILE: &str = "headers.whdr";
pub(crate) const ALLELES_WMETA_FILE: &str = "alleles.wmeta";
pub(crate) const LEGACY_ALLELES_JSON_FILE: &str = "alleles.json";
const LEGACY_ALLELE_OWNERS_FILE: &str = "allele_owners.json";
pub(crate) const ANNOTATIONS_DIR: &str = "annotations";
pub(crate) const COVERAGE_DIR: &str = "coverage";
pub(crate) const REGIONS_DIR: &str = "regions";

/// Persisted sample entry for `.psam` and CLI display.
#[derive(Debug, Clone, PartialEq, Eq)]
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

/// Sidecar metadata directory accompanying a local Warptile catalog store.
#[derive(Debug, Clone)]
pub struct StoreMeta {
    root: PathBuf,
    /// Bidirectional contig registry.
    pub contigs: ContigRegistry,
    /// SHA-256 deduplicated `VCF` header templates.
    pub headers: HeaderTemplateStore,
    /// Known linear/SV/repeat variant sites.
    index: SiteIndex,
    /// Known subjects keyed by `GlobalSubjectId.0`.
    pub samples: SampleTable,
    headers_loaded: bool,
    /// Why the files with sample names cannot be used, if so.
    names_missing: Option<String>,
}

impl StoreMeta {
    /// Loads the sidecar metadata files from `store_dir`, or initializes fresh defaults. The samples
    /// are not loaded, see [`SampleTable::load_subjects`], and neither are the sites, unless their
    /// file has an old format. Sites can be added, removed and saved without the others; what needs
    /// all of them needs [`Self::ensure_alleles_loaded`].
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt sidecar files.
    pub fn load_for_change(store_dir: &Path) -> Result<Self, CoreError> {
        let mut meta = Self::load_minimal(store_dir)?;
        meta.ensure_headers_loaded()?;
        meta.samples.open()?;
        meta.load_older_sites()?;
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
            samples: SampleTable::new(&root),
            root,
            contigs,
            headers: HeaderTemplateStore::new(),
            index: SiteIndex::default(),
            headers_loaded: false,
            names_missing: None,
        })
    }

    /// Refuses everything that needs the files with sample names, for the reason `missing`.
    pub fn set_names_missing(&mut self, missing: Option<String>) {
        self.samples.set_missing(missing.clone());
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

    /// Loads all samples that have not been loaded yet.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt sample files.
    pub fn ensure_samples_loaded(&mut self) -> Result<(), CoreError> {
        self.samples.load_all()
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
    pub fn save(&mut self) -> Result<(), CoreError> {
        if !self.headers_loaded {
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

        self.samples.save()?;

        let removed_legacy_alleles =
            remove_file_if_exists(&self.root.join(LEGACY_ALLELES_JSON_FILE))?;
        let removed_legacy_owners =
            remove_file_if_exists(&self.root.join(LEGACY_ALLELE_OWNERS_FILE))?;
        if removed_legacy_alleles || removed_legacy_owners {
            sync_dir(&self.root)?;
        }
        Ok(())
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
