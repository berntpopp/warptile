//! Local sidecar metadata (`contigs.json`, `headers.whdr`, binary Zstd `alleles.wmeta`,
//! the [`SampleTable`], and `.wtl.ann` windows) and GDPR subject sidecar scrubbing alongside a
//! [`warptile_catalog::WarptileEngine`] store directory.

use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use warptile_capsule::{FileEnvelopeKeyring, HeaderTemplateStore};
use warptile_core::{AlleleUid, ConsequenceClass, ContigId, CoreError, SexKaryotype, WindowId};
use warptile_io::ContigRegistry;
use warptile_stripe::AlleleAnnotationTable;

use crate::args::StoreAccessArgs;
use crate::import_log::ImportLog;
use crate::sample_table::SampleTable;
use crate::sample_values;
use crate::saved_groups::SavedGroups;
use crate::site_lists::SiteLists;
use crate::store_lock::{KEYRING_FILE, META_DIR, atomic_write_bytes, sync_dir};

#[path = "store_meta_sites.rs"]
mod sites;
use sites::SiteIndex;
pub use sites::WindowAlleles;
pub(crate) use sites::{clear_pending_sites, load_pending_sites};

pub(crate) const CONTIGS_FILE: &str = "contigs.json";
pub(crate) const HEADERS_FILE: &str = "headers.whdr";
pub(crate) const ALLELES_WMETA_FILE: &str = "alleles.wmeta";
pub(crate) const LEGACY_ALLELES_JSON_FILE: &str = "alleles.json";
const LEGACY_ALLELE_OWNERS_FILE: &str = "allele_owners.json";
pub(crate) const ANNOTATIONS_DIR: &str = "annotations";
pub(crate) const COVERAGE_DIR: &str = "coverage";
pub(crate) const DOSAGES_DIR: &str = "dosages";
pub(crate) const REGIONS_DIR: &str = "regions";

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

    /// Directory of the imputed dosages.
    #[must_use]
    pub fn dosages_dir(&self) -> PathBuf {
        self.root.join(DOSAGES_DIR)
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

    /// The groups that are saved with the store.
    #[must_use]
    pub fn saved_groups(&self) -> SavedGroups {
        SavedGroups::new(&self.root)
    }

    /// File of the values of an import that is not finished.
    #[must_use]
    pub fn pending_values(&self) -> PathBuf {
        self.root.join(sample_values::FILE)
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
        self.save_without_sites()?;
        self.save_sites()
    }

    /// Persists `contigs.json`, `headers.whdr`, and `samples` without updating `alleles.wmeta` so
    /// new variant sites do not become visible to concurrent readers before the catalog manifest
    /// commits.
    ///
    /// # Errors
    /// Same as [`Self::save`].
    pub fn save_without_sites(&mut self) -> Result<(), CoreError> {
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

        self.samples.save()?;

        if remove_file_if_exists(&self.root.join(LEGACY_ALLELE_OWNERS_FILE))? {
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
    ///
    /// # Errors
    /// Same as [`SampleTable::set`].
    pub fn register_sample(
        &mut self,
        subject_id: u64,
        sample_name: &str,
        karyotype: SexKaryotype,
    ) -> Result<(), CoreError> {
        if sample_name.is_empty() {
            let name = format!("S{subject_id}");
            return self.samples.set(subject_id, &name, karyotype);
        }
        self.samples.set(subject_id, sample_name, karyotype)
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

pub(super) fn remove_file_if_exists(path: &Path) -> Result<bool, CoreError> {
    match fs::remove_file(path) {
        Ok(()) => Ok(true),
        Err(err) if err.kind() == std::io::ErrorKind::NotFound => Ok(false),
        Err(err) => Err(CoreError::Storage(format!(
            "remove legacy {}: {err}",
            path.display()
        ))),
    }
}

/// Returns the default persistent envelope-keyring path (`<store>/warptile_meta/keyring.wkey`).
#[must_use]
pub fn default_keyring_path(store_dir: &Path) -> PathBuf {
    store_dir.join(META_DIR).join(KEYRING_FILE)
}

/// Opens (or initializes with `0600` permissions) the [`FileEnvelopeKeyring`] for a mutating CLI
/// command unless `--plaintext` was explicitly requested.
///
/// # Errors
/// Returns [`CoreError::Codec`] for a remote store without `--keyring` or `--local-state-dir`, and
/// propagates [`FileEnvelopeKeyring::open`] errors.
pub fn open_keyring_for_write(
    access: &StoreAccessArgs,
) -> Result<Option<Arc<FileEnvelopeKeyring>>, CoreError> {
    if access.plaintext {
        return Ok(None);
    }
    let path = match &access.keyring {
        Some(p) => p.clone(),
        None => default_keyring_path(&access.local_state_root()?),
    };
    if access.keyring.is_none() && access.local_state_dir.is_none() && access.is_remote()? {
        let earlier = if path.exists() {
            format!(
                " An earlier version left this store's keys in {}: move that file to a permanent place first.",
                path.display()
            )
        } else {
            String::new()
        };
        return Err(CoreError::Codec(format!(
            "writing an encrypted gs:// store needs a permanent key location: pass --keyring FILE or --local-state-dir DIR (or --plaintext to store unencrypted).{earlier}"
        )));
    }
    FileEnvelopeKeyring::open(path).map(Arc::new).map(Some)
}

/// Opens an existing [`FileEnvelopeKeyring`] for a read-only CLI command (`query`, `an`, `export`,
/// `inspect`) without creating stray keyring files in `--plaintext` stores.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if `--keyring` was explicitly supplied and does not exist, or
/// propagates [`FileEnvelopeKeyring::open_readonly`] verification errors.
pub fn open_keyring_for_read(
    access: &StoreAccessArgs,
) -> Result<Option<Arc<FileEnvelopeKeyring>>, CoreError> {
    if access.plaintext {
        return Ok(None);
    }
    if let Some(explicit) = &access.keyring {
        if !explicit.exists() {
            return Err(CoreError::NotFound(format!(
                "keyring file {}",
                explicit.display()
            )));
        }
        return FileEnvelopeKeyring::open_readonly(explicit)
            .map(Arc::new)
            .map(Some);
    }
    let default_path = default_keyring_path(&access.local_state_root()?);
    if default_path.exists() {
        FileEnvelopeKeyring::open_readonly(default_path)
            .map(Arc::new)
            .map(Some)
    } else {
        Ok(None)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::collections::BTreeMap;

    use warptile_core::{AllelePayload, CoordSystemDigest, LocusAnchor, VariantClass};
    use warptile_io::CohortVariantSite;

    use super::*;

    #[test]
    fn save_without_sites_preserves_legacy_alleles_json_until_save_sites() {
        let dir = tempfile::tempdir().unwrap();
        let meta_root = dir.path().join(META_DIR);
        fs::create_dir_all(&meta_root).unwrap();

        let anchor = LocusAnchor::Linear {
            contig: ContigId(1),
            pos_0based: 99,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: b"G".to_vec(),
        };
        let uid = AlleleUid::compute(
            CoordSystemDigest::from_descriptor("GRCh38"),
            &anchor,
            &payload,
        );
        let site = CohortVariantSite {
            contig: ContigId(1),
            pos_0based: 99,
            ref_bases: b"A".to_vec(),
            alt_bases: b"G".to_vec(),
            allele_uid: uid,
            variant_class: VariantClass::Snv,
            record_id: None,
            svlen: None,
        };
        let mut legacy = BTreeMap::new();
        legacy.insert("site_0".to_owned(), site);
        let legacy_path = meta_root.join(LEGACY_ALLELES_JSON_FILE);
        fs::write(&legacy_path, serde_json::to_vec(&legacy).unwrap()).unwrap();

        let mut meta = StoreMeta::load_for_change(dir.path()).unwrap();
        meta.save_without_sites().unwrap();

        assert!(
            legacy_path.exists(),
            "legacy alleles.json must survive if a write stops after save_without_sites()"
        );
        let mut reopened = StoreMeta::load_minimal(dir.path()).unwrap();
        reopened.ensure_alleles_loaded().unwrap();
        assert_eq!(reopened.sorted_sites().unwrap().len(), 1);
        assert_eq!(
            reopened.sorted_sites().unwrap().first().unwrap().allele_uid,
            uid
        );

        meta.save_sites().unwrap();
        assert!(meta_root.join(ALLELES_WMETA_FILE).exists());
        assert!(
            !legacy_path.exists(),
            "legacy alleles.json should be removed once alleles.wmeta is persisted"
        );
        let mut after = StoreMeta::load_minimal(dir.path()).unwrap();
        after.ensure_alleles_loaded().unwrap();
        assert_eq!(after.sorted_sites().unwrap().len(), 1);
        assert_eq!(
            after.sorted_sites().unwrap().first().unwrap().allele_uid,
            uid
        );
    }
}
