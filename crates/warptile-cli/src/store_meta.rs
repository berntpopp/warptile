//! Local sidecar metadata (`contigs.json`, `headers.whdr`, binary Zstd `alleles.wmeta`,
//! `samples.json`, and `.wtl.ann` windows) and GDPR subject sidecar scrubbing alongside a
//! [`warptile_catalog::WarptileEngine`] store directory.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use serde_json::{Value, json};
use warptile_capsule::{HeaderTemplateStore, WarpCapsuleData};
use warptile_catalog::{CallsetStatus, LocusQuery, WarptileEngine};
use warptile_core::{
    AlleleUid, ConsequenceClass, ContigId, CoreError, GlobalSubjectId, SexKaryotype, WindowId,
};
use warptile_io::{CohortVariantSite, ContigRegistry, IngestedCallset};
use warptile_stripe::AlleleAnnotationTable;

use crate::store_lock::{META_DIR, atomic_write_bytes, sync_dir};
pub use crate::store_lock::{acquire_write_lock, open_keyring_for_read, open_keyring_for_write};
use crate::store_meta_bin::{
    decode_alleles_wmeta, encode_alleles_wmeta, extract_cohort_site, record_is_indexable,
    record_linear_key, sort_and_dedup_sites,
};

const CONTIGS_FILE: &str = "contigs.json";
const HEADERS_FILE: &str = "headers.whdr";
const ALLELES_WMETA_FILE: &str = "alleles.wmeta";
const LEGACY_ALLELES_JSON_FILE: &str = "alleles.json";
const LEGACY_ALLELE_OWNERS_FILE: &str = "allele_owners.json";
const SAMPLES_FILE: &str = "samples.json";
const ANNOTATIONS_DIR: &str = "annotations";

/// Persisted sample entry for `.psam` and CLI display.
#[derive(Debug, Clone)]
pub struct SampleEntry {
    /// Subject identifier.
    pub subject_id: u64,
    /// Original sample name (or synthetic `S<id>`).
    pub sample_name: String,
    /// Registered sex karyotype.
    pub karyotype: SexKaryotype,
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
    sites: Vec<CohortVariantSite>,
    /// Known subjects keyed by `GlobalSubjectId.0`.
    pub samples: BTreeMap<u64, SampleEntry>,
    headers_loaded: bool,
    alleles_loaded: bool,
    samples_loaded: bool,
}

impl StoreMeta {
    /// Loads all sidecar metadata files from `store_dir` or initializes fresh defaults.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt sidecar files.
    pub fn load_or_init(store_dir: &Path) -> Result<Self, CoreError> {
        let mut meta = Self::load_minimal(store_dir)?;
        meta.ensure_headers_loaded()?;
        meta.ensure_alleles_loaded()?;
        meta.ensure_samples_loaded()?;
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
        })
    }

    /// Lazily loads `headers.whdr` if it has not been loaded yet.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt header store files.
    pub fn ensure_headers_loaded(&mut self) -> Result<(), CoreError> {
        if self.headers_loaded {
            return Ok(());
        }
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
        if !self.headers_loaded || !self.alleles_loaded || !self.samples_loaded {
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

        let wmeta_bytes = encode_alleles_wmeta(&self.sites)?;
        atomic_write_bytes(&self.root.join(ALLELES_WMETA_FILE), &wmeta_bytes)?;

        let samples_json = encode_samples_json(&self.samples)?;
        atomic_write_bytes(&self.root.join(SAMPLES_FILE), samples_json.as_bytes())?;

        let removed_legacy_alleles =
            remove_file_if_exists(&self.root.join(LEGACY_ALLELES_JSON_FILE))?;
        let removed_legacy_owners =
            remove_file_if_exists(&self.root.join(LEGACY_ALLELE_OWNERS_FILE))?;
        if removed_legacy_alleles || removed_legacy_owners {
            sync_dir(&self.root)?;
        }
        Ok(())
    }

    /// Records non-reference variant sites and sample identity from a single ingested capsule.
    pub fn index_capsule(
        &mut self,
        sample_name: &str,
        karyotype: SexKaryotype,
        data: &WarpCapsuleData,
    ) {
        self.register_sample(data.subject.0, sample_name, karyotype);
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

    /// Bulk-indexes a batch of ingested callsets, deduplicating raw 64-byte [`AlleleUid`]s in an
    /// [`warptile_core::AlleleUidHashSet`] BEFORE extracting [`CohortVariantSite`] metadata.
    pub fn index_capsules_bulk(&mut self, ingested: &[IngestedCallset], karyotype: SexKaryotype) {
        let mut seen = warptile_core::AlleleUidHashSet::with_capacity_and_hasher(
            self.sites.len().max(1024),
            warptile_core::AlleleUidBuildHasher,
        );
        for site in &self.sites {
            seen.insert(site.allele_uid);
        }
        let mut added = false;
        for item in ingested {
            self.register_sample(item.data.subject.0, &item.sample_name, karyotype);
            for rec in &item.data.records {
                if !record_is_indexable(rec) {
                    continue;
                }
                if !seen.insert(rec.allele_uid) {
                    continue;
                }
                if let Some(site) = extract_cohort_site(rec) {
                    self.sites.push(site);
                    added = true;
                }
            }
        }
        if added {
            sort_and_dedup_sites(&mut self.sites);
        }
    }

    /// Merges pre-deduplicated sample names and [`CohortVariantSite`]s emitted by streaming bulk
    /// VCF ingest.
    pub fn index_streamed_bulk(
        &mut self,
        samples: &[(u64, String)],
        unique_sites: Vec<CohortVariantSite>,
        karyotype: SexKaryotype,
    ) {
        for (sid, name) in samples {
            self.register_sample(*sid, name, karyotype);
        }
        if !unique_sites.is_empty() {
            self.sites.extend(unique_sites);
            sort_and_dedup_sites(&mut self.sites);
        }
    }

    /// Scrubs `subject` from `samples`, prunes any orphaned `AC=0` / carrier-free alleles from
    /// `alleles.wmeta` and `.wtl.ann` sidecars by querying live carrier state in `engine`, and
    /// returns the number of pruned allele entries.
    ///
    /// # Errors
    /// Propagates locus query or `.wtl.ann` sidecar rewrite errors.
    pub fn scrub_subject(
        &mut self,
        engine: &WarptileEngine,
        subject: GlobalSubjectId,
    ) -> Result<usize, CoreError> {
        self.scrub_subject_with_candidates(engine, subject, None)
    }

    /// Scrubs `subject` from `samples` and prunes orphaned alleles restricted to `candidates`
    /// (or all indexed sites when `candidates` is `None`).
    ///
    /// # Errors
    /// Propagates locus query or `.wtl.ann` sidecar rewrite errors.
    pub fn scrub_subject_with_candidates(
        &mut self,
        engine: &WarptileEngine,
        subject: GlobalSubjectId,
        candidates: Option<&HashSet<AlleleUid>>,
    ) -> Result<usize, CoreError> {
        self.samples.remove(&subject.0);
        self.prune_candidate_alleles(engine, candidates, Some(subject.0))
    }

    /// Prunes alleles in `self.sites` that have no remaining live germline or somatic carriers
    /// among active unshredded subjects in `engine`.
    ///
    /// # Errors
    /// Propagates locus query or `.wtl.ann` sidecar rewrite errors.
    pub fn prune_orphaned_alleles(
        &mut self,
        engine: &WarptileEngine,
        force_exclude_subject: Option<u64>,
    ) -> Result<usize, CoreError> {
        self.prune_candidate_alleles(engine, None, force_exclude_subject)
    }

    /// Prunes orphaned alleles from `self.sites` and `.wtl.ann`, restricting live carrier queries
    /// to `candidates` when provided (keeping non-candidate sites untouched while active subjects
    /// remain).
    ///
    /// # Errors
    /// Propagates locus query or `.wtl.ann` sidecar rewrite errors.
    pub fn prune_candidate_alleles(
        &mut self,
        engine: &WarptileEngine,
        candidates: Option<&HashSet<AlleleUid>>,
        force_exclude_subject: Option<u64>,
    ) -> Result<usize, CoreError> {
        let shredded = &engine.staged_snapshot().shredded_subjects;
        let has_active_subjects = engine.callsets().any(|(_, desc)| {
            desc.status == CallsetStatus::Active
                && !shredded.contains(&desc.subject)
                && force_exclude_subject != Some(desc.subject.0)
        });
        if has_active_subjects && candidates.is_some_and(HashSet::is_empty) {
            return Ok(0);
        }
        let unshredded_excluded =
            force_exclude_subject.filter(|&sid| !shredded.contains(&GlobalSubjectId(sid)));

        let mut kept = Vec::with_capacity(self.sites.len());
        let mut pruned_uids = BTreeSet::new();
        for site in self.sites.drain(..) {
            let keep = if !has_active_subjects {
                false
            } else if candidates.is_some_and(|cands| !cands.contains(&site.allele_uid)) {
                true
            } else {
                let q = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
                    .with_allele(site.allele_uid);
                let res = engine.query_locus_an(&q)?;
                if let Some(excluded) = unshredded_excluded {
                    let has_other_somatic = res.somatic.iter().any(|s| s.subject.0 != excluded);
                    if has_other_somatic {
                        true
                    } else if res.ac == 0 {
                        false
                    } else {
                        engine
                            .query_carriers(&q)?
                            .iter()
                            .any(|c| c.subject.0 != excluded)
                    }
                } else {
                    res.ac > 0 || !res.somatic.is_empty()
                }
            };
            if keep {
                kept.push(site);
            } else {
                pruned_uids.insert(site.allele_uid);
            }
        }
        self.sites = kept;
        let pruned_count = pruned_uids.len();
        if !pruned_uids.is_empty() {
            self.scrub_annotations(&pruned_uids)?;
        }
        Ok(pruned_count)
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

    /// Resolves a sorted `(GlobalSubjectId, SampleEntry)` list for `.psam` export.
    #[must_use]
    pub fn sorted_samples(&self) -> Vec<(GlobalSubjectId, SampleEntry)> {
        self.samples
            .iter()
            .map(|(&id, entry)| (GlobalSubjectId(id), entry.clone()))
            .collect()
    }

    fn register_sample(&mut self, subject_id: u64, sample_name: &str, karyotype: SexKaryotype) {
        let resolved_name = if sample_name.is_empty() {
            format!("S{subject_id}")
        } else {
            sample_name.to_owned()
        };
        self.samples.insert(
            subject_id,
            SampleEntry {
                subject_id,
                sample_name: resolved_name,
                karyotype,
            },
        );
    }

    fn annotation_path(&self, window: WindowId) -> PathBuf {
        self.root.join(ANNOTATIONS_DIR).join(format!(
            "c{:05}_w{:010}.wtl.ann",
            window.contig.0, window.window_idx
        ))
    }

    fn scrub_annotations(&self, pruned_uids: &BTreeSet<AlleleUid>) -> Result<(), CoreError> {
        let dir = self.root.join(ANNOTATIONS_DIR);
        if !dir.exists() {
            return Ok(());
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
            let mut rebuilt = AlleleAnnotationTable::new(table.window());
            let mut changed = false;
            for row_idx in 0..table.len() {
                let row_u32 = u32::try_from(row_idx).unwrap_or(u32::MAX);
                if let (Some(uid), Some(set)) =
                    (table.allele_uid(row_u32), table.consequences(row_u32))
                {
                    if pruned_uids.contains(&uid) {
                        changed = true;
                    } else {
                        let classes: Vec<ConsequenceClass> = set.iter().collect();
                        rebuilt.insert_allele(uid, &classes)?;
                    }
                }
            }
            if changed {
                if rebuilt.is_empty() {
                    fs::remove_file(&path).map_err(|e| {
                        CoreError::Storage(format!("remove {}: {e}", path.display()))
                    })?;
                    sync_dir(&dir)?;
                } else {
                    self.save_annotation_table(&rebuilt)?;
                }
            }
        }
        Ok(())
    }
}

fn encode_samples_json(samples: &BTreeMap<u64, SampleEntry>) -> Result<String, CoreError> {
    let items: Vec<Value> = samples
        .values()
        .map(|s| {
            json!({
                "subject_id": s.subject_id,
                "sample_name": s.sample_name,
                "karyotype": s.karyotype,
            })
        })
        .collect();
    serde_json::to_string_pretty(&items)
        .map_err(|e| CoreError::Codec(format!("serialize samples.json: {e}")))
}

fn decode_samples_json(text: &str) -> Result<BTreeMap<u64, SampleEntry>, CoreError> {
    let items: Vec<Value> = serde_json::from_str(text)
        .map_err(|e| CoreError::Codec(format!("parse samples.json: {e}")))?;
    let mut out = BTreeMap::new();
    for item in items {
        let subject_id = item
            .get("subject_id")
            .and_then(Value::as_u64)
            .ok_or_else(|| CoreError::Codec("samples.json entry missing subject_id".to_owned()))?;
        let sample_name = item
            .get("sample_name")
            .and_then(Value::as_str)
            .unwrap_or_default()
            .to_owned();
        let karyotype: SexKaryotype = item
            .get("karyotype")
            .cloned()
            .map(serde_json::from_value)
            .transpose()
            .map_err(|e| CoreError::Codec(format!("samples.json invalid karyotype: {e}")))?
            .unwrap_or(SexKaryotype::Unknown);
        out.insert(
            subject_id,
            SampleEntry {
                subject_id,
                sample_name,
                karyotype,
            },
        );
    }
    Ok(out)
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
