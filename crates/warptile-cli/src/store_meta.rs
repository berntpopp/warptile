//! Local sidecar metadata persisted alongside a [`warptile_catalog::WarptileEngine`] store directory.
//!
//! Stores [`ContigRegistry`], deduplicated [`HeaderTemplateStore`], known [`CohortVariantSite`]s,
//! sample names/karyotypes, and per-window [`AlleleAnnotationTable`] `.wtl.ann` bitmaps under
//! `<store>/warptile_meta/`.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use serde_json::{Value, json};
use warptile_capsule::{HeaderTemplateStore, WarpCapsuleData};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, ContigId, CoreError, GlobalSubjectId, LocusAnchor,
    SexKaryotype, VariantClass, WindowId,
};
use warptile_io::{CohortVariantSite, ContigRegistry, encode_uid_hex};
use warptile_stripe::{AlleleAnnotationTable, ConsequenceClass};

const META_DIR: &str = "warptile_meta";
const CONTIGS_FILE: &str = "contigs.json";
const HEADERS_FILE: &str = "headers.whdr";
const ALLELES_FILE: &str = "alleles.json";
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
    /// Known linear variant sites keyed by hex [`AlleleUid`].
    pub alleles: BTreeMap<String, CohortVariantSite>,
    /// Known subjects keyed by `GlobalSubjectId.0`.
    pub samples: BTreeMap<u64, SampleEntry>,
}

impl StoreMeta {
    /// Loads existing sidecar metadata from `store_dir` or initializes fresh defaults.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt sidecar files.
    pub fn load_or_init(store_dir: &Path) -> Result<Self, CoreError> {
        let root = store_dir.join(META_DIR);
        let contigs = if root.join(CONTIGS_FILE).exists() {
            let text = read_text(&root.join(CONTIGS_FILE))?;
            serde_json::from_str(&text)
                .map_err(|e| CoreError::Codec(format!("parse contigs.json: {e}")))?
        } else {
            ContigRegistry::grch38_default()
        };
        let headers = if root.join(HEADERS_FILE).exists() {
            let bytes = fs::read(root.join(HEADERS_FILE))
                .map_err(|e| CoreError::Storage(format!("read headers.whdr: {e}")))?;
            HeaderTemplateStore::wire_decode(&bytes)?
        } else {
            HeaderTemplateStore::new()
        };
        let alleles = if root.join(ALLELES_FILE).exists() {
            let text = read_text(&root.join(ALLELES_FILE))?;
            serde_json::from_str(&text)
                .map_err(|e| CoreError::Codec(format!("parse alleles.json: {e}")))?
        } else {
            BTreeMap::new()
        };
        let samples = if root.join(SAMPLES_FILE).exists() {
            let text = read_text(&root.join(SAMPLES_FILE))?;
            decode_samples_json(&text)?
        } else {
            BTreeMap::new()
        };
        Ok(Self {
            root,
            contigs,
            headers,
            alleles,
            samples,
        })
    }

    /// Persists all sidecar metadata files under `<store>/warptile_meta/`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on serialization/write failures.
    pub fn save(&self) -> Result<(), CoreError> {
        fs::create_dir_all(&self.root)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", self.root.display())))?;
        let contigs_json = serde_json::to_string_pretty(&self.contigs)
            .map_err(|e| CoreError::Codec(format!("serialize contigs.json: {e}")))?;
        write_text(&self.root.join(CONTIGS_FILE), &contigs_json)?;
        let hdr_bytes = self.headers.wire_encode()?;
        fs::write(self.root.join(HEADERS_FILE), hdr_bytes)
            .map_err(|e| CoreError::Storage(format!("write headers.whdr: {e}")))?;
        let alleles_json = serde_json::to_string_pretty(&self.alleles)
            .map_err(|e| CoreError::Codec(format!("serialize alleles.json: {e}")))?;
        write_text(&self.root.join(ALLELES_FILE), &alleles_json)?;
        let samples_json = encode_samples_json(&self.samples)?;
        write_text(&self.root.join(SAMPLES_FILE), &samples_json)?;
        Ok(())
    }

    /// Records linear variant sites and sample identity from an ingested capsule.
    pub fn index_capsule(
        &mut self,
        sample_name: &str,
        karyotype: SexKaryotype,
        data: &WarpCapsuleData,
    ) {
        let resolved_name = if sample_name.is_empty() {
            format!("S{}", data.subject.0)
        } else {
            sample_name.to_owned()
        };
        self.samples.insert(
            data.subject.0,
            SampleEntry {
                subject_id: data.subject.0,
                sample_name: resolved_name,
                karyotype,
            },
        );
        for rec in &data.records {
            if rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) {
                continue;
            }
            let LocusAnchor::Linear {
                contig, pos_0based, ..
            } = rec.anchor
            else {
                continue;
            };
            let AllelePayload::LinearAlt {
                ref_bases,
                alt_bases,
            } = &rec.payload
            else {
                continue;
            };
            let variant_class = if rec.flags.contains(AlleleFlags::IS_SV) {
                VariantClass::StructuralVariant
            } else if rec.flags.contains(AlleleFlags::IS_SNV) {
                VariantClass::Snv
            } else {
                VariantClass::SmallIndel
            };
            let key = encode_uid_hex(&rec.allele_uid);
            self.alleles
                .entry(key)
                .or_insert_with(|| CohortVariantSite {
                    contig,
                    pos_0based,
                    ref_bases: ref_bases.clone(),
                    alt_bases: alt_bases.clone(),
                    allele_uid: rec.allele_uid,
                    variant_class,
                    record_id: rec.record_id.clone(),
                });
        }
    }

    /// Returns all known sites sorted by `(contig, pos_0based)`.
    #[must_use]
    pub fn sorted_sites(&self) -> Vec<CohortVariantSite> {
        let mut sites: Vec<CohortVariantSite> = self.alleles.values().cloned().collect();
        sites.sort_by(|a, b| {
            a.contig
                .cmp(&b.contig)
                .then_with(|| a.pos_0based.cmp(&b.pos_0based))
                .then_with(|| a.allele_uid.cmp(&b.allele_uid))
        });
        sites
    }

    /// Returns all known sites anchored at `(contig, pos_0based)`.
    #[must_use]
    pub fn sites_at(&self, contig: ContigId, pos_0based: u32) -> Vec<CohortVariantSite> {
        self.alleles
            .values()
            .filter(|s| s.contig == contig && s.pos_0based == pos_0based)
            .cloned()
            .collect()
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

    /// Persists an [`AlleleAnnotationTable`] as a CRC32-verified `.wtl.ann` file.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::IntegerOverflow`] on write failure.
    pub fn save_annotation_table(&self, table: &AlleleAnnotationTable) -> Result<(), CoreError> {
        let dir = self.root.join(ANNOTATIONS_DIR);
        fs::create_dir_all(&dir)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", dir.display())))?;
        let path = self.annotation_path(table.window());
        let bytes = table.encode()?;
        fs::write(&path, bytes)
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display())))?;
        Ok(())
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

    /// Updates a single `AlleleUid` in its window's `.wtl.ann` table and saves it to disk.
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

    fn annotation_path(&self, window: WindowId) -> PathBuf {
        self.root.join(ANNOTATIONS_DIR).join(format!(
            "c{:05}_w{:010}.wtl.ann",
            window.contig.0, window.window_idx
        ))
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

fn write_text(path: &Path, text: &str) -> Result<(), CoreError> {
    fs::write(path, text).map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display())))
}
