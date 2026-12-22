//! Local sidecar metadata (`contigs.json`, `headers.whdr`, `alleles.json`, `allele_owners.json`,
//! `samples.json`, and `.wtl.ann` windows) and GDPR subject sidecar scrubbing alongside a
//! [`warptile_catalog::WarptileEngine`] store directory.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use serde_json::{Value, json};
use warptile_capsule::{HeaderTemplateStore, WarpCapsuleData};
use warptile_catalog::{CallsetStatus, LocusQuery, WarptileEngine};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CapsuleVariantRecord, ConsequenceClass, ContigId,
    CoreError, ExtTagValue, GlobalSubjectId, LocusAnchor, SexKaryotype, SvClaim, VariantClass,
    WindowId,
};
use warptile_io::vcf_tags::{TAG_ORIG_REF, TAG_SYM_ALT};
use warptile_io::{CohortVariantSite, ContigRegistry, encode_uid_hex};
use warptile_stripe::AlleleAnnotationTable;

use crate::store_lock::{META_DIR, atomic_write_bytes, sync_dir};
pub use crate::store_lock::{acquire_write_lock, open_keyring_for_read, open_keyring_for_write};

const CONTIGS_FILE: &str = "contigs.json";
const HEADERS_FILE: &str = "headers.whdr";
const ALLELES_FILE: &str = "alleles.json";
const ALLELE_OWNERS_FILE: &str = "allele_owners.json";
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
    /// Known linear/SV/repeat variant sites keyed by hex [`AlleleUid`].
    pub alleles: BTreeMap<String, CohortVariantSite>,
    /// Per-allele active carrier `GlobalSubjectId` ownership for exact GDPR singleton pruning.
    pub allele_owners: BTreeMap<String, BTreeSet<u64>>,
    /// Known subjects keyed by `GlobalSubjectId.0`.
    pub samples: BTreeMap<u64, SampleEntry>,
}

impl StoreMeta {
    /// Loads existing sidecar metadata from `store_dir` or initializes fresh defaults.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt sidecar files.
    pub fn load_or_init(store_dir: &Path) -> Result<Self, CoreError> {
        Self::load_inner(store_dir, true)
    }

    /// Loads sidecar metadata for read-only queries, skipping the write-only `allele_owners.json`
    /// GDPR pruning index to keep cold-start query latency and RAM minimal.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on corrupt sidecar files.
    pub fn load_for_read(store_dir: &Path) -> Result<Self, CoreError> {
        Self::load_inner(store_dir, false)
    }

    fn load_inner(store_dir: &Path, load_owners: bool) -> Result<Self, CoreError> {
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
        let allele_owners = if load_owners && root.join(ALLELE_OWNERS_FILE).exists() {
            let text = read_text(&root.join(ALLELE_OWNERS_FILE))?;
            serde_json::from_str(&text)
                .map_err(|e| CoreError::Codec(format!("parse allele_owners.json: {e}")))?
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
            allele_owners,
            samples,
        })
    }

    /// Atomically persists all sidecar metadata files under `<store>/warptile_meta/` via
    /// [`tempfile::NamedTempFile`] + `sync_all` + `persist` + parent directory `fsync`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on serialization/write failures.
    pub fn save(&self) -> Result<(), CoreError> {
        fs::create_dir_all(&self.root)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", self.root.display())))?;
        let contigs_json = serde_json::to_string_pretty(&self.contigs)
            .map_err(|e| CoreError::Codec(format!("serialize contigs.json: {e}")))?;
        atomic_write_bytes(&self.root.join(CONTIGS_FILE), contigs_json.as_bytes())?;

        let hdr_bytes = self.headers.wire_encode()?;
        atomic_write_bytes(&self.root.join(HEADERS_FILE), &hdr_bytes)?;

        let alleles_json = serde_json::to_vec(&self.alleles)
            .map_err(|e| CoreError::Codec(format!("serialize alleles.json: {e}")))?;
        atomic_write_bytes(&self.root.join(ALLELES_FILE), &alleles_json)?;

        let owners_json = serde_json::to_vec(&self.allele_owners)
            .map_err(|e| CoreError::Codec(format!("serialize allele_owners.json: {e}")))?;
        atomic_write_bytes(&self.root.join(ALLELE_OWNERS_FILE), &owners_json)?;

        let samples_json = encode_samples_json(&self.samples)?;
        atomic_write_bytes(&self.root.join(SAMPLES_FILE), samples_json.as_bytes())?;
        Ok(())
    }

    /// Records non-reference variant sites, allele subject ownership, and sample identity from an
    /// ingested capsule.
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
            if rec.gt.is_hom_ref() && rec.somatic_vaf.is_none() && rec.heteroplasmy.is_none() {
                continue;
            }
            let Some(site) = extract_cohort_site(rec) else {
                continue;
            };
            let key = encode_uid_hex(&rec.allele_uid);
            self.allele_owners
                .entry(key.clone())
                .or_default()
                .insert(data.subject.0);
            self.alleles.entry(key).or_insert(site);
        }
    }

    /// Removes `subject_id` from `allele_owners` prior to re-indexing a replacement callset when
    /// no other active callsets remain for that subject.
    pub fn clear_subject_allele_ownership(&mut self, subject_id: u64) {
        for owners in self.allele_owners.values_mut() {
            owners.remove(&subject_id);
        }
    }

    /// Scrubs `subject` from `samples`, removes all allele ownership for `subject`, prunes any
    /// orphaned `AC=0` / unowned alleles from `alleles` and `.wtl.ann` sidecars, and returns the
    /// number of pruned allele entries.
    ///
    /// # Errors
    /// Propagates locus query or `.wtl.ann` sidecar rewrite errors.
    pub fn scrub_subject(
        &mut self,
        engine: &WarptileEngine,
        subject: GlobalSubjectId,
    ) -> Result<usize, CoreError> {
        self.samples.remove(&subject.0);
        self.prune_orphaned_alleles(engine, Some(subject.0))
    }

    /// Prunes alleles in `self.alleles` that are no longer owned by any active unshredded subject.
    ///
    /// # Errors
    /// Propagates locus query or `.wtl.ann` sidecar rewrite errors.
    pub fn prune_orphaned_alleles(
        &mut self,
        engine: &WarptileEngine,
        force_exclude_subject: Option<u64>,
    ) -> Result<usize, CoreError> {
        let shredded = &engine.staged_snapshot().shredded_subjects;
        let active_subjects: BTreeSet<u64> = engine
            .callsets()
            .filter_map(|(_, desc)| {
                (desc.status == CallsetStatus::Active
                    && !shredded.contains(&desc.subject)
                    && force_exclude_subject != Some(desc.subject.0))
                .then_some(desc.subject.0)
            })
            .collect();

        let mut pruned_keys = Vec::new();
        let mut pruned_uids = BTreeSet::new();
        for (hex_key, site) in &self.alleles {
            let keep = if active_subjects.is_empty() {
                false
            } else if let Some(owners) = self.allele_owners.get_mut(hex_key) {
                owners.retain(|sid| active_subjects.contains(sid));
                !owners.is_empty()
            } else {
                let q = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
                    .with_allele(site.allele_uid);
                let res = engine.query_locus_an(&q)?;
                res.ac > 0 || !res.somatic.is_empty()
            };
            if !keep {
                pruned_keys.push(hex_key.clone());
                pruned_uids.insert(site.allele_uid);
            }
        }
        let pruned_count = pruned_keys.len();
        for key in pruned_keys {
            self.alleles.remove(&key);
            self.allele_owners.remove(&key);
        }
        if !pruned_uids.is_empty() {
            self.scrub_annotations(&pruned_uids)?;
        }
        Ok(pruned_count)
    }

    /// Returns all known sites sorted by `(contig, pos_0based, allele_uid)`.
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

fn extract_cohort_site(rec: &CapsuleVariantRecord) -> Option<CohortVariantSite> {
    let (contig, pos_0based) = match rec.anchor {
        LocusAnchor::Linear {
            contig, pos_0based, ..
        } => (contig, pos_0based),
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            ..
        } => (contig, start_0based),
        LocusAnchor::GraphSnarl { .. } => return None,
    };
    let lookup_str = |key: &str| -> Option<&str> {
        rec.ext_tags.iter().find_map(|(k, v)| match v {
            ExtTagValue::Str(s) if k == key => Some(s.as_str()),
            _ => None,
        })
    };
    let default_ref =
        || lookup_str(TAG_ORIG_REF).map_or_else(|| b"N".to_vec(), |s| s.as_bytes().to_vec());

    let (ref_bases, alt_bases, default_class) = match &rec.payload {
        AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        } => {
            let vc = if rec.flags.contains(AlleleFlags::IS_SV) {
                VariantClass::StructuralVariant
            } else if rec.flags.contains(AlleleFlags::IS_SNV) {
                VariantClass::Snv
            } else {
                VariantClass::SmallIndel
            };
            (ref_bases.clone(), alt_bases.clone(), vc)
        }
        AllelePayload::StructuralClaim {
            claim, length_bp, ..
        } => {
            let sym = lookup_str(TAG_SYM_ALT).unwrap_or(if *length_bp < 0 {
                "<DEL>"
            } else if *claim == SvClaim::Abundance {
                "<CNV>"
            } else {
                "<DUP>"
            });
            (
                default_ref(),
                sym.as_bytes().to_vec(),
                VariantClass::StructuralVariant,
            )
        }
        AllelePayload::NovelAssemblySeq {
            length_bp,
            inline_preview,
            ..
        } => {
            let r = default_ref();
            let alt = if !inline_preview.is_empty()
                && u32::try_from(inline_preview.len()).ok() == Some(*length_bp)
            {
                let mut joined = r.clone();
                joined.extend_from_slice(inline_preview);
                joined
            } else {
                b"<INS>".to_vec()
            };
            (r, alt, VariantClass::StructuralVariant)
        }
        AllelePayload::RepeatDiplotype {
            star_allele_tag, ..
        } => (
            default_ref(),
            star_allele_tag
                .as_deref()
                .unwrap_or("<CNV>")
                .as_bytes()
                .to_vec(),
            VariantClass::TandemRepeatVntr,
        ),
        AllelePayload::GraphWalk { .. } => return None,
    };

    Some(CohortVariantSite {
        contig,
        pos_0based,
        ref_bases,
        alt_bases,
        allele_uid: rec.allele_uid,
        variant_class: default_class,
        record_id: rec.record_id.clone(),
    })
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
