//! Native `tralala` / `TRGT` / `ExpansionHunter` / `GangSTR` tandem-repeat allele length &
//! per-motif catalog with robust leave-one-out cohort outlier queries, motif/inheritance-aware
//! clinical thresholds, `WTRG\x02` per-chunk AEAD wire format, and CI-aware trio expansion calling.

#[path = "analytics_tr_clinical.rs"]
mod clinical;
#[path = "analytics_tr_codec.rs"]
mod codec;
#[path = "analytics_tr_codec_chunk.rs"]
mod codec_chunk;
#[path = "analytics_tr_codec_v1.rs"]
mod codec_v1;
#[path = "analytics_tr_query.rs"]
mod query;
#[path = "analytics_tr_trios.rs"]
mod trios;
#[path = "analytics_tr_vcf.rs"]
mod vcf;
#[path = "analytics_tr_vcf_fields.rs"]
mod vcf_fields;

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use sha2::{Digest as _, Sha256};
use warptile_core::{AllelePayload, ContigId, GlobalSubjectId, LocusAnchor};

pub use clinical::{
    ClinicalRepeatThreshold, RepeatInheritance, TrClinicalClass, UNMEASURED_MOTIF_COUNT,
    canonical_motif, known_pathogenic_units, match_clinical_threshold,
};
use clinical::{classify_with_threshold, remap_incoming_motifs};
pub use codec::{TrShardHeaderCounts, WTR_V2_HEADER_LEN, peek_wtr_v2_header};
pub use trios::{TrTrioHit, TrTrioOptions};
pub use vcf::{parse_trgt_vcf, parse_trgt_vcf_reader, parse_trgt_vcf_reader_with_subjects};

/// Magic header for legacy `WTRG\x01` binary `.wtr` tandem-repeat catalog files.
pub const MAGIC_TR_V1: [u8; 8] = *b"WTRG\x01\x00\x00\x00";
/// Magic header for `WTRG\x02` binary `.wtr` tandem-repeat catalog files (per-chunk AEAD + directory).
pub const MAGIC_TR_V2: [u8; 8] = *b"WTRG\x02\x00\x00\x00";
/// Shared store-keyring subject scope (`NAMES_SUBJECT`) used for `.wtr` AEAD envelopes.
pub const TR_ENVELOPE_SUBJECT: GlobalSubjectId = GlobalSubjectId(u64::MAX);

/// Compact bitflags for per-sample tandem-repeat call metadata (`WTRG\x02`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrCallFlags(u16);

impl TrCallFlags {
    /// No flags set.
    pub const EMPTY: Self = Self(0);
    /// Record and sample passed VCF `FILTER` / `FORMAT/FT` (`PASS` or `.`).
    pub const PASS: Self = Self(1 << 0);
    /// `tralala` `SECOND_COPY_UNSEEN` flag (only one haplotype observed at a diploid locus).
    pub const SECOND_COPY_UNSEEN: Self = Self(1 << 1);
    /// `tralala` `RUS` motif-switch flag (observed repeat unit differs from reference motif).
    pub const MOTIF_SWITCH: Self = Self(1 << 2);
    /// Sample has one or more attached `<VNTRMUT>` events at this locus.
    pub const HAS_VNTR_MUT: Self = Self(1 << 3);

    /// Raw `u16` bit representation.
    #[must_use]
    pub const fn bits(self) -> u16 {
        self.0
    }

    /// Constructs flags from raw bits, truncating unknown high bits.
    #[must_use]
    pub const fn from_bits_truncate(bits: u16) -> Self {
        Self(bits & 0x000F)
    }

    /// Returns `true` if all bits in `other` are set in `self`.
    #[must_use]
    pub const fn contains(self, other: Self) -> bool {
        (self.0 & other.0) == other.0
    }

    /// Sets all bits from `other` in `self`.
    pub const fn insert(&mut self, other: Self) {
        self.0 |= other.0;
    }
}

/// Computes an 8-byte truncated SHA-256 digest of `trid` + primary motif for [`LocusAnchor::RegionRepeat`].
#[must_use]
pub fn repeat_motif_digest(trid: &str, primary_motif: &str) -> [u8; 8] {
    let mut hasher = Sha256::new();
    hasher.update(trid.as_bytes());
    hasher.update(b":");
    hasher.update(primary_motif.as_bytes());
    let digest = hasher.finalize();
    let mut out = [0_u8; 8];
    if let Some(prefix) = digest.get(..8) {
        out.copy_from_slice(prefix);
    }
    out
}

/// One haplotype's called tandem-repeat allele at a [`TrLocusRecord`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrAlleleCall {
    /// Allele length in base pairs.
    pub length_bp: u32,
    /// Per-motif repeat unit counts aligned to [`TrLocusRecord::motifs`].
    pub motif_counts: Vec<u32>,
    /// Spanning read depth (`FORMAT/SD` or `FORMAT/ADSP`), if reported.
    pub span_reads: Option<u16>,
    /// Mean `CpG` methylation in basis points (`0..=10_000`, from `FORMAT/AM` or `FORMAT/METH`).
    pub meth_bps: Option<u16>,
    /// Explicit repeat copy number from `FORMAT/REPCN`, when reported.
    #[serde(default)]
    pub repcn: Option<u32>,
    /// Lower confidence interval bound from `FORMAT/REPCI`, when reported.
    #[serde(default)]
    pub ci_lo: Option<u32>,
    /// Upper confidence interval bound from `FORMAT/REPCI`, when reported.
    #[serde(default)]
    pub ci_hi: Option<u32>,
    /// Allele purity (`FORMAT/AP`) in basis points (`0..=10_000`), when reported.
    #[serde(default)]
    pub ap_bps: Option<u16>,
}

impl TrAlleleCall {
    /// Repeat unit count for `motif_idx` (`None` if that motif was not measured on this allele).
    #[must_use]
    pub fn units_for(&self, motif_idx: usize) -> Option<u32> {
        if let Some(&v) = self.motif_counts.get(motif_idx) {
            return (v != UNMEASURED_MOTIF_COUNT).then_some(v);
        }
        (self.motif_counts.is_empty() && motif_idx == 0)
            .then_some(self.repcn)
            .flatten()
    }
}

/// One `<VNTRMUT>` intragenic mutation record attached to its parent [`TrLocusRecord`] via `VMUT_TRID`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrVntrMut {
    pub subject_id: GlobalSubjectId,
    pub pos_0based: u32,
    pub gt: String,
    pub filter: String,
    pub info: String,
}

/// One sample's tandem-repeat genotype call at a [`TrLocusRecord`], preserving missing alleles
/// (`None`) so per-haplotype methylation (`AM`/`METH`) and spanning depth (`SD`/`ADSP`) stay aligned.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrSampleCall {
    pub subject_id: GlobalSubjectId,
    /// Sample name (cleared to empty string in persisted `.wtr` shards; hydrated on query).
    pub sample_name: String,
    /// Per-haplotype allele calls (`None` for missing `.` allele slot).
    pub alleles: Vec<Option<TrAlleleCall>>,
    /// Whether the genotype was phased (`|`).
    pub phased: bool,
    /// Genotype quality (`FORMAT/GQ`), if reported.
    #[serde(default)]
    pub gq: Option<u16>,
    /// Call-level quality and `tralala` status flags (`PASS`, `SECOND_COPY_UNSEEN`, `MOTIF_SWITCH`).
    #[serde(default)]
    pub flags: TrCallFlags,
    /// Verbatim `tralala` metadata string (`FILTER`, `CLASS`, `RUS`, etc.; empty when absent).
    #[serde(default)]
    pub tralala_meta: String,
}

impl TrSampleCall {
    /// Haplotype 1 call, if called.
    #[must_use]
    pub fn hap1(&self) -> Option<&TrAlleleCall> {
        self.alleles.first().and_then(Option::as_ref)
    }

    /// Haplotype 2 call, if present and called.
    #[must_use]
    pub fn hap2(&self) -> Option<&TrAlleleCall> {
        self.alleles.get(1).and_then(Option::as_ref)
    }

    /// Iterator over called (non-missing) alleles.
    pub fn called_alleles(&self) -> impl Iterator<Item = &TrAlleleCall> {
        self.alleles.iter().filter_map(Option::as_ref)
    }

    /// Longest called allele length in base pairs.
    #[must_use]
    pub fn max_bp(&self) -> u32 {
        self.called_alleles()
            .map(|a| a.length_bp)
            .max()
            .unwrap_or(0)
    }

    /// Longest called repeat-unit count for `motif_idx` (`0` if unmeasured).
    #[must_use]
    pub fn max_units_for(&self, motif_idx: usize) -> u32 {
        self.called_alleles()
            .filter_map(|a| a.units_for(motif_idx))
            .max()
            .unwrap_or(0)
    }

    /// Minimum reported spanning read depth across called alleles (`None` if unreported).
    #[must_use]
    pub fn min_span_reads(&self) -> Option<u16> {
        let mut min_sd: Option<u16> = None;
        for a in self.called_alleles() {
            let sd = a.span_reads?;
            min_sd = Some(min_sd.map_or(sd, |prev| prev.min(sd)));
        }
        min_sd
    }

    /// Whether all called alleles satisfy `min_sd` (always true when `min_sd == 0`).
    #[must_use]
    pub fn meets_span_reads(&self, min_sd: u16) -> bool {
        min_sd == 0 || self.min_span_reads().is_some_and(|sd| sd >= min_sd)
    }

    /// Canonical [`AllelePayload::RepeatDiplotype`] representation for `motif_idx`.
    #[must_use]
    pub fn as_repeat_diplotype(&self, trid: &str, motif_idx: usize) -> AllelePayload {
        let counts = self
            .called_alleles()
            .map(|a| u16::try_from(a.units_for(motif_idx).unwrap_or(0)).unwrap_or(u16::MAX))
            .collect();
        AllelePayload::RepeatDiplotype {
            repeat_unit_counts: counts,
            star_allele_tag: Some(trid.to_owned()),
        }
    }
}

/// One tandem-repeat locus with all ingested cohort sample calls.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrLocusRecord {
    pub trid: String,
    pub contig: String,
    pub contig_id: ContigId,
    pub start_0based: u32,
    pub end_0based_excl: u32,
    pub motifs: Vec<String>,
    pub pathogenic_units: Option<u32>,
    /// Per-sample calls sorted by `subject_id`.
    pub calls: Vec<TrSampleCall>,
    /// Attached `<VNTRMUT>` records linked via `VMUT_TRID`, sorted by `(subject_id, pos_0based)`.
    #[serde(default)]
    pub vntr_muts: Vec<TrVntrMut>,
}

impl TrLocusRecord {
    /// Clinical threshold and target motif index for this locus, if recognized.
    #[must_use]
    pub fn clinical_threshold(&self) -> Option<(ClinicalRepeatThreshold, usize)> {
        match_clinical_threshold(&self.trid, &self.motifs)
    }

    /// Target motif index (pathogenic motif when recognized, else primary motif `0`).
    #[must_use]
    pub fn target_motif_idx(&self) -> usize {
        self.clinical_threshold().map_or(0, |(_, idx)| idx)
    }

    /// Primary or target pathogenic repeat motif.
    #[must_use]
    pub fn primary_motif(&self) -> &str {
        self.motifs
            .get(self.target_motif_idx())
            .or_else(|| self.motifs.first())
            .map_or("N", String::as_str)
    }

    /// Target motif length in base pairs (at least `1`).
    #[must_use]
    pub fn primary_motif_bp(&self) -> u32 {
        u32::try_from(self.primary_motif().len().max(1)).unwrap_or(1)
    }

    /// Canonical [`LocusAnchor::RegionRepeat`] anchor for this locus.
    #[must_use]
    pub fn locus_anchor(&self) -> LocusAnchor {
        LocusAnchor::RegionRepeat {
            contig: self.contig_id,
            start_0based: self.start_0based,
            end_0based: self.end_0based_excl,
            motif_digest: repeat_motif_digest(&self.trid, self.primary_motif()),
        }
    }

    /// Classifies `call` against this locus's motif-specific threshold, inheritance mode, and
    /// optional subject X-chromosome ploidy (`is_one_x == Some(true)` for XY/XYY/XO).
    #[must_use]
    pub fn classify_call(&self, call: &TrSampleCall, is_one_x: Option<bool>) -> TrClinicalClass {
        let Some((thresh, motif_idx)) = self.clinical_threshold() else {
            return match self.pathogenic_units {
                Some(t) if call.max_units_for(0) >= t => TrClinicalClass::Pathogenic,
                Some(_) => TrClinicalClass::Benign,
                None => TrClinicalClass::Unknown,
            };
        };
        let counts: Vec<u32> = call
            .called_alleles()
            .filter_map(|a| a.units_for(motif_idx))
            .collect();
        classify_with_threshold(thresh, &counts, is_one_x)
    }
}

/// Cohort-wide tandem-repeat distribution statistics for one locus.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TrLocusStats {
    pub trid: String,
    pub contig: String,
    pub start_0based: u32,
    pub end_0based_excl: u32,
    pub motif: String,
    pub n_samples: u32,
    pub n_alleles: u32,
    pub median_bp: f64,
    pub mad_bp: f64,
    pub mean_bp: f64,
    pub std_bp: f64,
    pub p95_bp: u32,
    pub p99_bp: u32,
    pub max_bp: u32,
    pub median_units: f64,
    pub pathogenic_units: Option<u32>,
}

/// Filter criteria for [`TrCatalog::query_outliers`].
#[derive(Debug, Clone, Default)]
pub struct TrOutlierQuery {
    pub trid: Option<String>,
    /// Preferred canonical contig ID filter (immune to `X` vs `chrX` aliases).
    pub contig_id: Option<ContigId>,
    pub contig: Option<String>,
    pub start_0based: Option<u32>,
    pub end_0based_excl: Option<u32>,
    pub min_repeat_units: Option<u32>,
    pub min_repeat_bp: Option<u32>,
    pub min_z_score: Option<f64>,
    pub min_percentile: Option<f64>,
    pub pathogenic_only: bool,
    pub min_span_reads: u16,
    pub samples: Option<BTreeSet<String>>,
    /// If set, excludes erased/inactive subjects from both background stats and hits.
    pub live_subjects: Option<BTreeSet<GlobalSubjectId>>,
    /// Optional subject X-chromosome hemizygosity map (`true` for XY/XYY/XO, `false` for XX/XXY)
    /// used to distinguish X-linked recessive (`AR`) female carriers from hemizygous males.
    pub subject_is_one_x: Option<BTreeMap<GlobalSubjectId, bool>>,
}

/// One tandem-repeat outlier or query hit.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TrOutlierHit {
    pub trid: String,
    pub contig: String,
    pub start_0based: u32,
    pub end_0based_excl: u32,
    pub motif: String,
    pub sample_name: String,
    pub subject_id: GlobalSubjectId,
    pub hap1_bp: Option<u32>,
    pub hap2_bp: Option<u32>,
    pub hap1_units: Option<u32>,
    pub hap2_units: Option<u32>,
    pub max_bp: u32,
    pub max_units: u32,
    pub min_span_reads: Option<u16>,
    pub hap1_meth: Option<f64>,
    pub hap2_meth: Option<f64>,
    pub z_score: f64,
    pub empirical_percentile: f64,
    pub cohort_median_bp: f64,
    pub cohort_p99_bp: u32,
    pub clinical_class: TrClinicalClass,
    pub pathogenic_flag: bool,
}

/// Persistent tandem-repeat catalog storing loci keyed by `TRID`.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct TrCatalog {
    pub loci: BTreeMap<String, TrLocusRecord>,
}

impl TrCatalog {
    /// Creates an empty tandem-repeat catalog.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of tandem-repeat loci stored.
    #[must_use]
    pub fn len(&self) -> usize {
        self.loci.len()
    }

    /// Returns `true` if the catalog has no loci.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.loci.is_empty()
    }

    /// Total number of per-sample calls across all loci.
    #[must_use]
    pub fn total_calls(&self) -> usize {
        self.loci.values().map(|locus| locus.calls.len()).sum()
    }

    /// Clears `sample_name` from all calls prior to persisting on disk.
    pub fn strip_sample_names(&mut self) {
        for locus in self.loci.values_mut() {
            for call in &mut locus.calls {
                call.sample_name.clear();
            }
        }
    }

    /// Populates `sample_name` on all calls using `resolve(subject_id)`.
    pub fn hydrate_sample_names(&mut self, resolve: impl Fn(GlobalSubjectId) -> Option<String>) {
        for locus in self.loci.values_mut() {
            for call in &mut locus.calls {
                if let Some(name) = resolve(call.subject_id) {
                    call.sample_name = name;
                }
            }
        }
    }

    /// Retains only calls and `<VNTRMUT>` records belonging to subjects where `keep(subject_id)`
    /// returns `true`, dropping empty loci.
    pub fn retain_subjects_where(&mut self, keep: impl Fn(GlobalSubjectId) -> bool) -> bool {
        let mut changed = false;
        self.loci.retain(|_, locus| {
            let before_calls = locus.calls.len();
            locus.calls.retain(|c| keep(c.subject_id));
            let before_vmuts = locus.vntr_muts.len();
            locus.vntr_muts.retain(|m| keep(m.subject_id));
            if locus.calls.len() != before_calls || locus.vntr_muts.len() != before_vmuts {
                changed = true;
            }
            !locus.calls.is_empty()
        });
        changed
    }

    /// Retains only calls belonging to subjects in `keep`, dropping empty loci.
    pub fn retain_subjects(&mut self, keep: &BTreeSet<GlobalSubjectId>) -> bool {
        self.retain_subjects_where(|sid| keep.contains(&sid))
    }

    /// Appends `other` into `self` in `O(|other|)` time without re-sorting per file; callers MUST
    /// invoke [`Self::finalize_batch`] once after all files in a batch have been appended.
    pub fn append_batch(&mut self, other: Self) {
        for (trid, mut incoming) in other.loci {
            if let Some(existing) = self.loci.get_mut(&trid) {
                remap_incoming_motifs(&mut existing.motifs, &incoming.motifs, &mut incoming.calls);
                existing.calls.extend(incoming.calls);
                existing.vntr_muts.extend(incoming.vntr_muts);
                existing.pathogenic_units =
                    known_pathogenic_units(&existing.trid, &existing.motifs)
                        .or(existing.pathogenic_units)
                        .or(incoming.pathogenic_units);
            } else {
                self.loci.insert(trid, incoming);
            }
        }
    }

    /// Sorts and deduplicates per-locus `calls` (keeping the last call per `subject_id`) and
    /// `vntr_muts` once after [`Self::append_batch`].
    pub fn finalize_batch(&mut self) {
        for locus in self.loci.values_mut() {
            if locus.calls.len() > 1 {
                let mut by_sub: BTreeMap<GlobalSubjectId, TrSampleCall> = BTreeMap::new();
                for call in locus.calls.drain(..) {
                    by_sub.insert(call.subject_id, call);
                }
                locus.calls = by_sub.into_values().collect();
            }
            if locus.vntr_muts.len() > 1 {
                locus.vntr_muts.sort_by(|a, b| {
                    a.subject_id
                        .cmp(&b.subject_id)
                        .then_with(|| a.pos_0based.cmp(&b.pos_0based))
                });
                locus.vntr_muts.dedup();
            }
        }
    }

    /// Merges `other` into `self`, remapping incoming per-motif counts by canonical motif onto
    /// the union motif list so cross-caller merges never misalign motif indices.
    ///
    /// Replaces both calls and `<VNTRMUT>` entries for any re-ingested subject.
    pub fn merge(&mut self, other: Self) {
        for (trid, mut incoming) in other.loci {
            if let Some(existing) = self.loci.get_mut(&trid) {
                remap_incoming_motifs(&mut existing.motifs, &incoming.motifs, &mut incoming.calls);
                let mut incoming_subjects: BTreeSet<GlobalSubjectId> =
                    incoming.calls.iter().map(|c| c.subject_id).collect();
                for m in &incoming.vntr_muts {
                    incoming_subjects.insert(m.subject_id);
                }
                let mut by_sub: BTreeMap<GlobalSubjectId, TrSampleCall> = existing
                    .calls
                    .drain(..)
                    .map(|c| (c.subject_id, c))
                    .collect();
                for call in incoming.calls {
                    by_sub.insert(call.subject_id, call);
                }
                existing.calls = by_sub.into_values().collect();
                existing
                    .vntr_muts
                    .retain(|m| !incoming_subjects.contains(&m.subject_id));
                if !incoming.vntr_muts.is_empty() {
                    existing.vntr_muts.extend(incoming.vntr_muts);
                    existing.vntr_muts.sort_by(|a, b| {
                        a.subject_id
                            .cmp(&b.subject_id)
                            .then_with(|| a.pos_0based.cmp(&b.pos_0based))
                    });
                    existing.vntr_muts.dedup();
                }
                existing.pathogenic_units =
                    known_pathogenic_units(&existing.trid, &existing.motifs)
                        .or(existing.pathogenic_units)
                        .or(incoming.pathogenic_units);
            } else {
                self.loci.insert(trid, incoming);
            }
        }
    }
}
