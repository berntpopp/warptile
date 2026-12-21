//! Core capsule records, callability intervals, witness records, `AN` summaries, and delta events.

use serde::{Deserialize, Serialize};

use crate::allele::{AlleleFlags, AllelePayload, AlleleUid, LocusAnchor};
use crate::ids::{ContigId, GlobalSubjectId, WindowId};
use crate::modality::{LogMicroVaf, ModalitySlot, PartitionKind};
use crate::ploidy::{CallabilityBand, LogHeteroplasmy, PloidyException};
use crate::vcf45::{GenotypeCall, LocalAlleleProjection, PhaseInfo};

/// Lossless passthrough value for unknown vendor `FORMAT`/`INFO` tags (`ext_tags` sidecar).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum ExtTagValue {
    /// Signed 64-bit integer tag value.
    Int(i64),
    /// 64-bit floating-point tag value.
    Float(f64),
    /// UTF-8 string tag value.
    Str(String),
    /// Presence-only boolean flag tag.
    Flag,
    /// Vector of signed 64-bit integers.
    IntVec(Vec<i64>),
    /// Vector of 32-bit floats.
    FloatVec(Vec<f32>),
}

/// Complete variant call record stored inside a `.warp` capsule.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CapsuleVariantRecord {
    /// Universal 64-byte allele identifier.
    pub allele_uid: AlleleUid,
    /// Anchor (linear, graph snarl, or repeat region).
    pub anchor: LocusAnchor,
    /// Canonical allele payload.
    pub payload: AllelePayload,
    /// Structural/phase flags.
    pub flags: AlleleFlags,
    /// Germline vs. somatic partition routing.
    pub partition: PartitionKind,
    /// Genotype call (1-based ALT allele index inside single-allele capsule view, or multi-allelic).
    pub gt: GenotypeCall,
    /// Extended `VCFv4.5` phasing metadata (`PS`, `PSL`, `PSO`).
    pub phase: PhaseInfo,
    /// `FILTER` labels (empty or `["PASS"]` when passing).
    pub filter: Vec<String>,
    /// Genotype quality (`0..=255`).
    pub gq: u8,
    /// Read depth.
    pub dp: u32,
    /// Optional allele depth of the primary ALT allele (used for `VAF` / quantization).
    pub alt_depth: Option<u32>,
    /// Optional somatic micro-VAF (populated for `SomaticDisjoint` records).
    pub somatic_vaf: Option<LogMicroVaf>,
    /// Optional mitochondrial heteroplasmy (`chrM`).
    pub heteroplasmy: Option<LogHeteroplasmy>,
    /// Optional `VCFv4.5` local-allele projection (`LAA`/`LAD`/`LPL`).
    pub local_alleles: Option<LocalAlleleProjection>,
    /// Original 1-based ALT allele index in the source VCF record (for lossless round-trip).
    pub source_alt_index: u16,
    /// Optional `chr` record `ID` column (e.g., `rs123`).
    pub record_id: Option<String>,
    /// Optional site `QUAL` value.
    pub qual: Option<f32>,
    /// Optional `VCFv4.5` methylation annotations (`M5mC`, `M5hmC`).
    pub m5mc: Option<u8>,
    /// Optional `VCFv4.5` hydroxymethylation annotation (`M5hmC`).
    pub m5hmc: Option<u8>,
    /// Optional explicit ploidy exception overriding expected sex-karyotype ploidy.
    pub ploidy_override: Option<PloidyException>,
    /// Optional sub-record `INFO` / vendor `FORMAT` tags preserved losslessly.
    pub ext_tags: Vec<(String, ExtTagValue)>,
}

/// Half-open `[start_0based, end_0based_excl)` reblocked `<*>` `FORMAT/LEN` reference interval.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct ReferenceBlockInterval {
    /// Contig index.
    pub contig: ContigId,
    /// Inclusive 0-based start coordinate.
    pub start_0based: u32,
    /// Exclusive 0-based end coordinate.
    pub end_0based_excl: u32,
    /// Reblocked callability quality band.
    pub band: CallabilityBand,
    /// Minimum depth recorded across the interval.
    pub min_dp: u32,
    /// Minimum GQ recorded across the interval.
    pub min_gq: u8,
}

/// Span covered by an upstream deletion (`>= 2 bp`) overlapping downstream loci (`*`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct SpanningDeletionInterval {
    /// Contig index.
    pub contig: ContigId,
    /// Inclusive 0-based start of overlapped downstream bases (`del_pos + 1`).
    pub start_0based: u32,
    /// Exclusive 0-based end of overlapped downstream bases (`del_pos + ref_len`).
    pub end_0based_excl: u32,
    /// `true` if homozygous `*/*`, `false` if heterozygous `*/x`.
    pub is_hom: bool,
    /// `AlleleUid` of the originating deletion record.
    pub origin_allele: AlleleUid,
}

/// Sub-threshold alternate-read witness on a `0/0` hom-ref call (`AD_alt >= 2` or `VAF >= 3%`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct SubthresholdWitness {
    /// Witnessed alternate allele identifier.
    pub allele_uid: AlleleUid,
    /// Contig index.
    pub contig: ContigId,
    /// Zero-based genomic position.
    pub pos_0based: u32,
    /// Supporting alternate read count.
    pub ad_alt: u16,
    /// Total read depth.
    pub dp: u16,
    /// Variant allele fraction in basis points (`300 == 3.00%`).
    pub vaf_bps: u16,
}

impl SubthresholdWitness {
    /// Returns `true` if the witness meets mosaicism rescue criteria (`AD_alt >= 2` or `VAF >= 3%`).
    #[must_use]
    pub const fn qualifies(ad_alt: u16, vaf_bps: u16) -> bool {
        ad_alt >= 2 || vaf_bps >= 300
    }
}

/// Joint allele-number summary distinguishing non-star alleles from spanning deletions (`*`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct LocusAnSummary {
    /// Callable non-star allele count (`AN` excluding `*`).
    pub an_non_star: u64,
    /// Allele count of spanning deletion (`*`) haplotypes overlapping this locus.
    pub star_ac: u64,
    /// Total allele count including spanning deletions (`an_non_star + star_ac`).
    pub an_total_with_star: u64,
    /// Number of unique human subjects contributing to this locus.
    pub callable_subjects: u64,
}

/// Sorted delta event emitted by the $O(|E_{v1}| + |E_{v2}|)$ streaming `CapsuleDiffer`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum CapsuleDeltaEvent {
    /// Signed change to allele count / hom-alt count / genotype state for one allele.
    AlleleCountDelta {
        /// Enclosing `64 kb` window.
        window: WindowId,
        /// Target allele identifier.
        allele_uid: AlleleUid,
        /// Subject affected.
        subject: GlobalSubjectId,
        /// Modality slot of the callset.
        modality: ModalitySlot,
        /// Signed dosage delta (`-2`, `-1`, `+1`, or `+2`).
        delta_ac: i8,
        /// Signed hom-alt carrier delta (`-1`, `0`, or `+1`).
        delta_hom: i8,
        /// Whether the added/removed call is phased.
        phased: bool,
        /// Whether the added/removed call passed `FILTER`.
        pass: bool,
        /// Genotype quality (`0..=255`).
        gq: u8,
        /// Germline vs. somatic partition.
        partition: PartitionKind,
        /// Optional somatic micro-VAF.
        somatic_vaf: Option<LogMicroVaf>,
        /// Optional mitochondrial heteroplasmy.
        heteroplasmy: Option<LogHeteroplasmy>,
    },
    /// Signed change to a window-clipped reference callability band interval.
    CallabilityBandDelta {
        /// Enclosing `64 kb` window.
        window: WindowId,
        /// Subject affected.
        subject: GlobalSubjectId,
        /// Modality slot of the callset.
        modality: ModalitySlot,
        /// Window-clipped inclusive 0-based start coordinate.
        start_0based: u32,
        /// Window-clipped exclusive 0-based end coordinate.
        end_0based_excl: u32,
        /// Callability band being added (`+1`) or removed (`-1`).
        band: CallabilityBand,
        /// Sign (`+1` for insert, `-1` for retract).
        sign: i8,
    },
    /// Signed change to a window-clipped spanning deletion (`*`) interval.
    SpanningDeletionDelta {
        /// Enclosing `64 kb` window.
        window: WindowId,
        /// Subject affected.
        subject: GlobalSubjectId,
        /// Modality slot of the callset.
        modality: ModalitySlot,
        /// Window-clipped inclusive 0-based start coordinate.
        start_0based: u32,
        /// Window-clipped exclusive 0-based end coordinate.
        end_0based_excl: u32,
        /// `true` if homozygous `*/*`.
        is_hom: bool,
        /// Originating deletion allele identifier.
        origin_allele: AlleleUid,
        /// Sign (`+1` for insert, `-1` for retract).
        sign: i8,
    },
    /// Signed change to a sub-threshold alternate-read witness.
    SubthresholdWitnessDelta {
        /// Enclosing `64 kb` window.
        window: WindowId,
        /// Subject affected.
        subject: GlobalSubjectId,
        /// Modality slot.
        modality: ModalitySlot,
        /// Witness metadata.
        witness: SubthresholdWitness,
        /// Sign (`+1` for insert, `-1` for retract).
        sign: i8,
    },
}
