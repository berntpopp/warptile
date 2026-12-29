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

bitflags::bitflags! {
    /// Sample quality fields the source did not report (`.` or absent `FORMAT` key).
    ///
    /// A flagged field holds `0` in its numeric slot; consumers must treat it as missing, not zero.
    #[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
    #[serde(transparent)]
    pub struct MissingQuality: u8 {
        /// `GQ` was not reported.
        const GQ = 0x01;
        /// `DP` (or `MIN_DP`) was not reported.
        const DP = 0x02;
        /// The allele depth was not reported (set only by quantized capsules, whose record view
        /// otherwise cannot tell an absent depth from `0`).
        const AD = 0x04;
    }
}

impl MissingQuality {
    /// Flags for a call with optional `gq` and `dp`.
    #[must_use]
    pub fn of(gq: Option<u8>, dp: Option<u32>) -> Self {
        let mut out = Self::empty();
        out.set(Self::GQ, gq.is_none());
        out.set(Self::DP, dp.is_none());
        out
    }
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
    /// Genotype quality (`0..=255`); `0` when [`Self::missing`] flags it. Prefer
    /// [`CapsuleVariantRecord::gq_opt`].
    pub gq: u8,
    /// Read depth; `0` when [`Self::missing`] flags it. Prefer [`CapsuleVariantRecord::dp_opt`].
    pub dp: u32,
    /// Quality fields the source did not report.
    #[serde(default)]
    pub missing: MissingQuality,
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

impl CapsuleVariantRecord {
    /// Whether this is a source line without `ALT`, stored as an allele that equals `REF`.
    #[must_use]
    pub fn is_reference_site(&self) -> bool {
        matches!(&self.payload, AllelePayload::LinearAlt { ref_bases, alt_bases }
            if ref_bases == alt_bases)
    }

    /// Reported genotype quality, `None` when missing.
    #[must_use]
    pub const fn gq_opt(&self) -> Option<u8> {
        if self.missing.contains(MissingQuality::GQ) {
            None
        } else {
            Some(self.gq)
        }
    }

    /// Reported read depth, `None` when missing.
    #[must_use]
    pub const fn dp_opt(&self) -> Option<u32> {
        if self.missing.contains(MissingQuality::DP) {
            None
        } else {
            Some(self.dp)
        }
    }
}

/// How a genotype with exactly one called copy is written.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum OneCopy {
    /// Not one called copy, or not recorded.
    #[default]
    Unknown = 0,
    /// Haploid call: `1`.
    Haploid = 1,
    /// Half of a longer call: `./1` or `1|.`.
    Half = 2,
}

impl OneCopy {
    /// `true` for the default, which is not serialized.
    #[must_use]
    pub const fn is_unknown(&self) -> bool {
        matches!(self, Self::Unknown)
    }
}

/// Call properties shared by every base of a [`ReferenceBlockInterval`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[allow(
    clippy::struct_excessive_bools,
    reason = "independent marks that are stored as bits"
)]
pub struct RefBlockAttrs {
    /// Quality fields the source did not report.
    pub missing: MissingQuality,
    /// Called copies where the genotype length differs from the contig's expected ploidy or the
    /// contig has no fixed ploidy (`chrX`/`chrY`). `None` leaves ploidy to the karyotype.
    pub ploidy: Option<PloidyException>,
    /// The block asserts callability only at positions that carry a record in the source cohort
    /// `VCF`; the bases between those records are unknown, not reference.
    pub sites_only: bool,
    /// The block stands for calls that the capsule also holds exactly: at lines of its site list,
    /// or without one, as records.
    /// Blocks without this mark are reference blocks of the source file.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub listed: bool,
    /// The genotypes behind the block are phased: `0|0`, or `.|.` in an uncallable block.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub phased: bool,
    /// The called copy of a half-call is written before the missing one: `0/.`.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub called_first: bool,
    /// How the genotypes behind a block with one called copy are written.
    #[serde(default, skip_serializing_if = "OneCopy::is_unknown")]
    pub one_copy: OneCopy,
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
    /// Missing-quality flags, called ploidy, and evidence scope.
    #[serde(default)]
    pub attrs: RefBlockAttrs,
}

impl ReferenceBlockInterval {
    /// Minimum reported `GQ`, `None` when missing.
    #[must_use]
    pub const fn min_gq_opt(&self) -> Option<u8> {
        if self.attrs.missing.contains(MissingQuality::GQ) {
            None
        } else {
            Some(self.min_gq)
        }
    }

    /// Minimum reported depth, `None` when missing.
    #[must_use]
    pub const fn min_dp_opt(&self) -> Option<u32> {
        if self.attrs.missing.contains(MissingQuality::DP) {
            None
        } else {
            Some(self.min_dp)
        }
    }
}

/// Span covered by an upstream deletion of any length overlapping downstream loci (`*`).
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
    /// Alleles called in the deletion's genotype, if that is not what the contig implies: always
    /// told on `chrX` and `chrY`. `None` leaves the ploidy to the karyotype.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub called_ploidy: Option<u8>,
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
    /// Default minimum alternate read depth on locus-only profiles (`locus-bcf`) to prevent
    /// single-read (`ad_alt = 1`, `DP <= 33`) witness explosion on WES cohorts (#69).
    pub const DEFAULT_LOCUS_MIN_AD: u16 = 2;

    /// Returns `true` if the witness meets mosaicism rescue criteria (`AD_alt >= 2` or `VAF >= 3%`).
    #[must_use]
    pub const fn qualifies(ad_alt: u16, vaf_bps: u16) -> bool {
        ad_alt >= 2 || vaf_bps >= 300
    }

    /// Returns `true` if the witness meets mosaicism rescue criteria AND has at least `min_ad`
    /// supporting alternate reads (`ad_alt >= min_ad && (ad_alt >= 2 || vaf_bps >= 300)`).
    #[must_use]
    pub const fn qualifies_with_min_ad(ad_alt: u16, vaf_bps: u16, min_ad: u16) -> bool {
        ad_alt >= min_ad && Self::qualifies(ad_alt, vaf_bps)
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
        /// Whether a single copy is the first allele of the genotype (`1|0`). Events stored before
        /// haplotype order was kept have none.
        #[serde(default)]
        written_first: Option<bool>,
        /// Whether the added/removed call passed `FILTER`.
        pass: bool,
        /// Genotype quality (`0..=255`), `0` also when missing.
        gq: u8,
        /// Whether the source gives the quality `0`.
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        zero_gq: bool,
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
        /// Whether a single explicit `*` is the first allele of the genotype (`*/1`).
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        written_first: bool,
        /// See [`SpanningDeletionInterval::called_ploidy`].
        #[serde(default, skip_serializing_if = "Option::is_none")]
        called_ploidy: Option<u8>,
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
