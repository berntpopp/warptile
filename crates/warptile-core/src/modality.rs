//! Assay modalities, precedence ordering, somatic partitioning, and `AssayScope`.

use serde::{Deserialize, Serialize};

use crate::error::CoreError;
use crate::ids::{ContigId, WindowId};

/// Sparse assay/technology plane index within every stripe (`0..=7`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum ModalitySlot {
    /// `PacBio` `HiFi` whole-genome sequencing.
    HiFiWgs = 0,
    /// Oxford Nanopore whole-genome sequencing.
    OntWgs = 1,
    /// Short-read whole-genome sequencing.
    SrsWgs = 2,
    /// Short-read whole-exome sequencing.
    SrsWes = 3,
    /// Targeted panel or amplicon sequencing.
    TargetedAmplicon = 4,
    /// Microarray / SNP genotyping chip.
    SnpArray = 5,
    /// Phased *de novo* assembly capsule.
    DeNovoAssembly = 6,
    /// Pangenome graph caller (e.g., Giraffe/vg).
    GraphGiraffe = 7,
}

impl ModalitySlot {
    /// All eight supported modalities ordered by discriminant.
    pub const ALL: [Self; 8] = [
        Self::HiFiWgs,
        Self::OntWgs,
        Self::SrsWgs,
        Self::SrsWes,
        Self::TargetedAmplicon,
        Self::SnpArray,
        Self::DeNovoAssembly,
        Self::GraphGiraffe,
    ];

    /// Converts a raw byte into a [`ModalitySlot`].
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidModality`] if `value > 7`.
    pub const fn from_u8(value: u8) -> Result<Self, CoreError> {
        match value {
            0 => Ok(Self::HiFiWgs),
            1 => Ok(Self::OntWgs),
            2 => Ok(Self::SrsWgs),
            3 => Ok(Self::SrsWes),
            4 => Ok(Self::TargetedAmplicon),
            5 => Ok(Self::SnpArray),
            6 => Ok(Self::DeNovoAssembly),
            7 => Ok(Self::GraphGiraffe),
            other => Err(CoreError::InvalidModality(other)),
        }
    }

    /// Returns the `u8` discriminant (`0..=7`).
    #[must_use]
    pub const fn as_u8(self) -> u8 {
        self as u8
    }

    /// Returns `true` for assays that require explicit resolution pass states at targeted loci.
    #[must_use]
    pub const fn is_targeted(self) -> bool {
        matches!(self, Self::TargetedAmplicon | Self::SnpArray)
    }

    /// Returns the single-bit mask (`1 << self`) for compact MVCC modality vectors.
    #[must_use]
    pub const fn bit(self) -> u8 {
        1_u8 << (self as u8)
    }
}

/// Variant-domain track within a [`ModalitySlot`], allowing orthogonal structural-variant
/// callsets (`sv-rd`, `sv-sr`) to coexist alongside primary SNV/indel callsets on the same
/// `(subject, modality)` plane without masking SNV genotypes or callability (`#87.1`).
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
#[repr(u8)]
pub enum CallsetDomain {
    /// Primary/full variant callset (SNVs, indels, and any co-called SVs).
    #[default]
    All = 0,
    /// Read-depth CNV/SV overlay track (`--modality sv-rd`, e.g., GATK gCNV).
    SvReadDepth = 1,
    /// Split-read / discordant-pair SV overlay track (`--modality sv-sr`, e.g., Manta, Delly2).
    SvSplitRead = 2,
}

impl CallsetDomain {
    /// Converts a raw 2-bit code (`0..=2`) into a [`CallsetDomain`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `value > 2`.
    pub fn from_u8(value: u8) -> Result<Self, CoreError> {
        match value {
            0 => Ok(Self::All),
            1 => Ok(Self::SvReadDepth),
            2 => Ok(Self::SvSplitRead),
            other => Err(CoreError::Codec(format!("unknown callset domain {other}"))),
        }
    }

    /// Returns the `u8` discriminant (`0..=2`).
    #[must_use]
    pub const fn as_u8(self) -> u8 {
        self as u8
    }

    /// Returns `true` for orthogonal SV/CNV overlay tracks (`sv-rd`, `sv-sr`).
    #[must_use]
    pub const fn is_sv_overlay(self) -> bool {
        !matches!(self, Self::All)
    }
}

/// Broad variant class used to select modality precedence $\pi(k)$.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum VariantClass {
    /// Single-nucleotide variant.
    Snv,
    /// Small insertion or deletion (`< 50 bp`).
    SmallIndel,
    /// Structural variant (`>= 50 bp`).
    StructuralVariant,
    /// Tandem repeat or VNTR locus.
    TandemRepeatVntr,
    /// Pangenome `rGFA` snarl walk allele.
    GraphSnarlAllele,
    /// Copy-number or ploidy exception event.
    CnvPloidy,
}

/// Total precedence order across all eight [`ModalitySlot`]s for a [`VariantClass`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct PrecedenceOrder(pub [ModalitySlot; 8]);

impl PrecedenceOrder {
    /// Default technology precedence for `class`, prioritizing the strongest caller per class.
    #[must_use]
    pub const fn default_for_class(class: VariantClass) -> Self {
        match class {
            VariantClass::Snv | VariantClass::SmallIndel => Self([
                ModalitySlot::HiFiWgs,
                ModalitySlot::DeNovoAssembly,
                ModalitySlot::SrsWgs,
                ModalitySlot::GraphGiraffe,
                ModalitySlot::OntWgs,
                ModalitySlot::SrsWes,
                ModalitySlot::TargetedAmplicon,
                ModalitySlot::SnpArray,
            ]),
            VariantClass::StructuralVariant | VariantClass::TandemRepeatVntr => Self([
                ModalitySlot::DeNovoAssembly,
                ModalitySlot::HiFiWgs,
                ModalitySlot::OntWgs,
                ModalitySlot::GraphGiraffe,
                ModalitySlot::SrsWgs,
                ModalitySlot::SrsWes,
                ModalitySlot::TargetedAmplicon,
                ModalitySlot::SnpArray,
            ]),
            VariantClass::GraphSnarlAllele => Self([
                ModalitySlot::GraphGiraffe,
                ModalitySlot::DeNovoAssembly,
                ModalitySlot::HiFiWgs,
                ModalitySlot::OntWgs,
                ModalitySlot::SrsWgs,
                ModalitySlot::SrsWes,
                ModalitySlot::TargetedAmplicon,
                ModalitySlot::SnpArray,
            ]),
            VariantClass::CnvPloidy => Self([
                ModalitySlot::DeNovoAssembly,
                ModalitySlot::HiFiWgs,
                ModalitySlot::SrsWgs,
                ModalitySlot::OntWgs,
                ModalitySlot::SnpArray,
                ModalitySlot::SrsWes,
                ModalitySlot::TargetedAmplicon,
                ModalitySlot::GraphGiraffe,
            ]),
        }
    }
}

/// Physical storage partition separating germline diploid data from somatic tumor/cfDNA data.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum PartitionKind {
    /// Germline diploid/haploid population partition contributing to joint `AC`/`AN`.
    GermlineDiploid,
    /// Physically disjoint somatic tumor/cfDNA partition (`LogMicroVaf`).
    SomaticDisjoint,
}

/// 1-byte log-scaled somatic variant allele fraction spanning `[0.01%, 100%]`.
///
/// Value `0` encodes absence; values `1..=255` map logarithmically across `[1e-4, 1.0]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct LogMicroVaf(pub u8);

impl LogMicroVaf {
    /// Encodes a fractional VAF in `[0.0, 1.0]` into 1 byte (`0` if `<= 0`).
    #[must_use]
    pub fn from_fraction(fraction: f64) -> Self {
        if !fraction.is_finite() || fraction <= 0.0 {
            return Self(0);
        }
        let clamped = fraction.clamp(0.0001, 1.0);
        // log10(0.0001) = -4.0, log10(1.0) = 0.0 -> normalized in [0.0, 1.0].
        let norm = (clamped.log10() + 4.0) / 4.0;
        let scaled = (norm * 254.0).round() + 1.0;
        let bounded = scaled.clamp(1.0, 255.0);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let byte = bounded as u8;
        Self(byte)
    }

    /// Decodes the representative fractional VAF in `[0.0, 1.0]`.
    #[must_use]
    pub fn to_fraction(self) -> f64 {
        if self.0 == 0 {
            return 0.0;
        }
        let norm = f64::from(self.0.saturating_sub(1)) / 254.0;
        10_f64.powf(norm.mul_add(4.0, -4.0))
    }
}

/// Static genomic bounding box defining where an assay can ever be callable.
///
/// Zero bytes are written to `.wtl` Super-Tiles outside this scope.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum AssayScope {
    /// Whole-genome assay covering every coordinate on every contig.
    FullGenome,
    /// Capture kit, exome, or amplicon assay defined by half-open `[start, end)` intervals.
    Intervals(Vec<(ContigId, u32, u32)>),
    /// Empty scope (callable nowhere).
    Empty,
}

impl AssayScope {
    /// Returns `true` if any callable region overlaps the half-open `64 kb` `window`.
    #[must_use]
    pub fn overlaps_window(&self, window: WindowId) -> bool {
        match self {
            Self::FullGenome => true,
            Self::Empty => false,
            Self::Intervals(intervals) => {
                let win_start = window.start_pos_0based();
                let win_end = window.end_pos_0based();
                intervals.iter().any(|&(contig, start, end)| {
                    contig == window.contig
                        && u64::from(start) < win_end
                        && u64::from(end) > win_start
                })
            }
        }
    }

    /// Returns `true` if `(contig, pos_0based)` falls within the assay scope.
    #[must_use]
    pub fn contains_locus(&self, contig: ContigId, pos_0based: u32) -> bool {
        match self {
            Self::FullGenome => true,
            Self::Empty => false,
            Self::Intervals(intervals) => intervals
                .iter()
                .any(|&(c, start, end)| c == contig && pos_0based >= start && pos_0based < end),
        }
    }
}
