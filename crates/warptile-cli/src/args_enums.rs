//! `clap` value enums and conversions to core/capsule enums for `warptile`.

use clap::ValueEnum;
use warptile_capsule::CapsuleMode;
use warptile_catalog::CallsetDescriptor;
use warptile_core::modality::CallsetDomain;
use warptile_core::{ModalitySlot, PartitionKind, SexKaryotype, StorageProfile, VariantClass};

/// Input format selector for `warptile ingest`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum IngestFormatArg {
    /// Auto-detect `VCF`, `.vcf.gz`, `BCF`, `BGEN`, `PGEN`, `rGFA`, or `GAF`.
    Auto,
    /// `VCFv4.2`–`v4.5` or `GVCF`.
    Vcf,
    /// `BCFv2.2`.
    Bcf,
    /// UK Biobank `BGEN v1.2` (`zlib` / `zstd` / uncompressed) with optional `.sample`; see
    /// `--bgen-alleles`.
    Bgen,
    /// PLINK 2 `.pgen` (`0x02`/`0x03`/`0x10`) fileset (`.pgen`/`.pvar`/`.psam`).
    Pgen,
    /// `rGFA` pangenome graph.
    Rgfa,
    /// `GAF` graph alignment walk.
    Gaf,
    /// `PAF` *de novo* assembly alignment with `--fasta` and `--ref-fasta`.
    Paf,
}

/// Order of the alleles in a `BGEN` file, in the words of `plink2`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum BgenAllelesArg {
    /// `REF` is the first allele, as in UK Biobank files and with `plink2 --export bgen-1.2 ref-first`.
    RefFirst,
    /// `REF` is the last allele, as `plink2 --export bgen-1.2` writes it by default.
    RefLast,
}

/// Sequencing/assay modality CLI enum.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ModalityArg {
    /// `PacBio` `HiFi` WGS.
    HifiWgs,
    /// Oxford Nanopore WGS.
    OntWgs,
    /// Short-read WGS.
    SrsWgs,
    /// Short-read WES.
    SrsWes,
    /// Targeted amplicon panel.
    TargetedAmplicon,
    /// SNP genotyping microarray.
    SnpArray,
    /// Phased *de novo* assembly.
    DeNovoAssembly,
    /// Pangenome graph caller.
    GraphGiraffe,
    /// Read-depth CNV/SV overlay on `srs-wes` (e.g., GATK gCNV; coexists without masking SNVs).
    SvRd,
    /// Split-read / discordant-pair SV overlay on `srs-wes` (e.g., Manta/Delly2; coexists without masking SNVs).
    SvSr,
}

impl ModalityArg {
    /// Variant-domain track within the underlying [`ModalitySlot`].
    #[must_use]
    pub const fn domain(self) -> CallsetDomain {
        match self {
            Self::SvRd => CallsetDomain::SvReadDepth,
            Self::SvSr => CallsetDomain::SvSplitRead,
            _ => CallsetDomain::All,
        }
    }
}

impl From<ModalityArg> for ModalitySlot {
    fn from(value: ModalityArg) -> Self {
        match value {
            ModalityArg::HifiWgs => Self::HiFiWgs,
            ModalityArg::OntWgs => Self::OntWgs,
            ModalityArg::SrsWgs => Self::SrsWgs,
            ModalityArg::SrsWes | ModalityArg::SvRd | ModalityArg::SvSr => Self::SrsWes,
            ModalityArg::TargetedAmplicon => Self::TargetedAmplicon,
            ModalityArg::SnpArray => Self::SnpArray,
            ModalityArg::DeNovoAssembly => Self::DeNovoAssembly,
            ModalityArg::GraphGiraffe => Self::GraphGiraffe,
        }
    }
}

/// Name of a technology as `--modality` takes it.
#[must_use]
pub fn technology_name(slot: ModalitySlot) -> String {
    name_of(slot, CallsetDomain::All)
}

/// The `--modality` with which a callset was stored.
#[must_use]
pub fn callset_technology(callset: &CallsetDescriptor) -> String {
    name_of(callset.modality, callset.domain)
}

fn name_of(slot: ModalitySlot, domain: CallsetDomain) -> String {
    let mut all = ModalityArg::value_variants().iter();
    let known = all.find(|m| ModalitySlot::from(**m) == slot && m.domain() == domain);
    let value = known.and_then(ValueEnum::to_possible_value);
    value.map_or_else(|| format!("{slot:?}"), |v| v.get_name().to_owned())
}

/// Germline vs. somatic partition CLI enum.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum PartitionArg {
    /// Germline diploid/haploid population partition.
    Germline,
    /// Physically disjoint somatic tumor/cfDNA partition.
    Somatic,
}

impl From<PartitionArg> for PartitionKind {
    fn from(value: PartitionArg) -> Self {
        match value {
            PartitionArg::Germline => Self::GermlineDiploid,
            PartitionArg::Somatic => Self::SomaticDisjoint,
        }
    }
}

/// Capsule fidelity mode CLI enum.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum CapsuleModeArg {
    /// Exact clinical round-trip.
    Lossless,
    /// Packed biobank mode.
    Quantized,
}

impl CapsuleModeArg {
    /// Mode given on the command line, or the one `profile` stands for.
    #[must_use]
    pub fn resolve(given: Option<Self>, profile: StorageProfile) -> CapsuleMode {
        match given {
            Some(mode) => mode.into(),
            None if profile == StorageProfile::BiobankDual => CapsuleMode::QuantizedBiobank,
            None => CapsuleMode::LosslessClinical,
        }
    }
}

impl From<CapsuleModeArg> for CapsuleMode {
    fn from(value: CapsuleModeArg) -> Self {
        match value {
            CapsuleModeArg::Lossless => Self::LosslessClinical,
            CapsuleModeArg::Quantized => Self::QuantizedBiobank,
        }
    }
}

/// Storage fidelity and axis-retention profile CLI enum.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum StorageProfileArg {
    /// Dual-axis Lossless Clinical mode (Axis 1 `.blob` + Axis 2+3 `.wtl` + `.wtl.col`).
    ClinicalDual,
    /// Dual-axis Quantized Biobank mode (quantized `.blob` + `.wtl` + `.wtl.col`).
    BiobankDual,
    /// `bcftools`-equivalent locus-major mode (skips Axis 1 `.blob`; keeps `.wtl` + `.wtl.col`).
    LocusBcf,
    /// `PLINK 2`-equivalent locus-major GT-only mode (skips Axis 1 `.blob` and `.wtl.col`).
    LocusGt,
}

impl From<StorageProfileArg> for StorageProfile {
    fn from(value: StorageProfileArg) -> Self {
        match value {
            StorageProfileArg::ClinicalDual => Self::ClinicalDual,
            StorageProfileArg::BiobankDual => Self::BiobankDual,
            StorageProfileArg::LocusBcf => Self::LocusBcf,
            StorageProfileArg::LocusGt => Self::LocusGt,
        }
    }
}

/// Sex karyotype CLI enum.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum KaryotypeArg {
    /// Typical female (`46,XX`).
    Xx,
    /// Typical male (`46,XY`).
    Xy,
    /// Turner syndrome (`45,X`).
    Xo,
    /// Klinefelter syndrome (`47,XXY`).
    Xxy,
    /// `47,XYY`.
    Xyy,
    /// Unknown/withheld.
    Unknown,
}

impl From<KaryotypeArg> for SexKaryotype {
    fn from(value: KaryotypeArg) -> Self {
        match value {
            KaryotypeArg::Xx => Self::XX,
            KaryotypeArg::Xy => Self::XY,
            KaryotypeArg::Xo => Self::XO,
            KaryotypeArg::Xxy => Self::XXY,
            KaryotypeArg::Xyy => Self::XYY,
            KaryotypeArg::Unknown => Self::Unknown,
        }
    }
}

/// Query mode selector for `warptile query`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum QueryModeArg {
    /// Resolved germline carriers.
    Carriers,
    /// Sub-threshold `0/0` alternate-read witnesses.
    Witnesses,
    /// Consequence-filtered alleles in a genomic range.
    Consequence,
    /// Single-process region-wide `AC`/`AN`/`AF` summary across indexed alleles in `[start, end)`.
    Summary,
}

/// Variant class selector for precedence order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum VariantClassArg {
    /// Single-nucleotide variant.
    Snv,
    /// Small insertion/deletion.
    SmallIndel,
    /// Structural variant (`>= 50 bp`).
    Sv,
    /// Tandem repeat / VNTR.
    Vntr,
    /// Pangenome graph snarl walk.
    GraphSnarl,
    /// CNV / ploidy event.
    Cnv,
}

impl From<VariantClassArg> for VariantClass {
    fn from(value: VariantClassArg) -> Self {
        match value {
            VariantClassArg::Snv => Self::Snv,
            VariantClassArg::SmallIndel => Self::SmallIndel,
            VariantClassArg::Sv => Self::StructuralVariant,
            VariantClassArg::Vntr => Self::TandemRepeatVntr,
            VariantClassArg::GraphSnarl => Self::GraphSnarlAllele,
            VariantClassArg::Cnv => Self::CnvPloidy,
        }
    }
}
