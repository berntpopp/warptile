//! `clap` command-line argument definitions and value enums for `warptile`.

use std::path::PathBuf;

use clap::{Args, Parser, Subcommand, ValueEnum};
use warptile_capsule::CapsuleMode;
use warptile_catalog::AlleleConsequence;
use warptile_core::{ModalitySlot, PartitionKind, SexKaryotype, VariantClass};
use warptile_stripe::ConsequenceClass;

/// Warptile billion-sample genomic variant and pangenome storage engine CLI.
#[derive(Debug, Parser)]
#[command(name = "warptile", version, about)]
pub struct Cli {
    /// Increase log verbosity (`-v` debug, `-vv` trace).
    #[arg(short, long, action = clap::ArgAction::Count, global = true)]
    pub verbose: u8,

    /// Subcommand to execute.
    #[command(subcommand)]
    pub command: Command,
}

/// Top-level `warptile` subcommands.
#[derive(Debug, Subcommand)]
pub enum Command {
    /// Bootstrap a local Warptile store directory (`open_local`).
    Init(InitArgs),
    /// Ingest a `VCF`/`GVCF`/`BCF` (or `rGFA`/`GAF`) into `.warp` capsules and the catalog.
    Ingest(IngestArgs),
    /// Replace an existing callset (`v1 -> v2`) via streaming `CapsuleDiffer`.
    Replace(ReplaceArgs),
    /// Delete a callset or irreversibly GDPR crypto-shred a subject.
    Delete(DeleteArgs),
    /// Query carriers, sub-threshold witnesses, or consequence-filtered alleles.
    Query(QueryArgs),
    /// Compute Three-Factor `AN`/`AC`/`*` summary and cross-technology concordance at a locus.
    An(AnArgs),
    /// Attach or update [`ConsequenceClass`] annotations on `AlleleUid`s.
    Annotate(AnnotateArgs),
    /// Export `vcf`, `bcf`, `arrow-json`, or `pgen` (`.pgen`/`.pvar`/`.psam`).
    Export(ExportArgs),
    /// Compact eligible (`>= 5%` tombstone) or explicitly specified stripes.
    Compact(CompactArgs),
    /// Inspect manifest snapshot sequence, stripe stats, capsule count, and `.blob` packs.
    Inspect(InspectArgs),
    /// Run an in-process `StripeCascadeBenchUnit` cascade micro-benchmark.
    Bench(BenchArgs),
}

/// Arguments for `warptile init`.
#[derive(Debug, Args)]
pub struct InitArgs {
    /// Local Warptile store directory.
    #[arg(long)]
    pub store: PathBuf,
    /// Initial catalog epoch (`0` by default).
    #[arg(long, default_value_t = 0)]
    pub epoch: u16,
}

/// Arguments for `warptile ingest`.
#[derive(Debug, Args)]
pub struct IngestArgs {
    /// Local Warptile store directory.
    #[arg(long)]
    pub store: PathBuf,
    /// Path to input `VCF`, `.vcf.gz`, `.bcf`, `.rgfa`, or `.gaf` file.
    #[arg(long)]
    pub input: PathBuf,
    /// Input format override (`auto` infers from magic bytes / extension).
    #[arg(long, value_enum, default_value_t = IngestFormatArg::Auto)]
    pub format: IngestFormatArg,
    /// Companion `rGFA` graph path when `--format gaf`.
    #[arg(long)]
    pub rgfa: Option<PathBuf>,
    /// Starting `CallsetId` (multi-sample inputs increment sequentially).
    #[arg(long)]
    pub callset_id: Option<u64>,
    /// Starting `GlobalSubjectId` (multi-sample inputs increment sequentially).
    #[arg(long, default_value_t = 1)]
    pub subject_id: u64,
    /// Sequencing/assay modality slot.
    #[arg(long, value_enum, default_value_t = ModalityArg::HifiWgs)]
    pub modality: ModalityArg,
    /// Germline vs. somatic partition routing.
    #[arg(long, value_enum, default_value_t = PartitionArg::Germline)]
    pub partition: PartitionArg,
    /// Capsule fidelity mode.
    #[arg(long, value_enum, default_value_t = CapsuleModeArg::Lossless)]
    pub mode: CapsuleModeArg,
    /// Sex karyotype registered for the ingested subject(s).
    #[arg(long, value_enum, default_value_t = KaryotypeArg::Unknown)]
    pub karyotype: KaryotypeArg,
    /// Coordinate system descriptor (`seqcol` / `pggname`).
    #[arg(long, default_value = "GRCh38")]
    pub coord_system: String,
}

/// Arguments for `warptile replace`.
#[derive(Debug, Args)]
pub struct ReplaceArgs {
    /// Local Warptile store directory.
    #[arg(long)]
    pub store: PathBuf,
    /// Active `CallsetId` (`v1`) to replace.
    #[arg(long)]
    pub old_callset_id: u64,
    /// Fresh `CallsetId` (`v2`) for the replacement.
    #[arg(long)]
    pub new_callset_id: u64,
    /// Replacement `VCF`/`GVCF`/`BCF` input path.
    #[arg(long)]
    pub input: PathBuf,
    /// Capsule fidelity mode.
    #[arg(long, value_enum, default_value_t = CapsuleModeArg::Lossless)]
    pub mode: CapsuleModeArg,
    /// Coordinate system descriptor (`seqcol` / `pggname`).
    #[arg(long, default_value = "GRCh38")]
    pub coord_system: String,
}

/// Arguments for `warptile delete`.
#[derive(Debug, Args)]
pub struct DeleteArgs {
    /// Local Warptile store directory.
    #[arg(long)]
    pub store: PathBuf,
    /// Retract a specific active `CallsetId`.
    #[arg(long)]
    pub callset_id: Option<u64>,
    /// Irreversibly GDPR crypto-shred all data for `GlobalSubjectId`.
    #[arg(long)]
    pub shred_subject: Option<u64>,
}

/// Arguments for `warptile query`.
#[derive(Debug, Args)]
pub struct QueryArgs {
    /// Local Warptile store directory.
    #[arg(long)]
    pub store: PathBuf,
    /// Query mode: `carriers`, `witnesses`, or `consequence`.
    #[arg(long, value_enum, default_value_t = QueryModeArg::Carriers)]
    pub mode: QueryModeArg,
    /// Contig name (e.g., `chr1`).
    #[arg(long)]
    pub contig: String,
    /// Zero-based genomic position (for `carriers` and `witnesses`).
    #[arg(long, default_value_t = 0)]
    pub pos: u32,
    /// Inclusive 0-based start for `consequence` range queries.
    #[arg(long, default_value_t = 0)]
    pub start: u32,
    /// Exclusive 0-based end for `consequence` range queries.
    #[arg(long, default_value_t = u32::MAX)]
    pub end: u32,
    /// Optional 128-character hex `AlleleUid`.
    #[arg(long)]
    pub allele: Option<String>,
    /// Consequence class filter (required for `--mode consequence`).
    #[arg(long, value_enum)]
    pub consequence: Option<ConsequenceArg>,
    /// Variant class selecting modality precedence.
    #[arg(long, value_enum, default_value_t = VariantClassArg::Snv)]
    pub class: VariantClassArg,
}

/// Arguments for `warptile an`.
#[derive(Debug, Args)]
pub struct AnArgs {
    /// Local Warptile store directory.
    #[arg(long)]
    pub store: PathBuf,
    /// Contig name (e.g., `chr1`).
    #[arg(long)]
    pub contig: String,
    /// Zero-based genomic position.
    #[arg(long)]
    pub pos: u32,
    /// Optional 128-character hex `AlleleUid` (auto-resolved from store if omitted).
    #[arg(long)]
    pub allele: Option<String>,
    /// Variant class selecting modality precedence.
    #[arg(long, value_enum, default_value_t = VariantClassArg::Snv)]
    pub class: VariantClassArg,
}

/// Arguments for `warptile annotate`.
#[derive(Debug, Args)]
pub struct AnnotateArgs {
    /// Local Warptile store directory.
    #[arg(long)]
    pub store: PathBuf,
    /// Target 128-character hex `AlleleUid` (or omit and specify `--contig` + `--pos`).
    #[arg(long)]
    pub allele: Option<String>,
    /// Target contig name when selecting alleles by locus.
    #[arg(long)]
    pub contig: Option<String>,
    /// Target 0-based genomic position when selecting alleles by locus.
    #[arg(long)]
    pub pos: Option<u32>,
    /// Optional ALT base filter when selecting alleles by locus.
    #[arg(long)]
    pub alt: Option<String>,
    /// Functional consequence class(es) to attach.
    #[arg(long, value_enum, value_delimiter = ',', required = true)]
    pub consequence: Vec<ConsequenceArg>,
}

/// Arguments for `warptile export`.
#[derive(Debug, Args)]
pub struct ExportArgs {
    /// Local Warptile store directory.
    #[arg(long)]
    pub store: PathBuf,
    /// Output format (`vcf`, `bcf`, `arrow-json`, `pgen`).
    #[arg(long, value_enum)]
    pub format: ExportFormatArg,
    /// Output file path (or output prefix for `--format pgen`).
    #[arg(long, visible_alias = "output-prefix")]
    pub output: PathBuf,
    /// Optional `CallsetId` for lossless single-callset export (omit for cohort export).
    #[arg(long)]
    pub callset_id: Option<u64>,
    /// Optional consequence filter pushed down onto `AlleleAnnotationTable` for `arrow-json`.
    #[arg(long, value_enum, value_delimiter = ',')]
    pub consequence: Vec<ConsequenceArg>,
    /// Optional comma-separated column names for `arrow-json` projection.
    #[arg(long, value_delimiter = ',')]
    pub fields: Vec<String>,
}

/// Arguments for `warptile compact`.
#[derive(Debug, Args)]
pub struct CompactArgs {
    /// Local Warptile store directory.
    #[arg(long)]
    pub store: PathBuf,
    /// Specific horizontal stripe ID to compact (omit to evaluate all eligible stripes).
    #[arg(long)]
    pub stripe: Option<u32>,
    /// Compact even when the tombstone ratio is below the `5%` threshold.
    #[arg(long, default_value_t = false)]
    pub force: bool,
}

/// Arguments for `warptile inspect`.
#[derive(Debug, Args)]
pub struct InspectArgs {
    /// Local Warptile store directory.
    #[arg(long)]
    pub store: PathBuf,
}

/// Arguments for `warptile bench`.
#[derive(Debug, Args)]
pub struct BenchArgs {
    /// Number of 65,536-subject stripes to evaluate (`15259` = `10^9` humans).
    #[arg(long, default_value_t = 100)]
    pub stripes: u32,
    /// Number of whole-genome modalities (`1..=8`).
    #[arg(long, default_value_t = 4)]
    pub modalities: u8,
    /// Synthetic carrier density in permille (`10` = `1%`).
    #[arg(long, default_value_t = 10)]
    pub carrier_permille: u16,
    /// Deterministic PRNG seed.
    #[arg(long, default_value_t = 42)]
    pub seed: u64,
}

/// Input format selector for `warptile ingest`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum IngestFormatArg {
    /// Auto-detect `VCF`, `.vcf.gz`, `BCF`, `rGFA`, or `GAF`.
    Auto,
    /// `VCFv4.2`–`v4.5` or `GVCF`.
    Vcf,
    /// `BCFv2.2`.
    Bcf,
    /// `rGFA` pangenome graph.
    Rgfa,
    /// `GAF` graph alignment walk.
    Gaf,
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
}

impl From<ModalityArg> for ModalitySlot {
    fn from(value: ModalityArg) -> Self {
        match value {
            ModalityArg::HifiWgs => Self::HiFiWgs,
            ModalityArg::OntWgs => Self::OntWgs,
            ModalityArg::SrsWgs => Self::SrsWgs,
            ModalityArg::SrsWes => Self::SrsWes,
            ModalityArg::TargetedAmplicon => Self::TargetedAmplicon,
            ModalityArg::SnpArray => Self::SnpArray,
            ModalityArg::DeNovoAssembly => Self::DeNovoAssembly,
            ModalityArg::GraphGiraffe => Self::GraphGiraffe,
        }
    }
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

impl From<CapsuleModeArg> for CapsuleMode {
    fn from(value: CapsuleModeArg) -> Self {
        match value {
            CapsuleModeArg::Lossless => Self::LosslessClinical,
            CapsuleModeArg::Quantized => Self::QuantizedBiobank,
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
}

/// Export format selector for `warptile export`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ExportFormatArg {
    /// `VCFv4.2`–`v4.5`.
    Vcf,
    /// `BCFv2.2`.
    Bcf,
    /// Apache Arrow `RecordBatch` serialized as JSON rows.
    ArrowJson,
    /// PLINK 2 `.pgen` / `.pvar` / `.psam` fileset.
    Pgen,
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

/// Functional consequence class CLI enum mapping to both `warptile-stripe` and `warptile-catalog`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ConsequenceArg {
    /// Missense substitution.
    Missense,
    /// Loss-of-function (stop-gained / frameshift / canonical splice).
    LossOfFunction,
    /// Synonymous substitution.
    Synonymous,
    /// Splice-region variant.
    Splice,
    /// Intronic variant.
    Intronic,
    /// Intergenic variant.
    Intergenic,
    /// Regulatory variant.
    Regulatory,
    /// Structural variant consequence.
    Structural,
    /// Tandem-repeat expansion.
    RepeatExpansion,
}

impl ConsequenceArg {
    /// Converts to [`ConsequenceClass`] for `warptile-stripe` [`warptile_stripe::AlleleAnnotationTable`].
    #[must_use]
    pub const fn to_stripe_class(self) -> ConsequenceClass {
        match self {
            Self::Missense => ConsequenceClass::Missense,
            Self::LossOfFunction => ConsequenceClass::LossOfFunction,
            Self::Synonymous => ConsequenceClass::Synonymous,
            Self::Splice => ConsequenceClass::Splice,
            Self::Intronic => ConsequenceClass::Intronic,
            Self::Intergenic => ConsequenceClass::Intergenic,
            Self::Regulatory => ConsequenceClass::Regulatory,
            Self::Structural => ConsequenceClass::Structural,
            Self::RepeatExpansion => ConsequenceClass::RepeatExpansion,
        }
    }

    /// Converts to [`AlleleConsequence`] for `warptile-catalog` queries.
    #[must_use]
    pub const fn to_catalog_consequence(self) -> AlleleConsequence {
        match self {
            Self::Missense => AlleleConsequence::Missense,
            Self::LossOfFunction => AlleleConsequence::StopGained,
            Self::Synonymous => AlleleConsequence::Synonymous,
            Self::Splice => AlleleConsequence::SpliceSite,
            Self::Intronic => AlleleConsequence::Intronic,
            Self::Intergenic => AlleleConsequence::Intergenic,
            Self::Regulatory => AlleleConsequence::Regulatory,
            Self::Structural => AlleleConsequence::Frameshift,
            Self::RepeatExpansion => AlleleConsequence::InframeIndel,
        }
    }
}
