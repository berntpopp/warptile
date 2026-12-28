//! `clap` command-line argument definitions and value enums for `warptile`.

use std::path::PathBuf;

use clap::{Args, Parser, Subcommand, ValueEnum};
use warptile_capsule::CapsuleMode;
use warptile_core::{
    ConsequenceClass, ModalitySlot, PartitionKind, SexKaryotype, StorageProfile, VariantClass,
};

use crate::args_annotate::AnnotateArgs;
use crate::args_catalog::{CallsetsArgs, FieldsArgs, RegionsArgs, ReplaceArgs};
use crate::args_filter::{FilterArgs, USES_GROUPS};
pub use crate::args_store::StoreAccessArgs;
use crate::sample_values::ValueArgs;

/// Warptile billion-sample genomic variant and pangenome storage engine CLI.
#[derive(Debug, Parser)]
#[command(name = "warptile", version, about)]
pub struct Cli {
    /// Increase log verbosity (`-v` debug, `-vv` trace).
    #[arg(short, long, action = clap::ArgAction::Count, global = true)]
    pub verbose: u8,

    /// Write a record of the run to this file: version, options, and size and SHA-256 of the input
    /// and output files, as `RO-Crate` metadata (Process Run Crate).
    #[arg(long, value_name = "FILE", global = true)]
    pub run_record: Option<PathBuf>,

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
    /// Export `vcf`, `bcf`, `arrow-json`, `pgen` (`.pgen`/`.pvar`/`.psam`), or `vcz` (VCF Zarr v2).
    Export(crate::args_export::ExportArgs),
    /// Compact eligible (`>= 5%` tombstone) or explicitly specified stripes.
    Compact(CompactArgs),
    /// Delete outdated files, which earlier changes left behind.
    Cleanup(crate::args_catalog::CleanupArgs),
    /// Inspect manifest snapshot sequence, stripe stats, capsule count, and `.blob` packs.
    Inspect(InspectArgs),
    /// Run a cascade-kernel micro-benchmark that repeats one synthetic in-memory stripe.
    Bench(BenchArgs),
    /// Compute compressive multi-trait batch Polygenic Risk Scores (`X · W`) over `.wtl` tiles.
    Prs(crate::args_analytics::PrsArgs),
    /// Regress quantitative traits on the dosage of every allele, optionally with covariates.
    Gwas(crate::args_analytics::GwasArgs),
    /// Add, remove or print attributes of samples: case status, batch, capture kit, quality metrics.
    Samples(crate::args_samples::SamplesArgs),
    /// Show what filters can refer to in this store: fields, their values, groups and region sets.
    Fields(FieldsArgs),
    /// List the callsets: person, technology, status, and the file each was read from.
    Callsets(CallsetsArgs),
    /// Add, remove or print the sequencing depth of samples or the target regions of capture kits.
    Coverage(crate::args_analytics::CoverageArgs),
    /// Add, remove or list named sets of regions from `BED` files, which filters can refer to.
    Regions(RegionsArgs),
    /// Find related and duplicate samples (`KING` kinship), and a set of unrelated ones.
    Relatedness(crate::args_relatedness::RelatednessArgs),
    /// List nearly independent alleles (pruning by linkage disequilibrium).
    Ld(crate::args_pca::LdArgs),
    /// Calculate the principal components of ancestry, or place further people among them.
    Pca(crate::args_pca::PcaArgs),
    /// Say to which reference groups the genome of each sample is most similar.
    Ancestry(crate::args_ancestry::AncestryArgs),
    /// Estimate the sex and sex chromosomes of samples from genotypes, `DP` and coverage files.
    SexCheck(crate::args_sex::SexCheckArgs),
    /// Test the rare alleles of each gene together (burden, `SKAT`, `ACAT-V` and their combination).
    GeneTest(crate::args_analytics::GeneTestArgs),
    /// Find persons with two selected alleles in one gene on different copies (compound heterozygous).
    CompoundHet(crate::args_compound::CompoundHetArgs),
    /// Find alleles that children have and their parents do not (de novo), for all trios at once.
    DeNovo(crate::args_trios::DeNovoArgs),
    /// Find runs of homozygosity of all persons.
    Roh(crate::args_roh::RohArgs),
    /// Find uniparental disomy: chromosomes or parts of them that a child has from one parent only.
    Upd(crate::args_trios::UpdArgs),
    /// Show the fractions of mitochondrial alleles in children beside those in their mothers.
    Heteroplasmy(crate::args_trios::HeteroplasmyArgs),
}

/// Arguments for `warptile init`.
#[derive(Debug, Args)]
pub struct InitArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Initial catalog epoch (default `0`). Fixed once the store exists.
    #[arg(long)]
    pub epoch: Option<u16>,
    /// Coordinate system of all alleles, see `ingest`. It decides the pseudoautosomal regions. Name
    /// it here to record it for a store written before coordinate systems were recorded.
    #[arg(long)]
    pub coord_system: Option<String>,
    /// Storage fidelity and axis-retention profile (default `clinical-dual`). Fixed once the store
    /// exists.
    #[arg(long, value_enum)]
    pub profile: Option<StorageProfileArg>,
    /// Keep the sample names, VCF headers and names of input files of a `gs://` store in the bucket
    /// too, so that several machines can change it without copying them. They are encrypted with a
    /// key of the keyring, unless the store is written with `--plaintext`. Cannot be undone for
    /// copies of the bucket.
    #[arg(long)]
    pub share_names: bool,
    /// Declare the sample names and keys on this machine as those of the `gs://` store, although
    /// another machine had newer ones. For use when that machine is lost.
    #[arg(long)]
    pub adopt_local_names: bool,
}

/// Arguments for `warptile ingest`.
#[derive(Debug, Args)]
#[expect(clippy::struct_excessive_bools, reason = "independent switches")]
pub struct IngestArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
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
    /// Tab-separated table with the header columns `sample`, `subject_id` and `sex` (`M`, `F` or
    /// `unknown`) assigning a subject and karyotype to every sample of a `VCF`/`BCF` input. A row
    /// without a matching sample, or a sample without a row, is an error.
    #[arg(long, conflicts_with_all = ["subject_id", "karyotype"])]
    pub samples: Option<PathBuf>,
    /// Starting `GlobalSubjectId` (multi-sample inputs increment sequentially; default `1`).
    #[arg(long)]
    pub subject_id: Option<u64>,
    /// Sequencing/assay modality slot.
    #[arg(long, value_enum, default_value_t = ModalityArg::HifiWgs)]
    pub modality: ModalityArg,
    /// Germline vs. somatic partition routing.
    #[arg(long, value_enum, default_value_t = PartitionArg::Germline)]
    pub partition: PartitionArg,
    /// Capsule fidelity mode (default: `quantized` for `biobank-dual`, otherwise `lossless`).
    #[arg(long, value_enum)]
    pub mode: Option<CapsuleModeArg>,
    /// Optional storage fidelity and axis-retention profile override (defaults to the store's profile).
    #[arg(long, value_enum)]
    pub profile: Option<StorageProfileArg>,
    /// Sex karyotype registered for the ingested subject(s).
    #[arg(long, value_enum, default_value_t = KaryotypeArg::Unknown)]
    pub karyotype: KaryotypeArg,
    /// Coordinate system of the input (`GRCh38`, `GRCh37`, `T2T-CHM13v2.0` or another `seqcol` /
    /// `pggname` descriptor). Fixed by the first ingest (default `GRCh38`); input of another one is
    /// rejected.
    #[arg(long)]
    pub coord_system: Option<String>,
    /// Genome of the input as `FASTA`, plain or compressed with `bgzip`, with its `samtools faidx`
    /// index. Indels in repeats are moved to the left and trimmed as by `bcftools norm -f`, so that
    /// files of different callers agree, also for each `ALT` of a line with several. A `REF` that
    /// differs from the genome is an error. Without this option alleles are only trimmed.
    #[arg(long, value_name = "FASTA")]
    pub reference: Option<PathBuf>,
    /// Text to tell this import from others in `warptile callsets`, such as `deepvariant-1.8`.
    #[arg(long, value_parser = crate::import_log::parse_label)]
    pub label: Option<String>,
    /// Optional 0-based `BED` file defining the static [`warptile_core::AssayScope`] intervals
    /// for `--modality` (e.g., exome capture kit or targeted amplicon panel).
    #[arg(long)]
    pub assay_scope: Option<PathBuf>,
    /// Comma-separated 0-based locus/range specs (`chr1:100`, `chr1:100-200`) or `BED` path(s)
    /// marking site-level QC / mappability failures for `--modality`.
    #[arg(long, value_delimiter = ',')]
    pub site_qc_fail: Vec<String>,
    /// Comma-separated 0-based locus/range specs (`chr1:100`, `chr1:100-200`) or `BED` path(s)
    /// marking explicit targeted-assay resolution passes (`targeted-amplicon` / `snp-array`).
    #[arg(long, value_delimiter = ',')]
    pub resolution_pass: Vec<String>,
    /// Collapse pure `0/0` hom-ref calls (`AD_alt < 2 && VAF < 3%`) into coalesced
    /// [`warptile_core::ReferenceBlockInterval`]s (`~50-100x` lower RAM on large cohorts).
    #[arg(long, default_value_t = false)]
    pub collapse_hom_ref: bool,
    /// Fast import for files with many samples, with one commit at the end. Use it for cohort files.
    /// It does not keep everything: plain hom-ref calls become reference blocks (as with
    /// `--collapse-hom-ref`), without their `DP` and with their `GQ` as one of a few bands, and
    /// `INFO` is not stored. Calls of an allele keep the common fields that the profile stores (`GT`,
    /// `GQ`, `DP`, `AD`, `PL`, `PS`, `VAF`), but not others, such as `SB` or `FT`. `locus-bcf` and
    /// `locus-gt` take the same fast way for more than 16 samples without it. With it, `locus-bcf` also
    /// stores how many reads of an allele its noncarriers have.
    #[arg(long, default_value_t = false)]
    pub bulk_load: bool,
    /// Store the callsets beside the current ones of the same technology, which stay current. For
    /// persons without a current one they become current. Samples are matched with those of the store
    /// by name, unless `--samples` or `--subject-id` tells the subjects. Persons for whom the same
    /// file is stored already are skipped, so an interrupted import can be repeated.
    #[arg(long, conflicts_with_all = ["bulk_load", "make_current"])]
    pub keep_current: bool,
    /// Like `--keep-current`, but the new callsets become current and the former ones are kept.
    #[arg(long, conflicts_with = "bulk_load")]
    pub make_current: bool,
    /// Store imputed dosages too, for `warptile gwas` and `prs`: `FORMAT/DS`, or else `FORMAT/GP`.
    ///
    /// The input is read twice. A dosage is the expected number of copies, from 0 to that of the
    /// alleles in `GT`; values that do not fit `GT` are an error. Missing genotypes stay missing.
    /// Calls of `--modality snp-array` count only in the regions of `--resolution-pass`, so imputed
    /// genomes need another one.
    #[arg(long)]
    pub dosages: bool,
    /// Tags and values of the persons.
    #[command(flatten)]
    pub values: ValueArgs,
}

/// Arguments for `warptile delete`.
#[derive(Debug, Args)]
pub struct DeleteArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Retract the current callset `CallsetId`, or erase one that is stored but not current.
    #[arg(long)]
    pub callset_id: Option<u64>,
    /// Irreversibly GDPR crypto-shred all data and sidecars for `GlobalSubjectId`.
    #[arg(long)]
    pub shred_subject: Option<u64>,
}

/// Arguments for `warptile query`.
#[derive(Debug, Args)]
pub struct QueryArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Query mode: `carriers`, `witnesses`, `consequence`, or `summary`. Defaults to `summary` with
    /// `--where`, and otherwise to `carriers`.
    #[arg(long, value_enum)]
    pub mode: Option<QueryModeArg>,
    /// Which alleles `--mode summary` lists.
    #[command(flatten)]
    pub filter: FilterArgs,
    /// List or count only these samples: samples or groups between commas, `@FILE` with a sample per
    /// line, or a condition on the sample table such as 'ukb and age >= 60'. Counts in --where, such
    /// as `af`, stay those of all.
    #[arg(long, value_name = "LIST|EXPR|@FILE", group = USES_GROUPS)]
    pub samples: Vec<String>,
    /// Adds the genes, effects and numbers of this annotation (see `warptile annotate --input`) to
    /// the table of `--mode summary`. `--where` uses the annotation `default` without this option.
    #[arg(long, value_name = "NAME")]
    pub annotation: Option<String>,
    /// Contig name (e.g., `chr1`). `summary` can do without, for all contigs.
    #[arg(long)]
    pub contig: Option<String>,
    /// Zero-based genomic position (for `carriers` and `witnesses`).
    #[arg(long, default_value_t = 0)]
    pub pos: u32,
    /// Inclusive 0-based start for `consequence` and `summary` range queries.
    #[arg(long, default_value_t = 0)]
    pub start: u32,
    /// Exclusive 0-based end for `consequence` and `summary` range queries.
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
    /// Optional TSV output file path for `--mode summary`
    /// (`CHROM\tPOS\tREF\tALT\tAC\tAN\tAF\tCARRIERS\tHOM_ALT`, 1-based `POS`).
    #[arg(long, visible_alias = "output")]
    pub out: Option<PathBuf>,
    /// Count only homozygous-reference calls of at least this genotype quality: `0` (every call),
    /// `20` or `30`, the thresholds the store keeps. Calls without a reported quality always count,
    /// and calls carrying an `ALT` allele are never filtered. Defaults to the store's policy.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
}

/// Arguments for `warptile an`.
#[derive(Debug, Args)]
pub struct AnArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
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
    /// Target modality when applying ad-hoc `--site-qc-fail` or `--resolution-pass` overrides.
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
    /// Ad-hoc 0-based locus/range specs or `BED` path(s) marking site-level QC failures.
    #[arg(long, value_delimiter = ',')]
    pub site_qc_fail: Vec<String>,
    /// Ad-hoc 0-based locus/range specs or `BED` path(s) marking targeted resolution passes.
    #[arg(long, value_delimiter = ',')]
    pub resolution_pass: Vec<String>,
    /// Count only homozygous-reference calls of at least this genotype quality: `0` (every call),
    /// `20` or `30`, the thresholds the store keeps. Calls without a reported quality always count,
    /// and calls carrying an `ALT` allele are never filtered. Defaults to the store's policy.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
}

/// Arguments for `warptile compact`.
#[derive(Debug, Args)]
pub struct CompactArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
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
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
}

/// Arguments for `warptile bench`.
#[derive(Debug, Args)]
pub struct BenchArgs {
    /// How often to evaluate the synthetic 65,536-subject stripe (`15259` = `10^9` slots).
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
    /// Execute single-threaded (`run_cohort_counts`) instead of `rayon` data-parallel
    /// (`run_cohort_counts_parallel`).
    #[arg(long, default_value_t = false)]
    pub single_thread: bool,
    /// Optional store URI (local directory or `gs://bucket/prefix`) to run a Tier D cold
    /// object-store `GetRange` latency benchmark on `.blob` packs and `.wtl` Super-Tiles.
    #[arg(long)]
    pub store: Option<String>,
    /// Number of uncached `GetRange` / `Get` iterations when `--store` is provided.
    #[arg(long, default_value_t = 25)]
    pub gcs_iterations: usize,
    /// Accepted for script ergonomics when benchmarking `--store` without envelope encryption.
    #[arg(long, default_value_t = false)]
    pub plaintext: bool,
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

/// Name of a technology as `--modality` takes it.
#[must_use]
pub fn technology_name(slot: ModalitySlot) -> String {
    let mut all = ModalityArg::value_variants().iter();
    let known = all.find(|m| ModalitySlot::from(**m) == slot);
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

/// Functional consequence class CLI enum mapping 1:1 to [`ConsequenceClass`].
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
    /// Converts 1:1 to canonical [`ConsequenceClass`].
    #[must_use]
    pub const fn to_class(self) -> ConsequenceClass {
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
}

impl From<ConsequenceArg> for ConsequenceClass {
    fn from(value: ConsequenceArg) -> Self {
        value.to_class()
    }
}
