//! `clap` command-line argument definitions and value enums for `warptile`.

use std::path::PathBuf;

use clap::{Args, Parser, Subcommand};
use warptile_core::CoreError;

use crate::args_annotate::AnnotateArgs;
use crate::args_catalog::{CallsetsArgs, FieldsArgs, RegionsArgs, ReplaceArgs};
pub use crate::args_export::ConsequenceArg;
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
    /// Attach or update [`warptile_core::ConsequenceClass`] annotations on `AlleleUid`s.
    Annotate(AnnotateArgs),
    /// Export `vcf`, `bcf`, `arrow-json`, `pgen` (`.pgen`/`.pvar`/`.psam`), or `vcz` (VCF Zarr v2).
    Export(crate::args_export::ExportArgs),
    /// Compact eligible (`>= 5%` tombstone) or explicitly specified stripes.
    Compact(CompactArgs),
    /// Delete outdated files, which earlier changes left behind.
    Cleanup(crate::args_catalog::CleanupArgs),
    /// Inspect manifest snapshot sequence, stripe stats, capsule count, and `.blob` packs.
    #[command(visible_alias = "info")]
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
    /// Federated rare-variant meta-analysis (Burden, `SKAT-O`, `ACAT-V`, `STAAR-O`) across cohorts.
    MetaGene(crate::args_analytics::MetaGeneArgs),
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
    /// Ingest and query `TRGT` / `ExpansionHunter` tandem-repeat alleles and cohort outliers.
    Tr(crate::cmd_tr::TrArgs),
    /// Ingest and query haplotype-resolved `bedMethyl` `5mC`/`5hmC` region tracks.
    Meth(crate::cmd_meth::MethArgs),
    /// Prioritize clinical rare-disease variants for a proband (Phenopacket/HPO, Axis-3 AF/AN, compound-het, de novo, ROH, UPD).
    Diagnose(crate::cmd_diagnose::DiagnoseArgs),
    /// Serve a stateless read-only GA4GH Beacon v2 HTTP JSON service with VRS 2.0 and DUO RBAC.
    Serve(crate::args_serve::ServeArgs),
    /// Inspect/encode `.gbz` & HPRC `W`-line pangenome snarls and run dark-gene SV-QTL tests.
    Gbz(crate::args_serve::GbzArgs),
    /// Build or query a compact per-window Roaring Panel of Normals (`PoN`, `WPON\x01`).
    Pon(crate::args_somatic::PonArgs),
    /// Run matched tumor-normal & ctDNA somatic filtering, TMB, BAF/logR CNA/LOH, and COSMIC SBS96.
    Somatic(crate::args_somatic::SomaticArgs),
    /// Ultra-fast filtered variant counts & summaries per cohort, contig, group, consequence, and sample.
    Stats(crate::args_stats::StatsArgs),
    /// Single-pass cohort, sample, site, sex-check, `F_ROH`, kinship, ancestry, and trio Mendelian QC.
    Qc(crate::args_qc::QcArgs),
    /// Atomically upgrade a store to V9 (`WMDR` 2-level directory + `WALP`/`WCSP` metadata).
    Migrate(crate::args_migrate::MigrateArgs),
    /// Execute Apache `DataFusion` SQL queries with window/region and consequence-bitmap pushdown.
    Sql(crate::args_sql::SqlArgs),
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
    /// Keep sample names, VCF headers and input file names of a `gs://` store in the bucket too
    /// (encrypted unless `--plaintext`), so multiple machines can update it. Cannot be undone.
    #[arg(long)]
    pub share_names: bool,
    /// Adopt local sample names and keys for a `gs://` store when another machine is lost.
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
    /// Path(s) to input `VCF`, `.vcf.gz`, `.bcf`, `.bgen`, `.pgen`, `.rgfa`, or `.gaf` file(s).
    /// Pass `-` to stream `VCF`/`BGZF`/`BCF` from standard input, or repeat `--input` for
    /// multi-file / per-chromosome cohort ingest.
    #[arg(long, required_unless_present = "input_list")]
    pub input: Vec<PathBuf>,
    /// Text file with one input `VCF`/`gVCF`/`BCF` path per line for streaming multi-`gVCF` or
    /// per-chromosome cohort ingest.
    #[arg(long, conflicts_with_all = ["input", "rgfa", "dosages", "keep_current", "make_current"])]
    pub input_list: Option<PathBuf>,
    /// Optional companion Oxford `.sample` file when `--format bgen`.
    #[arg(long)]
    pub sample_file: Option<PathBuf>,
    /// Which allele of a `BGEN` file is `REF`, as the file does not say it. Without this option the
    /// first one is, with a warning.
    #[arg(long, value_enum)]
    pub bgen_alleles: Option<BgenAllelesArg>,
    /// Restrict ingest to variants/reference blocks overlapping these comma-separated 1-based
    /// inclusive regions (`chr`, `chr:pos`, or `chr:start-end`), clipping `<NON_REF>` blocks to
    /// region bounds and using `.tbi`/`.csi` indexes when present.
    #[arg(long = "region", visible_alias = "regions", value_delimiter = ',')]
    pub regions: Vec<String>,
    /// Input format override (`auto` infers from magic bytes / extension).
    #[arg(long, value_enum, default_value_t = IngestFormatArg::Auto)]
    pub format: IngestFormatArg,
    /// Companion `rGFA` graph path when `--format gaf`.
    #[arg(long)]
    pub rgfa: Option<PathBuf>,
    /// Optional reference sample name override for `rGFA`/`GFA` walk snarl decomposition.
    #[arg(long)]
    pub reference_sample: Option<String>,
    /// Starting `CallsetId` (multi-sample inputs increment sequentially).
    #[arg(long)]
    pub callset_id: Option<u64>,
    /// TSV (`sample`, `subject_id`, `sex`: `M`/`F`/`unknown`) mapping every `VCF`/`BCF` sample.
    #[arg(long, conflicts_with_all = ["subject_id", "karyotype"])]
    pub samples: Option<PathBuf>,
    /// Starting `GlobalSubjectId` (multi-sample inputs increment sequentially; defaults to the
    /// next unused subject ID in the store).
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
    /// Coordinate system (`GRCh38`, `GRCh37`, `T2T-CHM13v2.0`, `seqcol`, or `pggname`).
    #[arg(long)]
    pub coord_system: Option<String>,
    /// Indexed `FASTA` reference (plain or `bgzip`) for `bcftools norm -f` left-alignment and
    /// `REF` checking. Without it, alleles are only trimmed.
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
    /// Fast cohort import with a single commit: collapses plain hom-ref calls into banded
    /// reference blocks, drops `INFO` and extra `FORMAT` tags, and keeps `GT`/`GQ`/`DP`/`AD`/`PL`/
    /// `PS`/`VAF`. Auto-enabled for `locus-bcf`/`locus-gt` cohorts (>16 samples).
    #[arg(long, default_value_t = false)]
    pub bulk_load: bool,
    /// Permit ingesting files whose genotypes are all `./.` / `.|.`.
    #[arg(long, default_value_t = false)]
    pub allow_empty_genotypes: bool,
    /// Store callsets beside current ones of the same modality (which stay current), matching
    /// samples by name unless `--samples`/`--subject-id` is set; already-stored files are skipped.
    #[arg(long, conflicts_with_all = ["bulk_load", "make_current"])]
    pub keep_current: bool,
    /// Like `--keep-current`, but the new callsets become current and the former ones are kept.
    #[arg(long, conflicts_with = "bulk_load")]
    pub make_current: bool,
    /// Also store imputed dosages (`FORMAT/DS` or `FORMAT/GP`) for `gwas`/`prs` (reads input
    /// twice; values must match `GT`).
    #[arg(long)]
    pub dosages: bool,
    /// Minimum alternate read depth (`AD_alt`) required to record a hom-ref sub-threshold witness
    /// (defaults to `2` on `locus-bcf` to avoid 1-read WES explosion, `1` on dual-axis profiles).
    #[arg(long)]
    pub min_witness_ad: Option<u16>,
    /// Immediately prune superseded generation blobs after commit (even on NFS/CephFS/Lustre
    /// where automatic post-change GC defers cleanup to protect concurrent readers). Only use
    /// when no concurrent readers are active on the store (`#83.2`).
    #[arg(long, default_value_t = false)]
    pub prune_superseded: bool,
    /// Maximum symbolic `<DEL>` span in base pairs that emits inferred `Fact::Star` spanning-deletion
    /// intervals across covered windows (`0` disables `Fact::Star` expansion for symbolic `<DEL>`s
    /// while preserving the `<DEL>` allele and its true `END`/`symbolic_span`; `#86.2`). `replace` uses the
    /// limit with which the replaced callset was imported.
    #[arg(long, default_value_t = warptile_io::DEFAULT_MAX_SPANNING_DEL_BP)]
    pub max_spanning_del_bp: u32,
    /// Opt-in deterministic ingest-time reciprocal-overlap cohort SV clustering threshold in
    /// `(0.0, 1.0]` (e.g., `0.5` for `>= 50%` RO per `(contig, SVTYPE)`; `#87.2`).
    #[arg(long, value_parser = parse_sv_cluster_ro)]
    pub sv_cluster_ro: Option<f64>,
    /// Tags and values of the persons.
    #[command(flatten)]
    pub values: ValueArgs,
    /// `PAF + FASTA` *de novo* assembly ingestion flags (`--fasta`, `--ref-fasta`, `--flagger-bed`).
    #[command(flatten)]
    pub paf: crate::cmd_paf::PafIngestArgs,
}

impl IngestArgs {
    /// Returns the `--input` path, or an error if omitted.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] when `--input` was not supplied.
    pub fn input_path(&self) -> Result<&std::path::Path, CoreError> {
        self.input
            .first()
            .map(PathBuf::as_path)
            .ok_or_else(|| CoreError::Codec("missing --input path".to_owned()))
    }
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
    /// Irreversibly GDPR crypto-shred all data and sidecars for `GlobalSubjectId`. Calls of other people
    /// from the same file stay, see "Files with several people" in the CLI guide.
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
    /// Inclusive 0-based start for `consequence` and `summary` range queries. `summary` lists alleles
    /// whose `POS` is in the range, also of deletions; `--where 'in_bed(@region.bed)'` and `export --regions` take all that overlap it.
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
    /// Minimum `GQ` (`0`, `20`, or `30`) for counting hom-ref calls (defaults to store policy).
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Treat genotypes at positions with fewer reads (`.wcov` coverage track) as missing.
    #[arg(long, value_name = "READS")]
    pub min_depth: Option<u32>,
    /// Opt-in `--assume-hom-ref` / `--assume-hom-ref-bed` for variant-only stores (`#70`).
    #[command(flatten)]
    pub hom_ref: crate::args_filter::AssumeHomRefArgs,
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
    /// Minimum `GQ` (`0`, `20`, or `30`) for counting hom-ref calls (defaults to store policy).
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Opt-in `--assume-hom-ref` / `--assume-hom-ref-bed` for variant-only stores (`#70`).
    #[command(flatten)]
    pub hom_ref: crate::args_filter::AssumeHomRefArgs,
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

fn parse_sv_cluster_ro(raw: &str) -> Result<f64, String> {
    let val: f64 = raw
        .parse()
        .map_err(|_| format!("invalid --sv-cluster-ro value {raw:?}"))?;
    warptile_io::validate_sv_cluster_ro(val).map_err(|e| e.to_string())
}

#[path = "args_enums.rs"]
mod enums;
pub use enums::*;
