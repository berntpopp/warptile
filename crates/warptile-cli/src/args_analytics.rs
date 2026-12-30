//! `clap` argument definitions for analytics subcommands (`prs` and `gwas`).

use std::path::PathBuf;

use clap::{Args, ValueEnum};

use crate::args::{ModalityArg, StoreAccessArgs};
use crate::args_filter::{FilterArgs, USES_DEFINITIONS, USES_GROUPS};
use crate::args_gene_priors::GenePriorsArgs;

/// Arguments for `warptile prs` (multi-trait polygenic scores).
///
/// The dosage is the number of called copies, so a haploid call of a male on `chrX` counts 0 or 1,
/// not 0 or 2 as in `plink2 --score`.
#[derive(Debug, Args)]
pub struct PrsArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Path to weights TSV (`TRAIT\tCHROM\tPOS_1BASED\tREF\tALT\tWEIGHT` or
    /// `TRAIT\tALLELE_UID_HEX\tWEIGHT`).
    #[arg(long)]
    pub weights: PathBuf,
    /// Write only the scores of these samples: samples or groups between commas, `@FILE` with a sample
    /// per line, or a condition on the sample table such as 'ukb and not withdrawn'. A missing genotype
    /// still counts as the mean of all, so that a score does not depend on who else is chosen.
    #[arg(long, value_name = "LIST|EXPR|@FILE", allow_hyphen_values = true)]
    pub samples: Vec<String>,
    /// Names a group for `--samples` by a condition on the sample table, as in 'old=age >= 60'. Can be
    /// repeated.
    #[arg(long, value_name = "NAME=EXPR", requires = "samples")]
    pub group: Vec<String>,
    /// Optional sequencing/assay modality filter (omit to use, at each locus, the highest-precedence modality
    /// that called it).
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
    /// Count missing genotypes as zero copies. By default they count as the mean dosage of the
    /// subjects that have a genotype.
    #[arg(long)]
    pub no_mean_imputation: bool,
    /// Use the whole copies of the genotypes although the store has imputed dosages (`warptile ingest
    /// --dosages`).
    #[arg(long)]
    pub hard_calls: bool,
    /// Optional TSV output file path (`SUBJECT_ID\tSAMPLE\tMISSING_GENOTYPES\t<trait1>...`).
    #[arg(long, visible_alias = "output")]
    pub out: Option<PathBuf>,
}

/// Traits of an association analysis.
#[derive(Debug, Args)]
pub struct TraitArgs {
    /// Path to phenotype TSV (`SAMPLE\t<pheno1>[\t<pheno2>...]`).
    ///
    /// Samples are matched by name; write `id:<number>` to select a subject by its numeric
    /// identifier. `NA`, `nan`, `.` and empty cells are missing, as are samples without a row.
    #[arg(long, required_unless_present = "traits", conflicts_with = "traits")]
    pub phenotypes: Option<PathBuf>,
    /// Comma-separated columns of the sample table to test, see `warptile samples`.
    #[arg(long, value_delimiter = ',')]
    pub traits: Vec<String>,
    /// Treat the traits as case-control traits: 1 for cases and 0 for controls, 2 and 1 as in PLINK
    /// files, or `case` and `control`.
    ///
    /// The test is a logistic score test. If its p-value is below 0.05, it is replaced by Firth's
    /// penalised likelihood ratio test, which stays reliable with few cases or rare alleles.
    #[arg(long)]
    pub case_control: bool,
    /// Replace the values of each quantitative trait by normal quantiles of their ranks, as REGENIE
    /// does with `--apply-rint`. Without it, extreme values make p-values of rare alleles too small.
    /// Effects are then in standard deviations.
    #[arg(long, conflicts_with = "case_control")]
    pub rank_normalize: bool,
    /// Treat homozygous-reference calls with a genotype quality below `20` or `30` as missing.
    /// Callers can write such calls where no read covers the site. Defaults to the store's policy.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Treat genotypes at positions with fewer reads as missing, whatever they are. It must be one of
    /// the `--levels` of `warptile coverage`, which adds the depth of samples.
    #[arg(long, value_name = "READS")]
    pub min_depth: Option<u32>,
    /// Treat calls as missing for each allele they carry for which this does not hold, such as `gq >= 20
    /// and dp >= 10 and (hom or 0.25 <= ab <= 0.75)`.
    ///
    /// Of a call `1/2`, `ab` can rule out one allele, and `gq` or `dp` both.
    /// Everything the command counts then lacks these calls, also `af` and `hwe` of `--where`. Calls
    /// without an alternate allele are kept, as a store does not keep their numbers: `--min-gq` and
    /// `--min-depth` are for them. `dp`, `ad` and `ab` need the profile `clinical-dual` or
    /// `biobank-dual`, and `gq` any but `locus-gt`.
    #[arg(long, value_name = "EXPR", allow_hyphen_values = true, group = USES_DEFINITIONS)]
    pub genotypes: Option<String>,
    /// Covariate TSV (`SAMPLE\t<covariate1>[\t<covariate2>...]`) to adjust for, with the sample and
    /// missing-value rules of `--phenotypes`.
    ///
    /// Subjects with a missing covariate are excluded. A column of text, such as a sequencing batch,
    /// is a category: each value but the most frequent one gets an effect of its own. Statistics
    /// equal `plink2 --glm hide-covar` for quantitative traits.
    #[arg(long)]
    pub covariates: Option<PathBuf>,
    /// Comma-separated covariate columns to use (default: all of `--covariates`). Without that file
    /// they come from the sample table, which has `sex` besides the columns of `warptile samples`.
    #[arg(long, value_delimiter = ',')]
    pub covar_names: Option<Vec<String>>,
    /// Covariates to treat as categories although their values are numbers.
    #[arg(long, value_delimiter = ',')]
    pub categorical: Vec<String>,
    /// Account for relatives: the table of `warptile relatedness --out` or of `plink2
    /// --make-king-table`. Every trait gets a mixed model with their kinship. Pairs that are not in
    /// the table count as unrelated.
    #[arg(long, value_name = "FILE")]
    pub related: Option<PathBuf>,
    /// Use only the samples named in this file, one per line, such as those of `warptile relatedness
    /// --unrelated`.
    #[arg(long, value_name = "FILE")]
    pub keep: Option<PathBuf>,
    /// Use only the samples for which this holds in the sample table, such as `sex == 2 and age >= 60
    /// and batch != 3`. Tags, saved groups, `cases`, `controls` and the names of `--group` are
    /// conditions, too. It can also be a list of samples and groups, or `@FILE` with a sample per line.
    ///
    /// A sample without the attribute is left out, also by `!=` and `not`. The status tells how many
    /// samples were left out and why. Combines with `--keep`: a sample needs both.
    #[arg(long, value_name = "LIST|EXPR|@FILE", allow_hyphen_values = true, group = USES_GROUPS)]
    pub samples: Option<String>,
}

/// Prediction of traits from the other chromosomes.
#[derive(Debug, Args)]
pub struct LocoArgs {
    /// Account for a prediction of the trait from the common alleles of all other autosomes than that
    /// of the tested allele (LOCO), as REGENIE does.
    ///
    /// This removes the inflation that many small effects, ancestry and distant relatives cause, and
    /// finds more alleles for heritable traits. It needs sites of the whole genome and a few hundred
    /// people or more. A quantitative trait is tested less its prediction, which `XTY` is then about;
    /// for a case-control trait, the prediction is a covariate. Can be combined with `--related`.
    #[arg(long)]
    pub loco: bool,
    /// Most sites for `--loco`; 0 means all.
    ///
    /// The genome is cut into up to this many parts. The first sites of each part with a frequency of
    /// the rarer allele of 5 % and a call rate of 95 % predict.
    #[arg(
        long,
        value_name = "SITES",
        default_value_t = 100_000,
        requires = "loco"
    )]
    pub loco_sites: usize,
    /// Most memory for the prediction of `--loco` in GB [default: half of what is free].
    ///
    /// The result does not depend on it. With less, genotypes are read twice, and intermediate results
    /// go to the directory for temporary files (`TMPDIR`). If even that needs more, the command stops
    /// and tells how many sites fit.
    #[arg(long, value_name = "GB", value_parser = parse_gigabytes, requires = "loco")]
    pub loco_memory: Option<f64>,
    /// Persist fitted Step-1 `--loco` predictions (`WLOC\x01`, Zstd + CRC32) to this file for reuse
    /// in subsequent `gwas` or `gene-test` runs via `--load-loco` (`#25`).
    #[arg(
        long,
        value_name = "FILE",
        requires = "loco",
        conflicts_with = "load_loco"
    )]
    pub save_loco: Option<PathBuf>,
    /// Reuse previously saved Step-1 `--loco` predictions from this file (`#25`).
    #[arg(long, value_name = "FILE", requires = "loco")]
    pub load_loco: Option<PathBuf>,
    /// Internal: exact `--min-depth` threshold propagated into WLOC `context_digest` (`H2`).
    #[arg(skip)]
    pub context_min_depth: Option<u32>,
    /// Internal: store coverage sidecar directory hashed when `--min-depth` is active (`M-1`).
    #[arg(skip)]
    pub context_coverage_dir: Option<PathBuf>,
    /// Internal: exact `--genotypes` expression propagated into WLOC `context_digest` (`H2`).
    #[arg(skip)]
    pub context_genotypes: Option<String>,
    /// Internal: exact `--define` entries propagated into WLOC `context_digest` (`H2`).
    #[arg(skip)]
    pub context_define: Vec<String>,
    /// Internal: exact `--definitions` file paths propagated into WLOC `context_digest` (`H2`).
    #[arg(skip)]
    pub context_definition_files: Vec<PathBuf>,
}

/// Layout of the result table of `warptile gwas`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum GwasFormatArg {
    /// One line per allele and trait with all results.
    Tsv,
    /// `GWAS-SSF` of the GWAS catalog.
    GwasSsf,
}

/// What `warptile gwas` tests an allele for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum GeneticModelArg {
    /// The number of its copies.
    Additive,
    /// At least one copy.
    Dominant,
    /// Two copies.
    Recessive,
    /// One copy and another allele, against all other genotypes.
    Hetonly,
    /// 2-df joint genotypic model (additive + dominance deviation).
    Genotypic,
}

/// Arguments for `warptile gwas` (regression of each trait on each allele).
#[derive(Debug, Args)]
#[expect(clippy::struct_excessive_bools, reason = "CLI boolean flags for gwas")]
pub struct GwasArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Traits and covariates.
    #[command(flatten)]
    pub traits: TraitArgs,
    /// What an allele is tested for, as with `plink2 --glm`. `BETA` is the effect of having it.
    ///
    /// With another model than `additive`, a single copy on chrX, chrY or MT counts like two, and a
    /// genotype such as `./1` is missing. `AC` and `AN` still count copies. Imputed dosages are coded
    /// between whole copies on the line through these, as by `plink2`.
    #[arg(long, value_enum, default_value_t = GeneticModelArg::Additive)]
    pub model: GeneticModelArg,
    /// Alleles to condition on, as `chr:pos:ref:alt` (1-based) with commas in between.
    ///
    /// Their numbers of copies, or imputed dosages, become covariates, so that an allele only linked with them loses its
    /// effect. They get no result themselves. Samples without a genotype of one of them are left out.
    #[arg(long, value_name = "ALLELES", value_delimiter = ',')]
    pub condition: Vec<String>,
    /// Never approximate Firth's test of case-control traits.
    ///
    /// Without this option, traits with fewer than 10 cases or controls per predictor and at least 1,000
    /// samples have fixed covariate effects where the p-value is at least 0.1; `TEST` is then
    /// `FIRTH_APPROX`. `--format gwas-ssf` implies this option, because it has no such column.
    #[arg(long, requires = "case_control")]
    pub exact_firth: bool,
    /// Approximate Firth's test of case-control traits also where at most 10 % of the samples carry the
    /// allele: the likelihood of the others is expanded to second order. This saves less than a fifth of
    /// the CPU time and changes `Z` by up to 0.3 %.
    #[arg(long, requires = "case_control", conflicts_with = "exact_firth")]
    pub fast_firth: bool,
    /// Fast 3-tier logistic Saddlepoint Approximation (`SPA`) for unbalanced binary GWAS/PheWAS:
    /// Score (`|Z| <= 2`) -> partial-CGF `SPA` (`P_SPA >= --firth-p-threshold`) -> exact Firth.
    #[arg(long, requires = "case_control", conflicts_with_all = ["exact_firth", "fast_firth"])]
    pub spa: bool,
    /// SPA p-value threshold below which `--spa` escalates to exact Firth for unbiased `BETA`/`SE`.
    #[arg(long, value_name = "P", default_value_t = 0.01, value_parser = parse_p_value, requires = "spa")]
    pub firth_p_threshold: f64,
    /// Test `G x E` interaction with this covariate column (Huber-White HC3 robust sandwich SEs).
    #[arg(long, value_name = "COVAR", conflicts_with_all = ["case_control", "survival_time"])]
    pub interaction: Option<String>,
    /// Time-to-event column in the sample table / phenotypes for `SPACox` survival GWAS.
    #[arg(long, value_name = "COL", requires = "survival_event", conflicts_with_all = ["case_control", "interaction"])]
    pub survival_time: Option<String>,
    /// Event indicator column (`1`/`0` or `case`/`control`) paired with `--survival-time`.
    #[arg(long, value_name = "COL", requires = "survival_time")]
    pub survival_event: Option<String>,
    /// Prediction from the other chromosomes.
    #[command(flatten)]
    pub loco: LocoArgs,
    /// Which alleles to test.
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Annotation whose fields `--where` can use (default: `default`).
    #[arg(long, value_name = "NAME", requires = "expression")]
    pub annotation: Option<String>,
    /// Optional contig name filter (e.g., `chr1`).
    #[arg(long)]
    pub contig: Option<String>,
    /// Optional inclusive 0-based start coordinate filter.
    #[arg(long)]
    pub start: Option<u32>,
    /// Optional exclusive 0-based end coordinate filter.
    #[arg(long)]
    pub end: Option<u32>,
    /// Optional sequencing/assay modality filter (omit to use, at each locus, the highest-precedence modality
    /// that called it).
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
    /// Use the whole copies of the genotypes although the store has imputed dosages (`warptile ingest
    /// --dosages`).
    #[arg(long)]
    pub hard_calls: bool,
    /// Write only results with a p-value up to this, such as `1e-5`. The status still has the number of
    /// all tests of each trait and their inflation (`lambda_gc`).
    #[arg(long, value_name = "P", value_parser = parse_p_value)]
    pub max_p: Option<f64>,
    /// Layout of `--out`: all results, or `GWAS-SSF`, the format of the GWAS catalog, for one trait.
    /// It has the alleles with an effect, which is the log odds ratio with `--case-control`.
    #[arg(long, value_enum, default_value_t = GwasFormatArg::Tsv)]
    pub format: GwasFormatArg,
    /// Omit the 128-character hex `ALLELE_UID` column from TSV output tables (`#41`).
    #[arg(long)]
    pub no_allele_uid: bool,
    /// Optional TSV output file path: one line per allele and trait with N, AC, AN, BETA, SE,
    /// `T_STAT` and P (1-based `POS`), and with `--case-control` the counts of each group. A path that
    /// ends in `.gz` is compressed (`BGZF`), to about a quarter of the size.
    #[arg(long, visible_alias = "output")]
    pub out: Option<PathBuf>,
    /// Opt-in `--assume-hom-ref` / `--assume-hom-ref-bed` for variant-only stores (`#70`).
    #[command(flatten)]
    pub hom_ref: crate::args_filter::AssumeHomRefArgs,
    /// Convenience `--include-bed` / `--exclude-bed` 0-based BED interval filters (`#76`).
    #[command(flatten)]
    pub beds: crate::args_gene_ergonomics::BedFilterArgs,
    /// Minimum genotype call rate across tested subjects (`0.0..=1.0`; for a single case-control
    /// trait, enforced in both cases and controls).
    #[arg(long, value_name = "RATE")]
    pub min_call_rate: Option<f64>,
    /// Maximum absolute call-rate difference between tested cases and controls (`0.0..=1.0`;
    /// requires `--case-control`).
    #[arg(long, value_name = "DIFF", requires = "case_control")]
    pub max_call_rate_difference: Option<f64>,
}

/// Arguments for `warptile gene-test` (tests of all rare alleles of a gene together).
#[derive(Debug, Args)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "CLI boolean flags for gene-test"
)]
pub struct GeneTestArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Traits and covariates.
    #[command(flatten)]
    pub traits: TraitArgs,
    /// Prediction from the other chromosomes, as for `gwas`.
    #[command(flatten)]
    pub loco: LocoArgs,
    /// Which alleles to test. The expression is evaluated for each gene, and an allele is tested only
    /// with the genes for which it holds. Without `--mask`, all of these are one mask, `where`.
    #[command(flatten)]
    pub filter: Box<FilterArgs>,
    /// Annotation with the genes and effects, see `warptile annotate --input`.
    #[arg(long, value_name = "NAME", default_value = "default")]
    pub annotation: String,
    /// Alleles to test together, as `NAME=TERM[,TERM...]`: those to which any term applies. A term is
    /// an impact (`HIGH`), a loss-of-function confidence (`HC`), a consequence
    /// (`missense_variant`), a limit on a number (`CADD_PHRED>=20`), or several joined by `+`, which
    /// must all apply. Effects count only for the gene they are about, and an allele without the
    /// number does not pass a limit. Can be repeated.
    /// Default: `high=HIGH` and `high_moderate=HIGH,MODERATE`.
    #[arg(long = "mask", value_name = "NAME=TERMS")]
    pub masks: Vec<String>,
    /// Another mask, of the alleles for which an expression as in `--where` holds, such as
    /// `damaging=lof == HC or CADD_PHRED >= 25`. As there, it is evaluated for each gene. Can be
    /// repeated and combined with `--mask`.
    #[arg(long = "mask-where", value_name = "NAME=EXPR", groups = [USES_GROUPS, USES_DEFINITIONS])]
    pub masks_where: Vec<String>,
    /// Test regions instead of genes: a `BED` file with a name in the fourth column. Lines with the
    /// same name are one region, and regions can overlap. An allele belongs to a region if one of the
    /// bases of its `REF` does. Without `--mask-where`, all alleles that `--where` selects are one mask.
    #[arg(long, value_name = "FILE", conflicts_with_all = ["masks", "rare_in", "genes"])]
    pub regions: Option<PathBuf>,
    /// Take the sets of alleles from a file of REGENIE instead of the annotation: lines of a set, its
    /// chromosome and position, and its alleles as `chr:pos:ref:alt`, joined by commas. Alleles that the
    /// store does not have are counted in the status.
    #[arg(long, value_name = "FILE", requires_all = ["anno_file", "mask_def"],
          conflicts_with_all = ["masks", "masks_where", "rare_in", "regions"])]
    pub set_list: Option<PathBuf>,
    /// Category of each allele for a set, as for REGENIE: lines of allele, set and category. Further
    /// columns with weights are not used.
    #[arg(long, value_name = "FILE", requires = "set_list")]
    pub anno_file: Option<PathBuf>,
    /// Masks, as for REGENIE: lines of a name and its categories, joined by commas. `NULL` are the
    /// alleles of a set without a category. Limits of frequency are those of `--max-af`.
    #[arg(long, value_name = "FILE", requires = "set_list")]
    pub mask_def: Option<PathBuf>,
    /// Add a column with the p-value of SKAT-O, the best mixture of SKAT and a weighted burden test. `P`
    /// stays the combination of the other three.
    #[arg(long)]
    pub skat_o: bool,
    /// For genes with several masks or limits, add `P_SBAT`, the test of all burdens together with
    /// effects in one direction (quantitative traits), and `P_GENE`, which combines it with SKAT-O,
    /// ACAT-V and the burden tests like `GENE_P` of REGENIE. Implies `--skat-o`.
    #[arg(long)]
    pub gene_p: bool,
    /// Largest frequency of the alleles in the store. Several values are tested separately.
    #[arg(long, value_delimiter = ',', default_value = "0.01")]
    pub max_af: Vec<f64>,
    /// Leave out alleles whose number in this annotation field is larger, as `FIELD=LIMIT`, such as
    /// `gnomADe_AF=0.001`. Alleles without a number for the gene count as rare.
    #[arg(long, value_name = "FIELD=LIMIT", value_delimiter = ',')]
    pub rare_in: Vec<String>,
    /// Leave out alleles for which a smaller part of the subjects, with `--case-control` of the cases
    /// or of the controls, has a genotype.
    #[arg(long, default_value_t = 0.9)]
    pub min_call_rate: f64,
    /// Leave out alleles for which that part differs by more between cases and controls. Such a
    /// difference comes from the sequencing and can look like an association.
    #[arg(long, default_value_t = 1.0, requires = "case_control")]
    pub max_call_rate_difference: f64,
    /// Parameters of the Beta density that weights alleles by frequency in SKAT and ACAT-V. `1,1`
    /// weights all alike.
    #[arg(long, value_delimiter = ',', num_args = 1, default_value = "1,25")]
    pub weights: Vec<f64>,
    /// Test only these genes (symbols, identifiers, `@FILE` lists, or sets of `--set-list`).
    #[arg(long, value_delimiter = ',')]
    pub genes: Vec<String>,
    /// Test only alleles on this contig.
    #[arg(long)]
    pub contig: Option<String>,
    /// Optional sequencing/assay modality filter, as for `gwas`.
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
    /// TSV output file: one line per gene, mask, largest frequency and trait, and a line `ALL` that
    /// combines those of a gene and trait.
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
    /// Use fast logistic CGF Saddlepoint Approximation (`SPA`) for binary marker calibration.
    #[arg(long, requires = "case_control")]
    pub spa: bool,
    /// Recessive / biallelic burden collapse (`hom_alt | true hemizygous | >=2 rare het alleles`;
    /// phase-set `PS` cis exclusion is not performed from `.wtl` bitplanes).
    #[arg(long, conflicts_with_all = ["export_summary", "skat_o", "gene_p", "staar_weights"])]
    pub recessive_compound_het: bool,
    /// Comma-separated numeric annotation fields for multi-annotation `STAAR-O` weighting (e.g.
    /// `CADD:phred,AlphaMissense:prob,SpliceAI`). Adds `P_STAAR_O` column.
    #[arg(long, value_delimiter = ',')]
    pub staar_weights: Vec<String>,
    /// Noncoding BED/enhancer mask linked to genes, as `NAME=FILE` (`CHROM START END GENE [SCORE]`).
    /// Can be repeated and combined with coding `--mask` options.
    #[arg(long = "mask-bed", value_name = "NAME=FILE")]
    pub mask_bed: Vec<String>,
    /// Export sparse variant score vector (`<PREFIX>.sumstats.tsv`) and regional LD covariance
    /// (`<PREFIX>.cov.tsv`) for federated `warptile meta-gene` (no sample IDs; use
    /// `--export-min-mac` to pre-collapse ultra-rare/singleton variants).
    #[arg(long, value_name = "PREFIX")]
    pub export_summary: Option<PathBuf>,
    /// Pre-collapse variants with `AC < N` into a per-gene super-marker in `(U, Phi)` before
    /// exporting summary statistics (`0` exports all variants individually).
    #[arg(long, default_value_t = 0, requires = "export_summary")]
    pub export_min_mac: u64,
    /// Opt-in `--assume-hom-ref` / `--assume-hom-ref-bed` for variant-only stores (`#70`).
    #[command(flatten)]
    pub hom_ref: crate::args_filter::AssumeHomRefArgs,
    /// Collapsing, negative-control masks, and BED interval filters (`#76`).
    #[command(flatten)]
    pub ergonomics: Box<crate::args_gene_ergonomics::GeneTestErgonomicsArgs>,
    /// Optional gene-prior weighted FDR (`wBH`) parameters (`#75`).
    #[command(flatten)]
    pub priors: GenePriorsArgs,
}

/// Pooling mode for `warptile meta-gene` (`#86.1`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, ValueEnum)]
pub enum MetaGeneModeArg {
    /// Exact variant-level score & LD covariance pooling (Burden, SKAT, SKAT-O, ACAT-V, STAAR-O).
    #[default]
    Variant,
    /// Cross-kit gene-level IVW burden meta-analysis (no cross-cohort breakpoint matching needed).
    GeneBurden,
}

/// Arguments for `warptile meta-gene` (federated rare-variant meta-analysis).
#[derive(Debug, Args)]
pub struct MetaGeneArgs {
    /// Summary prefix(es) written by `warptile gene-test --export-summary` or `BRaVa` /
    /// `MetaSTAARlite` `.sumstats.tsv` path(s). Can be repeated or comma-separated.
    #[arg(
        long,
        value_name = "PREFIX|TSV",
        value_delimiter = ',',
        required = true
    )]
    pub input: Vec<PathBuf>,
    /// Explicit companion sparse covariance `.cov.tsv` path(s) matching `--input` order. Required
    /// when not auto-discovered next to `--input` unless `--assume-independent` is set.
    #[arg(long, value_name = "COV_TSV", value_delimiter = ',')]
    pub cov: Vec<PathBuf>,
    /// Allow missing `.cov.tsv` files by assuming zero off-diagonal LD between variants.
    #[arg(long)]
    pub assume_independent: bool,
    /// Beta density parameters for meta-MAF weighting (`1,25` upweights rarer alleles).
    #[arg(long, value_delimiter = ',', num_args = 1, default_value = "1,25")]
    pub weights: Vec<f64>,
    /// Maximum pooled meta allele frequency (`AF <= max_af`).
    #[arg(long, default_value_t = 0.01)]
    pub max_af: f64,
    /// Variants with pooled `AC <= collapse_copies` are collapsed into one super-marker for SKAT,
    /// SKAT-O, and ACAT-V (`0` disables collapsing; default `1` collapses singletons only, matching
    /// `gene-test`; pass `10` for legacy biobank collapsing).
    #[arg(long, default_value_t = 1)]
    pub collapse_copies: u64,
    /// Compute multi-annotation `STAAR-O` when `ANNO_*` columns are present in summary inputs.
    #[arg(long)]
    pub staar_o: bool,
    /// Meta-analysis pooling mode: `variant` (default exact-variant score/LD pooling) or
    /// `gene-burden` (cross-kit gene-level IVW burden pooling without breakpoint matching).
    #[arg(long, value_enum, default_value_t = MetaGeneModeArg::Variant)]
    pub mode: MetaGeneModeArg,
    /// Output TSV path (`CHROM START END GENE GENE_ID MASK TRAIT COHORTS N ... P_SKATO P`).
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
}

/// Arguments for `warptile coverage` (sequencing depth of samples, for `--min-depth`).
#[derive(Debug, Args)]
pub struct CoverageArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Depth of the samples in `--sample`: `BED` of `mosdepth` (`per-base` or `quantized`),
    /// `bedGraph`, `bigWig`, or the output of `d4tools view`. Text can be compressed.
    #[arg(long, value_name = "FILE", requires = "sample")]
    pub input: Option<PathBuf>,
    /// Samples that `--input` is about: names or `id:<number>`.
    #[arg(long, value_delimiter = ',', value_name = "NAME", requires = "input")]
    pub sample: Vec<String>,
    /// Table without a header: sample, tab, file. Samples with the same file share it.
    #[arg(long, value_name = "FILE")]
    pub list: Option<PathBuf>,
    /// The files are `BED` files with the target regions of capture kits. All positions in them count
    /// as covered at every depth, and all others as not covered.
    #[arg(long)]
    pub targets: bool,
    /// Depths that `--min-depth` can ask for later. For `mosdepth --quantize` files they must be among
    /// the limits of its classes.
    #[arg(long, value_delimiter = ',', default_value = "10,20")]
    pub levels: Vec<u32>,
    /// Remove the coverage of these samples, before anything is added.
    #[arg(long, value_delimiter = ',', value_name = "NAME")]
    pub remove: Vec<String>,
    /// Write the number of bases with at least each depth per sample. `warptile samples --input`
    /// reads this table.
    #[arg(long, visible_alias = "output")]
    pub out: Option<PathBuf>,
}

fn parse_p_value(text: &str) -> Result<f64, String> {
    let value = text.parse::<f64>().ok();
    let value = value.filter(|p| *p > 0.0 && *p <= 1.0);
    value.ok_or_else(|| "a p-value is above 0 and at most 1".to_owned())
}

fn parse_gigabytes(text: &str) -> Result<f64, String> {
    match text.parse::<f64>() {
        Ok(number) if number.is_finite() && number > 0.0 => Ok(number),
        _ => Err("expected a number above 0".to_owned()),
    }
}
