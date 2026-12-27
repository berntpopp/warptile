//! `clap` argument definitions for analytics subcommands (`prs` and `gwas`).

use std::path::PathBuf;

use clap::{Args, ValueEnum};

use crate::args::{ModalityArg, StoreAccessArgs};
use crate::args_filter::FilterArgs;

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
    /// Optional sequencing/assay modality filter (omit to use, at each locus, the highest-precedence modality
    /// that called it).
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
    /// Count missing genotypes as zero copies. By default they count as the mean dosage of the
    /// subjects that have a genotype.
    #[arg(long)]
    pub no_mean_imputation: bool,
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
}

/// Layout of the result table of `warptile gwas`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum GwasFormatArg {
    /// One line per allele and trait with all results.
    Tsv,
    /// `GWAS-SSF` of the GWAS catalog.
    GwasSsf,
}

/// Arguments for `warptile gwas` (regression of each trait on each allele).
#[derive(Debug, Args)]
pub struct GwasArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Traits and covariates.
    #[command(flatten)]
    pub traits: TraitArgs,
    /// Never approximate Firth's test of case-control traits.
    ///
    /// With fewer than 10 cases or controls per predictor and at least 1,000 samples, covariate effects
    /// are otherwise fixed where the p-value is at least 0.1. `TEST` is then `FIRTH_APPROX`.
    /// `--format gwas-ssf` implies this option, because it has no such column.
    #[arg(long, requires = "case_control")]
    pub exact_firth: bool,
    /// Account for a prediction of the trait from the common alleles of all other autosomes than that
    /// of the tested allele (LOCO), as REGENIE does.
    ///
    /// This removes the inflation that many small effects, ancestry and distant relatives cause, and
    /// finds more alleles for heritable traits. It needs sites of the whole genome and a few hundred
    /// people or more. A quantitative trait is tested less its prediction, which `XTY` is then about;
    /// for a case-control trait, the prediction is a covariate. Can be combined with `--related`.
    #[arg(long)]
    pub loco: bool,
    /// Most sites for `--loco`; 0 means all. If more have a frequency of the rarer allele of 1 % and a
    /// call rate of 95 %, they are thinned out evenly.
    #[arg(
        long,
        value_name = "SITES",
        default_value_t = 100_000,
        requires = "loco"
    )]
    pub loco_sites: usize,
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
    /// Layout of `--out`: all results, or `GWAS-SSF`, the format of the GWAS catalog, for one trait.
    /// It has the alleles with an effect, which is the log odds ratio with `--case-control`.
    #[arg(long, value_enum, default_value_t = GwasFormatArg::Tsv)]
    pub format: GwasFormatArg,
    /// Optional TSV output file path: one line per allele and trait with N, AC, AN, BETA, SE,
    /// `T_STAT` and P (1-based `POS`), and with `--case-control` the counts of each group.
    #[arg(long, visible_alias = "output")]
    pub out: Option<PathBuf>,
}

/// Arguments for `warptile gene-test` (tests of all rare alleles of a gene together).
#[derive(Debug, Args)]
pub struct GeneTestArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Traits and covariates.
    #[command(flatten)]
    pub traits: TraitArgs,
    /// Which alleles to test. The expression is evaluated for each gene, and an allele is tested only
    /// with the genes for which it holds. Without `--mask`, all of these are one mask, `where`.
    #[command(flatten)]
    pub filter: FilterArgs,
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
    /// Test only these genes (symbols or identifiers).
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
}

/// Arguments for `warptile samples` (attributes of samples, for use as traits and covariates).
#[derive(Debug, Args)]
pub struct SamplesArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Table to add: a header, then one row per sample, with the sample name (or `id:<number>`)
    /// first. Columns are free, such as `status`, `batch`, `kit` or `mean_depth`. Values replace
    /// those stored before; `NA`, `.` and empty cells remove them. Other samples and columns stay.
    #[arg(long, value_name = "FILE")]
    pub input: Option<PathBuf>,
    /// Remove these columns, before `--input` is read.
    #[arg(long, value_delimiter = ',', value_name = "NAME")]
    pub remove: Vec<String>,
    /// Write the sample table with name, subject and sex of every sample.
    #[arg(long, visible_alias = "output")]
    pub out: Option<PathBuf>,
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
