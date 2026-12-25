//! `clap` argument definitions for analytics subcommands (`prs` and `gwas`).

use std::path::PathBuf;

use clap::Args;

use crate::args::{ModalityArg, StoreAccessArgs};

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

/// Arguments for `warptile gwas` (regression of each trait on each allele).
#[derive(Debug, Args)]
pub struct GwasArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Path to phenotype TSV (`SAMPLE\t<pheno1>[\t<pheno2>...]`).
    ///
    /// Samples are matched by name; write `id:<number>` to select a subject by its numeric
    /// identifier. `NA`, `nan`, `.` and empty cells are missing, as are samples without a row.
    #[arg(long)]
    pub phenotypes: PathBuf,
    /// Treat the phenotypes as case-control traits: 1 for cases and 0 for controls, or 2 and 1 as
    /// in PLINK files.
    ///
    /// Every allele gets a logistic score test. If its p-value is below 0.05, it is replaced by
    /// Firth's penalised likelihood ratio test, which stays reliable with few cases or rare alleles.
    #[arg(long)]
    pub case_control: bool,
    /// Treat homozygous-reference calls with a genotype quality below `20` or `30` as missing.
    /// Callers can write such calls where no read covers the site. Defaults to the store's policy.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Covariate TSV (`SAMPLE\t<covariate1>[\t<covariate2>...]`) to adjust for, with the sample and
    /// missing-value rules of `--phenotypes`.
    ///
    /// Subjects with a missing covariate are excluded. Values must be numeric. Statistics equal
    /// `plink2 --glm hide-covar` for quantitative traits.
    #[arg(long)]
    pub covariates: Option<PathBuf>,
    /// Comma-separated covariate columns to use (default: all).
    #[arg(long, value_delimiter = ',', requires = "covariates")]
    pub covar_names: Option<Vec<String>>,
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
    /// Optional TSV output file path: one line per allele and trait with N, AC, AN, BETA, SE,
    /// `T_STAT` and P (1-based `POS`), and with `--case-control` the counts of each group.
    #[arg(long, visible_alias = "output")]
    pub out: Option<PathBuf>,
}
