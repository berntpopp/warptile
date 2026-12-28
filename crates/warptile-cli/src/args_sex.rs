//! `clap` argument definitions of `warptile sex-check`.

use std::path::PathBuf;

use clap::Args;

use crate::args::{ModalityArg, StoreAccessArgs};

/// Arguments for `warptile sex-check` (sex of the samples from genotypes and depth).
#[derive(Debug, Args)]
pub struct SexCheckArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Table with the estimate, the evidence and the stated sex of every sample.
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
    /// Look only at these samples, as if the store had no others: samples or groups between commas,
    /// `@FILE` with a sample per line, or a condition on the sample table such as 'ukb and not
    /// withdrawn'. Allele frequencies come from them, so do not choose only a few.
    #[arg(long, value_name = "LIST|EXPR|@FILE", allow_hyphen_values = true)]
    pub samples: Vec<String>,
    /// Names a group for `--samples` by a condition on the sample table, as in 'old=age >= 60'. Can be
    /// repeated.
    #[arg(long, value_name = "NAME=EXPR", requires = "samples")]
    pub group: Vec<String>,
    /// Compare with the sex in this file (`PED` or `FAM`, fifth column: 1 male, 2 female) instead of
    /// the one given when the samples were loaded.
    #[arg(long, value_name = "FILE")]
    pub pedigree: Option<PathBuf>,
    /// Use only genotypes and coverage files, not the read depths (`DP`) of the genotypes. Reading
    /// those takes some seconds for each whole genome.
    #[arg(long)]
    pub no_genotype_depth: bool,
    /// Treat homozygous-reference genotypes with a quality below this value as missing, as for `gwas`.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Treat genotypes at positions with fewer reads as missing, as for `gwas`.
    #[arg(long, value_name = "READS")]
    pub min_depth: Option<u32>,
    /// Optional sequencing/assay modality filter, as for `gwas`.
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
}
