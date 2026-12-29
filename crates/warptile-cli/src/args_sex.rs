//! `clap` argument definitions of `warptile sex-check`.

use std::path::PathBuf;

use clap::Args;

use crate::args::{ModalityArg, StoreAccessArgs};
use crate::args_filter::{AssumeHomRefArgs, FilterArgs, USES_GROUPS};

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
    #[arg(
        long,
        value_name = "LIST|EXPR|@FILE",
        allow_hyphen_values = true,
        group = USES_GROUPS
    )]
    pub samples: Vec<String>,
    /// Which alleles to include (`--where`, `--group`, `--define`).
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Opt-in `--assume-hom-ref` / `--assume-hom-ref-bed` for variant-only stores (`#70`).
    #[command(flatten)]
    pub hom_ref: AssumeHomRefArgs,
    /// Annotation layer name used when `--where` refers to annotation fields (default: `default`).
    #[arg(long, value_name = "NAME")]
    pub annotation: Option<String>,
    /// Restrict chrX/chrY sites to 0-based BED target intervals (e.g., exome capture targets).
    #[arg(long, value_name = "FILE", visible_alias = "regions")]
    pub bed: Option<PathBuf>,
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
