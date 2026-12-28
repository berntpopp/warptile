//! `clap` argument definitions of `warptile compound-het`.

use std::path::PathBuf;

use clap::Args;

use crate::args::StoreAccessArgs;
use crate::args_filter::{FilterArgs, USES_GROUPS};

/// Arguments for `warptile compound-het` (persons without an intact copy of a gene).
#[derive(Debug, Args)]
pub struct CompoundHetArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Which alleles count, which is needed. The expression is evaluated for each gene, and an
    /// allele counts only for the genes for which it holds.
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Annotation with the genes and effects, see `warptile annotate --input`.
    #[arg(long, value_name = "NAME", default_value = "default")]
    pub annotation: String,
    /// Parents of the samples (`PED` or `FAM`: family, sample, father, mother). Without it they come
    /// from the columns `father` and `mother` of the sample table, see `warptile samples`.
    #[arg(long, value_name = "FILE")]
    pub pedigree: Option<PathBuf>,
    /// Look only for these persons: samples or groups between commas, `@FILE` with a sample per line,
    /// or a condition on the sample table such as 'ukb and not withdrawn'. Parents need not be named.
    #[arg(long, value_name = "LIST|EXPR|@FILE", group = USES_GROUPS)]
    pub samples: Vec<String>,
    /// Treat genotypes with a lower quality as missing, also those without the allele in parents.
    /// Callers can write `0/0` where no read covers the site, which would prove a wrong origin.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Also report pairs that are on the same copy, and persons who have only such pairs.
    #[arg(long)]
    pub cis: bool,
    /// TSV output file: one line per person and gene. The class is `hom`, `hemi`, `trans` (compound
    /// heterozygous, proven), or `possible`: two heterozygous alleles of which nothing tells whether
    /// they are on different copies, which other programs report as assumed compound heterozygous.
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
    /// TSV output file with one line per pair of heterozygous alleles. A person with 1,000 alleles
    /// in a gene has 499,500 pairs.
    #[arg(long, value_name = "FILE")]
    pub pairs: Option<PathBuf>,
    /// TSV output file with one line per gene: the number of persons of each class.
    #[arg(long, value_name = "FILE")]
    pub genes: Option<PathBuf>,
    /// Groups that `--genes` counts apart, such as `cases,controls`.
    #[arg(
        long,
        value_name = "NAME",
        value_delimiter = ',',
        default_value = "everyone",
        requires = "genes"
    )]
    pub by: Vec<String>,
}
