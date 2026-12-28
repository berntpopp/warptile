//! `clap` argument definitions of the commands for children and their parents.

use std::path::PathBuf;

use clap::Args;

use crate::args::StoreAccessArgs;
use crate::args_filter::{FilterArgs, USES_GROUPS};

/// Which trios to look at.
#[derive(Debug, Args)]
pub struct TrioArgs {
    /// Parents of the samples (`PED` or `FAM`: family, sample, father, mother). Without it they come
    /// from the columns `father` and `mother` of the sample table, see `warptile samples`.
    #[arg(long, value_name = "FILE")]
    pub pedigree: Option<PathBuf>,
    /// Look only at these children: samples, or the groups `cases`, `controls` and those of
    /// `--group`. Parents need not be named.
    #[arg(long, value_name = "NAME", value_delimiter = ',', group = USES_GROUPS)]
    pub samples: Vec<String>,
}

/// Arguments for `warptile de-novo` (alleles that a child has and the parents do not).
#[derive(Debug, Args)]
pub struct DeNovoArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// The trios.
    #[command(flatten)]
    pub trios: TrioArgs,
    /// Which alleles to look at, by default all.
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Annotation for `--where` and the column `GENES`, see `warptile annotate`.
    #[arg(long, value_name = "NAME")]
    pub annotation: Option<String>,
    /// Lowest genotype quality of the child. A missing `GQ` passes, as do missing `DP` and `AD` below.
    #[arg(long, value_name = "GQ", default_value_t = 20)]
    pub child_gq: u8,
    /// Lowest read depth (`DP`) of the child.
    #[arg(long, value_name = "READS", default_value_t = 10)]
    pub child_dp: u32,
    /// Lowest part of the reads (`AD` / `DP`) that has the allele in the child. Does not apply to the
    /// mitochondrial genome, where a small part is heteroplasmy.
    #[arg(long, value_name = "FRACTION", default_value_t = 0.25)]
    pub child_ab: f64,
    /// Lowest genotype quality of the parents: poorer genotypes count as not called. Callers can write
    /// `0/0` where no read covers the site. The default is 20, or 0 in a store with the profile
    /// `locus-gt`, which keeps no qualities.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub parent_gq: Option<String>,
    /// Lowest read depth (`DP`) of the parents, where the store knows it. `--min-depth` is stricter.
    #[arg(long, value_name = "READS", default_value_t = 10)]
    pub parent_dp: u32,
    /// Most reads of the allele that a parent may have by error. With more, the class is
    /// `possible_mosaic` instead of `new`.
    #[arg(long, value_name = "READS", default_value_t = 1)]
    pub parent_reads: u32,
    /// Treat genotypes of all persons at positions with fewer reads as missing. It must be one of the
    /// `--levels` of `warptile coverage`, which adds the depth of samples.
    #[arg(long, value_name = "READS")]
    pub min_depth: Option<u32>,
    /// TSV output file with one line per child and allele. The class is `new`, `possible_mosaic` (a
    /// parent without the allele in the genotype has reads of it), or `reads_unknown` (the store does
    /// not know the reads of a parent).
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
    /// TSV output file with one line per trio: how many alleles have each class, and how many were left
    /// out and why.
    #[arg(long, value_name = "FILE")]
    pub counts: Option<PathBuf>,
}
