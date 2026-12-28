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
    /// Look only at these children: samples or groups between commas, `@FILE` with a sample per line,
    /// or a condition on the sample table such as 'ukb and not withdrawn'. Parents need not be named.
    #[arg(long, value_name = "LIST|EXPR|@FILE", group = USES_GROUPS)]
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

/// Arguments for `warptile upd` (uniparental disomy).
#[derive(Debug, Args)]
pub struct UpdArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// The trios.
    #[command(flatten)]
    pub trios: TrioArgs,
    /// Which alleles to look at, by default all. Single bases in regions that are easy to sequence are
    /// best.
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Annotation for `--where`, see `warptile annotate`.
    #[arg(long, value_name = "NAME")]
    pub annotation: Option<String>,
    /// Lowest length in base pairs.
    #[arg(long, value_name = "BP", default_value_t = 5_000_000)]
    pub min_length: u32,
    /// Lowest number of sites that only one parent explains, such as `1/1` in the child and the mother
    /// and `0/0` in the father.
    #[arg(long, value_name = "SITES", default_value_t = 10)]
    pub min_evidence: u32,
    /// Probability that a genotype of the three persons at a site is wrong.
    #[arg(long, value_name = "PROBABILITY", default_value_t = 0.01)]
    pub error_rate: f64,
    /// Treat homozygous-reference calls with a genotype quality below `20` or `30` as missing. Defaults
    /// to the store's policy.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Treat genotypes at positions with fewer reads as missing. It must be one of the `--levels` of
    /// `warptile coverage`, which adds the depth of samples.
    #[arg(long, value_name = "READS")]
    pub min_depth: Option<u32>,
    /// TSV output file with one line per segment of a chromosome.
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
    /// TSV output file with one line per trio: sites outside of the segments, how many of them have a
    /// genotype that the child cannot have from both parents, and whether the parents are doubtful.
    #[arg(long, value_name = "FILE")]
    pub counts: Option<PathBuf>,
}

/// Arguments for `warptile heteroplasmy` (mitochondrial alleles of children and their mothers).
#[derive(Debug, Args)]
pub struct HeteroplasmyArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// The children. Only their mothers must be in the store.
    #[command(flatten)]
    pub trios: TrioArgs,
    /// Which alleles to look at, by default all.
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Annotation for `--where`, see `warptile annotate`.
    #[arg(long, value_name = "NAME")]
    pub annotation: Option<String>,
    /// List an allele if child or mother has at least this fraction of it.
    #[arg(long, value_name = "FRACTION", default_value_t = 0.01)]
    pub min_fraction: f64,
    /// TSV output file with one line per child and allele.
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
}
