//! `clap` argument definitions of `warptile roh`.

use std::path::PathBuf;

use clap::Args;

use crate::args::StoreAccessArgs;
use crate::args_filter::{FilterArgs, USES_GROUPS};

/// Arguments for `warptile roh` (runs of homozygosity).
#[derive(Debug, Args)]
pub struct RohArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Look only at these persons: samples or groups between commas, `@FILE` with a sample per line,
    /// or a condition on the sample table such as 'ukb and not withdrawn'. Allele frequencies are still
    /// those of the whole store.
    #[arg(long, value_name = "LIST|EXPR|@FILE", group = USES_GROUPS)]
    pub samples: Vec<String>,
    /// Which alleles to look at, by default all. Common single bases such as `type == snv and af >=
    /// 0.05` are enough for long runs.
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Annotation for `--where`, see `warptile annotate`.
    #[arg(long, value_name = "NAME")]
    pub annotation: Option<String>,
    /// Lowest length of a run in base pairs.
    #[arg(long, value_name = "BP", default_value_t = 1_000_000)]
    pub min_length: u32,
    /// Lowest number of sites of a run.
    #[arg(long, value_name = "SITES", default_value_t = 10)]
    pub min_sites: usize,
    /// End runs where a person has no genotype for more base pairs, as at centromeres.
    #[arg(long, value_name = "BP", default_value_t = 3_000_000)]
    pub max_gap: u32,
    /// Leave out positions where all alleles but the most frequent one are rarer in the store.
    #[arg(long, value_name = "FREQUENCY", default_value_t = 0.01)]
    pub min_af: f64,
    /// Use this frequency for the alternate alleles, for stores with few persons. Choose common alleles
    /// with `--where` then.
    #[arg(long, value_name = "FREQUENCY")]
    pub fixed_af: Option<f64>,
    /// Probability of a wrong genotype.
    #[arg(long, value_name = "PROBABILITY", default_value_t = 0.002)]
    pub error_rate: f64,
    /// Treat homozygous-reference calls with a genotype quality below `20` or `30` as missing. Defaults
    /// to the store's policy.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Treat genotypes at positions with fewer reads as missing. It must be one of the `--levels` of
    /// `warptile coverage`, which adds the depth of samples.
    #[arg(long, value_name = "READS")]
    pub min_depth: Option<u32>,
    /// TSV output file with one line per run.
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
    /// TSV output file with one line per person: number, total and largest length of the runs, and the
    /// total on the autosomes alone.
    #[arg(long, value_name = "FILE")]
    pub totals: Option<PathBuf>,
}
