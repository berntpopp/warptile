//! `clap` argument definitions of `warptile ld` and `warptile pca`.

use std::path::PathBuf;

use clap::Args;

use crate::args::{ModalityArg, StoreAccessArgs};
use crate::args_filter::FilterArgs;

/// People and positions of an analysis of common alleles.
#[derive(Debug, Args)]
pub struct CommonSiteArgs {
    /// Use only the genotypes of the samples named in this file, one per line, such as those of
    /// `warptile relatedness --unrelated`.
    #[arg(long, value_name = "FILE")]
    pub keep: Option<PathBuf>,
    /// Which alleles count as nearly independent, as `plink2 --indep-pairwise`: the window, as a
    /// distance (`1000kb`) or a number of positions, by how many positions it moves (1 with a
    /// distance), and the largest squared correlation of two alleles in a window.
    ///
    /// Of two alleles above it, the one with the lower minor allele frequency is left out.
    #[arg(
        long,
        num_args = 3,
        value_names = ["WINDOW", "STEP", "R2"],
        default_values = ["1000kb", "1", "0.1"]
    )]
    pub indep_pairwise: Vec<String>,
    /// Use positions where the rarer allele has at least this frequency.
    #[arg(long, default_value_t = 0.01)]
    pub min_maf: f64,
    /// Use positions where at least this part of the samples has a genotype.
    #[arg(long, default_value_t = 0.95)]
    pub min_call_rate: f64,
    /// Treat homozygous-reference genotypes with a quality below this value as missing, as for `gwas`.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Optional sequencing/assay modality filter, as for `gwas`.
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
}

/// Options of grouping associated alleles.
#[derive(Debug, Args)]
#[command(next_help_heading = "Clumping")]
pub struct ClumpArgs {
    /// Instead, group the associated alleles of this table of `warptile gwas`, as `plink2 --clump --clump-unphased`: each of the smallest p-values with the correlated alleles
    /// around it. `--out` then has a line for each group.
    #[arg(
        long,
        value_name = "TABLE",
        conflicts_with_all = ["indep_pairwise", "min_maf", "min_call_rate", "expression"]
    )]
    pub clump: Option<PathBuf>,
    /// Trait, if the table has several.
    #[arg(long = "trait", value_name = "NAME", requires = "clump")]
    pub trait_name: Option<String>,
    /// Largest p-value of the allele that a group is named after.
    #[arg(long, default_value_t = 1e-4, requires = "clump")]
    pub clump_p1: f64,
    /// Largest p-value of the others.
    #[arg(long, default_value_t = 0.01, requires = "clump")]
    pub clump_p2: f64,
    /// The squared correlation of the others with it is above this.
    #[arg(long, default_value_t = 0.5, requires = "clump")]
    pub clump_r2: f64,
    /// They are closer to it than this, in 1000 base pairs.
    #[arg(long, default_value_t = 250.0, requires = "clump")]
    pub clump_kb: f64,
}

/// Arguments for `warptile ld` (nearly independent alleles).
#[derive(Debug, Args)]
pub struct LdArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Table of the alleles that are kept, with `CHROM`, `POS`, `REF` and `ALT`, for `warptile pca
    /// --alleles`.
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
    /// People, and which alleles are independent.
    #[command(flatten)]
    pub sites: CommonSiteArgs,
    /// Groups of associated alleles.
    #[command(flatten)]
    pub clumping: ClumpArgs,
    /// Which alleles to look at. Useful to leave out regions with long haplotypes.
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Optional contig name filter (e.g., `chr1`). Only autosomes are used.
    #[arg(long)]
    pub contig: Option<String>,
}
