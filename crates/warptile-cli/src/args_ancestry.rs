//! Arguments of `warptile ancestry`.

use std::path::PathBuf;

use clap::{Args, ValueEnum};

use crate::args::{ModalityArg, StoreAccessArgs};

/// Assay density profile for `warptile ancestry` sparse-site admixed guarding.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum AncestryAssayArg {
    /// Whole-genome sequencing defaults.
    Wgs,
    /// Whole-exome sequencing (~5–20% of reference sites): enables uninflated typicality & separation guard.
    Exome,
    /// Sparse SNP genotyping array (~1–5% of reference sites): enables strict separation guard against admixed false calls.
    Array,
}

/// Arguments for `warptile ancestry` (genetic similarity to reference groups).
///
/// For each sample, this is the probability of each reference group, provided that the sample belongs to
/// one of them. It says to which reference people a genome is most similar. It is not the ethnicity,
/// nationality or identity of a person, and must not be reported as such. People between the groups or
/// outside of all of them, such as many with ancestors from several continents, are `unassigned`.
#[derive(Debug, Args)]
pub struct AncestryArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Reference people and loadings, as `scripts/ancestry/build_reference.sh` builds them from the 1000
    /// Genomes Project, or `warptile pca --loadings --labels` from any store.
    #[arg(long, value_name = "FILE")]
    pub reference: PathBuf,
    /// Table with a line for each sample.
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
    /// Also store the assigned group in this column of the sample table, for `--where`, `--samples` and
    /// covariates. The value is `unassigned` for samples without a group.
    #[arg(long, value_name = "COLUMN")]
    pub save: Option<String>,
    /// Only the samples named in this file, one per line.
    #[arg(long, value_name = "FILE")]
    pub keep: Option<PathBuf>,
    /// Smallest probability of an assigned group.
    #[arg(long, default_value_t = 0.9)]
    pub min_probability: f64,
    /// Leave a sample unassigned if fewer than this share of the people of the nearest population would
    /// lie as far from its middle.
    #[arg(long, default_value_t = 0.001)]
    pub min_typical: f64,
    /// Use this many components instead of those that separate the reference groups.
    #[arg(long)]
    pub components: Option<usize>,
    /// Read genotypes from this modality only.
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
    /// Treat homozygous-reference genotypes with a quality below this value as missing, as for `gwas`.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Use two-stage hierarchical sub-population calibration (tempers overconfident probabilities
    /// between neighbouring populations such as GBR/CEU or ITU/STU).
    #[arg(long, default_value_t = false)]
    pub hierarchical: bool,
    /// Assay density profile (`wgs`, `exome`, or `array`) enabling sparse-site admixed guarding.
    #[arg(long, value_enum, default_value_t = AncestryAssayArg::Wgs)]
    pub assay: AncestryAssayArg,
    /// Minimum number of genotyped reference sites required per sample (`0` uses the 1% default).
    #[arg(long, default_value_t = 0)]
    pub min_sites: usize,
    /// Use Online Augmentation, Decomposition, and Procrustes (OADP) reference projection to
    /// eliminate high-dimensional PCA shrinkage bias.
    #[arg(long, default_value_t = false)]
    pub oadp: bool,
}
