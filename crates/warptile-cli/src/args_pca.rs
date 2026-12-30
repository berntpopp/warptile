//! `clap` argument definitions of `warptile ld` and `warptile pca`.

use std::path::PathBuf;

use clap::{Args, ValueEnum};

use crate::args::{ModalityArg, StoreAccessArgs};
use crate::args_filter::{FilterArgs, USES_GROUPS};

/// People and positions of an analysis of common alleles.
#[derive(Debug, Args)]
pub struct CommonSiteArgs {
    /// Use only the genotypes of the samples named in this file, one per line, such as those of
    /// `warptile relatedness --unrelated`.
    #[arg(long, value_name = "FILE")]
    pub keep: Option<PathBuf>,
    /// Look only at these samples: samples or groups between commas, `@FILE` with a sample per line,
    /// or a condition on the sample table such as 'ukb and not withdrawn'. With `--keep`, a sample
    /// needs both. `pca` also leaves the others out of its table, where it places all others of
    /// `--keep`.
    #[arg(
        long,
        value_name = "LIST|EXPR|@FILE",
        allow_hyphen_values = true,
        group = USES_GROUPS
    )]
    pub samples: Vec<String>,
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
    #[arg(long, visible_alias = "min-af", default_value_t = 0.01)]
    pub min_maf: f64,
    /// Use positions where at least this part of the samples has a genotype.
    #[arg(long, default_value_t = 0.95)]
    pub min_call_rate: f64,
    /// Treat homozygous-reference genotypes with a quality below this value as missing, as for `gwas`.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Treat genotypes at positions with fewer reads (`.wcov` coverage track) as missing.
    #[arg(long, value_name = "READS")]
    pub min_depth: Option<u32>,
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

/// Output format for `warptile ld --export-matrix`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum LdMatrixFormatArg {
    /// Tab-separated annotated upper-triangle table (`IDX_A ... R R2 N_OBS`).
    Tsv,
    /// Compact 0-based coordinate triplets (`ROW COL R R2 N_OBS`).
    Coo,
    /// Matrix Market (`%%MatrixMarket matrix coordinate real symmetric`) 1-based format.
    Mtx,
    /// Uncompressed ZIP archive of `NumPy` `.npy` arrays (`scipy.sparse.load_npz` compatible).
    Npz,
}

/// Options for sparse upper-triangle LD matrix export (`warptile ld --export-matrix`).
#[derive(Debug, Args)]
#[command(next_help_heading = "Sparse LD Matrix Export")]
pub struct LdMatrixArgs {
    /// Export a sparse upper-triangle diploid LD correlation matrix (`r`, `r^2`, `n_obs`) to this
    /// file (format inferred from `.tsv`/`.coo`/`.mtx`/`.npz` or set via `--matrix-format`).
    #[arg(
        long,
        visible_alias = "matrix",
        value_name = "FILE",
        conflicts_with = "clump"
    )]
    pub export_matrix: Option<PathBuf>,
    /// Output format for `--export-matrix` (`tsv`, `coo`, `mtx`, or `npz`).
    #[arg(long, value_enum, requires = "export_matrix")]
    pub matrix_format: Option<LdMatrixFormatArg>,
    /// Maximum physical distance (in kilobases) between variant pairs in `--export-matrix`.
    #[arg(long, default_value_t = 1000.0, requires = "export_matrix")]
    pub matrix_window_kb: f64,
    /// Minimum squared correlation `r^2` emitted by `--export-matrix` (`0.0` exports all pairs).
    #[arg(long, default_value_t = 0.01, requires = "export_matrix")]
    pub matrix_min_r2: f64,
    /// Include unit diagonal entries `(i, i, 1.0)` in `mtx` and `npz` exports.
    #[arg(long, default_value_t = false, requires = "export_matrix")]
    pub include_diagonal: bool,
}

#[expect(
    clippy::unnecessary_wraps,
    reason = "clap value_parser requires Result return type"
)]
fn parse_optional_out_path(raw: &str) -> Result<PathBuf, std::convert::Infallible> {
    Ok(PathBuf::from(raw))
}

/// Arguments for `warptile ld` (nearly independent alleles).
#[derive(Debug, Args)]
pub struct LdArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Table of the alleles that are kept, with `CHROM`, `POS`, `REF` and `ALT`, for `warptile pca
    /// --alleles`. Optional when `--export-matrix` is supplied.
    #[arg(
        long,
        visible_alias = "output",
        default_value = "",
        hide_default_value = true,
        value_parser = parse_optional_out_path
    )]
    pub out: PathBuf,
    /// People, and which alleles are independent.
    #[command(flatten)]
    pub sites: CommonSiteArgs,
    /// Groups of associated alleles.
    #[command(flatten)]
    pub clumping: ClumpArgs,
    /// Sparse upper-triangle LD matrix export options.
    #[command(flatten)]
    pub matrix: LdMatrixArgs,
    /// Which alleles to look at. Useful to leave out regions with long haplotypes.
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Optional contig name filter (e.g., `chr1`). Only autosomes are used.
    #[arg(long)]
    pub contig: Option<String>,
}

/// Arguments for `warptile pca` (principal components of ancestry).
#[derive(Debug, Args)]
pub struct PcaArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Table with a line for each sample and a column for each component (`PC1`, ...), for
    /// `--covariates` of `gwas` and `gene-test`.
    ///
    /// The components are calculated from the samples of `--keep`, or else from all. All other samples of
    /// the store, or of `--samples`, are placed among them (projected).
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
    /// Number of components.
    #[arg(long, default_value_t = 10, conflicts_with = "project")]
    pub components: usize,
    /// People, and which alleles are used if there is no `--alleles`.
    #[command(flatten)]
    pub sites: CommonSiteArgs,
    /// Use the alleles in this file, as `warptile ld` writes it, whatever their frequency is.
    #[arg(long, value_name = "FILE", conflicts_with = "project")]
    pub alleles: Option<PathBuf>,
    /// Largest accepted error of a component: how far its product with the relationship matrix is
    /// from a multiple of itself, relative to its eigenvalue.
    #[arg(long, default_value_t = 1e-4, conflicts_with = "project")]
    pub tolerance: f64,
    /// Keep genotypes in up to this many MiB of memory instead of reading them again in each pass.
    ///
    /// They take 3 bits for a sample and an allele, so that small cohorts need less. No more than a
    /// quarter of the free memory is used, and what does not fit is read again. The result is the same.
    #[arg(
        long,
        value_name = "MIB",
        default_value_t = 1024,
        conflicts_with = "project"
    )]
    pub keep_genotypes: u32,
    /// Also write what each allele adds to the components, for `--project` with another store.
    #[arg(long, value_name = "FILE", conflicts_with = "project")]
    pub loadings: Option<PathBuf>,
    /// Table with one or more labels of the samples, such as `sample`, `ancestry` and `population`, the
    /// widest group first. The places and labels of the samples that have all of them are written to
    /// `--loadings`, which is then a reference for `warptile ancestry`.
    #[arg(long, value_name = "FILE", requires = "loadings")]
    pub labels: Option<PathBuf>,
    /// Calculate no components. Place the samples, of `--keep` if it is there, among the components of
    /// these `--loadings`.
    #[arg(long, value_name = "FILE")]
    pub project: Option<PathBuf>,
    /// Do not correct projected samples, which then lie too close to 0.
    #[arg(long)]
    pub uncorrected: bool,
    /// Use Online Augmentation, Decomposition, and Procrustes (OADP) projection to eliminate
    /// high-dimensional PCA shrinkage bias when projecting target samples onto `--project`.
    #[arg(
        long,
        default_value_t = false,
        requires = "project",
        conflicts_with = "uncorrected"
    )]
    pub oadp: bool,
    /// Restrict PCA to alleles matching this filter expression (e.g. `pass` or `in_bed(targets)`),
    /// mirroring `warptile ld --where`. Also accepts `--group`, `--define`, and `--definitions`.
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Restrict PCA to variants overlapping these comma-separated 1-based regions (`chr`, `chr:pos`,
    /// or `chr:start-end`).
    #[arg(
        long = "regions",
        visible_alias = "region",
        value_delimiter = ',',
        conflicts_with = "project"
    )]
    pub regions: Vec<String>,
    /// Restrict PCA to variants overlapping this `BED` file (plain or `.gz`) or stored region set.
    #[arg(long, value_name = "BED|NAME", conflicts_with = "project")]
    pub bed: Option<String>,
    /// Exclude variants overlapping this `BED` file (plain or `.gz`) or stored region set.
    #[arg(long, value_name = "BED|NAME", conflicts_with = "project")]
    pub exclude_bed: Option<String>,
    /// Include unplaced/decoy contigs (`GL*`, `KI*`, `chrUn_*`, `*_random`, `*_alt`) instead of
    /// restricting default PCA to primary autosomes (`1..=22`).
    #[arg(long, default_value_t = false, conflicts_with = "project")]
    pub all_contigs: bool,
    /// Opt-in `--assume-hom-ref` / `--assume-hom-ref-bed` for variant-only stores (`#70`).
    #[command(flatten)]
    pub hom_ref: crate::args_filter::AssumeHomRefArgs,
}
