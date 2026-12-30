//! `clap` argument definitions for single-pass `warptile qc` (Issue #28).

use std::path::PathBuf;

use clap::{Args, ValueEnum};

use crate::args::{ModalityArg, StoreAccessArgs};
use crate::args_filter::{FilterArgs, USES_GROUPS};

/// Output format for `warptile qc`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum QcFormatArg {
    /// Tab-separated per-sample QC table.
    Tsv,
    /// Structured JSON QC report.
    Json,
}

/// Arguments for single-pass `warptile qc` (sample call rate, missingness, `Ti/Tv`, `Het/Hom`,
/// inbreeding `F`, sex-check summary, kinship summary, `F_ROH`, ancestry summary, per-site `GENO`
/// & HWE, and optional per-trio Mendelian error rates).
#[derive(Debug, Args)]
pub struct QcArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Output format (`tsv` or `json`).
    #[arg(long, value_enum, default_value_t = QcFormatArg::Tsv)]
    pub format: QcFormatArg,
    /// Output path for the primary QC report (writes to stdout when omitted or `-`).
    #[arg(long, visible_alias = "output", value_name = "FILE")]
    pub out: Option<PathBuf>,
    /// Optional output TSV file for per-site QC (`CHROM POS REF ALT AC AN AF CALL_RATE GENO HWE_MID_P INBREEDING_F`).
    #[arg(long, value_name = "FILE")]
    pub site_out: Option<PathBuf>,
    /// Optional output TSV file for per-trio Mendelian error rates (requires `--pedigree`).
    #[arg(long, value_name = "FILE", requires = "pedigree")]
    pub trio_out: Option<PathBuf>,
    /// Restrict QC to these samples: names/groups between commas, `@FILE`, or sample-table expression.
    #[arg(long, value_name = "LIST|EXPR|@FILE", group = USES_GROUPS)]
    pub samples: Vec<String>,
    /// Filter expression (`--where`) and named sample groups (`--group`) / definitions.
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Restrict QC to variants overlapping these comma-separated 1-based regions (`chr`, `chr:pos`,
    /// or `chr:start-end`).
    #[arg(long = "regions", visible_alias = "region", value_delimiter = ',')]
    pub regions: Vec<String>,
    /// Restrict QC to variants overlapping this `BED` file (plain or `.gz`) or stored region set.
    #[arg(long, value_name = "BED|NAME")]
    pub bed: Option<String>,
    /// Exclude variants overlapping this `BED` file (plain or `.gz`) or stored region set.
    #[arg(long, value_name = "BED|NAME")]
    pub exclude_bed: Option<String>,
    /// Stratify QC by a sample-table column (e.g. `cohort`, `batch`), emitting per-group
    /// summaries and exact Fisher differential-missingness p-values per site.
    #[arg(long, value_name = "COLUMN")]
    pub group_by: Option<String>,
    /// Include unplaced/decoy contigs (`GL*`, `KI*`, `chrUn_*`, `*_random`, `*_alt`) in autosomal
    /// QC metrics instead of restricting autosomal QC to primary autosomes (`1..=22`).
    #[arg(long, default_value_t = false)]
    pub all_contigs: bool,
    /// Optional `FAM`/`PED` pedigree file for inline trio Mendelian error checking.
    #[arg(long, value_name = "FILE")]
    pub pedigree: Option<PathBuf>,
    /// Optional PCA reference loadings file (`warptile pca --loadings --labels`) for inline OADP
    /// ancestry assignment summary.
    #[arg(long, value_name = "FILE")]
    pub ancestry_reference: Option<PathBuf>,
    /// Compute inline pairwise KING-robust kinship summary (default on for cohorts <= 4,096).
    #[arg(long, default_value_t = true, action = clap::ArgAction::Set)]
    pub kinship: bool,
    /// Kinship `phi` threshold for counting relatives (default `0.0884`, 2nd-degree).
    #[arg(long, default_value_t = 0.0884)]
    pub kinship_threshold: f64,
    /// Minimum ROH segment length in kilobases for inline `F_ROH` (default `500` kb).
    #[arg(long, default_value_t = 500)]
    pub roh_min_kb: u32,
    /// Minimum homozygous marker count for inline `F_ROH` segments (default `20`).
    #[arg(long, default_value_t = 20)]
    pub roh_min_sites: u32,
    /// Maximum inter-marker gap in kilobases before breaking an inline ROH segment (default `1000` kb).
    #[arg(long, default_value_t = 1000)]
    pub roh_max_gap_kb: u32,
    /// Treat homozygous-reference genotypes with a quality below this value as missing.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Treat genotypes at positions with fewer reads (`.wcov` coverage track) as missing.
    #[arg(long, value_name = "READS")]
    pub min_depth: Option<u32>,
    /// Optional sequencing/assay modality filter.
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
}
