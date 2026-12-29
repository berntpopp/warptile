//! `clap` arguments for `warptile sql` (Apache `DataFusion` SQL engine, `#31`).

use std::path::PathBuf;

use clap::{Args, ValueEnum};

use crate::args::StoreAccessArgs;

/// Output serialization format for `warptile sql`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum SqlFormatArg {
    /// Tab-separated values with header row.
    Tsv,
    /// Structured JSON rows + pushdown telemetry.
    Json,
    /// Binary Apache Parquet (Zstd-compressed).
    Parquet,
    /// Binary Apache Arrow IPC (Feather v2).
    ArrowIpc,
}

/// Arguments for `warptile sql`.
#[derive(Debug, Args)]
pub struct SqlArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// SQL query to execute against logical tables `variants`, `annotations`, `subjects`, and
    /// `genotypes` (e.g. `SELECT contig, pos_1based, ac, af FROM variants WHERE contig = 'chr1'`).
    pub query: String,
    /// Output format (`tsv`, `json`, `parquet`, `arrow-ipc`).
    #[arg(long, value_enum, default_value_t = SqlFormatArg::Tsv)]
    pub format: SqlFormatArg,
    /// Optional output path (writes TSV/JSON to stdout when omitted; required for binary
    /// `parquet` and `arrow-ipc`).
    #[arg(long, visible_alias = "output")]
    pub out: Option<PathBuf>,
}
