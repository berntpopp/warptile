//! `clap` argument definitions for `warptile stats`.

use std::path::PathBuf;

use clap::{Args, ValueEnum};
use warptile_analytics::{StatsZygosity, VariantAlleleClass};

use crate::args::{ModalityArg, StoreAccessArgs};

/// Allele class filter value for `warptile stats --class`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum StatsClassArg {
    /// Single-nucleotide variant (`|REF| == 1, |ALT| == 1`).
    Snv,
    /// Small insertion or deletion (`|Δlen| < 50`).
    Indel,
    /// Multi-nucleotide variant (`|REF| == |ALT| > 1`).
    Mnv,
    /// Structural variant (`<...>`, breakend, or `|Δlen| >= 50`).
    Sv,
}

impl From<StatsClassArg> for VariantAlleleClass {
    fn from(value: StatsClassArg) -> Self {
        match value {
            StatsClassArg::Snv => Self::Snv,
            StatsClassArg::Indel => Self::Indel,
            StatsClassArg::Mnv => Self::Mnv,
            StatsClassArg::Sv => Self::Sv,
        }
    }
}

/// Zygosity filter value for `warptile stats --zygosity`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum StatsZygosityArg {
    /// Heterozygous (`0/1`).
    Het,
    /// Homozygous alternate (`1/1`).
    HomAlt,
    /// Any alternate carrier (`0/1` or `1/1`).
    Carrier,
    /// Homozygous reference (`0/0`).
    HomRef,
}

impl From<StatsZygosityArg> for StatsZygosity {
    fn from(value: StatsZygosityArg) -> Self {
        match value {
            StatsZygosityArg::Het => Self::Het,
            StatsZygosityArg::HomAlt => Self::HomAlt,
            StatsZygosityArg::Carrier => Self::Carrier,
            StatsZygosityArg::HomRef => Self::HomRef,
        }
    }
}

/// Output format for `warptile stats`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum StatsFormatArg {
    /// Tab-separated summary tables.
    Tsv,
    /// Structured JSON report.
    Json,
}

/// Arguments for `warptile stats` (filtered per-cohort, per-group, per-contig, per-consequence,
/// and per-sample variant counting & summaries).
#[derive(Debug, Args)]
#[expect(clippy::struct_excessive_bools, reason = "composable CLI switches")]
pub struct StatsArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Comma-separated 1-based inclusive regions (`chr`, `chr:pos`, or `chr:start-end`).
    #[arg(long = "regions", visible_alias = "region", value_delimiter = ',')]
    pub regions: Vec<String>,
    /// BED file path (plain or `.gz`) or named region set stored via `warptile regions --add`.
    #[arg(long, value_name = "BED|NAME")]
    pub bed: Option<String>,
    /// Exclude variants overlapping this BED file (plain or `.gz`) or stored `.wreg` region name.
    #[arg(long, value_name = "BED|NAME")]
    pub exclude_bed: Option<String>,
    /// Filter expression (`--where`) selecting alleles to count.
    #[arg(long = "where", value_name = "EXPR")]
    pub expression: Option<String>,
    /// Comma-separated gene symbols to restrict variants to (from annotation layer or `--set-list`).
    #[arg(long, value_delimiter = ',')]
    pub genes: Vec<String>,
    /// REGENIE `--set-list` file (`SET CHROM POS ALLELE1,ALLELE2,...`) restricting to listed genes/alleles.
    #[arg(long, value_name = "FILE")]
    pub set_list: Option<PathBuf>,
    /// Restrict to these samples: names/groups between commas, `@FILE`, or sample-table expression.
    #[arg(long, value_name = "LIST|EXPR|@FILE")]
    pub samples: Vec<String>,
    /// Named sample groups (`NAME=EXPR`) usable by `--samples`, `--group-by`, and `--private-to`.
    #[arg(long, value_name = "NAME=EXPR")]
    pub group: Vec<String>,
    /// Stratify variant counts by a sample-table column (e.g. `sex`, `ancestry`, `batch`) or
    /// `groups` (all `--group` definitions).
    #[arg(long, value_name = "COLUMN")]
    pub group_by: Option<String>,
    /// Comma-separated consequence classes or annotation effect terms to include (e.g. `lof`,
    /// `missense`, `synonymous`, `splice`, `missense_variant`).
    #[arg(long, value_delimiter = ',')]
    pub consequence: Vec<String>,
    /// Annotation layer name (defaults to `default` if present).
    #[arg(long, value_name = "NAME")]
    pub annotation: Option<String>,
    /// Restrict to one or more allele classes (`snv`, `indel`, `mnv`, `sv`).
    #[arg(long, value_enum, value_delimiter = ',')]
    pub class: Vec<StatsClassArg>,
    /// Minimum alternate allele frequency (`0.0..=1.0`).
    #[arg(long)]
    pub min_af: Option<f64>,
    /// Maximum alternate allele frequency (`0.0..=1.0`).
    #[arg(long)]
    pub max_af: Option<f64>,
    /// Minimum alternate allele count (`AC`).
    #[arg(long)]
    pub min_ac: Option<u64>,
    /// Maximum alternate allele count (`AC`).
    #[arg(long)]
    pub max_ac: Option<u64>,
    /// Minimum allele number (`AN`).
    #[arg(long)]
    pub min_an: Option<u64>,
    /// Minimum per-call read depth (`DP`; reads capsules when set).
    #[arg(long)]
    pub min_dp: Option<u32>,
    /// Treat genotypes at positions with fewer reads (`.wcov` coverage track) as missing.
    #[arg(long, value_name = "READS")]
    pub min_depth: Option<u32>,
    /// Minimum genotype quality (`GQ`; `0`/`20`/`30` use Axis-3 fast path without capsule reads).
    #[arg(long)]
    pub min_gq: Option<u8>,
    /// Restrict to sites/calls matching this zygosity (`het`, `hom-alt`, `carrier`, `hom-ref`).
    #[arg(long, value_enum)]
    pub zygosity: Option<StatsZygosityArg>,
    /// Retain only `PASS` calls/records (reads capsules on dual-axis stores).
    #[arg(long, default_value_t = false)]
    pub pass_only: bool,
    /// Retain only cohort singletons (`AC == 1`).
    #[arg(long, default_value_t = false, conflicts_with = "doubleton")]
    pub singleton: bool,
    /// Retain only cohort doubletons (`AC == 2`).
    #[arg(long, default_value_t = false, conflicts_with = "singleton")]
    pub doubleton: bool,
    /// Retain only alleles private to this sample group (`AC_in > 0 && AC_out == 0`; refers to a
    /// `--group` name or a `--group-by` value such as `EUR` or `XY`).
    #[arg(long, value_name = "GROUP")]
    pub private_to: Option<String>,
    /// Emit per-contig summary breakdown.
    #[arg(long, default_value_t = false)]
    pub by_contig: bool,
    /// Emit per-sample summary breakdown (`bcftools stats` PSC parity).
    #[arg(long, default_value_t = false)]
    pub by_sample: bool,
    /// Emit per-consequence summary breakdown.
    #[arg(long, default_value_t = false)]
    pub by_consequence: bool,
    /// Optional sequencing/assay modality filter.
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
    /// Output format (`tsv` or `json`).
    #[arg(long, value_enum, default_value_t = StatsFormatArg::Json)]
    pub format: StatsFormatArg,
    /// Optional output file path (writes to stdout when omitted or `-`).
    #[arg(long, visible_alias = "output", value_name = "FILE")]
    pub out: Option<PathBuf>,
}
