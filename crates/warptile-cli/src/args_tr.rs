//! CLI argument definitions and 1-based region parser for `warptile tr`.

use std::path::PathBuf;

use clap::{Args, Subcommand};
use warptile_core::{ContigId, CoreError};
use warptile_io::ContigRegistry;

use crate::args::StoreAccessArgs;

use super::TrTriosArgs;

/// Arguments for `warptile tr` (tandem-repeat allele length/motif catalog & outlier queries).
#[derive(Debug, Args)]
pub struct TrArgs {
    /// Subcommand for tandem-repeat management and queries.
    #[command(subcommand)]
    pub command: TrCommand,
}

/// Subcommands of `warptile tr`.
#[derive(Debug, Subcommand)]
pub enum TrCommand {
    /// Ingest one or a batched `--input-list` of `tralala` / `TRGT` / `ExpansionHunter` / `GangSTR` VCFs.
    Ingest(TrIngestArgs),
    /// Query tandem-repeat calls and cohort expansion outliers.
    Query(TrQueryArgs),
    /// Compute per-locus cohort repeat length/unit distribution statistics.
    Stats(TrStatsArgs),
    /// Call CI-separated tandem-repeat de novo expansions across trios.
    Trios(TrTriosArgs),
}

/// Arguments for `warptile tr ingest`.
#[derive(Debug, Args)]
pub struct TrIngestArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Input `tralala` / `TRGT` / `ExpansionHunter` / `GangSTR` VCF (plain text or `.gz`).
    #[arg(
        long,
        value_name = "VCF",
        required_unless_present = "input_list",
        conflicts_with = "input_list"
    )]
    pub input: Option<PathBuf>,
    /// File listing one input VCF path per line (blank lines and `#` comments ignored).
    #[arg(
        long,
        value_name = "FILE",
        required_unless_present = "input",
        conflicts_with = "input"
    )]
    pub input_list: Option<PathBuf>,
}

/// Arguments for `warptile tr query`.
#[derive(Debug, Args)]
pub struct TrQueryArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Restrict to exact `TRID` locus identifier (e.g., `FMR1_CGG`).
    #[arg(long)]
    pub trid: Option<String>,
    /// Genomic interval (`chrX:147911000-147913000`, `chrX:147912051`, or `chrX`, 1-based inclusive).
    #[arg(long)]
    pub region: Option<String>,
    /// Minimum longest-allele repeat units (`repeat_units >= N`).
    #[arg(long)]
    pub min_units: Option<u32>,
    /// Minimum longest-allele length in base pairs (`repeat_bp >= N`).
    #[arg(long)]
    pub min_bp: Option<u32>,
    /// Minimum robust MAD-based Z-score across cohort alleles.
    #[arg(long)]
    pub min_z: Option<f64>,
    /// Minimum empirical cohort percentile (`0.0..=1.0`).
    #[arg(long)]
    pub min_percentile: Option<f64>,
    /// Return only calls meeting or exceeding known clinical pathogenic expansion thresholds.
    #[arg(long, default_value_t = false)]
    pub pathogenic_only: bool,
    /// Minimum spanning read support (`FORMAT/SD` or `FORMAT/ADSP`).
    #[arg(long, default_value_t = 0)]
    pub min_sd: u16,
    /// Comma-separated sample names to include.
    #[arg(long, value_delimiter = ',')]
    pub samples: Vec<String>,
    /// TSV output file path (or `-` for stdout).
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
}

/// Arguments for `warptile tr stats`.
#[derive(Debug, Args)]
pub struct TrStatsArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Restrict to exact `TRID` locus identifier.
    #[arg(long)]
    pub trid: Option<String>,
    /// Minimum spanning read support (`FORMAT/SD` or `FORMAT/ADSP`).
    #[arg(long, default_value_t = 0)]
    pub min_sd: u16,
    /// TSV output file path (or `-` for stdout).
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
}

/// Parses 1-based inclusive `chr`, `chr:pos`, or `chr:start-end` into `(ContigId, canonical_name,
/// start_0based, end_0based_excl)` matching `cohort_scan::parse_region`.
pub(crate) fn parse_region_1based(
    spec: &str,
    contigs: &ContigRegistry,
) -> Result<(ContigId, String, u32, u32), CoreError> {
    let trimmed = spec.trim();
    if let Some(cid) = contigs.id_of(trimmed) {
        let name = contigs.name_of(cid).unwrap_or(trimmed).to_owned();
        return Ok((cid, name, 0, u32::MAX));
    }
    let bad = || CoreError::Codec(format!("--region: expected chr:start-end, got {spec:?}"));
    let (chrom, span) = trimmed
        .rsplit_once(':')
        .ok_or_else(|| CoreError::NotFound(format!("--region: contig {trimmed:?}")))?;
    let cid = contigs
        .id_of(chrom)
        .ok_or_else(|| CoreError::NotFound(format!("--region: contig {chrom:?}")))?;
    let name = contigs.name_of(cid).unwrap_or(chrom).to_owned();
    let (s_str, e_str) = span.split_once('-').unwrap_or((span, span));
    let start: u32 = s_str.replace(',', "").parse().map_err(|_| bad())?;
    let end: u32 = if e_str.is_empty() {
        u32::MAX
    } else {
        e_str.replace(',', "").parse().map_err(|_| bad())?
    };
    if start == 0 || end < start {
        return Err(bad());
    }
    Ok((cid, name, start - 1, end))
}
