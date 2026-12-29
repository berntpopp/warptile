//! CLI argument structs for `warptile somatic` and `warptile pon` (#35 Oncology Somatic Engine).

use std::path::PathBuf;

use clap::{Args, Subcommand};

/// Arguments for `warptile pon` (Panel of Normals builder & checker).
#[derive(Debug, Clone, Args)]
pub struct PonArgs {
    /// Panel of Normals subcommand.
    #[command(subcommand)]
    pub command: PonCommand,
}

/// Subcommands under `warptile pon`.
#[derive(Debug, Clone, Subcommand)]
pub enum PonCommand {
    /// Build a compact per-window Roaring `WPON\x01` Panel of Normals from normal observations JSON.
    Build {
        /// Name of the `PoN` (e.g. `DEFAULT`).
        #[arg(long, default_value = "DEFAULT")]
        name: String,
        /// Path to JSON array of `NormalSiteObservation` records.
        #[arg(long)]
        input: PathBuf,
        /// Output path for the `WPON\x01` binary file.
        #[arg(long)]
        output: PathBuf,
        /// Minimum distinct normal samples exhibiting the artifact to flag a site.
        #[arg(long, default_value_t = 2)]
        min_normals: u32,
        /// Minimum normal VAF threshold.
        #[arg(long, default_value_t = 0.01)]
        min_vaf: f64,
        /// Minimum normal alternate read count.
        #[arg(long, default_value_t = 2)]
        min_alt_reads: u32,
    },
    /// Inspect a `WPON\x01` file and optionally query a `(contig_id, pos_0based)` site.
    Check {
        /// Path to `WPON\x01` file.
        #[arg(long)]
        pon: PathBuf,
        /// Optional numeric contig ID to test.
        #[arg(long)]
        contig: Option<u16>,
        /// Optional 0-based position to test.
        #[arg(long)]
        pos: Option<u32>,
    },
}

/// Arguments for `warptile somatic` (Matched Tumor-Normal & ctDNA Somatic Engine).
#[derive(Debug, Clone, Args)]
pub struct SomaticArgs {
    /// Somatic oncology subcommand.
    #[command(subcommand)]
    pub command: SomaticCommand,
}

/// Subcommands under `warptile somatic`.
#[derive(Debug, Clone, Subcommand)]
pub enum SomaticCommand {
    /// Filter somatic calls (TLOD, NLOD, `F1R2`/`F2R1` `OxoG`/FFPE, SOR strand bias, `PoN`) and compute TMB.
    Filter {
        /// Path to JSON array of `SomaticCallEvidence` records.
        #[arg(long)]
        input: PathBuf,
        /// Optional `WPON\x01` Panel of Normals file.
        #[arg(long)]
        pon: Option<PathBuf>,
        /// Use ultra-deep ctDNA duplex preset (`min_vaf = 0.0005`, `min_tumor_dp = 500`).
        #[arg(long, default_value_t = false)]
        ctdna: bool,
        /// Tumor-only mode (skip matched-normal NLOD/depth checks).
        #[arg(long, default_value_t = false)]
        tumor_only: bool,
        /// Callable coding territory in base pairs (from Axis-3 `.wtl`/`.wcov` intersection) for TMB.
        #[arg(long, default_value_t = 30_000_000)]
        callable_bp: u64,
        /// Optional output JSON file path.
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Call allele-specific BAF / log2R CNA & LOH segments from germline-het marker bins JSON.
    Cna {
        /// Path to JSON array of `CnaMarkerBin` records.
        #[arg(long)]
        input: PathBuf,
        /// Estimated tumor purity (`0.05..=1.0`).
        #[arg(long, default_value_t = 0.7)]
        purity: f64,
        /// Baseline tumor ploidy.
        #[arg(long, default_value_t = 2.0)]
        ploidy: f64,
        /// Minimum bins per segment.
        #[arg(long, default_value_t = 3)]
        min_bins: usize,
        /// Optional output JSON file path.
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Decompose somatic SNVs (or 96-channel spectrum) into COSMIC SBS96 signatures via NNLS.
    Signatures {
        /// Path to JSON array of `SomaticCallEvidence` records (with `trinuc_context`).
        #[arg(long)]
        input: PathBuf,
        /// Optional output JSON file path.
        #[arg(long)]
        out: Option<PathBuf>,
    },
}
