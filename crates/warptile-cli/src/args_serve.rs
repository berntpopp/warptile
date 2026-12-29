//! CLI argument structs for `warptile serve` (stateless GA4GH Beacon v2) and `warptile gbz`
//! (pangenome `.gbz` / HPRC W-line snarls & dark-gene SV-QTL).

use std::path::PathBuf;

use clap::{Args, Subcommand, ValueEnum};

use crate::args::StoreAccessArgs;

/// Beacon v2 maximum granularity ceiling.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum BeaconGranularityArg {
    /// Existence only (`exists: true|false`).
    Boolean,
    /// Existence + counts.
    Count,
    /// Existence + counts + VRS 2.0 variation + aggregate Axis-3 `AC`/`AN`/`AF`.
    Aggregated,
}

/// Arguments for `warptile serve --beacon-v2`.
#[derive(Debug, Clone, Args)]
pub struct ServeArgs {
    /// Store path or cloud URI (`local`, `gs://`, `s3://`, `az://`, `abfs[s]://`, `http[s]://`).
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Enable stateless read-only GA4GH Beacon v2 HTTP JSON service.
    #[arg(long, default_value_t = true)]
    pub beacon_v2: bool,
    /// Socket address to bind (e.g. `127.0.0.1:8080`).
    #[arg(long, default_value = "127.0.0.1:8080")]
    pub bind: String,
    /// Optional Beacon identifier (`org.warptile.beacon`).
    #[arg(long, default_value = "org.warptile.beacon")]
    pub beacon_id: String,
    /// Optional human-readable Beacon name.
    #[arg(long, default_value = "Warptile Stateless Beacon v2")]
    pub name: String,
    /// Reference genome assembly identifier (derived from the store if omitted; startup refuses
    /// mismatched explicit values).
    #[arg(long)]
    pub assembly: Option<String>,
    /// Optional reference FASTA file for exact GA4GH Refget `SQ.*` accessions and VRS 2.0 indel
    /// repeat justification.
    #[arg(long)]
    pub reference: Option<PathBuf>,
    /// Maximum response granularity (strictly non-individual-level).
    #[arg(long, value_enum, default_value_t = BeaconGranularityArg::Aggregated)]
    pub granularity: BeaconGranularityArg,
    /// k-anonymity suppression floor (default `5`; requires both carriers and non-carriers >= k).
    #[arg(long, default_value_t = 5)]
    pub min_count: u64,
    /// Optional path to a `WCON\x01` or JSON DUO [`warptile_core::duo::ConsentRegistry`].
    /// Requires `--duo-tokens` (fail-closed).
    #[arg(long)]
    pub duo_registry: Option<PathBuf>,
    /// Path to a JSON map `{ "<bearer_token>": <AccessRequest | "DUO,CODE,LIST"> }` for
    /// authenticating `Authorization: Bearer` tokens against `--duo-registry`.
    #[arg(long)]
    pub duo_tokens: Option<PathBuf>,
    /// Optional local `NVMe` disk cache directory for remote cloud stores.
    #[arg(long)]
    pub disk_cache_dir: Option<PathBuf>,
    /// Maximum `NVMe` disk cache size in bytes (default `1 GiB`).
    #[arg(long, default_value_t = 1024 * 1024 * 1024)]
    pub disk_cache_max_bytes: u64,
}

/// Arguments for `warptile gbz` (pangenome `.gbz` / HPRC W-line snarls & dark-gene SV-QTL).
#[derive(Debug, Clone, Args)]
pub struct GbzArgs {
    /// Pangenome subcommand.
    #[command(subcommand)]
    pub command: GbzCommand,
}

/// Subcommands under `warptile gbz`.
#[derive(Debug, Clone, Subcommand)]
pub enum GbzCommand {
    /// Inspect a `WGBZ\x01` or HPRC GFA v1.1 `W`-line graph and report detected snarls & VRS records.
    Inspect {
        /// Path to `.gbz`, `.gbz.gz`, or `.gfa`/`.rgfa` input file.
        #[arg(long)]
        input: PathBuf,
        /// Graph coordinate system descriptor (used for GFA inputs).
        #[arg(long, default_value = "HPRC-v1.1")]
        coord_system: String,
        /// Optional explicit reference sample name override for snarl decomposition.
        #[arg(long)]
        reference_sample: Option<String>,
    },
    /// Convert an `rGFA` / HPRC GFA v1.1 `W`-line file into compact binary `WGBZ\x01` format.
    Encode {
        /// Path to input `.gfa`/`.rgfa` file.
        #[arg(long)]
        input: PathBuf,
        /// Path to output `.gbz` file.
        #[arg(long)]
        output: PathBuf,
        /// Graph coordinate system descriptor.
        #[arg(long, default_value = "HPRC-v1.1")]
        coord_system: String,
        /// Optional explicit reference sample name tag (when omitted, preserves GFA `H ... RS:Z:`).
        #[arg(long)]
        reference_sample: Option<String>,
    },
    /// Run covariate-adjusted dark-gene SV-QTL association tests from JSON allele & trait inputs.
    Svqtl {
        /// Path to JSON file containing `{ "alleles": [...], "trait_data": {...} }`.
        #[arg(long)]
        input: PathBuf,
        /// Minimum minor allele frequency filter.
        #[arg(long, default_value_t = 0.01)]
        min_maf: f64,
        /// Optional output JSON file path.
        #[arg(long)]
        out: Option<PathBuf>,
    },
}
