//! `clap` arguments for `warptile migrate` (`#29`).

use std::path::PathBuf;

use clap::Args;

use crate::args::StoreAccessArgs;

/// Arguments for `warptile migrate` (safe atomic catalog format migration).
#[derive(Debug, Args)]
#[expect(clippy::struct_excessive_bools, reason = "independent CLI flags")]
pub struct MigrateArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Atomically upgrade an existing v0.2–v0.4 store to V9 (`MAGIC_MANIFEST_V9` + 2-level binary
    /// `WMDR` directory + unified `WALP`/`WCSP` in-catalog metadata) with zero data loss and full
    /// rollback safety.
    #[arg(
        long,
        required_unless_present = "rollback_to_flat",
        conflicts_with = "rollback_to_flat"
    )]
    pub to_v9: bool,
    /// Safely roll back a V9 directory manifest to flat `PartitionPointers` via an atomic forward
    /// CAS commit without losing any data.
    #[arg(long, conflicts_with = "to_v9")]
    pub rollback_to_flat: bool,
    /// Inspect the store and report what would be migrated without writing a single byte.
    #[arg(long, default_value_t = false)]
    pub dry_run: bool,
    /// Skip post-commit lazy-open & metadata verification (not recommended).
    #[arg(long, default_value_t = false)]
    pub no_verify: bool,
    /// Optional local file path where the raw pre-migration manifest snapshot is saved for
    /// operator rollback auditing.
    #[arg(long, value_name = "FILE")]
    pub backup_manifest: Option<PathBuf>,
}
