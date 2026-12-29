//! Which store a command works on, and where its keys and local files are.

use std::path::PathBuf;
use std::sync::{Arc, OnceLock};

use clap::Args;

use crate::shared_state::SharedState;

/// Shared store URI/path and `WARPENC1` envelope-keyring flags across store commands.
#[derive(Debug, Clone, Args)]
pub struct StoreAccessArgs {
    /// Warptile store location: local directory, `file:///...`, or `gs://bucket[/prefix]`.
    #[arg(long)]
    pub store: String,
    /// Local directory for sidecar metadata (`warptile_meta/`), advisory write lock, and default
    /// keyring when `--store` is a remote `gs://` URI (defaults to `<store>` for local stores or
    /// a deterministic cache dir under `$TMPDIR` for `gs://`). Writing an encrypted `gs://` store
    /// requires this option or `--keyring`, because a key lost with a temporary directory makes
    /// the data unreadable.
    #[arg(long)]
    pub local_state_dir: Option<PathBuf>,
    /// Path to persistent [`warptile_capsule::FileEnvelopeKeyring`] (defaults to
    /// `<local_state_dir>/warptile_meta/keyring.wkey`).
    #[arg(long)]
    pub keyring: Option<PathBuf>,
    /// Opt out of `WARPENC1` envelope encryption (`cryptor: None`); disables cryptographic key
    /// destruction on GDPR shred.
    #[arg(long, default_value_t = false, conflicts_with = "keyring")]
    pub plaintext: bool,
    /// Seconds to wait while another process or machine changes the store.
    #[arg(long, default_value_t = 600)]
    pub wait_for_writer: u64,
    /// Set while a command changes a remote store, see [`crate::shared_state::changing`].
    #[arg(skip)]
    pub shared: Arc<OnceLock<Arc<SharedState>>>,
}

impl StoreAccessArgs {
    /// Returns `true` when `--store` is not a local directory.
    ///
    /// # Errors
    /// Returns [`warptile_core::CoreError::Codec`] for an invalid `--store`.
    pub fn is_remote(&self) -> Result<bool, warptile_core::CoreError> {
        Ok(!matches!(
            warptile_catalog::StoreUri::parse(&self.store)?,
            warptile_catalog::StoreUri::Local(_)
        ))
    }

    /// Resolves the local filesystem root used for `warptile_meta/`, write locks, and the default
    /// keyring path.
    ///
    /// # Errors
    /// Returns [`warptile_core::CoreError::Codec`] if `--store` is not a valid [`warptile_catalog::StoreUri`].
    pub fn local_state_root(&self) -> Result<PathBuf, warptile_core::CoreError> {
        if let Some(dir) = &self.local_state_dir {
            return Ok(dir.clone());
        }
        match warptile_catalog::StoreUri::parse(&self.store)? {
            warptile_catalog::StoreUri::Local(path) => Ok(path),
            remote @ (warptile_catalog::StoreUri::Gcs { .. }
            | warptile_catalog::StoreUri::S3 { .. }
            | warptile_catalog::StoreUri::Azure { .. }
            | warptile_catalog::StoreUri::Http { .. }) => {
                Ok(std::env::temp_dir()
                    .join(format!("warptile-state-{}", remote.fingerprint_hex())))
            }
        }
    }
}
