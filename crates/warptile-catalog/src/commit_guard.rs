//! What must happen before others can see a change of the catalog.

use std::future::Future;
use std::pin::Pin;

use warptile_core::CoreError;

/// Result of a [`CommitGuard`].
pub type Guarded<'a> = Pin<Box<dyn Future<Output = Result<(), CoreError>> + Send + 'a>>;

/// Publishes what the catalog refers to but does not hold itself, such as the list of alleles. An
/// error keeps the change from being made.
pub trait CommitGuard: Send + Sync {
    /// Called after the engine has read the latest snapshot and before it tries to create snapshot
    /// `seq`, for each attempt. Between two such calls no other process may have been here: this is
    /// what keeps a commit from being put on top of a state that this process has not seen.
    fn before_commit(&self, seq: u64) -> Guarded<'_>;

    /// Called before a segment of the write-ahead log is stored, which readers see at once.
    fn before_log(&self) -> Guarded<'_>;
}
