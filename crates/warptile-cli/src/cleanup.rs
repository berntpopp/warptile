//! Removing outdated files after a change, and `warptile cleanup`.
//!
//! A command that reads a store holds a shared lock from before it looks for the current state until
//! it ends. A command that changed the store can therefore see that no other one still reads the
//! state before. If there is one, or if the store is remote and nobody can know, the files stay.

use std::fs::{self, File, OpenOptions};
use std::path::{Path, PathBuf};

use serde_json::json;
use tracing::warn;
use warptile_catalog::{CleanupReport, CleanupScope, StoreUri, WarptileEngine};
use warptile_core::CoreError;

use crate::args::StoreAccessArgs;
use crate::args_catalog::CleanupArgs;
use crate::shared_state::changing;
use crate::store_lock::META_DIR;
use crate::store_open::{open_store_for_read, open_store_for_write, require_store};

const READERS_LOCK_FILE: &str = ".readers.lock";

/// Lock file of the readers. It belongs to the store, wherever the local state is. `None` for a
/// remote store.
fn readers_lock(access: &StoreAccessArgs) -> Result<Option<PathBuf>, CoreError> {
    Ok(match StoreUri::parse(&access.store)? {
        StoreUri::Local(store) => Some(store.join(META_DIR).join(READERS_LOCK_FILE)),
        StoreUri::Gcs { .. } => None,
    })
}

fn open_lock_file(path: &Path) -> std::io::Result<File> {
    // The lock needs no permission to write, which a reader may not have.
    File::open(path).or_else(|_| {
        let mut options = OpenOptions::new();
        options.read(true).write(true).create(true).truncate(false);
        options.open(path)
    })
}

/// Tells other commands that this one reads the store, until the result is dropped. Must be called
/// before the store is opened. `None` if that is impossible, as on a read-only disk; if files that
/// the command needs are deleted, it then fails.
pub(crate) fn announce_reader(access: &StoreAccessArgs) -> Result<Option<File>, CoreError> {
    let Some(path) = readers_lock(access)? else {
        return Ok(None);
    };
    let file = open_lock_file(&path).ok();
    Ok(file.filter(|file| file.lock_shared().is_ok()))
}

/// Whether no other command uses the store. One that starts later sees the current state, so this
/// remains true for everything that is outdated now. The caller must hold the write lock.
fn is_exclusive(access: &StoreAccessArgs) -> Result<bool, CoreError> {
    let Some(path) = readers_lock(access)? else {
        return Ok(false);
    };
    // With local state elsewhere, another writer may hold another write lock.
    if access
        .local_state_root()?
        .join(META_DIR)
        .join(READERS_LOCK_FILE)
        != path
    {
        return Ok(false);
    }
    if let Some(directory) = path.parent() {
        fs::create_dir_all(directory)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", directory.display())))?;
    }
    Ok(open_lock_file(&path).is_ok_and(|file| file.try_lock().is_ok()))
}

/// Deletes what the commits of `engine` made outdated, unless another command still reads the store.
/// The change before is committed, so a failure is a warning.
pub(crate) async fn after_change(engine: &mut WarptileEngine, access: &StoreAccessArgs) {
    if let Err(e) = Box::pin(engine.repack()).await {
        warn!("outdated data stays in objects that are still in use, until the next change: {e}");
    }
    let result = match is_exclusive(access) {
        Ok(true) => engine.clean_up_superseded().await.map(|_| ()),
        Ok(false) => Ok(()),
        Err(e) => Err(e),
    };
    if let Err(e) = result {
        warn!("outdated files were not deleted; `warptile cleanup` does it later: {e}");
    }
}

/// Deletes all outdated files, whoever left them behind, and describes them.
pub(crate) async fn everything(
    engine: &mut WarptileEngine,
    access: &StoreAccessArgs,
) -> Result<serde_json::Value, CoreError> {
    Box::pin(engine.repack()).await?;
    let scope = CleanupScope {
        exclusive: is_exclusive(access)?,
        dry_run: false,
    };
    let report = engine.clean_up(scope).await?;
    describe_all(&report, access, false).await
}

/// Adds the outdated shared files of a remote store to `report`, and deletes them unless it is a
/// `dry_run`.
async fn describe_all(
    report: &CleanupReport,
    access: &StoreAccessArgs,
    dry_run: bool,
) -> Result<serde_json::Value, CoreError> {
    let mut answer = describe(report);
    if let Some(shared) = access.shared.get()
        && let Some(answer) = answer.as_object_mut()
    {
        let (files, bytes) = shared.clean_up(dry_run).await?;
        answer.insert("outdated_shared_files".to_owned(), json!(files));
        answer.insert("outdated_shared_bytes".to_owned(), json!(bytes));
    }
    Ok(answer)
}

fn describe(report: &CleanupReport) -> serde_json::Value {
    let by_kind = report.removed.iter();
    let by_kind: serde_json::Map<_, _> = by_kind
        .map(|(kind, n)| {
            (
                (*kind).to_owned(),
                json!({"files": n.files, "bytes": n.bytes}),
            )
        })
        .collect();
    let total = report.total();
    json!({
        "outdated_files": total.files,
        "outdated_bytes": total.bytes,
        "outdated_by_kind": by_kind,
        "still_needed_by_readers_files": report.waiting.files,
        "still_needed_by_readers_bytes": report.waiting.bytes,
        "current_files": report.live.files,
        "current_bytes": report.live.bytes,
    })
}

/// Executes `warptile cleanup`.
///
/// # Errors
/// Propagates the errors of opening the store and of deleting files.
pub async fn run_cleanup(args: &CleanupArgs) -> Result<serde_json::Value, CoreError> {
    require_store(&args.access).await?;
    changing(&args.access, Box::pin(cleanup(args))).await
}

async fn cleanup(args: &CleanupArgs) -> Result<serde_json::Value, CoreError> {
    let access = &args.access;
    let (status, mut answer) = if args.dry_run {
        // Asked before this command itself counts as a reader.
        let scope = CleanupScope {
            exclusive: is_exclusive(access)?,
            dry_run: true,
        };
        let (engine, _meta, _keyring) = open_store_for_read(access).await?;
        (
            "dry run",
            describe_all(&engine.clean_up(scope).await?, access, true).await?,
        )
    } else {
        let (mut engine, _meta, _keyring) = open_store_for_write(access).await?;
        ("cleaned", everything(&mut engine, access).await?)
    };
    if let Some(answer) = answer.as_object_mut() {
        answer.insert("status".to_owned(), json!(status));
    }
    Ok(answer)
}
