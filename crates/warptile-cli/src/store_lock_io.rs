//! Crash-safe atomic file writes and directory fsync helpers for [`super::StoreWriteLock`].

use std::fs::{self, File};
use std::io::Write as _;
use std::path::Path;

use tempfile::Builder;
use warptile_core::{CoreError, crash_point};

use super::KEYRING_FILE;

/// Writes `bytes` atomically via temp file + `sync_all` + `persist` + parent-directory `fsync`.
/// Preserves existing permissions on `target_path`, or sets `0644` (`0600` for `keyring.wkey`).
///
/// # Errors
/// Returns [`CoreError::Storage`] on temp file creation, write, `fsync`, or `persist` failure.
pub fn atomic_write_bytes(target_path: &Path, bytes: &[u8]) -> Result<(), CoreError> {
    atomic_write_with_prefix(target_path, bytes, None, true)
}

pub(super) fn atomic_write_with_prefix(
    target_path: &Path,
    bytes: &[u8],
    prefix: Option<&str>,
    with_crash_points: bool,
) -> Result<(), CoreError> {
    let parent = target_path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(parent)
        .map_err(|e| CoreError::Storage(format!("create {}: {e}", parent.display())))?;
    let existing_perms = fs::metadata(target_path).ok().map(|m| m.permissions());
    if with_crash_points {
        crash_point();
    }
    let mut builder = Builder::new();
    if let Some(prefix) = prefix {
        builder.prefix(prefix);
    }
    let mut tmp = builder.tempfile_in(parent).map_err(|e| {
        CoreError::Storage(format!("create temp file in {}: {e}", parent.display()))
    })?;
    if let Some(perms) = existing_perms {
        let _ = tmp.as_file().set_permissions(perms);
    } else {
        #[cfg(unix)]
        {
            let mode = if target_path.file_name().and_then(|n| n.to_str()) == Some(KEYRING_FILE) {
                0o600
            } else {
                0o644
            };
            let _ = tmp
                .as_file()
                .set_permissions(std::os::unix::fs::PermissionsExt::from_mode(mode));
        }
    }
    tmp.write_all(bytes)
        .and_then(|()| tmp.as_file().sync_all())
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", target_path.display())))?;
    if with_crash_points {
        crash_point();
    }
    tmp.persist(target_path).map_err(|e| {
        CoreError::Storage(format!("persist {}: {}", target_path.display(), e.error))
    })?;
    sync_dir(parent)
}

/// Flushes directory metadata to durable storage on Unix platforms.
///
/// # Errors
/// Returns [`CoreError::Storage`] if opening or `fsync`ing `dir` fails.
#[cfg(unix)]
pub fn sync_dir(dir: &Path) -> Result<(), CoreError> {
    File::open(dir)
        .and_then(|handle| handle.sync_all())
        .map_err(|e| CoreError::Storage(format!("fsync dir {}: {e}", dir.display())))
}

/// No-op directory `fsync` fallback on non-Unix platforms.
#[cfg(not(unix))]
pub fn sync_dir(_dir: &Path) -> Result<(), CoreError> {
    Ok(())
}
