//! Advisory exclusive `.write.lock` file locking, persistent [`FileEnvelopeKeyring`] wiring, and
//! atomic [`NamedTempFile`] file persistence helpers for `<store>/warptile_meta/`.

use std::fs::{self, File, OpenOptions, TryLockError};
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use tempfile::NamedTempFile;
use warptile_capsule::FileEnvelopeKeyring;
use warptile_core::{CoreError, crash_point};

use crate::args::StoreAccessArgs;

/// Subdirectory name storing local sidecar metadata, lock files, and the default keyring.
pub const META_DIR: &str = "warptile_meta";
const KEYRING_FILE: &str = "keyring.wkey";
const WRITE_LOCK_FILE: &str = ".write.lock";

/// RAII guard holding an OS-level exclusive advisory file lock (`std::fs::File::lock`) on
/// `<store>/warptile_meta/.write.lock` across a mutating CLI operation.
#[derive(Debug)]
pub struct StoreWriteLock {
    _file: File,
}

/// Acquires an exclusive advisory write lock (`std::fs::File::lock`, stdlib Rust 1.89+) on
/// `<store>/warptile_meta/.write.lock`, blocking until concurrent local CLI writers finish.
///
/// # Errors
/// Returns [`CoreError::Storage`] if the lock directory/file cannot be created or locked.
pub fn acquire_write_lock(store_dir: &Path) -> Result<StoreWriteLock, CoreError> {
    let file = open_write_lock_file(store_dir)?;
    file.lock().map_err(|e| {
        CoreError::Storage(format!(
            "acquire exclusive write lock in {}: {e}",
            store_dir.display()
        ))
    })?;
    Ok(StoreWriteLock { _file: file })
}

/// Non-blocking attempt to acquire `<store>/warptile_meta/.write.lock` via [`File::try_lock`],
/// returning `Ok(None)` if another writer currently holds the lock.
///
/// # Errors
/// Returns [`CoreError::Storage`] on unexpected OS lock errors.
pub fn try_acquire_write_lock(store_dir: &Path) -> Result<Option<StoreWriteLock>, CoreError> {
    let file = open_write_lock_file(store_dir)?;
    match file.try_lock() {
        Ok(()) => Ok(Some(StoreWriteLock { _file: file })),
        Err(TryLockError::WouldBlock) => Ok(None),
        Err(TryLockError::Error(e)) => Err(CoreError::Storage(format!(
            "try_lock write lock in {}: {e}",
            store_dir.display()
        ))),
    }
}

fn open_write_lock_file(store_dir: &Path) -> Result<File, CoreError> {
    let meta_dir = store_dir.join(META_DIR);
    fs::create_dir_all(&meta_dir)
        .map_err(|e| CoreError::Storage(format!("create {}: {e}", meta_dir.display())))?;
    let lock_path = meta_dir.join(WRITE_LOCK_FILE);
    OpenOptions::new()
        .read(true)
        .write(true)
        .create(true)
        .truncate(false)
        .open(&lock_path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", lock_path.display())))
}

/// Returns the default persistent envelope-keyring path (`<store>/warptile_meta/keyring.wkey`).
#[must_use]
pub fn default_keyring_path(store_dir: &Path) -> PathBuf {
    store_dir.join(META_DIR).join(KEYRING_FILE)
}

/// Opens (or initializes with `0600` permissions) the [`FileEnvelopeKeyring`] for a mutating CLI
/// command unless `--plaintext` was explicitly requested.
///
/// # Errors
/// Returns [`CoreError::Codec`] for a remote store without `--keyring` or `--local-state-dir`, and
/// propagates [`FileEnvelopeKeyring::open`] errors.
pub fn open_keyring_for_write(
    access: &StoreAccessArgs,
) -> Result<Option<Arc<FileEnvelopeKeyring>>, CoreError> {
    if access.plaintext {
        return Ok(None);
    }
    let path = match &access.keyring {
        Some(p) => p.clone(),
        None => default_keyring_path(&access.local_state_root()?),
    };
    if access.keyring.is_none() && access.local_state_dir.is_none() && access.is_remote()? {
        // The default location is a temporary directory; losing the keys loses the data.
        let earlier = if path.exists() {
            format!(
                " An earlier version left this store's keys in {}: move that file to a permanent place first.",
                path.display()
            )
        } else {
            String::new()
        };
        return Err(CoreError::Codec(format!(
            "writing an encrypted gs:// store needs a permanent key location: pass --keyring FILE or --local-state-dir DIR (or --plaintext to store unencrypted).{earlier}"
        )));
    }
    FileEnvelopeKeyring::open(path).map(Arc::new).map(Some)
}

/// Opens an existing [`FileEnvelopeKeyring`] for a read-only CLI command (`query`, `an`, `export`,
/// `inspect`) without creating stray keyring files in `--plaintext` stores.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if `--keyring` was explicitly supplied and does not exist, or
/// propagates [`FileEnvelopeKeyring::open`] verification errors.
pub fn open_keyring_for_read(
    access: &StoreAccessArgs,
) -> Result<Option<Arc<FileEnvelopeKeyring>>, CoreError> {
    if access.plaintext {
        return Ok(None);
    }
    if let Some(explicit) = &access.keyring {
        if !explicit.exists() {
            return Err(CoreError::NotFound(format!(
                "keyring file {}",
                explicit.display()
            )));
        }
        return FileEnvelopeKeyring::open(explicit).map(Arc::new).map(Some);
    }
    let default_path = default_keyring_path(&access.local_state_root()?);
    if default_path.exists() {
        FileEnvelopeKeyring::open(default_path)
            .map(Arc::new)
            .map(Some)
    } else {
        Ok(None)
    }
}

/// Writes `bytes` atomically via [`NamedTempFile::new_in`], `sync_all`, atomic `persist`, and
/// parent-directory `fsync`.
///
/// # Errors
/// Returns [`CoreError::Storage`] on temp file creation, write, `fsync`, or `persist` failure.
pub fn atomic_write_bytes(target_path: &Path, bytes: &[u8]) -> Result<(), CoreError> {
    let parent = target_path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(parent)
        .map_err(|e| CoreError::Storage(format!("create {}: {e}", parent.display())))?;
    crash_point();
    let mut tmp = NamedTempFile::new_in(parent).map_err(|e| {
        CoreError::Storage(format!("create temp file in {}: {e}", parent.display()))
    })?;
    tmp.write_all(bytes).map_err(|e| {
        CoreError::Storage(format!(
            "write temp file for {}: {e}",
            target_path.display()
        ))
    })?;
    tmp.as_file().sync_all().map_err(|e| {
        CoreError::Storage(format!(
            "fsync temp file for {}: {e}",
            target_path.display()
        ))
    })?;
    crash_point();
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
    let handle = File::open(dir)
        .map_err(|e| CoreError::Storage(format!("open dir {}: {e}", dir.display())))?;
    handle
        .sync_all()
        .map_err(|e| CoreError::Storage(format!("fsync dir {}: {e}", dir.display())))
}

/// No-op directory `fsync` fallback on non-Unix platforms.
#[cfg(not(unix))]
pub fn sync_dir(_dir: &Path) -> Result<(), CoreError> {
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::{
        StoreAccessArgs, acquire_write_lock, atomic_write_bytes, open_keyring_for_write,
        try_acquire_write_lock,
    };

    #[test]
    fn remote_encryption_needs_a_permanent_key_location() {
        let tmp = tempfile::tempdir().unwrap();
        let mut access = StoreAccessArgs {
            store: "gs://bucket/keyring-test".to_owned(),
            local_state_dir: None,
            keyring: None,
            plaintext: false,
            wait_for_writer: 0,
            shared: std::sync::Arc::default(),
        };
        let err = open_keyring_for_write(&access).unwrap_err().to_string();
        assert!(err.contains("--keyring") && err.contains("--local-state-dir"));
        assert!(!access.local_state_root().unwrap().exists());

        access.keyring = Some(tmp.path().join("k.wkey"));
        assert!(open_keyring_for_write(&access).unwrap().is_some());
        access.keyring = None;
        access.local_state_dir = Some(tmp.path().to_owned());
        assert!(open_keyring_for_write(&access).unwrap().is_some());
        access.local_state_dir = None;
        access.plaintext = true;
        assert!(open_keyring_for_write(&access).unwrap().is_none());
    }

    #[test]
    fn exclusive_write_lock_blocks_concurrent_try_lock() {
        let tmp = tempfile::tempdir().unwrap();
        let guard = acquire_write_lock(tmp.path()).unwrap();
        assert!(try_acquire_write_lock(tmp.path()).unwrap().is_none());
        drop(guard);
        let second = try_acquire_write_lock(tmp.path()).unwrap();
        assert!(second.is_some());
    }

    #[test]
    fn atomic_write_bytes_replaces_target_cleanly() {
        let tmp = tempfile::tempdir().unwrap();
        let target = tmp.path().join("nested").join("meta.json");
        atomic_write_bytes(&target, b"{\"v\":1}").unwrap();
        assert_eq!(std::fs::read(&target).unwrap(), b"{\"v\":1}");
        atomic_write_bytes(&target, b"{\"v\":2}").unwrap();
        assert_eq!(std::fs::read(&target).unwrap(), b"{\"v\":2}");
    }
}
