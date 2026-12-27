//! Listing and deleting many files of a local store. The way over the object store takes several
//! times as long for each, and it leaves empty directories behind.

use std::fs;
use std::io::{Error, ErrorKind};
use std::path::{Path as FsPath, PathBuf};
use std::time::UNIX_EPOCH;

use object_store::path::Path;
use warptile_core::{CoreError, crash_point};

use crate::engine_cleanup::StoredFile;
use crate::frame::MAX_CONCURRENT_IO;

async fn blocking<T: Send + 'static>(
    work: impl FnOnce() -> Result<T, CoreError> + Send + 'static,
) -> Result<T, CoreError> {
    let task = tokio::task::spawn_blocking(work);
    task.await
        .map_err(|e| CoreError::Storage(format!("file task failed: {e}")))?
}

fn failed(what: &str, path: &FsPath, error: &Error) -> CoreError {
    CoreError::Storage(format!("{what} {}: {error}", path.display()))
}

/// Returns the files below `directory` of the store in `root`, none if it does not exist. Unlike the
/// object store, this also finds its uploads that a crash interrupted (`<name>#<number>`).
pub(crate) async fn list(root: PathBuf, directory: Path) -> Result<Vec<StoredFile>, CoreError> {
    blocking(move || {
        let mut out = Vec::new();
        let mut pending = vec![(root.join(directory.as_ref()), directory.to_string())];
        while let Some((at, key)) = pending.pop() {
            let entries = match fs::read_dir(&at) {
                Ok(entries) => entries,
                Err(e) if e.kind() == ErrorKind::NotFound => continue,
                Err(e) => return Err(failed("list", &at, &e)),
            };
            for entry in entries {
                let entry = entry.map_err(|e| failed("list", &at, &e))?;
                let name = entry.file_name();
                let Some(name) = name.to_str() else {
                    continue;
                };
                let path = format!("{key}/{name}");
                let meta = entry.metadata().map_err(|e| failed("read", &at, &e))?;
                if meta.is_dir() {
                    pending.push((entry.path(), path));
                    continue;
                }
                let changed = meta.modified().ok();
                let changed = changed.and_then(|t| t.duration_since(UNIX_EPOCH).ok());
                out.push(StoredFile {
                    path,
                    bytes: meta.len(),
                    changed_ms: changed
                        .map_or(0, |d| u64::try_from(d.as_millis()).unwrap_or(u64::MAX)),
                });
            }
        }
        Ok(out)
    })
    .await
}

/// Deletes `files` of the store in `root` and the directories that become empty. Returns how many of
/// the files there were.
pub(crate) async fn delete(root: PathBuf, files: Vec<String>) -> Result<u64, CoreError> {
    let size = files.len().div_ceil(MAX_CONCURRENT_IO).max(1);
    let mut tasks = Vec::new();
    let mut files = files.into_iter().peekable();
    while files.peek().is_some() {
        let (root, part) = (root.clone(), files.by_ref().take(size).collect::<Vec<_>>());
        tasks.push(tokio::spawn(blocking(move || {
            let mut deleted = 0_u64;
            for file in part {
                deleted += u64::from(delete_one(&root, &root.join(file))?);
            }
            Ok(deleted)
        })));
    }
    let mut deleted = 0_u64;
    for task in tasks {
        let of_task = task.await;
        deleted += of_task.map_err(|e| CoreError::Storage(format!("file task failed: {e}")))??;
    }
    Ok(deleted)
}

fn delete_one(root: &FsPath, file: &FsPath) -> Result<bool, CoreError> {
    crash_point();
    let existed = match fs::remove_file(file) {
        Ok(()) => true,
        Err(e) if e.kind() == ErrorKind::NotFound => false,
        Err(e) => return Err(failed("delete", file, &e)),
    };
    let mut parent = file.parent();
    while let Some(directory) = parent.filter(|p| *p != root) {
        // Fails if something else is in it.
        if fs::remove_dir(directory).is_err() {
            break;
        }
        parent = directory.parent();
    }
    Ok(existed)
}

/// Removes the empty directories of the catalog and the data of the store in `root`, which older
/// releases left behind.
pub(crate) async fn remove_empty_directories(root: PathBuf) -> Result<(), CoreError> {
    fn is_gone(directory: &FsPath) -> bool {
        let Ok(entries) = fs::read_dir(directory) else {
            return false;
        };
        let mut empty = true;
        for entry in entries {
            let is_directory = |e: &fs::DirEntry| e.file_type().is_ok_and(|t| t.is_dir());
            let gone = entry.is_ok_and(|e| is_directory(&e) && is_gone(&e.path()));
            empty &= gone;
        }
        empty && fs::remove_dir(directory).is_ok()
    }
    blocking(move || {
        for part in ["catalog", crate::engine::DATA_PREFIX] {
            is_gone(&root.join(part));
        }
        Ok(())
    })
    .await
}
