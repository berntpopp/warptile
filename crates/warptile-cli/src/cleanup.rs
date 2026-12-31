//! Removing outdated files after a change, and `warptile cleanup`.
//!
//! A command that reads a store holds a shared lock from before it looks for the current state until
//! it ends. A command that changed the store can therefore see that no other one still reads the
//! state before. If there is one, or if the store is remote and nobody can know, the files stay.

use std::fs::{self, File, OpenOptions};
use std::io::ErrorKind;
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
        StoreUri::Gcs { .. }
        | StoreUri::S3 { .. }
        | StoreUri::Azure { .. }
        | StoreUri::Http { .. } => None,
    })
}

fn open_reader_lock_file(path: &Path) -> std::io::Result<File> {
    // The lock needs no permission to write, which a reader may not have.
    File::open(path).or_else(|_| open_writer_lock_file(path))
}

fn open_writer_lock_file(path: &Path) -> std::io::Result<File> {
    // Exclusive `flock` requires a writable fd on NFSv4 (`EBADF` on `O_RDONLY`).
    let mut options = OpenOptions::new();
    options.read(true).write(true).create(true).truncate(false);
    options.open(path)
}

/// Tells other commands that this one reads the store, until the result is dropped. Must be called
/// before the store is opened. `None` if that is impossible, as on a read-only disk; if files that
/// the command needs are deleted, it then fails.
pub(crate) fn announce_reader(access: &StoreAccessArgs) -> Result<Option<File>, CoreError> {
    let Some(path) = readers_lock(access)? else {
        return Ok(None);
    };
    let file = open_reader_lock_file(&path).ok();
    Ok(file.filter(|file| file.lock_shared().is_ok()))
}

/// Network and cluster filesystems whose clients may cache directory listings (`acdirmin` /
/// `acdirmax` on `NFSv4`) across nodes, so immediate deletion of newly superseded files can cause
/// transient `ENOENT` on remote readers even when no reader currently holds `.readers.lock`.
#[cfg(target_os = "linux")]
const NETWORK_FS_TYPES: &[&str] = &[
    "nfs",
    "nfs4",
    "ceph",
    "fuse.ceph",
    "lustre",
    "beegfs",
    "gpfs",
    "cifs",
    "smb3",
    "sshfs",
    "glusterfs",
    "panfs",
    "wekafs",
];

#[cfg(target_os = "linux")]
fn unescape_mountinfo_path(raw: &str) -> String {
    raw.replace("\\040", " ")
        .replace("\\011", "\t")
        .replace("\\012", "\n")
        .replace("\\134", "\\")
}

#[cfg(target_os = "linux")]
fn mountinfo_fs_type(mountinfo: &str, canonical_path: &Path) -> Option<String> {
    let target = canonical_path.to_str()?;
    let mut best: Option<(usize, String)> = None;
    for line in mountinfo.lines() {
        let Some((pre, post)) = line.split_once(" - ") else {
            continue;
        };
        let Some(raw_mount) = pre.split(' ').nth(4) else {
            continue;
        };
        let Some(fs_type) = post.split(' ').next() else {
            continue;
        };
        let mount = unescape_mountinfo_path(raw_mount);
        let matches = mount == "/"
            || target == mount
            || target
                .strip_prefix(mount.as_str())
                .is_some_and(|rest| rest.starts_with('/'));
        if matches && best.as_ref().is_none_or(|(len, _)| mount.len() > *len) {
            best = Some((mount.len(), fs_type.to_owned()));
        }
    }
    best.map(|(_, fs_type)| fs_type)
}

#[cfg(target_os = "linux")]
fn is_network_filesystem(path: &Path) -> bool {
    let existing = path
        .ancestors()
        .find(|p| p.exists())
        .and_then(|p| p.canonicalize().ok());
    let Some(canonical) = existing else {
        return false;
    };
    let Ok(mountinfo) = fs::read_to_string("/proc/self/mountinfo") else {
        return false;
    };
    mountinfo_fs_type(&mountinfo, &canonical)
        .is_some_and(|fs_type| NETWORK_FS_TYPES.contains(&fs_type.as_str()))
}

#[cfg(not(target_os = "linux"))]
fn is_network_filesystem(_path: &Path) -> bool {
    false
}

/// Whether no other command uses the store. One that starts later sees the current state, so this
/// remains true for everything that is outdated now. The caller must hold the write lock.
///
/// Always returns `false` on network/cluster filesystems (`NFSv4`, `CephFS`, Lustre, `BeeGFS`, GPFS)
/// where other nodes can hold cached directory listings for up to `acdirmax` seconds; outdated
/// objects there are reclaimed after `gc_grace` by `warptile cleanup`.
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
    if is_network_filesystem(&path) {
        return Ok(false);
    }
    if let Some(directory) = path.parent() {
        fs::create_dir_all(directory)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", directory.display())))?;
    }
    let file = match open_writer_lock_file(&path) {
        Ok(file) => file,
        Err(e) if e.kind() == ErrorKind::PermissionDenied => match File::open(&path) {
            Ok(file) => file,
            Err(_) => return Ok(false),
        },
        Err(_) => return Ok(false),
    };
    Ok(file.try_lock().is_ok())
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

#[cfg(all(test, unix))]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::os::unix::fs::PermissionsExt as _;

    use super::*;

    #[test]
    fn is_exclusive_falls_back_to_readonly_open_on_permission_denied() {
        let dir = tempfile::tempdir().unwrap();
        let meta_dir = dir.path().join(META_DIR);
        fs::create_dir_all(&meta_dir).unwrap();
        let lock_path = meta_dir.join(READERS_LOCK_FILE);
        fs::write(&lock_path, b"").unwrap();
        fs::set_permissions(&lock_path, fs::Permissions::from_mode(0o444)).unwrap();

        let access = StoreAccessArgs {
            store: dir.path().display().to_string(),
            local_state_dir: None,
            keyring: None,
            plaintext: true,
            wait_for_writer: 0,
            shared: std::sync::Arc::default(),
        };
        assert!(is_exclusive(&access).unwrap());
        let reader = announce_reader(&access).unwrap();
        assert!(reader.is_some());
        assert!(!is_exclusive(&access).unwrap());
        drop(reader);
        assert!(is_exclusive(&access).unwrap());

        fs::set_permissions(&lock_path, fs::Permissions::from_mode(0o644)).unwrap();
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn mountinfo_detects_network_and_local_filesystems() {
        let sample = "\
22 1 253:0 / / rw,relatime shared:1 - xfs /dev/root rw
89 22 0:42 / /home rw,relatime shared:40 - nfs4 nfs.example:/export/home rw
90 22 0:43 / /home/local-nvme rw,relatime shared:41 - ext4 /dev/nvme0n1 rw
91 22 0:44 / /mnt/cephfs-test rw,relatime shared:42 - ceph 192.0.2.10:/cluster rw
92 22 0:45 / /mnt/beegfs\\040scratch rw,relatime shared:43 - beegfs beegfs_nodev rw
";
        assert_eq!(
            mountinfo_fs_type(sample, Path::new("/tmp/store")).as_deref(),
            Some("xfs")
        );
        assert_eq!(
            mountinfo_fs_type(sample, Path::new("/home/alice/store")).as_deref(),
            Some("nfs4")
        );
        assert_eq!(
            mountinfo_fs_type(sample, Path::new("/home/local-nvme/store")).as_deref(),
            Some("ext4")
        );
        assert_eq!(
            mountinfo_fs_type(sample, Path::new("/mnt/cephfs-test/scratch/wt")).as_deref(),
            Some("ceph")
        );
        assert_eq!(
            mountinfo_fs_type(sample, Path::new("/mnt/beegfs scratch/wt")).as_deref(),
            Some("beegfs")
        );
        assert_eq!(
            mountinfo_fs_type(sample, Path::new("/home2/user")).as_deref(),
            Some("xfs")
        );
    }
}
