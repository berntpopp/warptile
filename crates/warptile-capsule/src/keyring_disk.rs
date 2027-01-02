//! On-disk codec, cross-process locking, and atomic replacement for
//! [`crate::FileEnvelopeKeyring`].
//!
//! Every writer holds an exclusive advisory lock on the sibling `.{name}.lock` file while it
//! re-reads, merges, and replaces the keyring, so two keyring instances (threads or processes)
//! can never overwrite each other's keys or shred tombstones. The keyring file itself cannot be
//! the lock target because each commit replaces its inode by `rename`.

use std::collections::HashMap;
use std::ffi::OsString;
use std::fs::{self, File, OpenOptions};
use std::io::{ErrorKind, Write as _};
use std::path::{Path, PathBuf};
use std::thread;
use std::time::{Duration, Instant, SystemTime};

use warptile_core::wire::{WireCursor, verify_crc32};
use warptile_core::{CoreError, GlobalSubjectId};
use zeroize::Zeroizing;

use crate::crypto::{KekSlot, fill_random, new_boxed_key};

/// Binary magic header for [`crate::FileEnvelopeKeyring`] v1 files.
pub const MAGIC_KEYRING_V1: [u8; 8] = *b"WKEY\x01\x00\x00\x00";

const SLOT_ACTIVE: u8 = 1;
const SLOT_SHREDDED: u8 = 2;
const MIN_ENTRY_BYTES: usize = 9;

/// In-memory slot table keyed by subject.
pub(crate) type Slots = HashMap<GlobalSubjectId, KekSlot>;

/// Identity of one committed keyring file; changes on every atomic replacement.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct FileStamp {
    len: u64,
    modified: Option<SystemTime>,
    inode: u64,
}

fn storage_err(action: &str, path: &Path, err: &std::io::Error) -> CoreError {
    CoreError::Storage(format!("failed to {action} {}: {err}", path.display()))
}

fn stamp_of(meta: &fs::Metadata) -> FileStamp {
    #[cfg(unix)]
    let inode = std::os::unix::fs::MetadataExt::ino(meta);
    #[cfg(not(unix))]
    let inode = 0;
    FileStamp {
        len: meta.len(),
        modified: meta.modified().ok(),
        inode,
    }
}

/// Returns the stamp of the current keyring file, or `None` if it does not exist.
pub(crate) fn current_stamp(path: &Path) -> Result<Option<FileStamp>, CoreError> {
    match fs::metadata(path) {
        Ok(meta) => Ok(Some(stamp_of(&meta))),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(None),
        Err(e) => Err(storage_err("stat keyring", path, &e)),
    }
}

/// Reads and decodes the keyring file, returning `None` if it does not exist.
pub(crate) fn read_slots(path: &Path) -> Result<Option<(Slots, FileStamp)>, CoreError> {
    use std::io::Read as _;
    let mut file = match File::open(path) {
        Ok(file) => file,
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(storage_err("read keyring", path, &e)),
    };
    // Stamp the opened handle, not the path, so a concurrent rename cannot pair old bytes with
    // the new file's identity.
    let meta = file
        .metadata()
        .map_err(|e| storage_err("stat keyring", path, &e))?;
    let capacity = usize::try_from(meta.len()).unwrap_or(0).saturating_add(1);
    let mut raw = Zeroizing::new(Vec::with_capacity(capacity));
    file.read_to_end(&mut raw)
        .map_err(|e| storage_err("read keyring", path, &e))?;
    Ok(Some((decode_keyring_bytes(&raw)?, stamp_of(&meta))))
}

fn parent_of(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."))
}

/// Builds the hidden sibling path `.{name}{suffix}`.
fn sibling(path: &Path, suffix: &str) -> PathBuf {
    let mut name = OsString::from(".");
    name.push(path.file_name().unwrap_or_default());
    name.push(suffix);
    parent_of(path).join(name)
}

fn private_options() -> OpenOptions {
    let mut opts = OpenOptions::new();
    opts.write(true);
    #[cfg(unix)]
    std::os::unix::fs::OpenOptionsExt::mode(&mut opts, 0o600);
    opts
}

const ALLOW_LEASE_LOCK_VAR: &str = "WARPTILE_ALLOW_LEASE_LOCK";
const LEASE_FALLBACK_WAIT: Duration = Duration::from_secs(10);

fn allow_lease_only_lock() -> bool {
    std::env::var(ALLOW_LEASE_LOCK_VAR).is_ok_and(|v| v.trim() == "1")
}

/// Exclusive cross-process writer lock, released when dropped.
#[derive(Debug)]
pub(crate) struct KeyringLock {
    _file: Option<File>,
    lease_path: Option<PathBuf>,
}

impl Drop for KeyringLock {
    fn drop(&mut self) {
        if let Some(path) = self.lease_path.take() {
            let _ = fs::remove_file(path);
        }
    }
}

impl KeyringLock {
    /// Blocks until the exclusive writer lock of the keyring at `path` is held.
    pub(crate) fn acquire(path: &Path) -> Result<Self, CoreError> {
        match Self::try_open(path) {
            Ok(lock) => Ok(lock),
            Err(e) if e.kind() == ErrorKind::Unsupported => {
                if !allow_lease_only_lock() {
                    return Err(CoreError::Storage(format!(
                        "refusing to write keyring {}: cross-node file locking (flock) is \
                         unsupported on this filesystem ({e}). Mount with flock enabled (e.g. \
                         Lustre `-o flock`) or set {ALLOW_LEASE_LOCK_VAR}=1 to opt in to \
                         lease-file locking",
                        path.display()
                    )));
                }
                Self::acquire_lease_fallback(path)
            }
            Err(e) => Err(storage_err("lock keyring", path, &e)),
        }
    }

    /// Like [`Self::acquire`], but returns `None` where this process may not write next to the
    /// keyring (read-only media or directory) or advisory locks are unsupported (`ENOSYS`, e.g.
    /// Lustre without `-o flock`), so read-only use keeps working.
    pub(crate) fn acquire_if_writable(path: &Path) -> Result<Option<Self>, CoreError> {
        match Self::try_open(path) {
            Ok(lock) => Ok(Some(lock)),
            Err(e) if e.kind() == ErrorKind::Unsupported && allow_lease_only_lock() => {
                Self::acquire_lease_fallback(path).map(Some)
            }
            Err(e)
                if matches!(
                    e.kind(),
                    ErrorKind::PermissionDenied
                        | ErrorKind::ReadOnlyFilesystem
                        | ErrorKind::Unsupported
                ) =>
            {
                Ok(None)
            }
            Err(e) => Err(storage_err("lock keyring", path, &e)),
        }
    }

    fn try_open(path: &Path) -> std::io::Result<Self> {
        let file = private_options()
            .create(true)
            .truncate(false)
            .open(sibling(path, ".lock"))?;
        file.lock()?;
        Ok(Self {
            _file: Some(file),
            lease_path: None,
        })
    }

    fn acquire_lease_fallback(path: &Path) -> Result<Self, CoreError> {
        let lease_path = sibling(path, ".lease");
        let started = Instant::now();
        loop {
            match private_options().create_new(true).open(&lease_path) {
                Ok(_file) => {
                    return Ok(Self {
                        _file: None,
                        lease_path: Some(lease_path),
                    });
                }
                Err(e) if e.kind() == ErrorKind::AlreadyExists => {
                    if started.elapsed() >= LEASE_FALLBACK_WAIT {
                        return Err(CoreError::Storage(format!(
                            "timed out waiting for the keyring lease {0}; another command is \
                             changing the keys, or one was killed while it did. If no warptile \
                             command runs on any machine that uses this keyring, remove {0}",
                            lease_path.display()
                        )));
                    }
                    thread::sleep(Duration::from_millis(25));
                }
                Err(e) => return Err(storage_err("lock keyring", path, &e)),
            }
        }
    }
}

/// Deletes temporary keyring copies left behind by a crashed writer.
///
/// Each such file holds a full copy of every key, so an orphan would survive a later shred. The
/// caller must hold `_lock`: no live writer can then own a temporary file.
pub(crate) fn remove_stale_temps(path: &Path, _lock: &KeyringLock) -> Result<(), CoreError> {
    let parent = parent_of(path);
    let prefix_path = sibling(path, ".tmp.");
    let prefix = prefix_path
        .file_name()
        .unwrap_or_default()
        .as_encoded_bytes();
    let entries = fs::read_dir(parent).map_err(|e| storage_err("list directory", parent, &e))?;
    let mut removed = false;
    for entry in entries {
        let entry = entry.map_err(|e| storage_err("list directory", parent, &e))?;
        let name = entry.file_name();
        let is_temp = name
            .as_encoded_bytes()
            .strip_prefix(prefix)
            .is_some_and(|hex| !hex.is_empty() && hex.iter().all(u8::is_ascii_hexdigit));
        if is_temp {
            let stale = entry.path();
            match fs::remove_file(&stale) {
                Ok(()) => removed = true,
                Err(e) if e.kind() == ErrorKind::NotFound => {}
                Err(e) => return Err(storage_err("remove stale keyring temp file", &stale, &e)),
            }
        }
    }
    if removed {
        sync_dir(parent)?;
    }
    Ok(())
}

fn encode_keyring_bytes(slots: &Slots) -> Zeroizing<Vec<u8>> {
    let mut subjects: Vec<GlobalSubjectId> = slots.keys().copied().collect();
    subjects.sort_unstable();
    let cap = 20_usize.saturating_add(subjects.len().saturating_mul(41));
    let mut buf = Zeroizing::new(Vec::with_capacity(cap));
    buf.extend_from_slice(&MAGIC_KEYRING_V1);
    let count = u64::try_from(subjects.len()).unwrap_or(u64::MAX);
    buf.extend_from_slice(&count.to_le_bytes());
    for subject in subjects {
        if let Some(slot) = slots.get(&subject) {
            buf.extend_from_slice(&subject.0.to_le_bytes());
            match slot {
                KekSlot::Active(kek) => {
                    buf.push(SLOT_ACTIVE);
                    buf.extend_from_slice(kek.as_slice());
                }
                KekSlot::Shredded => {
                    buf.push(SLOT_SHREDDED);
                }
            }
        }
    }
    let crc = crc32fast::hash(&buf);
    buf.extend_from_slice(&crc.to_le_bytes());
    buf
}

fn decode_keyring_bytes(bytes: &[u8]) -> Result<Slots, CoreError> {
    CoreError::reject_newer(MAGIC_KEYRING_V1, bytes)?;
    let body_len = bytes.len().checked_sub(4).ok_or(CoreError::WireEof {
        needed: 20,
        remaining: bytes.len(),
    })?;
    let (body, crc_bytes) = bytes.split_at(body_len);
    let expected_crc = u32::from_le_bytes(WireCursor::new(crc_bytes).read_array::<4>()?);
    verify_crc32(body, expected_crc)?;

    let mut cur = WireCursor::new(body);
    cur.expect_magic(MAGIC_KEYRING_V1)?;
    let count_u64 = cur.read_u64()?;
    let count = usize::try_from(count_u64).map_err(|_| CoreError::IntegerOverflow {
        context: "keyring entry count (usize)",
    })?;
    let min_needed = count
        .checked_mul(MIN_ENTRY_BYTES)
        .ok_or(CoreError::IntegerOverflow {
            context: "keyring minimum byte bound",
        })?;
    if min_needed > cur.remaining() {
        return Err(CoreError::WireEof {
            needed: min_needed,
            remaining: cur.remaining(),
        });
    }
    let mut slots = HashMap::with_capacity(count);
    for _ in 0..count {
        let subject = GlobalSubjectId(cur.read_u64()?);
        let slot = match cur.read_u8()? {
            SLOT_ACTIVE => {
                let raw_kek = cur.read_slice(32)?;
                let mut boxed = new_boxed_key();
                boxed.copy_from_slice(raw_kek);
                KekSlot::Active(boxed)
            }
            SLOT_SHREDDED => KekSlot::Shredded,
            other => {
                return Err(CoreError::Codec(format!(
                    "unknown keyring slot state {other}"
                )));
            }
        };
        if slots.insert(subject, slot).is_some() {
            return Err(CoreError::Codec(format!(
                "duplicate subject {subject} in keyring"
            )));
        }
    }
    if !cur.is_eof() {
        return Err(CoreError::Codec(
            "trailing bytes in keyring file".to_owned(),
        ));
    }
    Ok(slots)
}

/// Atomically replaces the keyring file with `slots`; the caller must hold `_lock`.
///
/// An error from the final directory `fsync` is returned even though the new file is already
/// visible: the caller must not assume the change survives power loss.
pub(crate) fn persist_slots(
    path: &Path,
    slots: &Slots,
    _lock: &KeyringLock,
) -> Result<FileStamp, CoreError> {
    let encoded = encode_keyring_bytes(slots);
    let mut rnd = [0_u8; 8];
    fill_random(&mut rnd)?;
    let tmp_path = sibling(path, &format!(".tmp.{:016x}", u64::from_le_bytes(rnd)));
    let stamp = match write_temp(&tmp_path, &encoded).and_then(|stamp| {
        fs::rename(&tmp_path, path).map_err(|e| storage_err("replace keyring", path, &e))?;
        Ok(stamp)
    }) {
        Ok(stamp) => stamp,
        Err(err) => {
            let _ = fs::remove_file(&tmp_path);
            return Err(err);
        }
    };
    sync_dir(parent_of(path))?;
    Ok(stamp)
}

fn write_temp(tmp_path: &Path, encoded: &[u8]) -> Result<FileStamp, CoreError> {
    let mut file = private_options()
        .create_new(true)
        .open(tmp_path)
        .map_err(|e| storage_err("create keyring temp file", tmp_path, &e))?;
    // The create mode is masked by the umask, so set the exact mode as well.
    ensure_private_permissions(tmp_path)?;
    file.write_all(encoded)
        .and_then(|()| file.sync_all())
        .map_err(|e| storage_err("write keyring temp file", tmp_path, &e))?;
    let meta = file
        .metadata()
        .map_err(|e| storage_err("stat keyring temp file", tmp_path, &e))?;
    Ok(stamp_of(&meta))
}

#[cfg(unix)]
pub(crate) fn ensure_private_permissions(path: &Path) -> Result<(), CoreError> {
    use std::os::unix::fs::PermissionsExt as _;
    fs::set_permissions(path, fs::Permissions::from_mode(0o600)).map_err(|e| {
        CoreError::Storage(format!(
            "failed to enforce 0600 permissions on {}: {e}",
            path.display()
        ))
    })
}

#[cfg(not(unix))]
pub(crate) fn ensure_private_permissions(_path: &Path) -> Result<(), CoreError> {
    Ok(())
}

#[cfg(unix)]
fn sync_dir(dir: &Path) -> Result<(), CoreError> {
    File::open(dir)
        .and_then(|d| d.sync_all())
        .map_err(|e| storage_err("fsync keyring directory", dir, &e))
}

#[cfg(not(unix))]
fn sync_dir(_dir: &Path) -> Result<(), CoreError> {
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn a_lease_that_was_left_behind_is_named() {
        let dir = tempfile::tempdir().unwrap();
        let keyring = dir.path().join("k.wkey");
        let lease = sibling(&keyring, ".lease");
        fs::write(&lease, "").unwrap();
        let error = KeyringLock::acquire_lease_fallback(&keyring).unwrap_err();
        let advice = format!("remove {}", lease.display());
        assert!(error.to_string().contains(&advice), "{error}");
        // It may belong to a live writer.
        assert!(lease.exists());
    }
}
