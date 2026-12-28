//! Persistent disk-backed per-subject KEK store with atomic `0600` durability and GDPR shredding.
//!
//! [`FileEnvelopeKeyring`] stores active per-subject 32-byte key-encryption keys (KEKs) and
//! permanent crypto-shred tombstones in a CRC32-verified binary file (`MAGIC_KEYRING_V1`).
//!
//! Several instances may share one file. Every mutation (`provision_subject`, `import_kek`,
//! `shred`, or lazy first-write provisioning inside [`EnvelopeCryptor::encrypt_with_aad`]) takes
//! an exclusive lock on a sibling lock file, re-reads the file, merges it (a tombstone on either
//! side always wins), applies the change, and commits by:
//!
//! 1. Serializing into a [`zeroize::Zeroizing`] buffer (wiped on drop),
//! 2. Creating a sibling temporary file with `O_CREAT | O_EXCL` and Unix mode `0600`,
//! 3. `write_all` + `File::sync_all`,
//! 4. Atomic POSIX `rename` over the target keyring path + parent-directory `sync_all`.
//!
//! Reads notice a replaced file by its identity and reload it, so a shred by one instance also
//! stops the others. Orphan temporary files hold every key and are deleted on open and on each
//! mutation. Deleted blocks are not overwritten: use an encrypted volume where remanence matters.

use std::fmt;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::{RwLock, RwLockReadGuard, RwLockWriteGuard};

use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId};
use zeroize::Zeroize as _;

use crate::crypto::{
    BoxedKey, KekSlot, collect_missing_subjects, generate_batch_keks, new_boxed_key, open_envelope,
    open_envelope_with_aad, seal_envelope, seal_envelope_with_aad,
};
pub use crate::keyring_disk::MAGIC_KEYRING_V1;
use crate::keyring_disk::{
    FileStamp, KeyringLock, Slots, current_stamp, ensure_private_permissions, persist_slots,
    read_slots, remove_stale_temps,
};

/// Slot table plus the identity of the file version it reflects.
#[derive(Default)]
struct KeyringState {
    slots: Slots,
    stamp: Option<FileStamp>,
}

impl KeyringState {
    /// Merges a newer file version: tombstones from either side win, then file keys win.
    fn merge(&mut self, disk: Slots, stamp: FileStamp) {
        for (subject, slot) in disk {
            if !matches!(self.slots.get(&subject), Some(KekSlot::Shredded)) {
                self.slots.insert(subject, slot);
            }
        }
        self.stamp = Some(stamp);
    }

    fn reload(&mut self, path: &Path) -> Result<(), CoreError> {
        if let Some((disk, stamp)) = read_slots(path)? {
            self.merge(disk, stamp);
        }
        Ok(())
    }
}

/// Persistent disk-backed [`EnvelopeCryptor`] storing per-subject KEKs and GDPR shred tombstones.
///
/// Unlike [`crate::InMemoryEnvelopeKeyring`], [`FileEnvelopeKeyring`] survives process restarts
/// and auto-provisions unknown (non-shredded) subjects on `encrypt` / `encrypt_with_aad` so
/// trait-object callers (`&dyn EnvelopeCryptor`) can ingest new subjects seamlessly.
///
/// Uses an internal [`RwLock`] and clones the 32-byte zeroizing KEK before running AEAD so
/// multi-threaded encryption/decryption scales across cores without lock contention.
pub struct FileEnvelopeKeyring {
    path: PathBuf,
    state: RwLock<KeyringState>,
}

impl fmt::Debug for FileEnvelopeKeyring {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (active, shredded) = self.read_lock().map_or((0, 0), |state| {
            let shredded = state
                .slots
                .values()
                .filter(|s| matches!(s, KekSlot::Shredded))
                .count();
            (state.slots.len().saturating_sub(shredded), shredded)
        });
        f.debug_struct("FileEnvelopeKeyring")
            .field("path", &self.path)
            .field("active_subjects", &active)
            .field("shredded_subjects", &shredded)
            .finish_non_exhaustive()
    }
}

impl FileEnvelopeKeyring {
    /// Opens an existing keyring file at `path`, or initializes and persists a new `0600` keyring
    /// file if `path` does not yet exist.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O failure, or [`CoreError::InvalidMagic`],
    /// [`CoreError::ChecksumMismatch`], [`CoreError::WireEof`], or [`CoreError::Codec`] if an
    /// existing keyring file is corrupted.
    pub fn open(path: impl Into<PathBuf>) -> Result<Self, CoreError> {
        let path = path.into();
        if current_stamp(&path)?.is_none()
            && let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent).map_err(|e| {
                CoreError::Storage(format!(
                    "failed to create keyring directory {}: {e}",
                    parent.display()
                ))
            })?;
        }
        let lock = KeyringLock::acquire_if_writable(&path)?;
        if let Some(lock) = &lock {
            remove_stale_temps(&path, lock)?;
        }
        let mut state = KeyringState::default();
        state.reload(&path)?;
        if state.stamp.is_some() {
            // Without write access the mode cannot be repaired; reading must still work.
            if lock.is_some() {
                ensure_private_permissions(&path)?;
            }
        } else {
            let lock = match lock {
                Some(lock) => lock,
                None => KeyringLock::acquire(&path)?,
            };
            state.stamp = Some(persist_slots(&path, &state.slots, &lock)?);
        }
        Ok(Self {
            path,
            state: RwLock::new(state),
        })
    }

    /// Opens an existing keyring file at `path` for reading without taking the keyring lock,
    /// scanning for stale temporary files, or changing file permissions.
    ///
    /// Suitable for parallel read-only jobs and read-only or lockless filesystems (e.g. Lustre
    /// without `-o flock`).
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if `path` does not exist, [`CoreError::Storage`] on I/O
    /// failure, or [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`],
    /// [`CoreError::WireEof`], or [`CoreError::Codec`] if the keyring file is corrupted.
    pub fn open_readonly(path: impl AsRef<Path>) -> Result<Self, CoreError> {
        let path = path.as_ref().to_path_buf();
        let mut state = KeyringState::default();
        state.reload(&path)?;
        if state.stamp.is_none() {
            return Err(CoreError::NotFound(format!(
                "keyring file {}",
                path.display()
            )));
        }
        Ok(Self {
            path,
            state: RwLock::new(state),
        })
    }

    /// Returns the backing filesystem path of this keyring.
    #[must_use]
    pub fn path(&self) -> &Path {
        &self.path
    }

    fn read_lock(&self) -> Result<RwLockReadGuard<'_, KeyringState>, CoreError> {
        self.state
            .read()
            .map_err(|_| CoreError::Storage("file envelope keyring rwlock poisoned".to_owned()))
    }

    fn write_lock(&self) -> Result<RwLockWriteGuard<'_, KeyringState>, CoreError> {
        self.state
            .write()
            .map_err(|_| CoreError::Storage("file envelope keyring rwlock poisoned".to_owned()))
    }

    /// Returns a read guard whose slots reflect the current file version.
    ///
    /// Costs one `stat` when nothing changed. A missing file keeps the in-memory keys.
    fn fresh(&self) -> Result<RwLockReadGuard<'_, KeyringState>, CoreError> {
        let on_disk = current_stamp(&self.path)?;
        let guard = self.read_lock()?;
        if on_disk.is_none() || on_disk == guard.stamp {
            return Ok(guard);
        }
        drop(guard);
        self.write_lock()?.reload(&self.path)?;
        self.read_lock()
    }

    /// Runs `change` on the merged slots under the cross-process lock and commits the result.
    ///
    /// `change` returns the subjects it added; they are rolled back in memory if the commit
    /// fails, so an unpersisted key is never used. Returning an empty list skips the write.
    fn commit(
        &self,
        change: impl FnOnce(&mut Slots) -> Result<Vec<GlobalSubjectId>, CoreError>,
    ) -> Result<usize, CoreError> {
        let mut state = self.write_lock()?;
        let lock = KeyringLock::acquire(&self.path)?;
        remove_stale_temps(&self.path, &lock)?;
        state.reload(&self.path)?;
        let added = change(&mut state.slots)?;
        if added.is_empty() {
            return Ok(0);
        }
        match persist_slots(&self.path, &state.slots, &lock) {
            Ok(stamp) => {
                state.stamp = Some(stamp);
                Ok(added.len())
            }
            Err(err) => {
                for subject in &added {
                    state.slots.remove(subject);
                }
                // The file may or may not hold the change, so force a reload before next use.
                state.stamp = None;
                Err(err)
            }
        }
    }

    /// Generates and persists a random 32-byte KEK for `subject` if none exists (idempotent).
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if `subject` was shredded, or [`CoreError::Storage`]
    /// if randomness or atomic persistence fails.
    pub fn provision_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        let _ = self.get_or_provision_kek(subject)?;
        Ok(())
    }

    /// Pre-provisions active 32-byte KEKs for all unprovisioned subjects in `subjects` in a
    /// single write-lock acquisition and a single atomic disk write (`persist_slots`).
    ///
    /// Returns the count of newly provisioned subjects. Fails atomically without mutating memory
    /// or disk if any subject in `subjects` was permanently shredded.
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if any subject was shredded, or [`CoreError::Storage`]
    /// if randomness, lock acquisition, or atomic persistence fails.
    pub fn provision_subjects_batch(
        &self,
        subjects: &[GlobalSubjectId],
    ) -> Result<usize, CoreError> {
        if subjects.is_empty() {
            return Ok(0);
        }
        self.commit(|slots| {
            let missing = collect_missing_subjects(slots, subjects)?;
            let keks = generate_batch_keks(missing.len())?;
            for (&subject, kek) in missing.iter().zip(keks) {
                slots.insert(subject, KekSlot::Active(kek));
            }
            Ok(missing)
        })
    }

    fn get_or_provision_kek(&self, subject: GlobalSubjectId) -> Result<BoxedKey, CoreError> {
        if self.fresh()?.slots.contains_key(&subject) {
            return self.clone_active_kek(subject);
        }
        self.provision_subjects_batch(&[subject])?;
        self.clone_active_kek(subject)
    }

    fn clone_active_kek(&self, subject: GlobalSubjectId) -> Result<BoxedKey, CoreError> {
        match self.fresh()?.slots.get(&subject) {
            Some(KekSlot::Active(kek)) => Ok(kek.clone()),
            Some(KekSlot::Shredded) => Err(CoreError::CryptoShredded(subject)),
            None => Err(CoreError::NotFound(format!(
                "no envelope KEK provisioned for subject {subject}"
            ))),
        }
    }

    /// Imports and persists an externally managed 32-byte KEK for `subject`.
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if `subject` was shredded, or [`CoreError::Storage`]
    /// if atomic persistence fails.
    pub fn import_kek(&self, subject: GlobalSubjectId, mut kek: [u8; 32]) -> Result<(), CoreError> {
        let mut boxed = new_boxed_key();
        boxed.copy_from_slice(&kek);
        kek.zeroize();

        self.commit(|slots| {
            if matches!(slots.get(&subject), Some(KekSlot::Shredded)) {
                return Err(CoreError::CryptoShredded(subject));
            }
            slots.insert(subject, KekSlot::Active(boxed));
            Ok(vec![subject])
        })?;
        Ok(())
    }

    /// Returns `true` if `subject` currently has an active KEK.
    #[must_use]
    pub fn has_active_kek(&self, subject: GlobalSubjectId) -> bool {
        self.fresh()
            .is_ok_and(|state| matches!(state.slots.get(&subject), Some(KekSlot::Active(_))))
    }

    /// Runs `f` with a zeroizing copy of `subject`'s active KEK (releasing the keyring read lock
    /// before invoking `f`).
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] for shredded subjects, [`CoreError::NotFound`] for
    /// unknown subjects, or any error produced by `f`.
    pub fn with_kek<R>(
        &self,
        subject: GlobalSubjectId,
        f: impl FnOnce(&[u8; 32]) -> Result<R, CoreError>,
    ) -> Result<R, CoreError> {
        let kek = self.clone_active_kek(subject)?;
        f(&kek)
    }

    /// Permanently destroys `subject`'s KEK in memory and atomically rewrites the keyring file on
    /// disk without the key, recording an irreversible shred tombstone.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the lock is poisoned or atomic persistence fails.
    pub fn shred(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        let mut state = self.write_lock()?;
        // Drop any active KEK first (Zeroizing wipes the heap allocation), so this instance
        // fails closed even if the file cannot be updated.
        drop(state.slots.insert(subject, KekSlot::Shredded));
        let lock = KeyringLock::acquire(&self.path)?;
        remove_stale_temps(&self.path, &lock)?;
        state.reload(&self.path)?;
        state.stamp = Some(persist_slots(&self.path, &state.slots, &lock)?);
        Ok(())
    }

    /// Returns `true` if `subject`'s KEK has been permanently shredded.
    #[must_use]
    pub fn is_shredded(&self, subject: GlobalSubjectId) -> bool {
        self.fresh()
            .is_ok_and(|state| matches!(state.slots.get(&subject), Some(KekSlot::Shredded)))
    }
}

impl EnvelopeCryptor for FileEnvelopeKeyring {
    fn encrypt(&self, subject: GlobalSubjectId, plaintext: &[u8]) -> Result<Vec<u8>, CoreError> {
        let kek = self.get_or_provision_kek(subject)?;
        seal_envelope(&kek, subject, plaintext)
    }

    fn decrypt(&self, subject: GlobalSubjectId, envelope: &[u8]) -> Result<Vec<u8>, CoreError> {
        let kek = self.clone_active_kek(subject)?;
        open_envelope(&kek, subject, envelope)
    }

    fn encrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        plaintext: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        let kek = self.get_or_provision_kek(subject)?;
        seal_envelope_with_aad(&kek, subject, plaintext, aad)
    }

    fn decrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        envelope: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        let kek = self.clone_active_kek(subject)?;
        open_envelope_with_aad(&kek, subject, envelope, aad)
    }

    fn shred_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        self.shred(subject)
    }

    fn is_shredded(&self, subject: GlobalSubjectId) -> bool {
        Self::is_shredded(self, subject)
    }

    fn provision_subjects_batch(&self, subjects: &[GlobalSubjectId]) -> Result<usize, CoreError> {
        Self::provision_subjects_batch(self, subjects)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use tempfile::TempDir;
    use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId};

    use super::FileEnvelopeKeyring;
    use crate::keyring_disk::KeyringLock;

    #[test]
    fn open_readonly_works_while_writer_holds_lock() {
        let dir = TempDir::new().unwrap();
        let path = dir.path().join("keyring.wkey");
        let subject = GlobalSubjectId(42);
        let writer = FileEnvelopeKeyring::open(&path).unwrap();
        let envelope = writer.encrypt(subject, b"clinical-payload").unwrap();

        // Hold the exclusive cross-process lock; open_readonly must neither block nor fail.
        let _lock = KeyringLock::acquire(&path).unwrap();
        let reader = FileEnvelopeKeyring::open_readonly(&path).unwrap();
        assert!(reader.has_active_kek(subject));
        assert_eq!(
            reader.decrypt(subject, &envelope).unwrap(),
            b"clinical-payload"
        );
    }

    #[test]
    fn open_readonly_missing_file_returns_not_found_without_creating_lock() {
        let dir = TempDir::new().unwrap();
        let missing = dir.path().join("absent.wkey");
        let err = FileEnvelopeKeyring::open_readonly(&missing).unwrap_err();
        assert!(matches!(err, CoreError::NotFound(_)), "{err}");
        assert!(!missing.exists());
        assert!(!dir.path().join(".absent.wkey.lock").exists());
    }
}
