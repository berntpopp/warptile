//! Persistent disk-backed per-subject KEK store with atomic `0600` durability and GDPR shredding.
//!
//! [`FileEnvelopeKeyring`] stores active per-subject 32-byte key-encryption keys (KEKs) and
//! permanent crypto-shred tombstones in a CRC32-verified binary file (`MAGIC_KEYRING_V1`).
//! Every mutation (`provision_subject`, `import_kek`, `shred`, or lazy first-write provisioning
//! inside [`EnvelopeCryptor::encrypt_with_aad`]) is committed atomically via:
//!
//! 1. Serializing into a [`Zeroizing<Vec<u8>>`] buffer (wiped on drop),
//! 2. Creating a sibling temporary file with `O_CREAT | O_EXCL` and Unix mode `0600`,
//! 3. `write_all` + `File::sync_all`,
//! 4. Atomic POSIX `rename` over the target keyring path + parent-directory `sync_all`.

use std::collections::HashMap;
use std::fmt;
use std::fs::{self, OpenOptions};
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::{RwLock, RwLockReadGuard, RwLockWriteGuard};

use warptile_core::wire::{WireCursor, verify_crc32};
use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId};
use zeroize::{Zeroize as _, Zeroizing};

use crate::crypto::{
    BoxedKey, KekSlot, collect_missing_subjects, fill_random, generate_batch_keks, new_boxed_key,
    open_envelope, open_envelope_with_aad, seal_envelope, seal_envelope_with_aad,
};

/// Binary magic header for [`FileEnvelopeKeyring`] v1 files.
pub const MAGIC_KEYRING_V1: [u8; 8] = *b"WKEY\x01\x00\x00\x00";

const SLOT_ACTIVE: u8 = 1;
const SLOT_SHREDDED: u8 = 2;
const MIN_ENTRY_BYTES: usize = 9;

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
    slots: RwLock<HashMap<GlobalSubjectId, KekSlot>>,
}

impl fmt::Debug for FileEnvelopeKeyring {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (active, shredded) = self.read_lock().map_or((0, 0), |slots| {
            let shredded = slots
                .values()
                .filter(|s| matches!(s, KekSlot::Shredded))
                .count();
            (slots.len().saturating_sub(shredded), shredded)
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
        match fs::read(&path) {
            Ok(raw_vec) => {
                let raw = Zeroizing::new(raw_vec);
                ensure_private_permissions(&path)?;
                let slots = decode_keyring_bytes(&raw)?;
                Ok(Self {
                    path,
                    slots: RwLock::new(slots),
                })
            }
            Err(err) if err.kind() == std::io::ErrorKind::NotFound => {
                if let Some(parent) = path.parent()
                    && !parent.as_os_str().is_empty()
                {
                    fs::create_dir_all(parent).map_err(|e| {
                        CoreError::Storage(format!(
                            "failed to create keyring directory {}: {e}",
                            parent.display()
                        ))
                    })?;
                }
                let slots = HashMap::new();
                persist_slots(&path, &slots)?;
                Ok(Self {
                    path,
                    slots: RwLock::new(slots),
                })
            }
            Err(err) => Err(CoreError::Storage(format!(
                "failed to read keyring {}: {err}",
                path.display()
            ))),
        }
    }

    /// Returns the backing filesystem path of this keyring.
    #[must_use]
    pub fn path(&self) -> &Path {
        &self.path
    }

    fn read_lock(
        &self,
    ) -> Result<RwLockReadGuard<'_, HashMap<GlobalSubjectId, KekSlot>>, CoreError> {
        self.slots
            .read()
            .map_err(|_| CoreError::Storage("file envelope keyring rwlock poisoned".to_owned()))
    }

    fn write_lock(
        &self,
    ) -> Result<RwLockWriteGuard<'_, HashMap<GlobalSubjectId, KekSlot>>, CoreError> {
        self.slots
            .write()
            .map_err(|_| CoreError::Storage("file envelope keyring rwlock poisoned".to_owned()))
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
        let mut slots = self.write_lock()?;
        let missing = collect_missing_subjects(&slots, subjects)?;
        if missing.is_empty() {
            return Ok(0);
        }
        let keks = generate_batch_keks(missing.len())?;
        for (&subject, kek) in missing.iter().zip(keks) {
            slots.insert(subject, KekSlot::Active(kek));
        }
        if let Err(err) = persist_slots(&self.path, &slots) {
            for subject in &missing {
                slots.remove(subject);
            }
            return Err(err);
        }
        Ok(missing.len())
    }

    fn get_or_provision_kek(&self, subject: GlobalSubjectId) -> Result<BoxedKey, CoreError> {
        {
            let slots = self.read_lock()?;
            match slots.get(&subject) {
                Some(KekSlot::Active(kek)) => return Ok(kek.clone()),
                Some(KekSlot::Shredded) => return Err(CoreError::CryptoShredded(subject)),
                None => {}
            }
        }
        let mut slots = self.write_lock()?;
        self.ensure_active_locked(&mut slots, subject)
    }

    fn clone_active_kek(&self, subject: GlobalSubjectId) -> Result<BoxedKey, CoreError> {
        let slots = self.read_lock()?;
        match slots.get(&subject) {
            Some(KekSlot::Active(kek)) => Ok(kek.clone()),
            Some(KekSlot::Shredded) => Err(CoreError::CryptoShredded(subject)),
            None => Err(CoreError::NotFound(format!(
                "no envelope KEK provisioned for subject {subject}"
            ))),
        }
    }

    fn ensure_active_locked(
        &self,
        slots: &mut HashMap<GlobalSubjectId, KekSlot>,
        subject: GlobalSubjectId,
    ) -> Result<BoxedKey, CoreError> {
        match slots.get(&subject) {
            Some(KekSlot::Shredded) => Err(CoreError::CryptoShredded(subject)),
            Some(KekSlot::Active(kek)) => Ok(kek.clone()),
            None => {
                let mut kek = new_boxed_key();
                fill_random(kek.as_mut_slice())?;
                let copy = kek.clone();
                slots.insert(subject, KekSlot::Active(kek));
                if let Err(err) = persist_slots(&self.path, slots) {
                    slots.remove(&subject);
                    return Err(err);
                }
                Ok(copy)
            }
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

        let mut slots = self.write_lock()?;
        if matches!(slots.get(&subject), Some(KekSlot::Shredded)) {
            return Err(CoreError::CryptoShredded(subject));
        }
        let previous = slots.insert(subject, KekSlot::Active(boxed));
        if let Err(err) = persist_slots(&self.path, &slots) {
            if let Some(prev) = previous {
                slots.insert(subject, prev);
            } else {
                slots.remove(&subject);
            }
            return Err(err);
        }
        Ok(())
    }

    /// Returns `true` if `subject` currently has an active KEK.
    #[must_use]
    pub fn has_active_kek(&self, subject: GlobalSubjectId) -> bool {
        self.read_lock()
            .is_ok_and(|slots| matches!(slots.get(&subject), Some(KekSlot::Active(_))))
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
        let mut slots = self.write_lock()?;
        // Drop any active KEK immediately (Zeroizing wipes the heap allocation fail-closed).
        drop(slots.insert(subject, KekSlot::Shredded));
        persist_slots(&self.path, &slots)
    }

    /// Returns `true` if `subject`'s KEK has been permanently shredded.
    #[must_use]
    pub fn is_shredded(&self, subject: GlobalSubjectId) -> bool {
        self.read_lock()
            .is_ok_and(|slots| matches!(slots.get(&subject), Some(KekSlot::Shredded)))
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

fn encode_keyring_bytes(slots: &HashMap<GlobalSubjectId, KekSlot>) -> Zeroizing<Vec<u8>> {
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

fn decode_keyring_bytes(bytes: &[u8]) -> Result<HashMap<GlobalSubjectId, KekSlot>, CoreError> {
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

fn persist_slots(path: &Path, slots: &HashMap<GlobalSubjectId, KekSlot>) -> Result<(), CoreError> {
    let encoded = encode_keyring_bytes(slots);
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let base_name = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("keyring");
    let mut rnd = [0_u8; 8];
    fill_random(&mut rnd)?;
    let nonce = u64::from_le_bytes(rnd);
    let tmp_path = parent.join(format!(".{base_name}.tmp.{nonce:016x}"));

    let write_res = (|| -> Result<(), CoreError> {
        let mut opts = OpenOptions::new();
        opts.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt as _;
            opts.mode(0o600);
        }
        let mut file = opts.open(&tmp_path).map_err(|e| {
            CoreError::Storage(format!(
                "failed to create keyring temp file {}: {e}",
                tmp_path.display()
            ))
        })?;
        file.write_all(&encoded).map_err(|e| {
            CoreError::Storage(format!(
                "failed to write keyring temp file {}: {e}",
                tmp_path.display()
            ))
        })?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;
            file.set_permissions(fs::Permissions::from_mode(0o600))
                .map_err(|e| {
                    CoreError::Storage(format!(
                        "failed to enforce 0600 permissions on {}: {e}",
                        tmp_path.display()
                    ))
                })?;
        }
        file.sync_all().map_err(|e| {
            CoreError::Storage(format!(
                "failed to fsync keyring temp file {}: {e}",
                tmp_path.display()
            ))
        })?;
        Ok(())
    })();

    if let Err(err) = write_res {
        let _ = fs::remove_file(&tmp_path);
        return Err(err);
    }

    if let Err(err) = fs::rename(&tmp_path, path) {
        let _ = fs::remove_file(&tmp_path);
        return Err(CoreError::Storage(format!(
            "failed to atomically rename keyring {} -> {}: {err}",
            tmp_path.display(),
            path.display()
        )));
    }
    sync_parent_dir(parent);
    Ok(())
}

#[cfg(unix)]
fn ensure_private_permissions(path: &Path) -> Result<(), CoreError> {
    use std::os::unix::fs::PermissionsExt as _;
    fs::set_permissions(path, fs::Permissions::from_mode(0o600)).map_err(|e| {
        CoreError::Storage(format!(
            "failed to enforce 0600 permissions on {}: {e}",
            path.display()
        ))
    })
}

#[cfg(not(unix))]
fn ensure_private_permissions(_path: &Path) -> Result<(), CoreError> {
    Ok(())
}

#[cfg(unix)]
fn sync_parent_dir(parent: &Path) {
    if let Ok(dir) = fs::File::open(parent) {
        let _ = dir.sync_all();
    }
}

#[cfg(not(unix))]
fn sync_parent_dir(_parent: &Path) {}
