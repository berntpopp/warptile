//! Thread-safe in-memory per-subject KEK keyring and `ChaCha20-Poly1305` [`EnvelopeCryptor`].
//!
//! Uses a [`RwLock`] and clones the 32-byte zeroizing [`BoxedKey`] before running AEAD so
//! concurrent encryption/decryption threads execute in full parallel without lock contention.

use std::collections::HashMap;
use std::fmt;
use std::sync::{RwLock, RwLockReadGuard, RwLockWriteGuard};

use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId};
use zeroize::Zeroize as _;

use crate::crypto::{
    BoxedKey, KekSlot, collect_missing_subjects, fill_random, generate_batch_keks, new_boxed_key,
    open_envelope, open_envelope_with_aad, seal_envelope, seal_envelope_with_aad,
};

/// Thread-safe in-memory per-subject KEK store with permanent shred tombstones.
#[derive(Default)]
pub struct InMemoryEnvelopeKeyring {
    slots: RwLock<HashMap<GlobalSubjectId, KekSlot>>,
}

impl fmt::Debug for InMemoryEnvelopeKeyring {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (active, shredded) = self.read_lock().map_or((0, 0), |slots| {
            let shredded = slots
                .values()
                .filter(|s| matches!(s, KekSlot::Shredded))
                .count();
            (slots.len().saturating_sub(shredded), shredded)
        });
        f.debug_struct("InMemoryEnvelopeKeyring")
            .field("active_subjects", &active)
            .field("shredded_subjects", &shredded)
            .finish_non_exhaustive()
    }
}

impl InMemoryEnvelopeKeyring {
    /// Creates an empty keyring.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    fn read_lock(
        &self,
    ) -> Result<RwLockReadGuard<'_, HashMap<GlobalSubjectId, KekSlot>>, CoreError> {
        self.slots
            .read()
            .map_err(|_| CoreError::Storage("envelope keyring rwlock poisoned".to_owned()))
    }

    fn write_lock(
        &self,
    ) -> Result<RwLockWriteGuard<'_, HashMap<GlobalSubjectId, KekSlot>>, CoreError> {
        self.slots
            .write()
            .map_err(|_| CoreError::Storage("envelope keyring rwlock poisoned".to_owned()))
    }

    /// Generates a random KEK for `subject` if none exists (idempotent).
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if the subject was shredded, or
    /// [`CoreError::Storage`] if randomness or the lock is unavailable.
    pub fn provision_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        {
            let slots = self.read_lock()?;
            match slots.get(&subject) {
                Some(KekSlot::Shredded) => return Err(CoreError::CryptoShredded(subject)),
                Some(KekSlot::Active(_)) => return Ok(()),
                None => {}
            }
        }
        let mut slots = self.write_lock()?;
        match slots.get(&subject) {
            Some(KekSlot::Shredded) => Err(CoreError::CryptoShredded(subject)),
            Some(KekSlot::Active(_)) => Ok(()),
            None => {
                let mut kek = new_boxed_key();
                fill_random(kek.as_mut_slice())?;
                slots.insert(subject, KekSlot::Active(kek));
                Ok(())
            }
        }
    }

    /// Pre-provisions active KEKs for all unprovisioned subjects in `subjects` under one write
    /// lock, returning the count of newly provisioned subjects.
    ///
    /// Fails atomically without mutating any slot if any subject in `subjects` was shredded.
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if any subject was shredded, or [`CoreError::Storage`]
    /// if randomness or the lock is unavailable.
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
        let count = missing.len();
        for (subject, kek) in missing.into_iter().zip(keks) {
            slots.insert(subject, KekSlot::Active(kek));
        }
        Ok(count)
    }

    /// Imports an externally managed KEK for `subject` (e.g., from an HSM export).
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if the subject was shredded.
    pub fn import_kek(&self, subject: GlobalSubjectId, mut kek: [u8; 32]) -> Result<(), CoreError> {
        let mut boxed = new_boxed_key();
        boxed.copy_from_slice(&kek);
        kek.zeroize();

        let mut slots = self.write_lock()?;
        if matches!(slots.get(&subject), Some(KekSlot::Shredded)) {
            return Err(CoreError::CryptoShredded(subject));
        }
        // Replacing an existing `KekSlot::Active` drops and zeroizes the old heap-boxed key.
        drop(slots.insert(subject, KekSlot::Active(boxed)));
        Ok(())
    }

    /// Returns `true` if `subject` currently has an active KEK.
    #[must_use]
    pub fn has_active_kek(&self, subject: GlobalSubjectId) -> bool {
        self.read_lock()
            .is_ok_and(|slots| matches!(slots.get(&subject), Some(KekSlot::Active(_))))
    }

    /// Clones `subject`'s active zeroizing KEK under a shared read lock and drops the lock
    /// immediately before returning.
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

    /// Runs `f` with a zeroizing copy of `subject`'s active KEK (releasing the keyring read lock
    /// before invoking `f`).
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] for shredded subjects, [`CoreError::NotFound`]
    /// for unknown subjects, or any error produced by `f`.
    pub fn with_kek<R>(
        &self,
        subject: GlobalSubjectId,
        f: impl FnOnce(&[u8; 32]) -> Result<R, CoreError>,
    ) -> Result<R, CoreError> {
        let kek = self.clone_active_kek(subject)?;
        f(&kek)
    }

    /// Irreversibly zeroes and removes the subject's KEK, leaving a shred tombstone.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the keyring lock is poisoned.
    pub fn shred(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        let mut slots = self.write_lock()?;
        drop(slots.insert(subject, KekSlot::Shredded));
        Ok(())
    }

    /// Returns `true` if the subject has been shredded.
    #[must_use]
    pub fn is_shredded(&self, subject: GlobalSubjectId) -> bool {
        self.read_lock()
            .is_ok_and(|slots| matches!(slots.get(&subject), Some(KekSlot::Shredded)))
    }
}

/// `ChaCha20-Poly1305` [`EnvelopeCryptor`] backed by an [`InMemoryEnvelopeKeyring`].
#[derive(Debug, Default)]
pub struct ChaCha20EnvelopeCryptor {
    keyring: InMemoryEnvelopeKeyring,
}

impl ChaCha20EnvelopeCryptor {
    /// Creates a cryptor with an empty keyring.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Creates a cryptor over an existing keyring.
    #[must_use]
    pub const fn with_keyring(keyring: InMemoryEnvelopeKeyring) -> Self {
        Self { keyring }
    }

    /// Borrows the underlying keyring (for provisioning and imports).
    #[must_use]
    pub const fn keyring(&self) -> &InMemoryEnvelopeKeyring {
        &self.keyring
    }
}

impl EnvelopeCryptor for ChaCha20EnvelopeCryptor {
    fn encrypt(&self, subject: GlobalSubjectId, plaintext: &[u8]) -> Result<Vec<u8>, CoreError> {
        let kek = self.keyring.clone_active_kek(subject)?;
        seal_envelope(&kek, subject, plaintext)
    }

    fn decrypt(&self, subject: GlobalSubjectId, envelope: &[u8]) -> Result<Vec<u8>, CoreError> {
        let kek = self.keyring.clone_active_kek(subject)?;
        open_envelope(&kek, subject, envelope)
    }

    fn encrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        plaintext: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        let kek = self.keyring.clone_active_kek(subject)?;
        seal_envelope_with_aad(&kek, subject, plaintext, aad)
    }

    fn decrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        envelope: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        let kek = self.keyring.clone_active_kek(subject)?;
        open_envelope_with_aad(&kek, subject, envelope, aad)
    }

    fn shred_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        self.keyring.shred(subject)
    }

    fn is_shredded(&self, subject: GlobalSubjectId) -> bool {
        self.keyring.is_shredded(subject)
    }

    fn provision_subjects_batch(&self, subjects: &[GlobalSubjectId]) -> Result<usize, CoreError> {
        self.keyring.provision_subjects_batch(subjects)
    }
}
