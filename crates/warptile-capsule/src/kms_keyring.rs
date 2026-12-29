//! KMS-wrapped per-stripe keyrings (`WKEYENC1`) and lock-free read-only snapshots (for stateless
//! Beacon v2).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, RwLock};
use std::time::{SystemTime, UNIX_EPOCH};

use chacha20poly1305::aead::{Aead as _, KeyInit as _, Payload};
use chacha20poly1305::{ChaCha20Poly1305, Nonce};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId, SubjectStripeId};
use zeroize::Zeroizing;

use crate::crypto::{
    BoxedKey, fill_random, new_boxed_key, open_envelope_with_aad, seal_envelope_with_aad,
};
pub use crate::kms_provider::{
    CloudKmsSpec, KmsKekProvider, LocalKmsProvider, ReadOnlyStripeKeyring, ShredAuditCertificate,
};

/// Wire magic for KMS-wrapped per-stripe keyring blobs (`keys/s{stripe:05}.wkeyenc`).
pub const MAGIC_STRIPE_KEYRING_V1: [u8; 8] = *b"WKEYENC1";
/// Reserved system subject used by `meta_catalog` to encrypt `WCSP` sample pages.
const SYSTEM_META_KEY_SUBJECT: GlobalSubjectId = GlobalSubjectId(u64::MAX);
/// Reserved stripe hosting the system `meta_catalog` key (`GlobalSubjectId(u64::MAX)`) in
/// [`EncryptedStripeKeyring`].
pub const SYSTEM_KEYRING_STRIPE: SubjectStripeId = SubjectStripeId(u32::MAX);

fn keyring_stripe_for(subject: GlobalSubjectId) -> Result<SubjectStripeId, CoreError> {
    if subject == SYSTEM_META_KEY_SUBJECT {
        Ok(SYSTEM_KEYRING_STRIPE)
    } else {
        subject.stripe_id()
    }
}

enum StripeSlot {
    Active(BoxedKey),
    Shredded,
}

fn stripe_slots_equal(
    a: &BTreeMap<GlobalSubjectId, StripeSlot>,
    b: &BTreeMap<GlobalSubjectId, StripeSlot>,
) -> bool {
    if a.len() != b.len() {
        return false;
    }
    a.iter().zip(b.iter()).all(|((ka, va), (kb, vb))| {
        ka == kb
            && match (va, vb) {
                (StripeSlot::Shredded, StripeSlot::Shredded) => true,
                (StripeSlot::Active(xa), StripeSlot::Active(xb)) => {
                    let mut diff = 0_u8;
                    for (&x, &y) in xa.as_slice().iter().zip(xb.as_slice().iter()) {
                        diff |= x ^ y;
                    }
                    diff == 0
                }
                _ => false,
            }
    })
}

struct StripeState {
    epoch: u64,
    slots: BTreeMap<GlobalSubjectId, StripeSlot>,
}

/// Returns the canonical object-store key for a stripe's KMS-wrapped keyring blob.
#[must_use]
pub fn stripe_keyring_object_key(stripe: SubjectStripeId) -> String {
    format!("keys/s{:05}.wkeyenc", stripe.0)
}

/// Stripe-sharded KMS-wrapped keyring (`WKEYENC1`) supporting O(1) GDPR crypto-shredding,
/// keyed HMAC-SHA256 [`ShredAuditCertificate`] chaining, monotone epoch/tombstone enforcement,
/// and lock-free read-only snapshots.
pub struct EncryptedStripeKeyring {
    store_fingerprint: String,
    kms: Arc<dyn KmsKekProvider>,
    audit_hmac_key: Zeroizing<[u8; 32]>,
    stripes: RwLock<BTreeMap<SubjectStripeId, StripeState>>,
    last_cert_sha256: RwLock<String>,
}

impl std::fmt::Debug for EncryptedStripeKeyring {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EncryptedStripeKeyring")
            .field("store_fingerprint", &self.store_fingerprint)
            .field("kms_key_uri", &self.kms.key_uri())
            .finish_non_exhaustive()
    }
}

impl EncryptedStripeKeyring {
    /// Creates an empty KMS-wrapped stripe keyring bound to `store_fingerprint` with a fresh
    /// OS-random HMAC-SHA256 audit signing key.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if OS cryptographic randomness is unavailable.
    pub fn new(
        store_fingerprint: impl Into<String>,
        kms: Arc<dyn KmsKekProvider>,
    ) -> Result<Self, CoreError> {
        let mut audit_key = Zeroizing::new([0_u8; 32]);
        fill_random(audit_key.as_mut())?;
        Ok(Self::new_with_audit_key(store_fingerprint, kms, *audit_key))
    }

    /// Explicitly initializes an empty stripe at epoch `0` (for brand-new stores without an
    /// existing `keys/s{stripe:05}.wkeyenc` blob). Rejects re-initializing an already-loaded
    /// stripe.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on lock poisoning or [`CoreError::Codec`] if already loaded.
    pub fn init_stripe(&self, stripe: SubjectStripeId) -> Result<(), CoreError> {
        let mut guard = self
            .stripes
            .write()
            .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
        if guard.contains_key(&stripe) {
            return Err(CoreError::Codec(format!(
                "stripe {} is already initialized/loaded in keyring",
                stripe.0
            )));
        }
        guard.insert(
            stripe,
            StripeState {
                epoch: 0,
                slots: BTreeMap::new(),
            },
        );
        Ok(())
    }

    /// Creates an empty KMS-wrapped stripe keyring with an explicit 32-byte HMAC-SHA256 audit
    /// signing key (for cross-process certificate verification).
    #[must_use]
    pub fn new_with_audit_key(
        store_fingerprint: impl Into<String>,
        kms: Arc<dyn KmsKekProvider>,
        audit_hmac_key: [u8; 32],
    ) -> Self {
        Self {
            store_fingerprint: store_fingerprint.into(),
            kms,
            audit_hmac_key: Zeroizing::new(audit_hmac_key),
            stripes: RwLock::new(BTreeMap::new()),
            last_cert_sha256: RwLock::new(String::new()),
        }
    }

    /// Returns the 32-byte HMAC-SHA256 audit signing key used to authenticate shred certificates.
    #[must_use]
    pub fn audit_hmac_key(&self) -> &[u8; 32] {
        &self.audit_hmac_key
    }

    /// Verifies both the content digest and keyed HMAC-SHA256 tag of `cert`.
    #[must_use]
    pub fn verify_shred_certificate(&self, cert: &ShredAuditCertificate) -> bool {
        cert.verify_mac(&self.audit_hmac_key)
    }

    /// Restores the persisted audit chain head (hex SHA-256 of the most recent persisted
    /// [`ShredAuditCertificate`]) across process restarts.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on lock poisoning.
    pub fn set_audit_chain_head(
        &self,
        prev_cert_sha256: impl Into<String>,
    ) -> Result<(), CoreError> {
        let mut guard = self
            .last_cert_sha256
            .write()
            .map_err(|_| CoreError::Storage("audit chain lock poisoned".to_owned()))?;
        *guard = prev_cert_sha256.into();
        Ok(())
    }

    fn stripe_aad(&self, stripe: SubjectStripeId) -> Vec<u8> {
        let mut aad = Vec::with_capacity(16 + self.store_fingerprint.len());
        aad.extend_from_slice(&MAGIC_STRIPE_KEYRING_V1);
        aad.extend_from_slice(&stripe.0.to_le_bytes());
        aad.extend_from_slice(self.store_fingerprint.as_bytes());
        aad
    }

    fn seal_stripe_state(
        &self,
        stripe: SubjectStripeId,
        state: &StripeState,
    ) -> Result<Vec<u8>, CoreError> {
        let count = u32::try_from(state.slots.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "stripe keyring entry count",
        })?;
        let mut pw = WireWriter::with_capacity(12 + state.slots.len().saturating_mul(41));
        pw.write_u64(state.epoch);
        pw.write_u32(count);
        for (&subj, slot) in &state.slots {
            pw.write_u64(subj.0);
            match slot {
                StripeSlot::Active(k) => {
                    pw.write_u8(1);
                    pw.write_raw(k.as_slice());
                }
                StripeSlot::Shredded => {
                    pw.write_u8(0);
                }
            }
        }
        let plain_payload = Zeroizing::new(pw.into_bytes());

        let mut stripe_dek = Zeroizing::new([0_u8; 32]);
        fill_random(stripe_dek.as_mut())?;
        let aad = self.stripe_aad(stripe);
        let wrapped_dek = self.kms.wrap_dek(&stripe_dek, &aad)?;
        let mut body_nonce = [0_u8; 12];
        fill_random(&mut body_nonce)?;
        let cipher = ChaCha20Poly1305::new_from_slice(&*stripe_dek)
            .map_err(|_| CoreError::DecryptionFailed("invalid stripe DEK".to_owned()))?;
        let sealed_body = cipher
            .encrypt(
                &Nonce::from(body_nonce),
                Payload {
                    msg: &plain_payload,
                    aad: &aad,
                },
            )
            .map_err(|_| CoreError::DecryptionFailed("stripe keyring seal failed".to_owned()))?;

        let wrapped_len =
            u32::try_from(wrapped_dek.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "wrapped stripe DEK length",
            })?;
        let body_len =
            u32::try_from(sealed_body.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "sealed stripe keyring body length",
            })?;
        let mut w = WireWriter::with_capacity(32 + wrapped_dek.len() + sealed_body.len());
        w.write_raw(&MAGIC_STRIPE_KEYRING_V1);
        w.write_u32(stripe.0);
        w.write_u32(wrapped_len);
        w.write_raw(&wrapped_dek);
        w.write_raw(&body_nonce);
        w.write_u32(body_len);
        w.write_raw(&sealed_body);
        Ok(w.into_bytes())
    }

    /// Ensures `subject` has an active KEK (generating one if absent; rejecting shredded IDs or
    /// unloaded stripes). Call [`Self::init_stripe`] (for brand-new stripes) or
    /// [`Self::load_sealed_stripe`] (for existing stripes) first so an unloaded stripe is never
    /// silently overwritten at epoch 0.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if the stripe is not loaded/initialized, or
    /// [`CoreError::CryptoShredded`] if `subject` was previously shredded.
    pub fn ensure_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        let stripe = keyring_stripe_for(subject)?;
        let mut guard = self
            .stripes
            .write()
            .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
        let state = guard.get_mut(&stripe).ok_or_else(|| {
            CoreError::NotFound(format!(
                "stripe {} must be loaded via load_sealed_stripe or initialized via init_stripe before adding subject {subject}",
                stripe.0
            ))
        })?;
        match state.slots.get(&subject) {
            Some(StripeSlot::Active(_)) => Ok(()),
            Some(StripeSlot::Shredded) => Err(CoreError::CryptoShredded(subject)),
            None => {
                let mut key = new_boxed_key();
                fill_random(key.as_mut_slice())?;
                state.slots.insert(subject, StripeSlot::Active(key));
                state.epoch = state.epoch.saturating_add(1);
                Ok(())
            }
        }
    }

    /// Permanently destroys `subject`'s KEK, seals the updated `WKEYENC1` stripe blob, invokes
    /// `persist_fn(&sealed_blob, &cert)` to durably persist both the re-sealed stripe and audit
    /// chain entry BEFORE committing in-memory state, and returns the HMAC-authenticated
    /// [`ShredAuditCertificate`].
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if `subject`'s stripe is not loaded in memory (preventing
    /// epoch-0 overwrites of unloaded stripes), or propagates any persistence / KMS error without
    /// advancing in-memory state.
    pub fn shred_subject_and_persist<F>(
        &self,
        subject: GlobalSubjectId,
        persist_fn: F,
    ) -> Result<ShredAuditCertificate, CoreError>
    where
        F: FnOnce(&[u8], &ShredAuditCertificate) -> Result<(), CoreError>,
    {
        let stripe = keyring_stripe_for(subject)?;
        let mut guard = self
            .stripes
            .write()
            .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
        let current = guard.get(&stripe).ok_or_else(|| {
            CoreError::NotFound(format!(
                "stripe {} must be loaded before shredding subject {subject}",
                stripe.0
            ))
        })?;
        // Clone state into a staged next epoch so a persistence failure leaves memory untouched.
        let mut staged_slots = BTreeMap::new();
        for (&subj, slot) in &current.slots {
            match slot {
                StripeSlot::Active(k) => {
                    let mut copy = new_boxed_key();
                    copy.copy_from_slice(k.as_slice());
                    staged_slots.insert(subj, StripeSlot::Active(copy));
                }
                StripeSlot::Shredded => {
                    staged_slots.insert(subj, StripeSlot::Shredded);
                }
            }
        }
        staged_slots.insert(subject, StripeSlot::Shredded);
        let next_epoch = current
            .epoch
            .checked_add(1)
            .ok_or(CoreError::IntegerOverflow {
                context: "stripe keyring epoch",
            })?;
        let staged = StripeState {
            epoch: next_epoch,
            slots: staged_slots,
        };
        let sealed_blob = self.seal_stripe_state(stripe, &staged)?;

        let now_ms = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map_or(0, |d| u64::try_from(d.as_millis()).unwrap_or(u64::MAX));
        let mut prev_guard = self
            .last_cert_sha256
            .write()
            .map_err(|_| CoreError::Storage("audit chain lock poisoned".to_owned()))?;
        let mut cert = ShredAuditCertificate {
            version: 1,
            store_fingerprint: self.store_fingerprint.clone(),
            subject_id: subject.0,
            stripe_id: stripe.0,
            keyring_epoch: next_epoch,
            shredded_at_epoch_ms: now_ms,
            kms_key_uri: self.kms.key_uri().to_owned(),
            previous_cert_sha256: prev_guard.clone(),
            certificate_sha256: String::new(),
            certificate_hmac_sha256: String::new(),
        };
        cert.certificate_sha256 = cert.compute_digest();
        cert.certificate_hmac_sha256 = cert.compute_hmac(&self.audit_hmac_key);

        // Durable persistence MUST succeed before we advance in-memory state or emit the cert.
        persist_fn(&sealed_blob, &cert)?;

        guard.insert(stripe, staged);
        prev_guard.clone_from(&cert.certificate_sha256);
        Ok(cert)
    }

    /// Permanently destroys `subject`'s KEK in memory and returns an HMAC-authenticated
    /// [`ShredAuditCertificate`]. Callers needing durable storage MUST prefer
    /// [`Self::shred_subject_and_persist`].
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if the subject's stripe is not loaded, or storage errors.
    pub fn shred_subject_with_certificate(
        &self,
        subject: GlobalSubjectId,
    ) -> Result<ShredAuditCertificate, CoreError> {
        self.shred_subject_and_persist(subject, |_, _| Ok(()))
    }

    /// Serializes and KMS-encrypts one stripe's keyring (`keys/s{stripe:05}.wkeyenc`).
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if `stripe` has no entries, or KMS/codec errors.
    pub fn seal_stripe(&self, stripe: SubjectStripeId) -> Result<Vec<u8>, CoreError> {
        let guard = self
            .stripes
            .read()
            .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
        let state = guard
            .get(&stripe)
            .ok_or_else(|| CoreError::NotFound(format!("stripe {} not in keyring", stripe.0)))?;
        self.seal_stripe_state(stripe, state)
    }

    /// Loads and KMS-decrypts a `WKEYENC1` stripe blob into this keyring, enforcing monotone
    /// epochs (rejecting rollback) and monotone tombstones (rejecting resurrection of shredded
    /// subjects).
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::DecryptionFailed`],
    /// [`CoreError::CryptoShredded`], or [`CoreError::Codec`].
    pub fn load_sealed_stripe(&self, blob: &[u8]) -> Result<SubjectStripeId, CoreError> {
        let mut cur = WireCursor::new(blob);
        cur.expect_magic(MAGIC_STRIPE_KEYRING_V1)?;
        let stripe = SubjectStripeId(cur.read_u32()?);
        let wrapped_len =
            usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                context: "wrapped DEK length",
            })?;
        let wrapped_dek = cur.read_slice(wrapped_len)?;
        let body_nonce = cur.read_array::<12>()?;
        let body_len =
            usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                context: "sealed body length",
            })?;
        let sealed_body = cur.read_slice(body_len)?;
        if cur.remaining() != 0 {
            return Err(CoreError::Codec(
                "trailing bytes after WKEYENC1 sealed stripe body".to_owned(),
            ));
        }

        let aad = self.stripe_aad(stripe);
        let stripe_dek = self.kms.unwrap_dek(wrapped_dek, &aad)?;
        let cipher = ChaCha20Poly1305::new_from_slice(&*stripe_dek)
            .map_err(|_| CoreError::DecryptionFailed("invalid stripe DEK".to_owned()))?;
        let plain = Zeroizing::new(
            cipher
                .decrypt(
                    &Nonce::from(body_nonce),
                    Payload {
                        msg: sealed_body,
                        aad: &aad,
                    },
                )
                .map_err(|_| {
                    CoreError::DecryptionFailed(
                        "stripe keyring body authentication failed".to_owned(),
                    )
                })?,
        );

        let mut pcur = WireCursor::new(&plain);
        let epoch = pcur.read_u64()?;
        let count = pcur.read_u32()?;
        let mut slots = BTreeMap::new();
        for _ in 0..count {
            let subj = GlobalSubjectId(pcur.read_u64()?);
            if keyring_stripe_for(subj)? != stripe {
                return Err(CoreError::Codec(format!(
                    "subject {subj} does not belong to stripe {}",
                    stripe.0
                )));
            }
            let active = pcur.read_u8()?;
            match active {
                1 => {
                    let raw = pcur.read_array::<32>()?;
                    let mut boxed = new_boxed_key();
                    boxed.copy_from_slice(&raw);
                    slots.insert(subj, StripeSlot::Active(boxed));
                }
                0 => {
                    slots.insert(subj, StripeSlot::Shredded);
                }
                other => {
                    return Err(CoreError::Codec(format!(
                        "invalid stripe keyring slot flag {other}"
                    )));
                }
            }
        }
        if pcur.remaining() != 0 {
            return Err(CoreError::Codec(
                "trailing bytes inside WKEYENC1 plaintext payload".to_owned(),
            ));
        }

        let mut guard = self
            .stripes
            .write()
            .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
        if let Some(existing) = guard.get(&stripe) {
            if epoch < existing.epoch {
                return Err(CoreError::Codec(format!(
                    "stripe {} keyring epoch rollback rejected ({epoch} < {})",
                    stripe.0, existing.epoch
                )));
            }
            if epoch == existing.epoch && !stripe_slots_equal(&existing.slots, &slots) {
                return Err(CoreError::Codec(format!(
                    "stripe {} divergent keyring blob at equal epoch {epoch} rejected",
                    stripe.0
                )));
            }
            for (&subj, existing_slot) in &existing.slots {
                if matches!(existing_slot, StripeSlot::Shredded)
                    && !matches!(slots.get(&subj), Some(StripeSlot::Shredded))
                {
                    return Err(CoreError::CryptoShredded(subj));
                }
            }
        }
        guard.insert(stripe, StripeState { epoch, slots });
        Ok(stripe)
    }

    /// Produces a lock-free immutable [`ReadOnlyStripeKeyring`] snapshot for stateless read-only
    /// servers (`warptile serve --beacon-v2`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on lock poisoning.
    pub fn snapshot_readonly(&self) -> Result<ReadOnlyStripeKeyring, CoreError> {
        let guard = self
            .stripes
            .read()
            .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
        let mut keys = BTreeMap::new();
        let mut shredded = BTreeSet::new();
        for state in guard.values() {
            for (&subj, slot) in &state.slots {
                match slot {
                    StripeSlot::Active(k) => {
                        let mut copy = new_boxed_key();
                        copy.copy_from_slice(k.as_slice());
                        keys.insert(subj, copy);
                    }
                    StripeSlot::Shredded => {
                        shredded.insert(subj);
                    }
                }
            }
        }
        Ok(ReadOnlyStripeKeyring { keys, shredded })
    }
}

impl EnvelopeCryptor for EncryptedStripeKeyring {
    fn encrypt(&self, subject: GlobalSubjectId, plaintext: &[u8]) -> Result<Vec<u8>, CoreError> {
        self.encrypt_with_aad(subject, plaintext, &[])
    }

    fn decrypt(&self, subject: GlobalSubjectId, envelope: &[u8]) -> Result<Vec<u8>, CoreError> {
        self.decrypt_with_aad(subject, envelope, &[])
    }

    fn encrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        plaintext: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        self.ensure_subject(subject)?;
        let stripe = keyring_stripe_for(subject)?;
        let guard = self
            .stripes
            .read()
            .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
        let slot = guard
            .get(&stripe)
            .and_then(|s| s.slots.get(&subject))
            .ok_or_else(|| CoreError::NotFound(format!("missing KEK for subject {subject}")))?;
        match slot {
            StripeSlot::Active(kek) => seal_envelope_with_aad(kek, subject, plaintext, aad),
            StripeSlot::Shredded => Err(CoreError::CryptoShredded(subject)),
        }
    }

    fn decrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        envelope: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        let stripe = keyring_stripe_for(subject)?;
        let guard = self
            .stripes
            .read()
            .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
        let slot = guard
            .get(&stripe)
            .and_then(|s| s.slots.get(&subject))
            .ok_or_else(|| CoreError::NotFound(format!("missing KEK for subject {subject}")))?;
        match slot {
            StripeSlot::Active(kek) => open_envelope_with_aad(kek, subject, envelope, aad),
            StripeSlot::Shredded => Err(CoreError::CryptoShredded(subject)),
        }
    }

    fn provision_subjects_batch(&self, subjects: &[GlobalSubjectId]) -> Result<usize, CoreError> {
        let mut created = 0_usize;
        let mut guard = self
            .stripes
            .write()
            .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
        for &subject in subjects {
            let stripe = keyring_stripe_for(subject)?;
            let state = guard.get_mut(&stripe).ok_or_else(|| {
                CoreError::NotFound(format!(
                    "stripe {} must be loaded or initialized before provisioning {subject}",
                    stripe.0
                ))
            })?;
            match state.slots.get(&subject) {
                Some(StripeSlot::Active(_)) => {}
                Some(StripeSlot::Shredded) => return Err(CoreError::CryptoShredded(subject)),
                None => {
                    let mut key = new_boxed_key();
                    fill_random(key.as_mut_slice())?;
                    state.slots.insert(subject, StripeSlot::Active(key));
                    state.epoch = state.epoch.saturating_add(1);
                    created = created.saturating_add(1);
                }
            }
        }
        Ok(created)
    }

    fn shred_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        let _ = self.shred_subject_with_certificate(subject)?;
        Ok(())
    }

    fn is_shredded(&self, subject: GlobalSubjectId) -> bool {
        let Ok(stripe) = keyring_stripe_for(subject) else {
            return false;
        };
        self.stripes.read().is_ok_and(|guard| {
            matches!(
                guard.get(&stripe).and_then(|s| s.slots.get(&subject)),
                Some(StripeSlot::Shredded)
            )
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
#[path = "kms_keyring_tests.rs"]
mod tests;
