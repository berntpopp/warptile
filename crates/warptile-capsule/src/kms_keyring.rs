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
    CloudKmsSpec, KmsKekProvider, LocalKmsProvider, ShredAuditCertificate,
};

/// Wire magic for KMS-wrapped per-stripe keyring blobs (`keys/s{stripe:05}.wkeyenc`).
pub const MAGIC_STRIPE_KEYRING_V1: [u8; 8] = *b"WKEYENC1";

enum StripeSlot {
    Active(BoxedKey),
    Shredded,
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
/// tamper-evident [`ShredAuditCertificate`] chaining, and lock-free read-only snapshots.
pub struct EncryptedStripeKeyring {
    store_fingerprint: String,
    kms: Arc<dyn KmsKekProvider>,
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
    /// Creates an empty KMS-wrapped stripe keyring bound to `store_fingerprint`.
    #[must_use]
    pub fn new(store_fingerprint: impl Into<String>, kms: Arc<dyn KmsKekProvider>) -> Self {
        Self {
            store_fingerprint: store_fingerprint.into(),
            kms,
            stripes: RwLock::new(BTreeMap::new()),
            last_cert_sha256: RwLock::new(String::new()),
        }
    }

    fn stripe_aad(&self, stripe: SubjectStripeId) -> Vec<u8> {
        let mut aad = Vec::with_capacity(16 + self.store_fingerprint.len());
        aad.extend_from_slice(&MAGIC_STRIPE_KEYRING_V1);
        aad.extend_from_slice(&stripe.0.to_le_bytes());
        aad.extend_from_slice(self.store_fingerprint.as_bytes());
        aad
    }

    /// Ensures `subject` has an active KEK (generating one if absent; rejecting shredded IDs).
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if `subject` was previously shredded.
    pub fn ensure_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        let stripe = subject.stripe_id()?;
        let mut guard = self
            .stripes
            .write()
            .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
        let state = guard.entry(stripe).or_insert_with(|| StripeState {
            epoch: 0,
            slots: BTreeMap::new(),
        });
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

    /// Permanently destroys `subject`'s KEK and returns a signed [`ShredAuditCertificate`].
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on lock poisoning.
    pub fn shred_subject_with_certificate(
        &self,
        subject: GlobalSubjectId,
    ) -> Result<ShredAuditCertificate, CoreError> {
        let stripe = subject.stripe_id()?;
        let epoch = {
            let mut guard = self
                .stripes
                .write()
                .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
            let state = guard.entry(stripe).or_insert_with(|| StripeState {
                epoch: 0,
                slots: BTreeMap::new(),
            });
            state.slots.insert(subject, StripeSlot::Shredded);
            state.epoch = state.epoch.saturating_add(1);
            state.epoch
        };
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
            keyring_epoch: epoch,
            shredded_at_epoch_ms: now_ms,
            kms_key_uri: self.kms.key_uri().to_owned(),
            previous_cert_sha256: prev_guard.clone(),
            certificate_sha256: String::new(),
        };
        cert.certificate_sha256 = cert.compute_digest();
        prev_guard.clone_from(&cert.certificate_sha256);
        Ok(cert)
    }

    /// Serializes and KMS-encrypts one stripe's keyring (`keys/s{stripe:05}.wkeyenc`).
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if `stripe` has no entries, or KMS/codec errors.
    pub fn seal_stripe(&self, stripe: SubjectStripeId) -> Result<Vec<u8>, CoreError> {
        let plain_payload = {
            let guard = self
                .stripes
                .read()
                .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
            let state = guard.get(&stripe).ok_or_else(|| {
                CoreError::NotFound(format!("stripe {} not in keyring", stripe.0))
            })?;
            let count =
                u32::try_from(state.slots.len()).map_err(|_| CoreError::IntegerOverflow {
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
            Zeroizing::new(pw.into_bytes())
        };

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

    /// Loads and KMS-decrypts a `WKEYENC1` stripe blob into this keyring.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::DecryptionFailed`], or [`CoreError::Codec`].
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
        let mut guard = self
            .stripes
            .write()
            .map_err(|_| CoreError::Storage("stripe keyring lock poisoned".to_owned()))?;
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
        let stripe = subject.stripe_id()?;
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
        let stripe = subject.stripe_id()?;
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

    fn shred_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        let _ = self.shred_subject_with_certificate(subject)?;
        Ok(())
    }

    fn is_shredded(&self, subject: GlobalSubjectId) -> bool {
        let Ok(stripe) = subject.stripe_id() else {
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

/// Lock-free, immutable read-only keyring snapshot for stateless `warptile serve --beacon-v2`.
///
/// Rejects mutations (`encrypt`, `shred_subject`) and serves concurrent `decrypt_with_aad`
/// reads with zero mutex contention.
pub struct ReadOnlyStripeKeyring {
    keys: BTreeMap<GlobalSubjectId, BoxedKey>,
    shredded: BTreeSet<GlobalSubjectId>,
}

impl std::fmt::Debug for ReadOnlyStripeKeyring {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ReadOnlyStripeKeyring")
            .field("active_subjects", &self.keys.len())
            .field("shredded_subjects", &self.shredded.len())
            .finish()
    }
}

impl ReadOnlyStripeKeyring {
    /// Returns the number of active subjects in this read-only keyring snapshot.
    #[must_use]
    pub fn active_count(&self) -> usize {
        self.keys.len()
    }
}

impl EnvelopeCryptor for ReadOnlyStripeKeyring {
    fn encrypt(&self, _subject: GlobalSubjectId, _plaintext: &[u8]) -> Result<Vec<u8>, CoreError> {
        Err(CoreError::Storage(
            "read-only Beacon keyring does not permit sealing new envelopes".to_owned(),
        ))
    }

    fn decrypt(&self, subject: GlobalSubjectId, envelope: &[u8]) -> Result<Vec<u8>, CoreError> {
        self.decrypt_with_aad(subject, envelope, &[])
    }

    fn encrypt_with_aad(
        &self,
        _subject: GlobalSubjectId,
        _plaintext: &[u8],
        _aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        Err(CoreError::Storage(
            "read-only Beacon keyring does not permit sealing new envelopes".to_owned(),
        ))
    }

    fn decrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        envelope: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        if self.shredded.contains(&subject) {
            return Err(CoreError::CryptoShredded(subject));
        }
        let kek = self
            .keys
            .get(&subject)
            .ok_or_else(|| CoreError::NotFound(format!("missing KEK for subject {subject}")))?;
        open_envelope_with_aad(kek, subject, envelope, aad)
    }

    fn shred_subject(&self, _subject: GlobalSubjectId) -> Result<(), CoreError> {
        Err(CoreError::Storage(
            "read-only Beacon keyring does not permit shredding".to_owned(),
        ))
    }

    fn is_shredded(&self, subject: GlobalSubjectId) -> bool {
        self.shredded.contains(&subject)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use warptile_core::{EnvelopeCryptor, GlobalSubjectId, SubjectStripeId};

    use super::{
        CloudKmsSpec, EncryptedStripeKeyring, LocalKmsProvider, stripe_keyring_object_key,
    };

    #[test]
    fn kms_stripe_keyring_seals_reloads_shreds_and_snapshots() {
        let kms = Arc::new(LocalKmsProvider::generate("local://unit-test-kek").unwrap());
        let kr = EncryptedStripeKeyring::new("store-fp-abc", kms.clone());
        let s1 = GlobalSubjectId(42);
        let s2 = GlobalSubjectId(43);

        let ct1 = kr
            .encrypt_with_aad(s1, b"clinical-payload-1", b"cs1")
            .unwrap();
        let ct2 = kr
            .encrypt_with_aad(s2, b"clinical-payload-2", b"cs2")
            .unwrap();
        assert_eq!(
            kr.decrypt_with_aad(s1, &ct1, b"cs1").unwrap(),
            b"clinical-payload-1"
        );

        // Lock-free read-only snapshot serves reads without locks and rejects writes.
        let ro = kr.snapshot_readonly().unwrap();
        assert_eq!(
            ro.decrypt_with_aad(s1, &ct1, b"cs1").unwrap(),
            b"clinical-payload-1"
        );
        assert!(ro.encrypt_with_aad(s1, b"x", b"").is_err());

        // Persist stripe 0 as KMS-wrapped WKEYENC1 blob and reload into a fresh keyring.
        assert_eq!(
            stripe_keyring_object_key(SubjectStripeId(0)),
            "keys/s00000.wkeyenc"
        );
        let blob = kr.seal_stripe(SubjectStripeId(0)).unwrap();
        let kr2 = EncryptedStripeKeyring::new("store-fp-abc", kms);
        kr2.load_sealed_stripe(&blob).unwrap();
        assert_eq!(
            kr2.decrypt_with_aad(s2, &ct2, b"cs2").unwrap(),
            b"clinical-payload-2"
        );

        // Wrong store fingerprint fails AAD authentication.
        let wrong_fp = EncryptedStripeKeyring::new(
            "wrong-store",
            Arc::new(LocalKmsProvider::generate("local://other").unwrap()),
        );
        assert!(wrong_fp.load_sealed_stripe(&blob).is_err());

        // Shredding emits a verifiable SHA-256 certificate and permanently denies decryption.
        let cert = kr2.shred_subject_with_certificate(s1).unwrap();
        assert!(cert.verify());
        assert_eq!(cert.subject_id, 42);
        assert!(kr2.is_shredded(s1));
        assert!(kr2.decrypt_with_aad(s1, &ct1, b"cs1").is_err());

        assert!(matches!(
            CloudKmsSpec::parse("aws-kms://arn:aws:kms:eu-central-1:123:key/abc").unwrap(),
            CloudKmsSpec::AwsKms { .. }
        ));
        assert!(matches!(
            CloudKmsSpec::parse("gcp-kms://projects/p/locations/l/keyRings/r/cryptoKeys/k")
                .unwrap(),
            CloudKmsSpec::GcpCloudKms { .. }
        ));
        assert!(matches!(
            CloudKmsSpec::parse("azure-kv://myvault.vault.azure.net/keys/k").unwrap(),
            CloudKmsSpec::AzureKeyVault { .. }
        ));
    }
}
