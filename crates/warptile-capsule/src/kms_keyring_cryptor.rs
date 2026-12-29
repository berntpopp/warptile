//! [`EnvelopeCryptor`] implementation for [`super::EncryptedStripeKeyring`].

use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId};

use super::{EncryptedStripeKeyring, StripeSlot, keyring_stripe_for};
use crate::crypto::{fill_random, new_boxed_key, open_envelope_with_aad, seal_envelope_with_aad};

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
