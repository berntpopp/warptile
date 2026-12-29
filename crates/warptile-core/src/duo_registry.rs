//! Per-store GA4GH DUO [`ConsentRegistry`] (`WCON\x01` wire format) and compiled [`ConsentMask`].

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::duo::{AccessRequest, MAGIC_CONSENT_V1, SubjectConsent};
use crate::error::CoreError;
use crate::ids::{GlobalSubjectId, LocalSubjectId, SubjectStripeId};
use crate::wire::{WireCursor, WireWriter};

/// Compiled per-stripe authorization mask produced by [`ConsentRegistry::authorize`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ConsentMask {
    /// Authorized `LocalSubjectId`s grouped by `SubjectStripeId`.
    pub by_stripe: BTreeMap<SubjectStripeId, Vec<LocalSubjectId>>,
    /// Total number of authorized subjects across all stripes.
    pub authorized_count: u64,
    /// Total number of registered subjects evaluated.
    pub total_registered: u64,
    /// `true` whenever at least one registered subject is excluded (signals callers to bypass
    /// precomputed whole-cohort `.wsum` summaries and evaluate the masked Axis-3 cascade!).
    pub is_restricted: bool,
}

/// Per-store GA4GH DUO consent registry mapping subjects to [`SubjectConsent`].
///
/// Strict deny-by-default: any subject absent from the registry is excluded when DUO enforcement
/// is enabled.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ConsentRegistry {
    entries: BTreeMap<GlobalSubjectId, SubjectConsent>,
}

impl ConsentRegistry {
    /// Creates an empty consent registry.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            entries: BTreeMap::new(),
        }
    }

    /// Registers or updates `subject`'s DUO consent policy.
    pub fn set_consent(&mut self, subject: GlobalSubjectId, consent: SubjectConsent) {
        self.entries.insert(subject, consent);
    }

    /// Revokes / removes `subject` from the registry (immediately denying future access).
    pub fn revoke(&mut self, subject: GlobalSubjectId) -> bool {
        self.entries.remove(&subject).is_some()
    }

    /// Returns `subject`'s consent policy, if registered.
    #[must_use]
    pub fn get(&self, subject: GlobalSubjectId) -> Option<&SubjectConsent> {
        self.entries.get(&subject)
    }

    /// Total number of subjects with consent entries.
    #[must_use]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Returns `true` when no subjects are registered.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Validates every entry in the registry (invoked automatically after wire/JSON decode).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any entry has an invalid primary or modifier code.
    pub fn validate(&self) -> Result<(), CoreError> {
        for consent in self.entries.values() {
            consent.validate()?;
        }
        Ok(())
    }

    /// Evaluates `request` against all registered subjects and compiles a per-stripe
    /// [`ConsentMask`].
    #[must_use]
    pub fn authorize(&self, request: &AccessRequest) -> ConsentMask {
        let mut by_stripe: BTreeMap<SubjectStripeId, Vec<LocalSubjectId>> = BTreeMap::new();
        let mut authorized_count = 0_u64;
        for (&subject, consent) in &self.entries {
            if consent.permits(request)
                && let Ok(stripe) = subject.stripe_id()
            {
                let local = subject.local_id();
                by_stripe.entry(stripe).or_default().push(local);
                authorized_count = authorized_count.saturating_add(1);
            }
        }
        let total_registered = u64::try_from(self.entries.len()).unwrap_or(u64::MAX);
        ConsentMask {
            by_stripe,
            authorized_count,
            total_registered,
            is_restricted: authorized_count < total_registered,
        }
    }

    /// Encodes the registry in `WCON\x01` binary wire format (magic + u32 JSON length + UTF-8 JSON + CRC32).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::IntegerOverflow`] on serialization failure.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        self.validate()?;
        let json = serde_json::to_vec(self)
            .map_err(|e| CoreError::Codec(format!("encode WCON consent registry: {e}")))?;
        let json_len = u32::try_from(json.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "WCON consent payload length",
        })?;
        let mut w = WireWriter::with_capacity(16 + json.len());
        w.write_raw(&MAGIC_CONSENT_V1);
        w.write_u32(json_len);
        w.write_raw(&json);
        let crc = w.crc32();
        w.write_u32(crc);
        Ok(w.into_bytes())
    }

    /// Decodes a `WCON\x01` binary consent registry, verifying magic, CRC32, and schema validity.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], or [`CoreError::Codec`].
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        if bytes.len() < 16 {
            return Err(CoreError::WireEof {
                needed: 16,
                remaining: bytes.len(),
            });
        }
        let body_len = bytes.len() - 4;
        let (body, crc_slice) = bytes.split_at(body_len);
        let expected_crc = {
            let mut arr = [0_u8; 4];
            arr.copy_from_slice(crc_slice);
            u32::from_le_bytes(arr)
        };
        let actual_crc = crc32fast::hash(body);
        if actual_crc != expected_crc {
            return Err(CoreError::ChecksumMismatch {
                expected: expected_crc,
                actual: actual_crc,
            });
        }
        let mut cur = WireCursor::new(body);
        cur.expect_magic(MAGIC_CONSENT_V1)?;
        let json_len =
            usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                context: "WCON JSON length",
            })?;
        let json = cur.read_slice(json_len)?;
        if cur.remaining() != 0 {
            return Err(CoreError::Codec(
                "trailing bytes in WCON consent registry".to_owned(),
            ));
        }
        Self::from_json_slice(json)
    }

    /// Parses and validates a [`ConsentRegistry`] from UTF-8 JSON bytes.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on malformed JSON or invalid DUO policy entries.
    pub fn from_json_slice(json: &[u8]) -> Result<Self, CoreError> {
        let reg: Self = serde_json::from_slice(json)
            .map_err(|e| CoreError::Codec(format!("decode WCON consent registry: {e}")))?;
        reg.validate()?;
        Ok(reg)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::duo::{DuoCode, ResearchPurpose};

    #[test]
    fn duo_curies_dbgap_chains_and_fail_closed_defaults() {
        // Official GA4GH DUO CURIE verification (A-H2, A-H3).
        assert_eq!(DuoCode::parse("DUO:0000016").unwrap(), DuoCode::Gso);
        assert_eq!(DuoCode::parse("DUO:0000024").unwrap(), DuoCode::Mor);
        assert_eq!(DuoCode::parse("DUO:0000045").unwrap(), DuoCode::Npu);
        assert_eq!(DuoCode::parse("DUO:0000046").unwrap(), DuoCode::Ncu);
        assert_eq!(DuoCode::parse("DUO:0000018").unwrap(), DuoCode::NpuNcu);

        // Hyphenated dbGaP chains (A-M12).
        let c = SubjectConsent::parse("DS-CA-IRB-NPU").unwrap();
        assert_eq!(c.primary, DuoCode::Ds("CA".to_owned()));
        assert!(c.modifiers.contains(&DuoCode::Irb));
        assert!(c.modifiers.contains(&DuoCode::Npu));

        // GSO defaults to false; MOR fails closed; NPUNCU requires both NPU & NCU.
        let mut reg = ConsentRegistry::new();
        reg.set_consent(GlobalSubjectId(1), SubjectConsent::parse("GRU").unwrap());
        reg.set_consent(
            GlobalSubjectId(2),
            SubjectConsent::parse("GRU,GSO").unwrap(),
        );
        reg.set_consent(
            GlobalSubjectId(3),
            SubjectConsent::parse("GRU,MOR").unwrap(),
        );
        reg.set_consent(
            GlobalSubjectId(4),
            SubjectConsent::parse("HMB,NPUNCU").unwrap(),
        );

        assert_eq!(reg.authorize(&AccessRequest::general()).authorized_count, 1);
        let npu_only = AccessRequest::from_duo_codes("HMB,NPU").unwrap();
        assert_eq!(reg.authorize(&npu_only).authorized_count, 1);
        let npunc_ok = AccessRequest::from_duo_codes("HMB,NPUNCU").unwrap();
        assert_eq!(reg.authorize(&npunc_ok).authorized_count, 2);

        // Narrowing never escalates verified claims.
        let verified = AccessRequest::from_duo_codes("HMB,IRB").unwrap();
        let attempted = AccessRequest::from_duo_codes("DS-CA,IRB,NPU").unwrap();
        let narrowed = verified.narrow(&attempted);
        assert_eq!(narrowed.purpose, ResearchPurpose::HealthBiomedical);
        assert!(!narrowed.non_profit);
        assert!(narrowed.irb_approved);

        let wire = reg.encode_wire().unwrap();
        assert_eq!(ConsentRegistry::decode_wire(&wire).unwrap(), reg);
    }
}
