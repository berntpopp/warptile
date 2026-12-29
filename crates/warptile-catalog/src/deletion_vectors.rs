//! Per-stripe MVCC active-modality and tombstone vectors with inline / Puffin serialization.
//!
//! A [`StripeMvccVector`] tracks, for one [`SubjectStripeId`] (65,536 local subject slots):
//!
//! - `registered_subjects`: every local slot that ever registered a callset (until purged),
//! - `tombstoned_subjects`: GDPR-deleted / retracted subjects masked from every query,
//! - `active_by_modality[m]`: subjects holding an active germline callset in `ModalitySlot(m)`.
//!
//! Serialized vectors smaller than [`INLINE_VECTOR_LIMIT`] (`1 KiB`) are embedded **inline** in the
//! manifest (`'I' | body | crc32`); larger vectors are written as standalone **Puffin** blobs
//! (`PFA1 | body | body_len | crc32 | flags | PFA1`).

use warptile_codec::{Portable, RoaringBitmap as Bitmap};
use warptile_core::wire::{MAGIC_PUFFIN_V1, WireCursor, WireWriter, verify_crc32};
use warptile_core::{CoreError, LocalSubjectId, ModalitySlot, SubjectStripeId};

use crate::frame::{len_u32, to_usize};

/// Serialized body size (bytes) below which a vector is stored inline.
pub const INLINE_VECTOR_LIMIT: usize = 1024;
/// Tombstone ratio (`tombstoned / registered`) at or above which a stripe is compacted.
pub const COMPACTION_TOMBSTONE_THRESHOLD: f64 = 0.05;
/// Number of sparse modality planes per stripe.
pub const MODALITY_COUNT: usize = 8;
/// Tag byte prefixing inline-encoded vectors.
pub const INLINE_VECTOR_TAG: u8 = b'I';

/// Puffin footer length: `body_len (u32) | crc32 (u32) | flags (u32) | magic (4 B)`.
const PUFFIN_FOOTER_LEN: usize = 16;

/// Per-stripe MVCC tombstone and active-modality bitmaps.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StripeMvccVector {
    /// Stripe covered by this vector.
    pub stripe: SubjectStripeId,
    /// Local slots registered in this stripe (not yet purged by compaction).
    pub registered_subjects: Bitmap,
    /// Tombstoned (deleted / crypto-shredded) local slots.
    pub tombstoned_subjects: Bitmap,
    /// Local slots with an active germline callset per `ModalitySlot`.
    pub active_by_modality: [Bitmap; MODALITY_COUNT],
    /// Number of registered slots (`registered_subjects.cardinality()`).
    pub total_registered_slots: u64,
}

/// Encoded vector bytes tagged with their storage tier.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum EncodedVector {
    /// Inline (`< 1 KiB` body) bytes embedded directly in the manifest.
    Inline(Vec<u8>),
    /// Standalone Puffin (`PFA1`) blob bytes.
    Puffin(Vec<u8>),
}

impl EncodedVector {
    /// Borrows the encoded bytes.
    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        match self {
            Self::Inline(b) | Self::Puffin(b) => b,
        }
    }

    /// Returns `true` for the inline tier.
    #[must_use]
    pub const fn is_inline(&self) -> bool {
        matches!(self, Self::Inline(_))
    }
}

fn modality_index(modality: ModalitySlot) -> usize {
    usize::from(modality.as_u8())
}

impl StripeMvccVector {
    /// Creates an empty vector for `stripe`.
    #[must_use]
    pub fn new(stripe: SubjectStripeId) -> Self {
        Self {
            stripe,
            registered_subjects: Bitmap::new(),
            tombstoned_subjects: Bitmap::new(),
            active_by_modality: std::array::from_fn(|_| Bitmap::new()),
            total_registered_slots: 0,
        }
    }

    fn refresh_total(&mut self) {
        self.total_registered_slots = self.registered_subjects.cardinality();
    }

    /// Registers `local`; returns `true` if the slot was newly registered.
    pub fn register_subject(&mut self, local: LocalSubjectId) -> bool {
        let added = self.registered_subjects.add_checked(u32::from(local.0));
        self.refresh_total();
        added
    }

    /// Returns `true` if `local` is registered.
    #[must_use]
    pub fn is_registered(&self, local: LocalSubjectId) -> bool {
        self.registered_subjects.contains(u32::from(local.0))
    }

    /// Sets the active germline bit of `local` for `modality` (registering the slot if needed).
    pub fn activate(&mut self, local: LocalSubjectId, modality: ModalitySlot) {
        self.register_subject(local);
        if let Some(plane) = self.active_by_modality.get_mut(modality_index(modality)) {
            plane.add(u32::from(local.0));
        }
    }

    /// Clears the active germline bit of `local` for `modality`.
    pub fn deactivate(&mut self, local: LocalSubjectId, modality: ModalitySlot) {
        if let Some(plane) = self.active_by_modality.get_mut(modality_index(modality)) {
            plane.remove(u32::from(local.0));
        }
    }

    /// Returns `true` if `local` is active for `modality` and not tombstoned.
    #[must_use]
    pub fn is_active(&self, local: LocalSubjectId, modality: ModalitySlot) -> bool {
        let raw = u32::from(local.0);
        !self.tombstoned_subjects.contains(raw)
            && self
                .active_by_modality
                .get(modality_index(modality))
                .is_some_and(|p| p.contains(raw))
    }

    /// Returns `true` if `local` holds an active bit in any modality (ignoring tombstones).
    #[must_use]
    pub fn has_any_active(&self, local: LocalSubjectId) -> bool {
        let raw = u32::from(local.0);
        self.active_by_modality.iter().any(|p| p.contains(raw))
    }

    /// Flips the tombstone bit of `local`; returns `true` if newly tombstoned.
    pub fn tombstone(&mut self, local: LocalSubjectId) -> bool {
        self.register_subject(local);
        self.tombstoned_subjects.add_checked(u32::from(local.0))
    }

    /// Clears the tombstone bit of `local` (re-registration of a retracted subject).
    pub fn untombstone(&mut self, local: LocalSubjectId) {
        self.tombstoned_subjects.remove(u32::from(local.0));
    }

    /// Returns `true` if `local` is tombstoned.
    #[must_use]
    pub fn is_tombstoned(&self, local: LocalSubjectId) -> bool {
        self.tombstoned_subjects.contains(u32::from(local.0))
    }

    /// Returns the live (non-tombstoned) active bitmap for `modality` (`active ANDNOT tombstoned`).
    #[must_use]
    pub fn effective_active(&self, modality: ModalitySlot) -> Bitmap {
        self.active_by_modality
            .get(modality_index(modality))
            .map_or_else(Bitmap::new, |p| p.andnot(&self.tombstoned_subjects))
    }

    /// Number of tombstoned slots.
    #[must_use]
    pub fn tombstone_count(&self) -> u64 {
        self.tombstoned_subjects.cardinality()
    }

    /// Fraction of registered slots that are tombstoned (`0.0` for an empty stripe).
    #[must_use]
    pub fn tombstone_ratio(&self) -> f64 {
        if self.total_registered_slots == 0 {
            return 0.0;
        }
        let tomb = u32::try_from(self.tombstone_count()).map_or(f64::from(u32::MAX), f64::from);
        let total =
            u32::try_from(self.total_registered_slots).map_or(f64::from(u32::MAX), f64::from);
        tomb / total
    }

    /// Returns `true` when `tombstoned / registered >= 5%` (exact integer comparison).
    #[must_use]
    pub fn needs_compaction(&self) -> bool {
        let tomb = u128::from(self.tombstone_count());
        let total = u128::from(self.total_registered_slots);
        total > 0 && tomb > 0 && tomb.saturating_mul(100) >= total.saturating_mul(5)
    }

    /// Removes tombstoned slots from every plane, clears the tombstone bitmap, and returns the
    /// purged slots.
    pub fn purge_tombstones(&mut self) -> Bitmap {
        let purged = self.tombstoned_subjects.clone();
        self.registered_subjects.andnot_inplace(&purged);
        for plane in &mut self.active_by_modality {
            plane.andnot_inplace(&purged);
        }
        self.tombstoned_subjects.clear();
        self.refresh_total();
        purged
    }

    /// Serializes the vector body (without tier framing).
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if a bitmap exceeds `u32::MAX` bytes.
    pub fn encode_body(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        w.write_u32(self.stripe.0);
        w.write_u64(self.total_registered_slots);
        for bitmap in [&self.registered_subjects, &self.tombstoned_subjects]
            .into_iter()
            .chain(self.active_by_modality.iter())
        {
            w.write_bytes_u32(&bitmap.serialize::<Portable>())?;
        }
        Ok(w.into_bytes())
    }

    /// Encodes the vector, choosing inline (`< 1 KiB` body) or Puffin (`>= 1 KiB`) framing.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized bitmaps.
    pub fn encode(&self) -> Result<EncodedVector, CoreError> {
        let body = self.encode_body()?;
        let crc = crc32fast::hash(&body);
        if body.len() < INLINE_VECTOR_LIMIT {
            let mut w = WireWriter::with_capacity(body.len().saturating_add(5));
            w.write_u8(INLINE_VECTOR_TAG);
            w.write_raw(&body);
            w.write_u32(crc);
            return Ok(EncodedVector::Inline(w.into_bytes()));
        }
        let mut w = WireWriter::with_capacity(body.len().saturating_add(20));
        w.write_raw(&MAGIC_PUFFIN_V1);
        w.write_raw(&body);
        w.write_u32(len_u32(body.len(), "puffin body length")?);
        w.write_u32(crc);
        w.write_u32(0);
        w.write_raw(&MAGIC_PUFFIN_V1);
        Ok(EncodedVector::Puffin(w.into_bytes()))
    }

    /// Decodes inline or Puffin-framed bytes, verifying CRC32 and plane consistency.
    ///
    /// # Errors
    /// Returns [`CoreError::ChecksumMismatch`] on corruption, [`CoreError::WireEof`] on truncation,
    /// or [`CoreError::Codec`] on malformed framing / inconsistent planes.
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let body = match bytes.first() {
            Some(&INLINE_VECTOR_TAG) => decode_inline(bytes)?,
            Some(_) if bytes.starts_with(&MAGIC_PUFFIN_V1) => decode_puffin(bytes)?,
            _ => {
                return Err(CoreError::Codec(
                    "unrecognized stripe vector framing".to_owned(),
                ));
            }
        };
        Self::decode_body(body)
    }

    fn decode_body(body: &[u8]) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(body);
        let stripe = SubjectStripeId(cur.read_u32()?);
        let total = cur.read_u64()?;
        let mut planes = Vec::with_capacity(MODALITY_COUNT.saturating_add(2));
        for _ in 0..MODALITY_COUNT.saturating_add(2) {
            let raw = cur.read_bytes_u32()?;
            let bitmap = Bitmap::try_deserialize::<Portable>(raw)
                .ok_or_else(|| CoreError::Codec("invalid portable Roaring bitmap".to_owned()))?;
            planes.push(bitmap);
        }
        if !cur.is_eof() {
            return Err(CoreError::Codec(
                "trailing bytes in stripe vector".to_owned(),
            ));
        }
        let mut iter = planes.into_iter();
        let registered = iter.next().unwrap_or_default();
        let tombstoned = iter.next().unwrap_or_default();
        let active: [Bitmap; MODALITY_COUNT] =
            std::array::from_fn(|_| iter.next().unwrap_or_default());
        let vector = Self {
            stripe,
            registered_subjects: registered,
            tombstoned_subjects: tombstoned,
            active_by_modality: active,
            total_registered_slots: total,
        };
        vector.validate()?;
        Ok(vector)
    }

    fn validate(&self) -> Result<(), CoreError> {
        if self.total_registered_slots != self.registered_subjects.cardinality() {
            return Err(CoreError::Codec(
                "stripe vector registered count mismatch".to_owned(),
            ));
        }
        let within = |b: &Bitmap| b.is_subset(&self.registered_subjects);
        if !within(&self.tombstoned_subjects) || !self.active_by_modality.iter().all(within) {
            return Err(CoreError::Codec(
                "stripe vector plane references unregistered slot".to_owned(),
            ));
        }
        if self
            .registered_subjects
            .maximum()
            .is_some_and(|m| m > u32::from(u16::MAX))
        {
            return Err(CoreError::Codec(
                "stripe vector slot exceeds LocalSubjectId range".to_owned(),
            ));
        }
        Ok(())
    }
}

fn decode_inline(bytes: &[u8]) -> Result<&[u8], CoreError> {
    let len = bytes.len();
    if len < 5 {
        return Err(CoreError::WireEof {
            needed: 5,
            remaining: len,
        });
    }
    let body = bytes
        .get(1..len.saturating_sub(4))
        .ok_or(CoreError::WireEof {
            needed: 5,
            remaining: len,
        })?;
    let mut tail = WireCursor::new(bytes.get(len.saturating_sub(4)..).unwrap_or_default());
    verify_crc32(body, tail.read_u32()?)?;
    Ok(body)
}

fn decode_puffin(bytes: &[u8]) -> Result<&[u8], CoreError> {
    let len = bytes.len();
    let min = MAGIC_PUFFIN_V1.len().saturating_add(PUFFIN_FOOTER_LEN);
    let footer = bytes
        .get(len.saturating_sub(PUFFIN_FOOTER_LEN)..)
        .filter(|_| len >= min)
        .ok_or(CoreError::WireEof {
            needed: min,
            remaining: len,
        })?;
    let mut cur = WireCursor::new(footer);
    let body_len = to_usize(u64::from(cur.read_u32()?), "puffin body length")?;
    let crc = cur.read_u32()?;
    let _flags = cur.read_u32()?;
    let magic = cur.read_array::<4>()?;
    if magic != MAGIC_PUFFIN_V1 {
        return Err(CoreError::Codec("missing Puffin footer magic".to_owned()));
    }
    if body_len.saturating_add(min) != len {
        return Err(CoreError::Codec(format!(
            "Puffin body length {body_len} inconsistent with blob size {len}"
        )));
    }
    let body = bytes
        .get(MAGIC_PUFFIN_V1.len()..MAGIC_PUFFIN_V1.len().saturating_add(body_len))
        .ok_or(CoreError::WireEof {
            needed: body_len,
            remaining: len,
        })?;
    verify_crc32(body, crc)?;
    Ok(body)
}
