//! Physically disjoint Somatic partition (`.wtl.som`) storing `(LocalSubjectId, LogMicroVaf)`.
//!
//! Somatic planes are never consulted by germline `AC`/`AN` aggregation.

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, LocalSubjectId, LogMicroVaf, ModalitySlot, SubjectStripeId};

use crate::wirefmt::{read_count, write_count};

/// Section marker of the somatic partition inside a `.wtl` Super-Tile.
pub const MAGIC_SOMATIC_V1: [u8; 8] = *b"WSOM\x01\x00\x00\x00";

/// Somatic tumor/cfDNA carriers of one allele in one `(stripe, modality)`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SomaticPlane {
    stripe: SubjectStripeId,
    modality: ModalitySlot,
    allele_idx: u32,
    entries: Vec<(LocalSubjectId, LogMicroVaf)>,
}

impl SomaticPlane {
    /// Creates a plane; entries are sorted by subject.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on duplicate subjects or `LogMicroVaf(0)` (absence).
    pub fn new(
        stripe: SubjectStripeId,
        modality: ModalitySlot,
        allele_idx: u32,
        mut entries: Vec<(LocalSubjectId, LogMicroVaf)>,
    ) -> Result<Self, CoreError> {
        entries.sort_unstable_by_key(|(local, _)| *local);
        if entries
            .windows(2)
            .any(|p| matches!(p, [a, b] if a.0 == b.0))
        {
            return Err(CoreError::Codec("duplicate somatic subject".to_owned()));
        }
        if entries.iter().any(|(_, vaf)| vaf.0 == 0) {
            return Err(CoreError::Codec("somatic entry with zero VAF".to_owned()));
        }
        Ok(Self {
            stripe,
            modality,
            allele_idx,
            entries,
        })
    }

    /// Stripe.
    #[must_use]
    pub const fn stripe(&self) -> SubjectStripeId {
        self.stripe
    }

    /// Modality.
    #[must_use]
    pub const fn modality(&self) -> ModalitySlot {
        self.modality
    }

    /// Allele directory index.
    #[must_use]
    pub const fn allele_idx(&self) -> u32 {
        self.allele_idx
    }

    /// Sorted `(subject, VAF)` entries.
    #[must_use]
    pub fn entries(&self) -> &[(LocalSubjectId, LogMicroVaf)] {
        &self.entries
    }

    /// Somatic carriers as a Roaring bitmap.
    #[must_use]
    pub fn carriers(&self) -> Bitmap {
        self.entries.iter().map(|(l, _)| u32::from(l.0)).collect()
    }

    /// `LogMicroVaf` of `local`, if a somatic carrier.
    #[must_use]
    pub fn vaf_of(&self, local: LocalSubjectId) -> Option<LogMicroVaf> {
        self.entries
            .binary_search_by_key(&local, |(l, _)| *l)
            .ok()
            .and_then(|i| self.entries.get(i))
            .map(|(_, v)| *v)
    }

    pub(crate) fn scrub_subjects(&mut self, shredded: &Bitmap) {
        self.entries
            .retain(|(local, _)| !shredded.contains(u32::from(local.0)));
    }

    pub(crate) const fn set_allele_idx(&mut self, new_idx: u32) {
        self.allele_idx = new_idx;
    }

    /// Appends the wire form.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized payloads.
    pub fn encode_into(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        w.write_u32(self.stripe.0);
        w.write_u8(self.modality.as_u8());
        w.write_u32(self.allele_idx);
        write_count(w, self.entries.len(), "somatic entry count")?;
        for (local, vaf) in &self.entries {
            w.write_u16(local.0);
            w.write_u8(vaf.0);
        }
        Ok(())
    }

    /// Decodes a plane written by [`Self::encode_into`].
    ///
    /// # Errors
    /// Returns wire or validation errors.
    pub fn decode_from(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        let stripe = SubjectStripeId(cur.read_u32()?);
        let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
        let allele_idx = cur.read_u32()?;
        let count = read_count(cur, 3, "somatic entry count")?;
        let mut entries = Vec::with_capacity(count);
        for _ in 0..count {
            entries.push((LocalSubjectId(cur.read_u16()?), LogMicroVaf(cur.read_u8()?)));
        }
        if entries
            .windows(2)
            .any(|p| matches!(p, [a, b] if a.0 >= b.0))
        {
            return Err(CoreError::Codec(
                "somatic entries not strictly ascending".to_owned(),
            ));
        }
        Self::new(stripe, modality, allele_idx, entries)
    }
}
