//! Pure-Rust inline sorted unique `u16` carrier list for rare sites (`k < 512`).
//!
//! Stores up to [`INLINE_RARE_CAP`] (`8`) carriers inline on the stack (zero heap allocation for
//! singletons, doubletons, and ultra-rare sites) and uses Rust's global allocator (`mimalloc`)
//! for larger rare lists, avoiding C `croaring` glibc-arena allocations entirely.

use std::sync::OnceLock;

use crate::RoaringBitmap as Bitmap;
use smallvec::SmallVec;
use warptile_core::{CoreError, LocalSubjectId};

use crate::{RareCarrierCall, SubjectSet, bitmap_from_u16s, dequantize_gq};

/// Inline stack capacity of [`InlineRareList`] (covers singletons through AC = 8 without heap).
pub const INLINE_RARE_CAP: usize = 8;

/// Pure-Rust inline sorted unique `u16` carrier list for rare sites (`k < 512`).
#[derive(Debug, Clone, Default, PartialEq, Eq, Hash)]
pub struct InlineRareList {
    ids: SmallVec<[u16; INLINE_RARE_CAP]>,
}

impl InlineRareList {
    /// Creates an empty rare list.
    #[must_use]
    pub fn empty() -> Self {
        Self {
            ids: SmallVec::new(),
        }
    }

    /// Creates a rare list from strictly ascending `u16` values (`ids.len() < 512`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `ids` is not strictly ascending or has `>= 512` items.
    pub fn from_sorted_u16s(ids: &[u16]) -> Result<Self, CoreError> {
        if ids.len() >= 512 {
            return Err(CoreError::Codec(
                "inline rare list exceeds 511 carriers".to_owned(),
            ));
        }
        if !ids.windows(2).all(|w| matches!(w, [a, b] if a < b)) {
            return Err(CoreError::Codec(
                "inline rare list is not strictly ascending".to_owned(),
            ));
        }
        Ok(Self {
            ids: SmallVec::from_slice(ids),
        })
    }

    /// Builds directly from a trusted strictly-ascending slice of `< 512` `u16`s.
    #[must_use]
    pub fn from_trusted_sorted(ids: &[u16]) -> Self {
        Self {
            ids: SmallVec::from_slice(ids),
        }
    }

    /// Borrowed sorted slice of local subject IDs.
    #[must_use]
    pub fn as_slice(&self) -> &[u16] {
        &self.ids
    }

    /// Number of subjects in this list.
    #[must_use]
    pub fn len(&self) -> usize {
        self.ids.len()
    }

    /// Number of subjects as `u64`.
    #[must_use]
    pub fn count(&self) -> u64 {
        u64::try_from(self.ids.len()).unwrap_or(u64::MAX)
    }

    /// Returns `true` when empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }

    /// Returns `true` if `id` is present (linear scan for tiny lists, binary search otherwise).
    #[must_use]
    pub fn contains(&self, id: u16) -> bool {
        if self.ids.len() <= 16 {
            for &v in &self.ids {
                if v == id {
                    return true;
                }
                if v > id {
                    return false;
                }
            }
            false
        } else {
            self.ids.binary_search(&id).is_ok()
        }
    }

    /// Returns `true` when every element of `self` also appears in `superset`.
    #[must_use]
    pub fn is_subset_of(&self, superset: &Self) -> bool {
        if self.ids.len() > superset.ids.len() {
            return false;
        }
        let mut j = 0_usize;
        for &x in &self.ids {
            while let Some(&y) = superset.ids.get(j) {
                if y < x {
                    j += 1;
                } else {
                    break;
                }
            }
            if superset.ids.get(j) != Some(&x) {
                return false;
            }
            j += 1;
        }
        true
    }

    /// Overwrites `out` with the bits set in `self`.
    pub fn fill_words(&self, out: &mut [u64]) {
        out.fill(0);
        self.or_into_words(out);
    }

    /// Sets every bit in `self` inside `out`.
    pub fn or_into_words(&self, out: &mut [u64]) {
        for &id in &self.ids {
            if let Some(w) = out.get_mut(usize::from(id >> 6)) {
                *w |= 1_u64 << (id & 63);
            }
        }
    }

    /// Clears every bit in `self` inside `out`.
    pub fn clear_from_words(&self, out: &mut [u64]) {
        for &id in &self.ids {
            if let Some(w) = out.get_mut(usize::from(id >> 6)) {
                *w &= !(1_u64 << (id & 63));
            }
        }
    }

    /// Toggles every bit in `self` inside `out`.
    pub fn xor_into_words(&self, out: &mut [u64]) {
        for &id in &self.ids {
            if let Some(w) = out.get_mut(usize::from(id >> 6)) {
                *w ^= 1_u64 << (id & 63);
            }
        }
    }

    /// Counts how many members of `self` are set in `mask`.
    #[must_use]
    pub fn and_cardinality_words(&self, mask: &[u64]) -> u64 {
        let mut total = 0_u64;
        for &id in &self.ids {
            if let Some(&w) = mask.get(usize::from(id >> 6)) {
                total += (w >> (id & 63)) & 1;
            }
        }
        total
    }

    /// Retains only elements not contained in `excluded`.
    pub fn retain_not_in_bitmap(&mut self, excluded: &Bitmap) {
        self.ids.retain(|id| !excluded.contains(u32::from(*id)));
    }

    /// Materializes this rare list into a `crate::RoaringBitmap` on demand (cold path only).
    #[must_use]
    pub fn to_bitmap(&self) -> Bitmap {
        bitmap_from_u16s(&self.ids)
    }
}

/// Pure-Rust inline `u16` backing for decoded rare sites (`k < 512`), avoiding C `croaring`
/// allocations on decode and materializing `SubjectSet`/`Bitmap` lazily only on legacy access.
///
/// Fields are private so lazy bitmap caches can never desync from the inline lists.
#[derive(Debug)]
pub struct RareSiteBacking {
    carriers: InlineRareList,
    hom_alt: InlineRareList,
    /// `None` if every carrier is phased.
    phased: Option<InlineRareList>,
    /// `None` if every carrier passes.
    pass: Option<InlineRareList>,
    lazy_sets: OnceLock<[SubjectSet; 2]>,
    lazy_phased: OnceLock<Bitmap>,
    lazy_pass: OnceLock<Bitmap>,
}

impl RareSiteBacking {
    /// Builds a rare-site backing with uninitialized lazy bitmap caches (zero C-heap allocs).
    #[must_use]
    pub const fn new(
        carriers: InlineRareList,
        hom_alt: InlineRareList,
        phased: Option<InlineRareList>,
        pass: Option<InlineRareList>,
    ) -> Self {
        Self {
            carriers,
            hom_alt,
            phased,
            pass,
            lazy_sets: OnceLock::new(),
            lazy_phased: OnceLock::new(),
            lazy_pass: OnceLock::new(),
        }
    }

    /// Sorted unique carrier local subject IDs (`< 512`).
    #[must_use]
    pub const fn carriers(&self) -> &InlineRareList {
        &self.carriers
    }

    /// Sorted `HOM_ALT` subset of carriers.
    #[must_use]
    pub const fn hom_alt(&self) -> &InlineRareList {
        &self.hom_alt
    }

    /// Partial `PHASE` list (`None` when every carrier is phased).
    #[must_use]
    pub const fn phased(&self) -> Option<&InlineRareList> {
        self.phased.as_ref()
    }

    /// Partial `PASS` list (`None` when every carrier passes).
    #[must_use]
    pub const fn pass(&self) -> Option<&InlineRareList> {
        self.pass.as_ref()
    }

    /// Creates an empty rare-site backing with zero allocations.
    #[must_use]
    pub fn empty() -> Self {
        Self::new(InlineRareList::empty(), InlineRareList::empty(), None, None)
    }

    /// Lazily materializes `[carriers, hom_alt]` as [`SubjectSet`]s.
    #[must_use]
    pub fn sets(&self) -> &[SubjectSet; 2] {
        self.lazy_sets.get_or_init(|| {
            [
                SubjectSet::from(self.carriers.to_bitmap()),
                SubjectSet::from(self.hom_alt.to_bitmap()),
            ]
        })
    }

    /// Lazily materializes partial `PHASE` bitmap (`None` when all carriers are phased).
    #[must_use]
    pub fn phased_bitmap(&self) -> Option<&Bitmap> {
        self.phased
            .as_ref()
            .map(|list| self.lazy_phased.get_or_init(|| list.to_bitmap()))
    }

    /// Lazily materializes partial `PASS` bitmap (`None` when all carriers pass).
    #[must_use]
    pub fn pass_bitmap(&self) -> Option<&Bitmap> {
        self.pass
            .as_ref()
            .map(|list| self.lazy_pass.get_or_init(|| list.to_bitmap()))
    }

    /// Converts directly to [`RareCarrierCall`]s without materializing any `crate::RoaringBitmap`.
    #[must_use]
    pub fn to_rare_calls(&self, gq_bins: &[u8]) -> Vec<RareCarrierCall> {
        self.carriers
            .as_slice()
            .iter()
            .enumerate()
            .map(|(rank, &id)| RareCarrierCall {
                subject: LocalSubjectId(id),
                hom_alt: self.hom_alt.contains(id),
                phased: self.phased.as_ref().is_none_or(|p| p.contains(id)),
                pass: self.pass.as_ref().is_none_or(|p| p.contains(id)),
                gq: dequantize_gq(gq_bins.get(rank).copied().unwrap_or(0)),
            })
            .collect()
    }

    /// ORs `het` and `hom` carrier bits from the inline `u16` slices into caller-zeroed word
    /// buffers; returns `(has_het, has_hom)`.
    pub fn fill_het_hom_words(&self, het_words: &mut [u64], hom_words: &mut [u64]) -> (bool, bool) {
        if self.carriers.is_empty() {
            return (false, false);
        }
        let (mut has_het, mut has_hom) = (false, false);
        let mut hom_iter = self.hom_alt.as_slice().iter().peekable();
        for &id in self.carriers.as_slice() {
            let word = usize::from(id >> 6);
            let mask = 1_u64 << (id & 63);
            if hom_iter.next_if_eq(&&id).is_some() {
                if let Some(w) = hom_words.get_mut(word) {
                    *w |= mask;
                }
                has_hom = true;
            } else {
                if let Some(w) = het_words.get_mut(word) {
                    *w |= mask;
                }
                has_het = true;
            }
        }
        (has_het, has_hom)
    }

    /// Removes `shredded` subjects from all inline lists and clears any cached bitmaps.
    pub fn scrub(&mut self, shredded: &Bitmap, gq_bins: &mut Vec<u8>) {
        let ids = self.carriers.as_slice();
        if !ids.iter().any(|&id| shredded.contains(u32::from(id))) {
            return;
        }
        if !gq_bins.is_empty() {
            *gq_bins = ids
                .iter()
                .zip(gq_bins.iter())
                .filter(|&(&id, _)| !shredded.contains(u32::from(id)))
                .map(|(_, &bin)| bin)
                .collect();
        }
        self.carriers.retain_not_in_bitmap(shredded);
        self.hom_alt.retain_not_in_bitmap(shredded);
        let left = self.carriers.len();
        for plane in [&mut self.phased, &mut self.pass] {
            if let Some(partial) = plane {
                partial.retain_not_in_bitmap(shredded);
                if partial.len() == left {
                    *plane = None;
                }
            }
        }
        (self.lazy_sets, self.lazy_phased, self.lazy_pass) =
            (OnceLock::new(), OnceLock::new(), OnceLock::new());
    }
}

impl Clone for RareSiteBacking {
    fn clone(&self) -> Self {
        Self::new(
            self.carriers.clone(),
            self.hom_alt.clone(),
            self.phased.clone(),
            self.pass.clone(),
        )
    }
}

impl PartialEq for RareSiteBacking {
    fn eq(&self, other: &Self) -> bool {
        self.carriers == other.carriers
            && self.hom_alt == other.hom_alt
            && self.phased == other.phased
            && self.pass == other.pass
    }
}

impl Eq for RareSiteBacking {}
