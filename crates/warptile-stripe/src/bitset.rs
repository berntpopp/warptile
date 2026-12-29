//! L1-cache resident 8-KiB stripe bitset covering all `65,536` `LocalSubjectId`s.

use std::fmt;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{CoreError, LocalSubjectId};

/// Number of `u64` words in a [`StripeBitset`] (`1024 * 64 = 65,536` subjects).
pub const STRIPE_WORDS: usize = 1024;

/// Static all-zero [`StripeBitset`] usable as a zero-allocation borrowed empty mask.
pub static EMPTY_STRIPE_BITSET: StripeBitset = StripeBitset::new();

/// Static all-ones [`StripeBitset`] usable as a zero-allocation borrowed full mask.
pub static FULL_STRIPE_BITSET: StripeBitset = StripeBitset::full();

/// Dense 8-KiB (`1024 * 8` bytes) bitset representing every human inside one stripe.
///
/// Bit `i` corresponds to `LocalSubjectId(i)`. All bulk operations are word-parallel
/// loops over a fixed-size array, which the compiler auto-vectorizes.
#[derive(Clone, PartialEq, Eq, Hash)]
pub struct StripeBitset([u64; STRIPE_WORDS]);

impl Default for StripeBitset {
    fn default() -> Self {
        Self::new()
    }
}

impl fmt::Debug for StripeBitset {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("StripeBitset")
            .field("popcnt", &self.popcnt())
            .finish()
    }
}

/// Splits a subject id into `(word_index, bit_mask)`.
fn locate(id: LocalSubjectId) -> (usize, u64) {
    let word = usize::from(id.0 >> 6);
    let bit = 1_u64 << (id.0 & 63);
    (word, bit)
}

impl StripeBitset {
    /// Creates an empty bitset.
    #[must_use]
    pub const fn new() -> Self {
        Self([0; STRIPE_WORDS])
    }

    /// Creates a bitset with all `65,536` subjects set.
    #[must_use]
    pub const fn full() -> Self {
        Self([u64::MAX; STRIPE_WORDS])
    }

    /// Wraps raw little-endian bit words.
    #[must_use]
    pub const fn from_words(words: [u64; STRIPE_WORDS]) -> Self {
        Self(words)
    }

    /// Borrows the raw bit words.
    #[must_use]
    pub const fn words(&self) -> &[u64; STRIPE_WORDS] {
        &self.0
    }

    /// Mutably borrows the raw bit words.
    #[must_use]
    pub const fn words_mut(&mut self) -> &mut [u64; STRIPE_WORDS] {
        &mut self.0
    }

    /// Builds a bitset from an iterator of subject ids.
    #[must_use]
    pub fn from_ids<I: IntoIterator<Item = LocalSubjectId>>(ids: I) -> Self {
        let mut out = Self::new();
        for id in ids {
            out.set(id);
        }
        out
    }

    /// Builds a bitset covering the half-open subject range `[start, end)`.
    #[must_use]
    pub fn from_range(start: u16, end_excl: u32) -> Self {
        let mut out = Self::new();
        let end = end_excl.min(u32::from(u16::MAX) + 1);
        for raw in u32::from(start)..end {
            if let Ok(id) = u16::try_from(raw) {
                out.set(LocalSubjectId(id));
            }
        }
        out
    }

    /// Sets the bit for `id`.
    pub fn set(&mut self, id: LocalSubjectId) {
        let (word, bit) = locate(id);
        if let Some(w) = self.0.get_mut(word) {
            *w |= bit;
        }
    }

    /// Clears the bit for `id`.
    pub fn clear(&mut self, id: LocalSubjectId) {
        let (word, bit) = locate(id);
        if let Some(w) = self.0.get_mut(word) {
            *w &= !bit;
        }
    }

    /// Toggles (`XOR`s) the bit for `id`.
    pub fn toggle(&mut self, id: LocalSubjectId) {
        let (word, bit) = locate(id);
        if let Some(w) = self.0.get_mut(word) {
            *w ^= bit;
        }
    }

    /// Returns `true` if `id` is set.
    #[must_use]
    pub fn contains(&self, id: LocalSubjectId) -> bool {
        let (word, bit) = locate(id);
        self.0.get(word).is_some_and(|w| w & bit != 0)
    }

    /// Clears every bit.
    pub fn clear_all(&mut self) {
        self.0.fill(0);
    }

    /// Returns `true` if no bit is set.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        for chunk in self.0.as_chunks::<16>().0 {
            let mut acc = 0_u64;
            for &w in chunk {
                acc |= w;
            }
            if acc != 0 {
                return false;
            }
        }
        true
    }

    /// Population count (number of set subjects).
    #[must_use]
    pub fn popcnt(&self) -> u64 {
        self.0.iter().map(|w| u64::from(w.count_ones())).sum()
    }

    /// In-place `self &= other`.
    pub fn and_inplace(&mut self, other: &Self) {
        for (a, b) in self.0.iter_mut().zip(other.0.iter()) {
            *a &= *b;
        }
    }

    /// In-place `self |= other`.
    pub fn or_inplace(&mut self, other: &Self) {
        for (a, b) in self.0.iter_mut().zip(other.0.iter()) {
            *a |= *b;
        }
    }

    /// In-place `self &= !other`.
    pub fn andnot_inplace(&mut self, other: &Self) {
        for (a, b) in self.0.iter_mut().zip(other.0.iter()) {
            *a &= !*b;
        }
    }

    /// In-place `self ^= other`.
    pub fn xor_inplace(&mut self, other: &Self) {
        for (a, b) in self.0.iter_mut().zip(other.0.iter()) {
            *a ^= *b;
        }
    }

    /// In-place bitwise complement over all `65,536` subjects.
    pub fn not_inplace(&mut self) {
        for a in &mut self.0 {
            *a = !*a;
        }
    }

    /// In-place `self |= (a & b)` without allocating an intermediate bitset.
    pub fn or_and_inplace(&mut self, a: &Self, b: &Self) {
        for ((dst, x), y) in self.0.iter_mut().zip(a.0.iter()).zip(b.0.iter()) {
            *dst |= *x & *y;
        }
    }

    /// Returns `self & other`.
    #[must_use]
    pub fn and(&self, other: &Self) -> Self {
        let mut out = self.clone();
        out.and_inplace(other);
        out
    }

    /// Returns `self | other`.
    #[must_use]
    pub fn or(&self, other: &Self) -> Self {
        let mut out = self.clone();
        out.or_inplace(other);
        out
    }

    /// Returns `self & !other`.
    #[must_use]
    pub fn andnot(&self, other: &Self) -> Self {
        let mut out = self.clone();
        out.andnot_inplace(other);
        out
    }

    /// Returns `self ^ other`.
    #[must_use]
    pub fn xor(&self, other: &Self) -> Self {
        let mut out = self.clone();
        out.xor_inplace(other);
        out
    }

    /// Returns `!self` over all `65,536` subjects.
    #[must_use]
    pub fn not(&self) -> Self {
        let mut out = self.clone();
        out.not_inplace();
        out
    }

    /// Returns `popcnt(self & other)` without materializing the intersection.
    #[must_use]
    pub fn and_popcnt(&self, other: &Self) -> u64 {
        self.0
            .iter()
            .zip(other.0.iter())
            .map(|(a, b)| u64::from((a & b).count_ones()))
            .sum()
    }

    /// Returns `true` if `self` and `other` share at least one subject.
    #[must_use]
    pub fn intersects(&self, other: &Self) -> bool {
        self.0.iter().zip(other.0.iter()).any(|(a, b)| a & b != 0)
    }

    /// Iterates set subject ids in ascending order.
    pub fn iter_ones(&self) -> impl Iterator<Item = LocalSubjectId> + '_ {
        self.0
            .iter()
            .zip(0_u32..)
            .flat_map(|(&word, idx)| WordOnes {
                base: idx.saturating_mul(64),
                word,
            })
    }

    /// Overwrites `self` from a `warptile_codec::RoaringBitmap` without allocating a temporary bitset.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the bitmap holds a value `>= 65,536`.
    pub fn fill_from_roaring(&mut self, bitmap: &Bitmap) -> Result<(), CoreError> {
        crate::wirefmt::check_local_bitmap(bitmap, "StripeBitset::fill_from_roaring")?;
        self.clear_all();
        bitmap.word_range_to_bitset(0, &mut self.0);
        Ok(())
    }

    /// Sets `self = active & !bitmap` in place without allocating a temporary bitset.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `bitmap` holds a value `>= 65,536`.
    pub fn fill_complement_from_roaring(
        &mut self,
        active: &Self,
        bitmap: &Bitmap,
    ) -> Result<(), CoreError> {
        self.fill_from_roaring(bitmap)?;
        for (dst, a) in self.0.iter_mut().zip(active.0.iter()) {
            *dst = *a & !*dst;
        }
        Ok(())
    }

    /// Unions `bitmap` into `self` in place, using direct bit sets for sparse bitmaps and
    /// word-range bulk transfer for dense bitmaps.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `bitmap` holds a value `>= 65,536`.
    pub fn or_from_roaring(&mut self, bitmap: &Bitmap) -> Result<(), CoreError> {
        crate::wirefmt::check_local_bitmap(bitmap, "StripeBitset::or_from_roaring")?;
        let card = bitmap.cardinality();
        if card == 0 {
            return Ok(());
        }
        if card <= 512 {
            for raw in bitmap.iter() {
                if let Ok(id) = u16::try_from(raw) {
                    self.set(LocalSubjectId(id));
                }
            }
            return Ok(());
        }
        let mut tmp = [0_u64; STRIPE_WORDS];
        bitmap.word_range_to_bitset(0, &mut tmp);
        for (dst, src) in self.0.iter_mut().zip(tmp.iter()) {
            *dst |= *src;
        }
        Ok(())
    }

    /// Clears every subject present in `bitmap` in place (`self &= !bitmap`), using direct bit
    /// clears for sparse deficits and word-range bulk `ANDNOT` for dense bitmaps.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `bitmap` holds a value `>= 65,536`.
    pub fn clear_from_roaring(&mut self, bitmap: &Bitmap) -> Result<(), CoreError> {
        crate::wirefmt::check_local_bitmap(bitmap, "StripeBitset::clear_from_roaring")?;
        let card = bitmap.cardinality();
        if card == 0 {
            return Ok(());
        }
        if card <= 1_024 {
            for raw in bitmap.iter() {
                if let Ok(id) = u16::try_from(raw) {
                    self.clear(LocalSubjectId(id));
                }
            }
            return Ok(());
        }
        let mut tmp = [0_u64; STRIPE_WORDS];
        bitmap.word_range_to_bitset(0, &mut tmp);
        for (dst, src) in self.0.iter_mut().zip(tmp.iter()) {
            *dst &= !*src;
        }
        Ok(())
    }

    /// Toggles every subject present in `bitmap` in place without allocating a temporary bitset.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `bitmap` holds a value `>= 65,536`.
    pub fn xor_from_roaring(&mut self, bitmap: &Bitmap) -> Result<(), CoreError> {
        crate::wirefmt::check_local_bitmap(bitmap, "StripeBitset::xor_from_roaring")?;
        for raw in bitmap.iter() {
            if let Ok(id) = u16::try_from(raw) {
                let (word, bit) = locate(LocalSubjectId(id));
                if let Some(w) = self.0.get_mut(word) {
                    *w ^= bit;
                }
            }
        }
        Ok(())
    }

    /// Converts a `warptile_codec::RoaringBitmap` into a dense stripe bitset.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the bitmap holds a value `>= 65,536`.
    pub fn from_roaring(bitmap: &Bitmap) -> Result<Self, CoreError> {
        let mut out = Self::new();
        out.fill_from_roaring(bitmap)?;
        Ok(out)
    }

    /// Converts this bitset into a run-optimized `warptile_codec::RoaringBitmap`.
    #[must_use]
    pub fn to_roaring(&self) -> Bitmap {
        let mut bitmap: Bitmap = self.iter_ones().map(|id| u32::from(id.0)).collect();
        bitmap.run_optimize();
        bitmap
    }
}

/// Iterator over the set bits of a single word.
struct WordOnes {
    base: u32,
    word: u64,
}

impl Iterator for WordOnes {
    type Item = LocalSubjectId;

    fn next(&mut self) -> Option<Self::Item> {
        while self.word != 0 {
            let tz = self.word.trailing_zeros();
            self.word &= self.word.wrapping_sub(1);
            if let Ok(id) = u16::try_from(self.base.saturating_add(tz)) {
                return Some(LocalSubjectId(id));
            }
        }
        None
    }
}
