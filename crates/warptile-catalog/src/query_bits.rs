//! Width-bounded subject bitset used by the shared locus evaluator.
//!
//! A stripe holds up to 65,536 subjects but most cohorts fill a fraction of it. Every mask of one
//! stripe evaluation shares the same word count, derived from the highest active subject.

use croaring::Bitmap;
use warptile_codec::SubjectSet;
use warptile_core::LocalSubjectId;

/// Cardinality up to which setting bits one by one beats a word-range transfer.
const SPARSE_LIMIT: u64 = 64;

/// Subjects of a stripe to read into [`Bits`].
#[derive(Clone, Copy)]
pub(crate) enum Locals<'a> {
    Words(&'a [u64]),
    Bitmap(&'a Bitmap),
}

impl<'a> From<&'a Bitmap> for Locals<'a> {
    fn from(set: &'a Bitmap) -> Self {
        Self::Bitmap(set)
    }
}

impl<'a> From<&'a SubjectSet> for Locals<'a> {
    fn from(set: &'a SubjectSet) -> Self {
        let bitmap = || Self::Bitmap(set.bitmap());
        set.words().map_or_else(bitmap, Self::Words)
    }
}

/// Dense bitset over `0..64 * words` stripe-local subjects; out-of-range subjects are ignored.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Bits {
    words: Vec<u64>,
    tmp: Vec<u64>,
}

/// Number of 64-bit words needed to hold every subject of `active`.
pub(crate) fn words_for(active: &Bitmap) -> usize {
    active
        .maximum()
        .and_then(|m| usize::try_from(m / 64).ok())
        .map_or(0, |w| w.saturating_add(1))
}

impl Bits {
    pub(crate) fn new(words: usize) -> Self {
        Self {
            words: vec![0; words],
            tmp: Vec::new(),
        }
    }

    pub(crate) fn from_bitmap(words: usize, bitmap: &Bitmap) -> Self {
        let mut out = Self::new(words);
        out.or_bitmap(bitmap);
        out
    }

    /// Underlying 64-bit word slice.
    #[must_use]
    pub fn as_words(&self) -> &[u64] {
        &self.words
    }

    pub(crate) fn words_mut(&mut self) -> &mut [u64] {
        &mut self.words
    }

    pub(crate) fn clear_all(&mut self) {
        self.words.fill(0);
    }

    pub(crate) fn copy_from(&mut self, other: &Self) {
        self.words.clear();
        self.words.extend_from_slice(&other.words);
    }

    pub(crate) fn set(&mut self, local: u16) {
        if let Some(w) = self.words.get_mut(usize::from(local >> 6)) {
            *w |= 1_u64 << (local & 63);
        }
    }

    pub(crate) fn clear(&mut self, local: u16) {
        if let Some(w) = self.words.get_mut(usize::from(local >> 6)) {
            *w &= !(1_u64 << (local & 63));
        }
    }

    /// Whether `local` is set in this bitset.
    #[must_use]
    pub fn contains(&self, local: u16) -> bool {
        self.words
            .get(usize::from(local >> 6))
            .is_some_and(|w| w & (1_u64 << (local & 63)) != 0)
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.words.iter().all(|&w| w == 0)
    }

    /// Number of set bits.
    #[must_use]
    pub fn popcnt(&self) -> u64 {
        self.words.iter().map(|w| u64::from(w.count_ones())).sum()
    }

    pub(crate) fn and_popcnt(&self, other: &Self) -> u64 {
        self.words
            .iter()
            .zip(&other.words)
            .map(|(a, b)| u64::from((a & b).count_ones()))
            .sum()
    }

    /// `self = f(self, other)` word by word.
    pub(crate) fn zip(&mut self, other: &Self, f: impl Fn(u64, u64) -> u64) {
        for (a, b) in self.words.iter_mut().zip(&other.words) {
            *a = f(*a, *b);
        }
    }

    pub(crate) fn or(&mut self, other: &Self) {
        self.zip(other, |a, b| a | b);
    }

    pub(crate) fn and(&mut self, other: &Self) {
        self.zip(other, |a, b| a & b);
    }

    pub(crate) fn andnot(&mut self, other: &Self) {
        self.zip(other, |a, b| a & !b);
    }

    /// `self |= a & b`.
    pub(crate) fn or_and(&mut self, a: &Self, b: &Self) {
        for ((dst, x), y) in self.words.iter_mut().zip(&a.words).zip(&b.words) {
            *dst |= x & y;
        }
    }

    /// `self |= a ^ b`.
    pub(crate) fn or_xor(&mut self, a: &Self, b: &Self) {
        for ((dst, x), y) in self.words.iter_mut().zip(&a.words).zip(&b.words) {
            *dst |= x ^ y;
        }
    }

    /// Unions raw words; words beyond the width are ignored.
    pub(crate) fn or_words(&mut self, src: &[u64]) {
        for (dst, src) in self.words.iter_mut().zip(src) {
            *dst |= *src;
        }
    }

    /// Unions a set of subjects.
    pub(crate) fn or_bitmap<'a>(&mut self, set: impl Into<Locals<'a>>) {
        let bitmap = match set.into() {
            Locals::Words(words) => return self.or_words(words),
            Locals::Bitmap(bitmap) => bitmap,
        };
        let card = bitmap.cardinality();
        if card == 0 {
            return;
        }
        if card <= SPARSE_LIMIT {
            for raw in bitmap.iter() {
                if let Ok(local) = u16::try_from(raw) {
                    self.set(local);
                }
            }
            return;
        }
        self.tmp.resize(self.words.len(), 0);
        bitmap.word_range_to_bitset(0, &mut self.tmp);
        for (dst, src) in self.words.iter_mut().zip(&self.tmp) {
            *dst |= *src;
        }
    }

    /// Replaces the contents with a Roaring bitmap.
    pub(crate) fn andnot_bitmap(&mut self, bitmap: &Bitmap) {
        for raw in bitmap.iter() {
            if let Ok(local) = u16::try_from(raw) {
                self.clear(local);
            }
        }
    }

    pub(crate) fn load_bitmap<'a>(&mut self, set: impl Into<Locals<'a>>) {
        self.clear_all();
        self.or_bitmap(set);
    }

    /// Set subjects in ascending order.
    /// Iterates over every set stripe-local subject ascending.
    pub fn iter(&self) -> impl Iterator<Item = LocalSubjectId> + '_ {
        self.words.iter().zip(0_u32..).flat_map(|(&word, idx)| {
            let base = idx.saturating_mul(64);
            std::iter::successors((word != 0).then_some(word), |w| {
                let next = w & (w - 1);
                (next != 0).then_some(next)
            })
            .filter_map(move |w| {
                u16::try_from(base.saturating_add(w.trailing_zeros()))
                    .ok()
                    .map(LocalSubjectId)
            })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bitmap_transfer_respects_width_and_iterates_in_order() {
        let ids: Vec<u32> = (0..400).step_by(3).chain([700, 65_535]).collect();
        let bitmap: Bitmap = ids.iter().copied().collect();
        let mut bits = Bits::new(7);
        bits.or_bitmap(&bitmap);
        let expected: Vec<u16> = (0..400).step_by(3).collect();
        assert_eq!(bits.iter().map(|l| l.0).collect::<Vec<_>>(), expected);
        assert_eq!(bits.popcnt(), 134);
        assert_eq!(words_for(&bitmap), 1024);
        bits.load_bitmap(&Bitmap::of(&[5, 9]));
        bits.clear(5);
        assert!(bits.contains(9) && !bits.contains(5) && !bits.contains(700));
    }
}
