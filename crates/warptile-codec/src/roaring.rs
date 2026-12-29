//! Pure-Rust zero-unsafe, zero-FFI Roaring Bitmap (`u32` domain) with exact Portable Roaring
//! Format v1 wire compatibility (`Array`, `Bitmap`, and `Run` containers).

mod container;
mod container_runs;
mod iter;
mod ops;
mod ops_inplace;
#[cfg(test)]
mod ops_inplace_tests;
mod serde_portable;

use std::fmt;
use std::ops::{
    BitAnd, BitAndAssign, BitOr, BitOrAssign, BitXor, BitXorAssign, Bound, RangeBounds, Sub,
    SubAssign,
};

use self::container::Container;
pub use self::iter::{RoaringCursor, RoaringIter};

/// Marker type selecting the standard Portable Roaring wire format (cross-language compatible
/// with `CRoaring`, Java `RoaringBitmap`, and Go roaring).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Portable;

/// Format marker trait for [`RoaringBitmap::serialize`] and
/// [`RoaringBitmap::get_serialized_size_in_bytes`].
pub trait RoaringSerializer {
    /// Serializes `bitmap` to bytes in this wire format.
    fn serialize_bitmap(bitmap: &RoaringBitmap) -> Vec<u8>;
    /// Exact byte length that [`Self::serialize_bitmap`] produces.
    fn serialized_size(bitmap: &RoaringBitmap) -> usize;
}

/// Format marker trait for [`RoaringBitmap::try_deserialize`].
pub trait RoaringDeserializer {
    /// Parses a [`RoaringBitmap`] from a prefix of `bytes`, returning `None` on malformed input.
    fn try_deserialize_bitmap(bytes: &[u8]) -> Option<RoaringBitmap>;
}

impl RoaringSerializer for Portable {
    fn serialize_bitmap(bitmap: &RoaringBitmap) -> Vec<u8> {
        serde_portable::serialize(bitmap)
    }

    fn serialized_size(bitmap: &RoaringBitmap) -> usize {
        serde_portable::serialized_size(bitmap)
    }
}

impl RoaringDeserializer for Portable {
    fn try_deserialize_bitmap(bytes: &[u8]) -> Option<RoaringBitmap> {
        serde_portable::try_deserialize(bytes)
    }
}

/// Pure-Rust `u32` Roaring Bitmap backed by sorted 16-bit high-key containers (`Array`, `Bitmap`,
/// and `Run`), with zero `unsafe` code and zero C FFI dependencies.
#[derive(Clone, Default)]
pub struct RoaringBitmap {
    /// Strictly ascending `(high_16_bits, non_empty_container)` pairs.
    pub(crate) containers: Vec<(u16, Container)>,
}

impl fmt::Debug for RoaringBitmap {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("RoaringBitmap")
            .field("cardinality", &self.cardinality())
            .field("containers", &self.containers.len())
            .finish()
    }
}

impl PartialEq for RoaringBitmap {
    fn eq(&self, other: &Self) -> bool {
        self.containers == other.containers
    }
}

impl Eq for RoaringBitmap {}

#[inline]
const fn split_u32(value: u32) -> (u16, u16) {
    let [b0, b1, b2, b3] = value.to_le_bytes();
    (u16::from_le_bytes([b2, b3]), u16::from_le_bytes([b0, b1]))
}

#[inline]
const fn join_u32(high: u16, low: u16) -> u32 {
    (high as u32) << 16 | (low as u32)
}

pub(crate) fn resolve_range<R: RangeBounds<u32>>(range: R) -> Option<(u32, u32)> {
    let start = match range.start_bound() {
        Bound::Included(&s) => s,
        Bound::Excluded(&s) => s.checked_add(1)?,
        Bound::Unbounded => 0,
    };
    let end = match range.end_bound() {
        Bound::Included(&e) => e,
        Bound::Excluded(&e) => e.checked_sub(1)?,
        Bound::Unbounded => u32::MAX,
    };
    (start <= end).then_some((start, end))
}

impl RoaringBitmap {
    /// Creates an empty bitmap.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            containers: Vec::new(),
        }
    }

    /// Creates a bitmap containing all elements in `values` (arbitrary order, duplicates allowed).
    #[must_use]
    pub fn of(values: &[u32]) -> Self {
        if values.is_empty() {
            return Self::new();
        }
        // Fast path: strictly ascending values.
        let ascending = values.windows(2).all(|w| matches!(w, [a, b] if a < b));
        if ascending {
            return Self::from_sorted_unique_u32s(values);
        }
        let mut sorted = values.to_vec();
        sorted.sort_unstable();
        sorted.dedup();
        Self::from_sorted_unique_u32s(&sorted)
    }

    /// Builds a bitmap directly from strictly sorted unique `u32` values.
    #[must_use]
    pub(crate) fn from_sorted_unique_u32s(values: &[u32]) -> Self {
        if values.is_empty() {
            return Self::new();
        }
        let mut containers = Vec::new();
        let mut idx = 0_usize;
        while let Some(&first) = values.get(idx) {
            let high = split_u32(first).0;
            let start = idx;
            idx += 1;
            while let Some(&v) = values.get(idx) {
                if split_u32(v).0 != high {
                    break;
                }
                idx += 1;
            }
            let slice = values.get(start..idx).unwrap_or_default();
            let container = Container::from_sorted_u32_lows(slice);
            containers.push((high, container));
        }
        Self { containers }
    }

    /// Builds a single-container (`high == 0`) bitmap from sorted unique `u16` values.
    #[must_use]
    pub fn from_sorted_unique_u16s(values: &[u16]) -> Self {
        if values.is_empty() {
            return Self::new();
        }
        Self {
            containers: vec![(0, Container::from_sorted_u16s(values))],
        }
    }

    /// Builds a single-container (`high == 0`) bitmap directly from `<= 1024` `u64` words.
    #[must_use]
    pub(crate) fn from_stripe_words(words: &[u64]) -> Self {
        match Container::from_words(words) {
            Some(c) => Self {
                containers: vec![(0, c)],
            },
            None => Self::new(),
        }
    }

    /// Creates a bitmap containing every `u32` in `range`.
    #[must_use]
    pub fn from_range<R: RangeBounds<u32>>(range: R) -> Self {
        let mut bm = Self::new();
        bm.add_range(range);
        bm
    }

    /// Computes the union of all bitmaps in `bitmaps`.
    #[must_use]
    pub fn fast_or(bitmaps: &[&Self]) -> Self {
        ops::fast_or(bitmaps)
    }

    /// Returns `true` if the bitmap contains no elements.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.containers.is_empty()
    }

    /// Clears all elements from the bitmap.
    pub fn clear(&mut self) {
        self.containers.clear();
    }

    /// Total number of set elements (`0..=2^32`).
    #[must_use]
    pub fn cardinality(&self) -> u64 {
        self.containers
            .iter()
            .map(|(_, c)| u64::from(c.cardinality()))
            .sum()
    }

    /// Inserts `value` into the bitmap.
    pub fn add(&mut self, value: u32) {
        let _ = self.add_checked(value);
    }

    /// Inserts `value` into the bitmap, returning `true` if it was not already present.
    pub fn add_checked(&mut self, value: u32) -> bool {
        let (high, low) = split_u32(value);
        match self.containers.binary_search_by_key(&high, |&(k, _)| k) {
            Ok(idx) => self
                .containers
                .get_mut(idx)
                .is_some_and(|(_, c)| c.add(low)),
            Err(idx) => {
                self.containers
                    .insert(idx, (high, Container::singleton(low)));
                true
            }
        }
    }

    /// Inserts every `u32` in `range` into the bitmap.
    pub fn add_range<R: RangeBounds<u32>>(&mut self, range: R) {
        let Some((start, end)) = resolve_range(range) else {
            return;
        };
        let (hi_start, lo_start) = split_u32(start);
        let (hi_end, lo_end) = split_u32(end);
        for high in hi_start..=hi_end {
            let lo = if high == hi_start { lo_start } else { 0 };
            let hi = if high == hi_end { lo_end } else { u16::MAX };
            match self.containers.binary_search_by_key(&high, |&(k, _)| k) {
                Ok(idx) => {
                    if let Some((_, c)) = self.containers.get_mut(idx) {
                        c.add_range(lo, hi);
                    }
                }
                Err(idx) => {
                    self.containers
                        .insert(idx, (high, Container::from_range(lo, hi)));
                }
            }
        }
    }

    /// Removes `value` from the bitmap.
    pub fn remove(&mut self, value: u32) {
        let (high, low) = split_u32(value);
        if let Ok(idx) = self.containers.binary_search_by_key(&high, |&(k, _)| k) {
            let empty = self.containers.get_mut(idx).is_some_and(|(_, c)| {
                c.remove(low);
                c.is_empty()
            });
            if empty {
                self.containers.remove(idx);
            }
        }
    }

    /// Returns `true` if `value` is present in the bitmap.
    #[must_use]
    pub fn contains(&self, value: u32) -> bool {
        let (high, low) = split_u32(value);
        self.containers
            .binary_search_by_key(&high, |&(k, _)| k)
            .ok()
            .and_then(|idx| self.containers.get(idx))
            .is_some_and(|(_, c)| c.contains(low))
    }

    /// Smallest element in the bitmap, if non-empty.
    #[must_use]
    pub fn minimum(&self) -> Option<u32> {
        let (high, c) = self.containers.first()?;
        Some(join_u32(*high, c.minimum()?))
    }

    /// Largest element in the bitmap, if non-empty.
    #[must_use]
    pub fn maximum(&self) -> Option<u32> {
        let (high, c) = self.containers.last()?;
        Some(join_u32(*high, c.maximum()?))
    }

    /// Number of elements in the bitmap that are `<= value`.
    #[must_use]
    pub fn rank(&self, value: u32) -> u64 {
        let (high, low) = split_u32(value);
        let mut total = 0_u64;
        for &(k, ref c) in &self.containers {
            match k.cmp(&high) {
                std::cmp::Ordering::Less => total += u64::from(c.cardinality()),
                std::cmp::Ordering::Equal => {
                    total += u64::from(c.rank(low));
                    break;
                }
                std::cmp::Ordering::Greater => break,
            }
        }
        total
    }

    /// Returns the `rank`-th (`0`-indexed) smallest element in the bitmap, if present.
    #[must_use]
    pub fn select(&self, rank: u32) -> Option<u32> {
        let mut remaining = u64::from(rank);
        for &(high, ref c) in &self.containers {
            let card = u64::from(c.cardinality());
            if remaining < card {
                let low = c.select(u32::try_from(remaining).ok()?)?;
                return Some(join_u32(high, low));
            }
            remaining -= card;
        }
        None
    }

    /// Optimizes each container between `Array`, `Bitmap`, and `Run` representations for minimum
    /// Portable Roaring serialized size. Returns `true` if any container is a `Run` container.
    pub fn run_optimize(&mut self) -> bool {
        let mut has_run = false;
        for (_, c) in &mut self.containers {
            if c.run_optimize() {
                has_run = true;
            }
        }
        has_run
    }

    /// Overwrites `out` with the dense bitset for 64-bit word range `start_word..start_word+out.len()`.
    pub fn word_range_to_bitset(&self, start_word: u32, out: &mut [u64]) {
        out.fill(0);
        if out.is_empty() || self.containers.is_empty() {
            return;
        }
        let start_w = u64::from(start_word);
        let end_w = start_w.saturating_add(u64::try_from(out.len()).unwrap_or(u64::MAX));
        let first_key = u16::try_from(start_w >> 10).unwrap_or(u16::MAX);
        let last_key = u16::try_from(end_w.saturating_sub(1) >> 10).unwrap_or(u16::MAX);
        let start_idx = self.containers.partition_point(|&(k, _)| k < first_key);
        for &(key, ref c) in self.containers.get(start_idx..).unwrap_or_default() {
            if key > last_key {
                break;
            }
            let c_word_base = u64::from(key) << 10;
            let lo_w = start_w.max(c_word_base);
            let hi_w = end_w.min(c_word_base + 1_024);
            if lo_w >= hi_w {
                continue;
            }
            let local_start = usize::try_from(lo_w - c_word_base).unwrap_or(0);
            let local_len = usize::try_from(hi_w - lo_w).unwrap_or(0);
            let out_start = usize::try_from(lo_w - start_w).unwrap_or(0);
            if let Some(dst) = out.get_mut(out_start..out_start.saturating_add(local_len)) {
                c.copy_words_range(local_start, dst);
            }
        }
    }

    /// Returns a sorted iterator over all set `u32` values.
    #[allow(
        clippy::iter_without_into_iter,
        reason = "matches croaring::Bitmap API so callers using .iter() stay warning-free"
    )]
    #[must_use]
    pub fn iter(&self) -> RoaringIter<'_> {
        RoaringIter::new(&self.containers)
    }

    /// Returns a seekable cursor positioned at the smallest element (if any).
    #[must_use]
    pub fn cursor(&self) -> RoaringCursor<'_> {
        RoaringCursor::new(&self.containers)
    }

    /// Materializes all set elements in ascending order into a `Vec<u32>`.
    #[must_use]
    pub fn to_vec(&self) -> Vec<u32> {
        let cap = usize::try_from(self.cardinality()).unwrap_or(0);
        let mut out = vec![0_u32; cap];
        let mut it = self.iter();
        let written = it.next_many(&mut out);
        out.truncate(written);
        out
    }

    /// Returns `self & other`.
    #[must_use]
    pub fn and(&self, other: &Self) -> Self {
        ops::and(self, other)
    }

    /// Computes `self &= other` in place.
    pub fn and_inplace(&mut self, other: &Self) {
        ops_inplace::and_inplace(self, other);
    }

    /// Returns `|self & other|` without allocating a result bitmap.
    #[must_use]
    pub fn and_cardinality(&self, other: &Self) -> u64 {
        ops::and_cardinality(self, other)
    }

    /// Returns `true` if `self` and `other` share at least one element.
    #[must_use]
    pub fn intersect(&self, other: &Self) -> bool {
        ops::intersect(self, other)
    }

    /// Returns `self | other`.
    #[must_use]
    pub fn or(&self, other: &Self) -> Self {
        ops::or(self, other)
    }

    /// Computes `self |= other` in place.
    pub fn or_inplace(&mut self, other: &Self) {
        ops_inplace::or_inplace(self, other);
    }

    /// Returns `self \ other` (`self & !other`).
    #[must_use]
    pub fn andnot(&self, other: &Self) -> Self {
        ops::andnot(self, other)
    }

    /// Computes `self &= !other` in place.
    pub fn andnot_inplace(&mut self, other: &Self) {
        ops_inplace::andnot_inplace(self, other);
    }

    /// Returns `|self \ other|` without allocating a result bitmap.
    #[must_use]
    pub fn andnot_cardinality(&self, other: &Self) -> u64 {
        ops::andnot_cardinality(self, other)
    }

    /// Returns `self ^ other`.
    #[must_use]
    pub fn xor(&self, other: &Self) -> Self {
        ops::xor(self, other)
    }

    /// Computes `self ^= other` in place.
    pub fn xor_inplace(&mut self, other: &Self) {
        ops_inplace::xor_inplace(self, other);
    }

    /// Returns `|self ^ other|` without allocating a result bitmap.
    #[must_use]
    pub fn xor_cardinality(&self, other: &Self) -> u64 {
        ops::xor_cardinality(self, other)
    }

    /// Returns a copy of `self` with every element in `range` toggled.
    #[must_use]
    pub fn flip<R: RangeBounds<u32>>(&self, range: R) -> Self {
        ops::flip(self, range)
    }

    /// Returns a new bitmap with every element shifted by `offset`, dropping values outside
    /// `0..=u32::MAX`.
    #[must_use]
    pub fn add_offset(&self, offset: i64) -> Self {
        if offset == 0 || self.containers.is_empty() {
            return self.clone();
        }
        if offset % 65_536 == 0 {
            let key_delta = offset / 65_536;
            let mut containers = Vec::with_capacity(self.containers.len());
            for (k, c) in &self.containers {
                if let Ok(new_k) = u16::try_from(i64::from(*k).saturating_add(key_delta)) {
                    containers.push((new_k, c.clone()));
                }
            }
            return Self { containers };
        }
        let mut out = Vec::with_capacity(usize::try_from(self.cardinality()).unwrap_or(0));
        for v in self.iter() {
            let shifted = i64::from(v).saturating_add(offset);
            if let Ok(u) = u32::try_from(shifted) {
                out.push(u);
            }
        }
        Self::from_sorted_unique_u32s(&out)
    }

    /// Returns `true` if every element of `self` is also in `other`.
    #[must_use]
    pub fn is_subset(&self, other: &Self) -> bool {
        ops::is_subset(self, other)
    }

    /// Serializes `self` into the wire format selected by `S` (e.g. [`Portable`]).
    #[must_use]
    pub fn serialize<S: RoaringSerializer>(&self) -> Vec<u8> {
        S::serialize_bitmap(self)
    }

    /// Exact serialized byte length in format `S` (e.g. [`Portable`]).
    #[must_use]
    pub fn get_serialized_size_in_bytes<S: RoaringSerializer>(&self) -> usize {
        S::serialized_size(self)
    }

    /// Deserializes a bitmap from `bytes` in format `S` (e.g. [`Portable`]).
    #[must_use]
    pub fn try_deserialize<S: RoaringDeserializer>(bytes: &[u8]) -> Option<Self> {
        S::try_deserialize_bitmap(bytes)
    }
}

impl FromIterator<u32> for RoaringBitmap {
    fn from_iter<I: IntoIterator<Item = u32>>(iter: I) -> Self {
        let mut vals: Vec<u32> = iter.into_iter().collect();
        if vals.is_empty() {
            return Self::new();
        }
        let ascending = vals.windows(2).all(|w| matches!(w, [a, b] if a < b));
        if !ascending {
            vals.sort_unstable();
            vals.dedup();
        }
        Self::from_sorted_unique_u32s(&vals)
    }
}

impl Extend<u32> for RoaringBitmap {
    fn extend<I: IntoIterator<Item = u32>>(&mut self, iter: I) {
        let incoming: Self = iter.into_iter().collect();
        if !incoming.is_empty() {
            self.or_inplace(&incoming);
        }
    }
}

impl BitAnd<&Self> for &RoaringBitmap {
    type Output = RoaringBitmap;
    fn bitand(self, rhs: &Self) -> RoaringBitmap {
        self.and(rhs)
    }
}

impl BitAndAssign<&Self> for RoaringBitmap {
    fn bitand_assign(&mut self, rhs: &Self) {
        self.and_inplace(rhs);
    }
}

impl BitOr<&Self> for &RoaringBitmap {
    type Output = RoaringBitmap;
    fn bitor(self, rhs: &Self) -> RoaringBitmap {
        self.or(rhs)
    }
}

impl BitOrAssign<&Self> for RoaringBitmap {
    fn bitor_assign(&mut self, rhs: &Self) {
        self.or_inplace(rhs);
    }
}

impl BitXor<&Self> for &RoaringBitmap {
    type Output = RoaringBitmap;
    fn bitxor(self, rhs: &Self) -> RoaringBitmap {
        self.xor(rhs)
    }
}

impl BitXorAssign<&Self> for RoaringBitmap {
    fn bitxor_assign(&mut self, rhs: &Self) {
        self.xor_inplace(rhs);
    }
}

impl Sub<&Self> for &RoaringBitmap {
    type Output = RoaringBitmap;
    fn sub(self, rhs: &Self) -> RoaringBitmap {
        self.andnot(rhs)
    }
}

impl SubAssign<&Self> for RoaringBitmap {
    fn sub_assign(&mut self, rhs: &Self) {
        self.andnot_inplace(rhs);
    }
}
