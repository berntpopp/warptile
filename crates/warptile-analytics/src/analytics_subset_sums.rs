//! Products of a matrix of bits with a dense matrix, without a multiplication for each bit.
//!
//! A row of bits picks rows of the dense matrix, whose sum is wanted. The sums of all subsets of four
//! neighbouring rows are made once, so that every four bits then cost one addition. Tables for eight bits
//! save additions but do not fit into the first cache, and were not faster.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

/// Columns of the dense matrices.
pub(crate) const COLUMNS: usize = 16;
pub(crate) type Row = [f32; COLUMNS];
/// Bits that are looked up together, and the subsets of so many rows.
const BITS: usize = 4;
const SUBSETS: usize = 1 << BITS;

/// Adds a row to another.
#[inline(always)]
pub(crate) fn add_row(to: &mut Row, row: &Row) {
    for (to, x) in to.iter_mut().zip(row) {
        *to += x;
    }
}

/// Sums of the subsets of each four of 64 rows.
pub(crate) struct SubsetSums(Vec<[Row; SUBSETS]>);

impl SubsetSums {
    pub(crate) fn new() -> Self {
        Self(vec![[[0.0; COLUMNS]; SUBSETS]; 64 / BITS])
    }

    /// Takes up to 64 rows. Those that are missing count as 0.
    #[inline(always)]
    pub(crate) fn set(&mut self, rows: &[Row]) {
        let mut rows = rows.iter();
        for sums in &mut self.0 {
            for bit in 0..BITS {
                let row = rows.next().copied().unwrap_or_default();
                let (without, with) = sums.split_at_mut(1 << bit);
                for (without, with) in without.iter().zip(with) {
                    *with = *without;
                    add_row(with, &row);
                }
            }
        }
    }

    /// Adds the rows whose bits are set in `word`.
    #[inline(always)]
    pub(crate) fn add(&self, word: u64, to: &mut Row) {
        let mut total = *to;
        for (bytes, byte) in self.0.as_chunks::<2>().0.iter().zip(word.to_le_bytes()) {
            for (sums, bits) in bytes.iter().zip([byte & 15, byte >> 4]) {
                if let Some(sum) = sums.get(usize::from(bits)) {
                    add_row(&mut total, sum);
                }
            }
        }
        *to = total;
    }
}

/// The same as [`SubsetSums::add`] for a word with few bits, straight from the rows.
#[inline(always)]
pub(crate) fn add_few(rows: &[Row], mut word: u64, to: &mut Row) {
    while word != 0 {
        let row = usize::try_from(word.trailing_zeros()).ok();
        if let Some(row) = row.and_then(|nth| rows.get(nth)) {
            add_row(to, row);
        }
        word &= word - 1;
    }
}

#[cfg(test)]
#[allow(clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn a_word_picks_the_sum_of_its_rows() {
        // Whole numbers, so that sums are exact.
        let value =
            |row: usize, column: usize| f32::from(u8::try_from(row * 3 + column).unwrap_or(0));
        for count in [1, 7, 40, 64] {
            let rows: Vec<Row> = (0..count)
                .map(|row| std::array::from_fn(|column| value(row, column)))
                .collect();
            let mut sums = SubsetSums::new();
            sums.set(&[[9.0; COLUMNS]; 64]);
            sums.set(&rows);
            for word in [0, 1, 0x8000_0000_0000_0001, 0x0123_4567_89AB_CDEF, u64::MAX] {
                let picked = (0..count).filter(|row| word >> row & 1 == 1);
                let picked: Vec<usize> = picked.collect();
                let expected: Row =
                    std::array::from_fn(|c| picked.iter().map(|row| value(*row, c)).sum());
                let (mut found, mut few) = ([0.0; COLUMNS], [0.0; COLUMNS]);
                sums.add(word, &mut found);
                add_few(&rows, word, &mut few);
                assert_eq!((found, few), (expected, expected), "{count} {word}");
            }
        }
    }
}
