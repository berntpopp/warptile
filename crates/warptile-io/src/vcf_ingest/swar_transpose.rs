//! Register-resident `64x64` SWAR bit-matrix transpose (Issue #23).
//!
//! Transposes a `64 x 64` bit matrix stored as `[u64; 64]` (64 variant rows x 64 subject columns)
//! into 64 subject rows x 64 variant columns in 6 shift-mask stages (~0.09 ops/bit) with zero
//! `unsafe`, zero heap allocation, and zero slice indexing.

/// Six Hacker's Delight / Knuth SWAR butterfly stages `(shift, mask)`.
const SWAR_STAGES: [(usize, u64); 6] = [
    (32, 0x0000_0000_FFFF_FFFF),
    (16, 0x0000_FFFF_0000_FFFF),
    (8, 0x00FF_00FF_00FF_00FF),
    (4, 0x0F0F_0F0F_0F0F_0F0F),
    (2, 0x3333_3333_3333_3333),
    (1, 0x5555_5555_5555_5555),
];

/// Transposes a `64 x 64` bit matrix in place using 6 SWAR butterfly stages.
///
/// Before: bit `c` of `m[r]` holds entry `(r, c)`.
/// After:  bit `r` of `m[c]` holds entry `(r, c)`.
#[inline]
pub(crate) fn transpose_64x64(m: &mut [u64; 64]) {
    for (j, mask) in SWAR_STAGES {
        for block in m.chunks_exact_mut(j * 2) {
            let (lo, hi) = block.split_at_mut(j);
            for (a, b) in lo.iter_mut().zip(hi.iter_mut()) {
                let t = ((*a >> j) ^ *b) & mask;
                *b ^= t;
                *a ^= t << j;
            }
        }
    }
}

/// Transposes up to 64 row bitvectors (each covering `n_cols` columns in `u64` words) into
/// column-major `u64` masks via [`transpose_64x64`], invoking `on_col(col, row_mask)` only for
/// columns whose 64-row mask is non-zero.
pub(crate) fn transpose_rows_to_cols(
    rows: &[&[u64]],
    n_cols: usize,
    mut on_col: impl FnMut(u32, u64),
) {
    debug_assert!(rows.len() <= 64);
    let n_words = n_cols.div_ceil(64);
    for word_idx in 0..n_words {
        let mut block = [0_u64; 64];
        let mut any = 0_u64;
        for (dst, row) in block.iter_mut().zip(rows.iter()) {
            let w = row.get(word_idx).copied().unwrap_or(0);
            *dst = w;
            any |= w;
        }
        if any == 0 {
            continue;
        }
        transpose_64x64(&mut block);
        let base_col = word_idx.saturating_mul(64);
        let limit = n_cols.saturating_sub(base_col).min(64);
        for (bit, &col_mask) in block.iter().take(limit).enumerate() {
            if col_mask != 0
                && let Ok(col) = u32::try_from(base_col.saturating_add(bit))
            {
                on_col(col, col_mask);
            }
        }
    }
}

use warptile_core::bits::set_bit;

use super::bulk::ParsedLine;
use super::genotype::GtKind;

/// 64-line slab SWAR `64x64` transpose for missingness bitplanes in columnar windows (#23).
pub(super) fn sort_samples_swar(
    lines: &[ParsedLine<'_>],
    samples: usize,
) -> (Vec<bool>, Vec<(u32, usize)>) {
    let mut replayed = vec![false; samples];
    let n_words = samples.div_ceil(64);
    let mut no_calls = Vec::new();
    for (slab_idx, slab) in lines.chunks(64).enumerate() {
        let base_line = slab_idx.saturating_mul(64);
        let mut row_bufs: Vec<Vec<u64>> = Vec::with_capacity(slab.len());
        let mut any_missing = false;
        for line in slab {
            let mut row = Vec::new();
            for cell in line.listed_cells().unwrap_or(&[]) {
                match cell.gt.kind() {
                    GtKind::Diploid { .. } => {}
                    GtKind::Missing => {
                        if row.is_empty() {
                            row.resize(n_words, 0);
                        }
                        set_bit(&mut row, cell.sample);
                        any_missing = true;
                    }
                    GtKind::Other => {
                        let index = usize::try_from(cell.sample).unwrap_or(usize::MAX);
                        if let Some(slot) = replayed.get_mut(index) {
                            *slot = true;
                        }
                    }
                }
            }
            row_bufs.push(row);
        }
        if !any_missing {
            continue;
        }
        let row_slices: Vec<&[u64]> = row_bufs.iter().map(Vec::as_slice).collect();
        transpose_rows_to_cols(&row_slices, samples, |sample, mut mask| {
            while mask != 0 {
                let bit = usize::try_from(mask.trailing_zeros()).unwrap_or(0);
                no_calls.push((sample, base_line.saturating_add(bit)));
                mask &= mask.wrapping_sub(1);
            }
        });
    }
    (replayed, no_calls)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn transpose_64x64_is_exact_for_every_single_bit_and_involution() {
        for r in 0..64_usize {
            for c in 0..64_usize {
                let mut m = [0_u64; 64];
                if let Some(slot) = m.get_mut(r) {
                    *slot = 1_u64 << c;
                }
                transpose_64x64(&mut m);
                let got = m.get(c).copied().unwrap_or(0);
                assert_eq!(got, 1_u64 << r, "single bit ({r}, {c})");
            }
        }
        let mut orig = [0_u64; 64];
        for (i, slot) in orig.iter_mut().enumerate() {
            let x = u64::try_from(i).unwrap().wrapping_add(1);
            *slot = x.wrapping_mul(0x9E37_79B9_7F4A_7C15).rotate_left(13);
        }
        let mut m = orig;
        transpose_64x64(&mut m);
        for r in 0..64_usize {
            for c in 0..64_usize {
                let a = (orig.get(r).copied().unwrap_or(0) >> c) & 1;
                let b = (m.get(c).copied().unwrap_or(0) >> r) & 1;
                assert_eq!(a, b, "random bit ({r}, {c})");
            }
        }
        transpose_64x64(&mut m);
        assert_eq!(m, orig);
    }

    #[test]
    fn transpose_rows_to_cols_emits_only_nonzero_columns_in_order() {
        let mut row0 = vec![0_u64; 3];
        let mut row1 = vec![0_u64; 3];
        let mut row2 = vec![0_u64; 3];
        // col 0 in row0 & row2; col 65 in row1; col 129 in row0, row1, row2.
        if let Some(w) = row0.first_mut() {
            *w |= 1 << 0;
        }
        if let Some(w) = row2.first_mut() {
            *w |= 1 << 0;
        }
        if let Some(w) = row1.get_mut(1) {
            *w |= 1 << 1;
        }
        for r in [&mut row0, &mut row1, &mut row2] {
            if let Some(w) = r.get_mut(2) {
                *w |= 1 << 1;
            }
        }
        let row_refs: Vec<&[u64]> = vec![&row0, &row1, &row2];
        let mut got = Vec::new();
        transpose_rows_to_cols(&row_refs, 130, |col, mask| got.push((col, mask)));
        assert_eq!(got, vec![(0, 0b101), (65, 0b010), (129, 0b111)]);
    }
}
