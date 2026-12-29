//! Four-Russians 4-subject nibble subset-sum LUT ([`NibbleLut`]), single-pass fused
//! QC + dot-product ([`DiploidSiteStats`]), and 16-bit bit-sliced fixed-point CSA screening
//! ([`BitSlicedProjection`]).

#![allow(
    clippy::inline_always,
    reason = "inner LUT/screening loops must inline into vectorised callers"
)]

use crate::roaring_view_simd::harley_seal_and_popcnt;

/// Valid-bit mask for word `w_idx` given `n_subjects` (zeroing any trailing bits past `n_subjects`).
#[inline(always)]
const fn tail_word_mask(w_idx: usize, n_subjects: usize) -> u64 {
    let full_words = n_subjects >> 6;
    if w_idx < full_words {
        u64::MAX
    } else if w_idx == full_words {
        let rem = n_subjects & 63;
        if rem == 0 { 0 } else { (1_u64 << rem) - 1 }
    } else {
        0
    }
}

/// Site-level genotype summary computed in a single fused pass over bitplanes.
///
/// Supports both pure diploid autosomes (`n_haploid == 0`) and mixed diploid/haploid loci
/// (e.g., `chrX` non-PAR where haploid males contribute 1 allele to `AN`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DiploidSiteStats {
    /// Number of called subjects in the tested mask.
    pub n_called: u64,
    /// Number of called haploid subjects (each contributes `1` allele to `AN`, not `2`).
    pub n_haploid: u64,
    /// Number of homozygous-reference (`0/0` or `0`) subjects.
    pub n_hom_ref: u64,
    /// Number of heterozygous (`0/1`) or haploid-ALT (`1`) subjects.
    pub n_het: u64,
    /// Number of homozygous-alternate (`1/1`) subjects.
    pub n_hom_alt: u64,
}

impl DiploidSiteStats {
    /// Alternate allele count (`n_het + 2 * n_hom_alt`).
    #[must_use]
    pub const fn ac(self) -> u64 {
        self.n_het.saturating_add(self.n_hom_alt.saturating_mul(2))
    }

    /// Total called alleles (`2 * (n_called - n_haploid) + n_haploid`).
    #[must_use]
    pub const fn an(self) -> u64 {
        self.n_called
            .saturating_mul(2)
            .saturating_sub(self.n_haploid)
    }

    /// Minor allele count `min(AC, AN - AC)`.
    #[must_use]
    pub const fn mac(self) -> u64 {
        let ac = self.ac();
        let ref_c = self.an().saturating_sub(ac);
        if ac < ref_c { ac } else { ref_c }
    }

    /// Alternate allele frequency (`AC / AN`, or `0.0` if `AN == 0`).
    #[must_use]
    #[allow(
        clippy::cast_precision_loss,
        reason = "allele counts fit well within f64 mantissa"
    )]
    pub fn af(self) -> f64 {
        let an = self.an();
        if an == 0 {
            0.0
        } else {
            (self.ac() as f64) / (an as f64)
        }
    }

    /// Call rate `n_called / n_total` (`0.0` if `n_total == 0`).
    #[must_use]
    #[allow(
        clippy::cast_precision_loss,
        reason = "subject counts fit well within f64 mantissa"
    )]
    pub fn call_rate(self, n_total: u64) -> f64 {
        if n_total == 0 {
            0.0
        } else {
            (self.n_called as f64) / (n_total as f64)
        }
    }
}

/// Four-Russians 4-subject nibble subset-sum lookup table for `T` traits/predictors (`1..=4`).
///
/// Precomputes `16` subset sums per `4` consecutive subjects so dense `[u64]` genotype bitplanes
/// execute 16 branchless lookups per 64 subjects (zero branches regardless of MAF).
#[derive(Debug, Clone)]
pub struct NibbleLut<const T: usize> {
    table: Vec<[[f64; T]; 16]>,
    n_subjects: usize,
}

impl<const T: usize> NibbleLut<T> {
    /// Builds the 4-subject nibble lookup table from per-subject trait vectors `ys`.
    #[must_use]
    pub fn new(ys: &[[f64; T]]) -> Self {
        let n_subjects = ys.len();
        let n_groups = n_subjects.div_ceil(4);
        let mut table = vec![[[0.0_f64; T]; 16]; n_groups];
        for (g, entries) in table.iter_mut().enumerate() {
            let base = g.saturating_mul(4);
            for bit in 0..4_usize {
                let row = ys
                    .get(base.saturating_add(bit))
                    .copied()
                    .unwrap_or([0.0; T]);
                let half = 1_usize << bit;
                let (lo, hi) = entries.split_at_mut(half);
                for (src, dst) in lo.iter().zip(hi.iter_mut().take(half)) {
                    for t in 0..T {
                        if let (Some(d), Some(&s), Some(&r)) =
                            (dst.get_mut(t), src.get(t), row.get(t))
                        {
                            *d = s + r;
                        }
                    }
                }
            }
        }
        Self { table, n_subjects }
    }

    /// Number of subjects represented by this table.
    #[must_use]
    pub const fn n_subjects(&self) -> usize {
        self.n_subjects
    }

    /// Computes `sum_{s in bits} y[s]` via branchless nibble lookups (masking trailing tail bits).
    #[inline(always)]
    #[must_use]
    pub fn dot_words(&self, words: &[u64]) -> [f64; T] {
        let (mut even, mut odd) = ([0.0; T], [0.0; T]);
        for (w_idx, (groups, &raw_word)) in self.table.chunks(16).zip(words).enumerate() {
            let word = raw_word & tail_word_mask(w_idx, self.n_subjects);
            if word != 0 {
                accum_word_nibble(groups, word, &mut even, &mut odd);
            }
        }
        add_arr(&mut even, &odd);
        even
    }

    /// Computes `sum_s (het[s] + 2 * hom[s]) * y[s]` over disjoint diploid bitplanes in a single
    /// cache-coherent pass over the LUT (masking trailing tail bits past `n_subjects`).
    #[inline(always)]
    #[must_use]
    pub fn dot_diploid(&self, het: &[u64], hom: &[u64]) -> [f64; T] {
        let (mut het_even, mut het_odd) = ([0.0; T], [0.0; T]);
        let (mut hom_even, mut hom_odd) = ([0.0; T], [0.0; T]);
        for (w_idx, groups) in self.table.chunks(16).enumerate() {
            let valid = tail_word_mask(w_idx, self.n_subjects);
            let w_het = het.get(w_idx).copied().unwrap_or(0) & valid;
            let w_hom = hom.get(w_idx).copied().unwrap_or(0) & valid;
            if w_het != 0 {
                accum_word_nibble(groups, w_het, &mut het_even, &mut het_odd);
            }
            if w_hom != 0 {
                accum_word_nibble(groups, w_hom, &mut hom_even, &mut hom_odd);
            }
        }
        let mut dot = het_even;
        add_arr(&mut dot, &het_odd);
        for ((out, &a), &b) in dot.iter_mut().zip(&hom_even).zip(&hom_odd) {
            *out += 2.0 * (a + b);
        }
        dot
    }

    /// Single-pass fused autosomal diploid QC summary AND branchless nibble-LUT dot product
    /// `X^T Y` directly over bitplanes (ignoring any bits at `>= n_subjects`).
    #[inline(always)]
    #[must_use]
    pub fn fused_qc_and_dot(
        &self,
        het: &[u64],
        hom: &[u64],
        called_mask: &[u64],
    ) -> (DiploidSiteStats, [f64; T]) {
        self.fused_qc_and_dot_with_haploid(het, hom, called_mask, &[])
    }

    /// Single-pass fused QC summary (supporting mixed diploid/haploid loci via `haploid_mask`)
    /// AND branchless nibble-LUT dot product `X^T Y` directly over bitplanes.
    #[inline(always)]
    #[must_use]
    pub fn fused_qc_and_dot_with_haploid(
        &self,
        het: &[u64],
        hom: &[u64],
        called_mask: &[u64],
        haploid_mask: &[u64],
    ) -> (DiploidSiteStats, [f64; T]) {
        let (mut n_called, mut n_haploid, mut n_het, mut n_hom) = (0_u64, 0_u64, 0_u64, 0_u64);
        let (mut het_even, mut het_odd) = ([0.0; T], [0.0; T]);
        let (mut hom_even, mut hom_odd) = ([0.0; T], [0.0; T]);
        for (w_idx, (groups, &raw_mask)) in self.table.chunks(16).zip(called_mask).enumerate() {
            let mask = raw_mask & tail_word_mask(w_idx, self.n_subjects);
            if mask == 0 {
                continue;
            }
            n_called = n_called.wrapping_add(u64::from(mask.count_ones()));
            let hap = haploid_mask.get(w_idx).copied().unwrap_or(0) & mask;
            n_haploid = n_haploid.wrapping_add(u64::from(hap.count_ones()));
            let raw_het = het.get(w_idx).copied().unwrap_or(0) & mask;
            let raw_hom = hom.get(w_idx).copied().unwrap_or(0) & mask;
            // Haploid subjects (e.g. chrX non-PAR males) carry at most 1 copy: fold `1/1` into
            // single-copy `1` so AC, AN, AF, MAC, and dosage dot products match cascade_kernel.
            let w_hom = raw_hom & !hap;
            let w_het = (raw_het & !w_hom) | (raw_hom & hap);
            if w_het != 0 {
                n_het = n_het.wrapping_add(u64::from(w_het.count_ones()));
                accum_word_nibble(groups, w_het, &mut het_even, &mut het_odd);
            }
            if w_hom != 0 {
                n_hom = n_hom.wrapping_add(u64::from(w_hom.count_ones()));
                accum_word_nibble(groups, w_hom, &mut hom_even, &mut hom_odd);
            }
        }
        let mut dot = het_even;
        add_arr(&mut dot, &het_odd);
        for ((out, &a), &b) in dot.iter_mut().zip(&hom_even).zip(&hom_odd) {
            *out += 2.0 * (a + b);
        }
        let stats = DiploidSiteStats {
            n_called,
            n_haploid,
            n_hom_ref: n_called.saturating_sub(n_het.saturating_add(n_hom)),
            n_het,
            n_hom_alt: n_hom,
        };
        (stats, dot)
    }
}

#[inline(always)]
fn add_arr<const T: usize>(dst: &mut [f64; T], src: &[f64; T]) {
    for (d, &s) in dst.iter_mut().zip(src) {
        *d += s;
    }
}

#[inline(always)]
fn accum_word_nibble<const T: usize>(
    groups: &[[[f64; T]; 16]],
    word: u64,
    even: &mut [f64; T],
    odd: &mut [f64; T],
) {
    for (pair_idx, (pair, byte)) in groups.chunks(2).zip(word.to_le_bytes()).enumerate() {
        let acc = if pair_idx & 1 == 0 {
            &mut *even
        } else {
            &mut *odd
        };
        if let Some(g0) = pair.first()
            && let Some(e) = g0.get(usize::from(byte & 0x0F))
        {
            add_arr(acc, e);
        }
        if let Some(g1) = pair.get(1)
            && let Some(e) = g1.get(usize::from(byte >> 4))
        {
            add_arr(acc, e);
        }
    }
}

/// 16-bit bit-sliced fixed-point CSA projection of one phenotype/covariate column.
///
/// Quantizes finite values to signed `i16` (`scale = max_abs / 32767.0`; non-finite or
/// underflowing values map cleanly to `0`) and transposes once per stripe into 16 `[u64; W]`
/// bitplanes so common variants screen at 64 subjects per bitwise op.
#[derive(Debug, Clone)]
pub struct BitSlicedProjection {
    planes: [Vec<u64>; 16],
    scale: f64,
    n_subjects: usize,
}

impl BitSlicedProjection {
    /// Quantizes and bit-slices `values` into 16 two's-complement bitplanes.
    #[must_use]
    #[allow(
        clippy::cast_possible_truncation,
        reason = "value is explicitly clamped to [-32767.0, 32767.0] before i16 conversion"
    )]
    pub fn from_column(values: &[f64]) -> Self {
        let n_subjects = values.len();
        let words = n_subjects.div_ceil(64);
        let max_abs = values
            .iter()
            .copied()
            .filter(|v| v.is_finite())
            .map(f64::abs)
            .fold(0.0_f64, f64::max);
        let scale = max_abs / 32_767.0;
        let inv_scale = if scale > 0.0 { 1.0 / scale } else { 0.0 };
        let mut planes: [Vec<u64>; 16] = std::array::from_fn(|_| vec![0_u64; words]);
        if !inv_scale.is_finite() || inv_scale == 0.0 {
            return Self {
                planes,
                scale: 0.0,
                n_subjects,
            };
        }
        for (s, &v) in values.iter().enumerate() {
            if !v.is_finite() {
                continue;
            }
            let q = (v * inv_scale).round().clamp(-32_767.0, 32_767.0) as i16;
            let bits = u16::from_ne_bytes(q.to_ne_bytes());
            let w_idx = s >> 6;
            let bit_mask = 1_u64 << (s & 63);
            for (b, plane) in planes.iter_mut().enumerate() {
                if (bits >> b) & 1 != 0
                    && let Some(w) = plane.get_mut(w_idx)
                {
                    *w |= bit_mask;
                }
            }
        }
        Self {
            planes,
            scale,
            n_subjects,
        }
    }

    /// Number of subjects in this projection.
    #[must_use]
    pub const fn n_subjects(&self) -> usize {
        self.n_subjects
    }

    /// Quantization scale (`max_abs / 32767.0`).
    #[must_use]
    pub const fn scale(&self) -> f64 {
        self.scale
    }

    /// Screens `sum_{s in bits} y[s]` via 16 Harley-Seal CSA `and_popcnt` passes.
    #[inline(always)]
    #[must_use]
    #[allow(
        clippy::cast_precision_loss,
        reason = "signed 16-bit fixed-point accumulator converted to f64"
    )]
    pub fn dot_words(&self, bits: &[u64]) -> f64 {
        if self.scale == 0.0 {
            return 0.0;
        }
        let mut acc = 0_i64;
        for (b, plane) in self.planes.iter().enumerate() {
            let c = i64::try_from(harley_seal_and_popcnt(bits, plane)).unwrap_or(i64::MAX);
            if b == 15 {
                acc = acc.saturating_sub(c << 15);
            } else {
                acc = acc.saturating_add(c << b);
            }
        }
        (acc as f64) * self.scale
    }

    /// Screens diploid `sum_s (het[s] + 2 * hom[s]) * y[s]` over disjoint bitplanes.
    #[inline(always)]
    #[must_use]
    pub fn dot_diploid(&self, het: &[u64], hom: &[u64]) -> f64 {
        self.dot_words(het) + 2.0 * self.dot_words(hom)
    }
}
