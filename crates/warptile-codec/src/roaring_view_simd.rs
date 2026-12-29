//! Portable 100%-safe Harley-Seal 15:4 Carry-Save Adder (CSA) popcount kernels under
//! `#![forbid(unsafe_code)]`.
//!
//! All inner loops are `#[inline(always)]` over 4-wide `[u64; 4]` lanes so they both
//! auto-vectorize cleanly and inline directly into `fearless_simd::Simd::vectorize` callers
//! (AVX-512 `vpternlogq`, AVX2, NEON), reducing `popcnt` instructions by `93.75%` (`15/16`).

#![allow(
    clippy::inline_always,
    reason = "inner SWAR/CSA kernels must inline into vectorised callers for AVX2/AVX-512/NEON"
)]

/// Minimum word length where 15:4 Harley-Seal CSA outperforms direct hardware `popcnt`.
const CSA_MIN_WORDS: usize = 16;

/// Single 3:2 Carry-Save Adder step on one `u64` word.
#[inline(always)]
const fn csa_u64(lhs: u64, rhs: u64, carry_in: u64) -> (u64, u64) {
    let xor_ab = lhs ^ rhs;
    let carry = (lhs & rhs) | (xor_ab & carry_in);
    let sum = xor_ab ^ carry_in;
    (sum, carry)
}

/// 4-lane parallel 3:2 Carry-Save Adder step (maps to 256-bit YMM / 2xNEON / AVX-512 `vpternlogq`).
#[inline(always)]
const fn csa_lane4(lhs: [u64; 4], rhs: [u64; 4], carry_in: [u64; 4]) -> ([u64; 4], [u64; 4]) {
    let (s0, c0) = csa_u64(lhs[0], rhs[0], carry_in[0]);
    let (s1, c1) = csa_u64(lhs[1], rhs[1], carry_in[1]);
    let (s2, c2) = csa_u64(lhs[2], rhs[2], carry_in[2]);
    let (s3, c3) = csa_u64(lhs[3], rhs[3], carry_in[3]);
    ([s0, s1, s2, s3], [c0, c1, c2, c3])
}

#[inline(always)]
const fn and_lane4(lhs: [u64; 4], rhs: [u64; 4]) -> [u64; 4] {
    [
        lhs[0] & rhs[0],
        lhs[1] & rhs[1],
        lhs[2] & rhs[2],
        lhs[3] & rhs[3],
    ]
}

#[inline(always)]
fn popcnt_lane4(vec: [u64; 4]) -> u64 {
    u64::from(vec[0].count_ones())
        + u64::from(vec[1].count_ones())
        + u64::from(vec[2].count_ones())
        + u64::from(vec[3].count_ones())
}

/// Streaming 15:4 Harley-Seal CSA state operating on 4 parallel `u64` lanes (64 words = 4,096 bits
/// per full fold, 16 folds per 65,536-subject stripe).
#[derive(Clone, Copy, Default)]
struct Csa15x4 {
    ones: [u64; 4],
    twos: [u64; 4],
    fours: [u64; 4],
    eights: [u64; 4],
    sixteens_total: u64,
}

impl Csa15x4 {
    /// Folds 16 4-lane blocks (`64` `u64` words) into the carry-save tree with one popcount step.
    #[inline(always)]
    fn fold16(&mut self, block: &[[u64; 4]; 16]) {
        let (ones, twos_a) = csa_lane4(self.ones, block[0], block[1]);
        let (ones, twos_b) = csa_lane4(ones, block[2], block[3]);
        let (twos, fours_a) = csa_lane4(self.twos, twos_a, twos_b);

        let (ones, twos_c) = csa_lane4(ones, block[4], block[5]);
        let (ones, twos_d) = csa_lane4(ones, block[6], block[7]);
        let (twos, fours_b) = csa_lane4(twos, twos_c, twos_d);
        let (fours, eights_a) = csa_lane4(self.fours, fours_a, fours_b);

        let (ones, twos_e) = csa_lane4(ones, block[8], block[9]);
        let (ones, twos_f) = csa_lane4(ones, block[10], block[11]);
        let (twos, fours_c) = csa_lane4(twos, twos_e, twos_f);

        let (ones, twos_g) = csa_lane4(ones, block[12], block[13]);
        let (ones, twos_h) = csa_lane4(ones, block[14], block[15]);
        let (twos, fours_d) = csa_lane4(twos, twos_g, twos_h);
        let (fours, eights_b) = csa_lane4(fours, fours_c, fours_d);

        let (eights, sixteens) = csa_lane4(self.eights, eights_a, eights_b);
        self.ones = ones;
        self.twos = twos;
        self.fours = fours;
        self.eights = eights;
        self.sixteens_total = self.sixteens_total.wrapping_add(popcnt_lane4(sixteens));
    }

    #[inline(always)]
    fn finish(self) -> u64 {
        self.sixteens_total
            .wrapping_mul(16)
            .wrapping_add(popcnt_lane4(self.eights).wrapping_mul(8))
            .wrapping_add(popcnt_lane4(self.fours).wrapping_mul(4))
            .wrapping_add(popcnt_lane4(self.twos).wrapping_mul(2))
            .wrapping_add(popcnt_lane4(self.ones))
    }
}

/// Scalar 15:4 Harley-Seal CSA for slices of 16..63 words (folds 16 `u64` words at a time).
#[derive(Clone, Copy, Default)]
struct Csa15x1 {
    ones: u64,
    twos: u64,
    fours: u64,
    eights: u64,
    sixteens_total: u64,
}

impl Csa15x1 {
    #[inline(always)]
    fn fold16(&mut self, words: &[u64; 16]) {
        let (ones, twos_a) = csa_u64(self.ones, words[0], words[1]);
        let (ones, twos_b) = csa_u64(ones, words[2], words[3]);
        let (twos, fours_a) = csa_u64(self.twos, twos_a, twos_b);

        let (ones, twos_c) = csa_u64(ones, words[4], words[5]);
        let (ones, twos_d) = csa_u64(ones, words[6], words[7]);
        let (twos, fours_b) = csa_u64(twos, twos_c, twos_d);
        let (fours, eights_a) = csa_u64(self.fours, fours_a, fours_b);

        let (ones, twos_e) = csa_u64(ones, words[8], words[9]);
        let (ones, twos_f) = csa_u64(ones, words[10], words[11]);
        let (twos, fours_c) = csa_u64(twos, twos_e, twos_f);

        let (ones, twos_g) = csa_u64(ones, words[12], words[13]);
        let (ones, twos_h) = csa_u64(ones, words[14], words[15]);
        let (twos, fours_d) = csa_u64(twos, twos_g, twos_h);
        let (fours, eights_b) = csa_u64(fours, fours_c, fours_d);

        let (eights, sixteens) = csa_u64(self.eights, eights_a, eights_b);
        self.ones = ones;
        self.twos = twos;
        self.fours = fours;
        self.eights = eights;
        self.sixteens_total = self
            .sixteens_total
            .wrapping_add(u64::from(sixteens.count_ones()));
    }

    #[inline(always)]
    fn finish(self) -> u64 {
        self.sixteens_total
            .wrapping_mul(16)
            .wrapping_add(u64::from(self.eights.count_ones()).wrapping_mul(8))
            .wrapping_add(u64::from(self.fours.count_ones()).wrapping_mul(4))
            .wrapping_add(u64::from(self.twos.count_ones()).wrapping_mul(2))
            .wrapping_add(u64::from(self.ones.count_ones()))
    }
}

/// Computes `sum(w.count_ones())` using 15:4 Harley-Seal CSA over 4-wide `u64` lanes.
#[inline(always)]
#[must_use]
pub fn harley_seal_popcnt(words: &[u64]) -> u64 {
    if words.len() < CSA_MIN_WORDS {
        return words.iter().map(|w| u64::from(w.count_ones())).sum();
    }
    let (blocks64, rem64) = words.as_chunks::<64>();
    let mut csa4 = Csa15x4::default();
    for blk in blocks64 {
        let mut lanes = [[0_u64; 4]; 16];
        for (dst, src) in lanes.iter_mut().zip(blk.as_chunks::<4>().0) {
            *dst = *src;
        }
        csa4.fold16(&lanes);
    }
    let (blocks16, tail) = rem64.as_chunks::<16>();
    let mut csa1 = Csa15x1::default();
    for blk in blocks16 {
        csa1.fold16(blk);
    }
    let rem_sum: u64 = tail.iter().map(|w| u64::from(w.count_ones())).sum();
    csa4.finish()
        .wrapping_add(csa1.finish())
        .wrapping_add(rem_sum)
}

/// Computes `popcnt(a & b)` using 15:4 Harley-Seal CSA over 4-wide `u64` lanes.
#[inline(always)]
#[must_use]
pub fn harley_seal_and_popcnt(lhs: &[u64], rhs: &[u64]) -> u64 {
    let n = lhs.len().min(rhs.len());
    let (Some(lhs), Some(rhs)) = (lhs.get(..n), rhs.get(..n)) else {
        return 0;
    };
    if n < CSA_MIN_WORDS {
        return lhs
            .iter()
            .zip(rhs)
            .map(|(&x, &y)| u64::from((x & y).count_ones()))
            .sum();
    }
    let (lhs_blocks, lhs_rem) = lhs.as_chunks::<64>();
    let (rhs_blocks, rhs_rem) = rhs.as_chunks::<64>();
    let mut csa4 = Csa15x4::default();
    for (ab, bb) in lhs_blocks.iter().zip(rhs_blocks) {
        let mut lanes = [[0_u64; 4]; 16];
        for ((dst, sa), sb) in lanes
            .iter_mut()
            .zip(ab.as_chunks::<4>().0)
            .zip(bb.as_chunks::<4>().0)
        {
            *dst = [sa[0] & sb[0], sa[1] & sb[1], sa[2] & sb[2], sa[3] & sb[3]];
        }
        csa4.fold16(&lanes);
    }
    let (lhs16, lhs_tail) = lhs_rem.as_chunks::<16>();
    let (rhs16, rhs_tail) = rhs_rem.as_chunks::<16>();
    let mut csa1 = Csa15x1::default();
    for (ab, bb) in lhs16.iter().zip(rhs16) {
        let mut buf = [0_u64; 16];
        for ((dst, &x), &y) in buf.iter_mut().zip(ab).zip(bb) {
            *dst = x & y;
        }
        csa1.fold16(&buf);
    }
    let tail_sum: u64 = lhs_tail
        .iter()
        .zip(rhs_tail)
        .map(|(&x, &y)| u64::from((x & y).count_ones()))
        .sum();
    csa4.finish()
        .wrapping_add(csa1.finish())
        .wrapping_add(tail_sum)
}

/// Computes `[popcnt(one & mask), popcnt(two & mask)]` in a single fused 15:4 Harley-Seal CSA pass.
#[inline(always)]
#[must_use]
pub fn harley_seal_diploid_counts(one: &[u64], two: &[u64], mask: &[u64]) -> [u64; 2] {
    let n = one.len().min(two.len()).min(mask.len());
    let (Some(one), Some(two), Some(mask)) = (one.get(..n), two.get(..n), mask.get(..n)) else {
        return [0, 0];
    };
    if n < CSA_MIN_WORDS {
        let (mut c_one, mut c_two) = (0_u64, 0_u64);
        for ((&x, &y), &m) in one.iter().zip(two).zip(mask) {
            c_one = c_one.wrapping_add(u64::from((x & m).count_ones()));
            c_two = c_two.wrapping_add(u64::from((y & m).count_ones()));
        }
        return [c_one, c_two];
    }
    let (one_blocks, one_rem) = one.as_chunks::<64>();
    let (two_blocks, two_rem) = two.as_chunks::<64>();
    let (mask_blocks, mask_rem) = mask.as_chunks::<64>();
    let (mut csa_one, mut csa_two) = (Csa15x4::default(), Csa15x4::default());
    for ((ob, tb), mb) in one_blocks.iter().zip(two_blocks).zip(mask_blocks) {
        let (mut lanes_one, mut lanes_two) = ([[0_u64; 4]; 16], [[0_u64; 4]; 16]);
        for ((((d_one, d_two), so), st), sm) in lanes_one
            .iter_mut()
            .zip(&mut lanes_two)
            .zip(ob.as_chunks::<4>().0)
            .zip(tb.as_chunks::<4>().0)
            .zip(mb.as_chunks::<4>().0)
        {
            *d_one = [so[0] & sm[0], so[1] & sm[1], so[2] & sm[2], so[3] & sm[3]];
            *d_two = [st[0] & sm[0], st[1] & sm[1], st[2] & sm[2], st[3] & sm[3]];
        }
        csa_one.fold16(&lanes_one);
        csa_two.fold16(&lanes_two);
    }
    let (mut c_one, mut c_two) = (csa_one.finish(), csa_two.finish());
    for ((&x, &y), &m) in one_rem.iter().zip(two_rem).zip(mask_rem) {
        c_one = c_one.wrapping_add(u64::from((x & m).count_ones()));
        c_two = c_two.wrapping_add(u64::from((y & m).count_ones()));
    }
    [c_one, c_two]
}

/// Computes `(popcnt(ha & hb), popcnt(ha & hb & (ta ^ tb)))` using 15:4 Harley-Seal CSA.
#[inline(always)]
#[must_use]
pub fn harley_seal_diploid_dot(lhs: &[[u64; 2]], rhs: &[[u64; 2]]) -> (u64, u64) {
    let n = lhs.len().min(rhs.len());
    let (Some(lhs), Some(rhs)) = (lhs.get(..n), rhs.get(..n)) else {
        return (0, 0);
    };
    if n < CSA_MIN_WORDS {
        let (mut both, mut unlike) = (0_u64, 0_u64);
        for (&[ha, ta], &[hb, tb]) in lhs.iter().zip(rhs) {
            let m = ha & hb;
            both = both.wrapping_add(u64::from(m.count_ones()));
            unlike = unlike.wrapping_add(u64::from((m & (ta ^ tb)).count_ones()));
        }
        return (both, unlike);
    }
    let (lhs_blocks, lhs_rem) = lhs.as_chunks::<64>();
    let (rhs_blocks, rhs_rem) = rhs.as_chunks::<64>();
    let (mut csa_both, mut csa_unlike) = (Csa15x4::default(), Csa15x4::default());
    for (ab, bb) in lhs_blocks.iter().zip(rhs_blocks) {
        let (mut lanes_both, mut lanes_unlike) = ([[0_u64; 4]; 16], [[0_u64; 4]; 16]);
        for (((db, du), sa), sb) in lanes_both
            .iter_mut()
            .zip(&mut lanes_unlike)
            .zip(ab.as_chunks::<4>().0)
            .zip(bb.as_chunks::<4>().0)
        {
            let m0 = sa[0][0] & sb[0][0];
            let m1 = sa[1][0] & sb[1][0];
            let m2 = sa[2][0] & sb[2][0];
            let m3 = sa[3][0] & sb[3][0];
            *db = [m0, m1, m2, m3];
            *du = [
                m0 & (sa[0][1] ^ sb[0][1]),
                m1 & (sa[1][1] ^ sb[1][1]),
                m2 & (sa[2][1] ^ sb[2][1]),
                m3 & (sa[3][1] ^ sb[3][1]),
            ];
        }
        csa_both.fold16(&lanes_both);
        csa_unlike.fold16(&lanes_unlike);
    }
    let (lhs16, lhs_tail) = lhs_rem.as_chunks::<16>();
    let (rhs16, rhs_tail) = rhs_rem.as_chunks::<16>();
    let (mut scalar_both, mut scalar_unlike) = (Csa15x1::default(), Csa15x1::default());
    for (ab, bb) in lhs16.iter().zip(rhs16) {
        let (mut words_both, mut words_unlike) = ([0_u64; 16], [0_u64; 16]);
        for (((db, du), &[ha, ta]), &[hb, tb]) in
            words_both.iter_mut().zip(&mut words_unlike).zip(ab).zip(bb)
        {
            let m = ha & hb;
            *db = m;
            *du = m & (ta ^ tb);
        }
        scalar_both.fold16(&words_both);
        scalar_unlike.fold16(&words_unlike);
    }
    let mut both = csa_both.finish().wrapping_add(scalar_both.finish());
    let mut unlike = csa_unlike.finish().wrapping_add(scalar_unlike.finish());
    for (&[ha, ta], &[hb, tb]) in lhs_tail.iter().zip(rhs_tail) {
        let m = ha & hb;
        both = both.wrapping_add(u64::from(m.count_ones()));
        unlike = unlike.wrapping_add(u64::from((m & (ta ^ tb)).count_ones()));
    }
    (both, unlike)
}

/// Computes the exact diploid dosage Gram inner product `sum_s (g_a[s] * g_b[s])` where
/// `g[s] = het[s] + 2 * hom[s]` (disjoint bitplanes), using 15:4 Harley-Seal CSA in one pass.
#[inline(always)]
#[must_use]
pub fn harley_seal_diploid_gram(a_het: &[u64], a_hom: &[u64], b_het: &[u64], b_hom: &[u64]) -> u64 {
    let n = a_het
        .len()
        .min(a_hom.len())
        .min(b_het.len())
        .min(b_hom.len());
    let (Some(a_het), Some(a_hom), Some(b_het), Some(b_hom)) = (
        a_het.get(..n),
        a_hom.get(..n),
        b_het.get(..n),
        b_hom.get(..n),
    ) else {
        return 0;
    };
    let (a_het_blocks, a_het_rem) = a_het.as_chunks::<64>();
    let (a_hom_blocks, a_hom_rem) = a_hom.as_chunks::<64>();
    let (b_het_blocks, b_het_rem) = b_het.as_chunks::<64>();
    let (b_hom_blocks, b_hom_rem) = b_hom.as_chunks::<64>();
    let mut acc = [Csa15x4::default(); 4];
    for (((ah_blk, ad_blk), bh_blk), bd_blk) in a_het_blocks
        .iter()
        .zip(a_hom_blocks)
        .zip(b_het_blocks)
        .zip(b_hom_blocks)
    {
        let mut lanes = [[[0_u64; 4]; 16]; 4];
        for (step, (((sah, sad), sbh), sbd)) in ah_blk
            .as_chunks::<4>()
            .0
            .iter()
            .zip(ad_blk.as_chunks::<4>().0)
            .zip(bh_blk.as_chunks::<4>().0)
            .zip(bd_blk.as_chunks::<4>().0)
            .enumerate()
        {
            if let Some(slot) = lanes[0].get_mut(step) {
                *slot = and_lane4(*sah, *sbh);
            }
            if let Some(slot) = lanes[1].get_mut(step) {
                *slot = and_lane4(*sah, *sbd);
            }
            if let Some(slot) = lanes[2].get_mut(step) {
                *slot = and_lane4(*sad, *sbh);
            }
            if let Some(slot) = lanes[3].get_mut(step) {
                *slot = and_lane4(*sad, *sbd);
            }
        }
        for (csa, blk) in acc.iter_mut().zip(&lanes) {
            csa.fold16(blk);
        }
    }
    let mut hh = acc[0].finish();
    let mut cross = acc[1].finish().wrapping_add(acc[2].finish());
    let mut dd = acc[3].finish();
    for (((&x0, &x1), &y0), &y1) in a_het_rem
        .iter()
        .zip(a_hom_rem)
        .zip(b_het_rem)
        .zip(b_hom_rem)
    {
        hh = hh.wrapping_add(u64::from((x0 & y0).count_ones()));
        cross = cross
            .wrapping_add(u64::from((x0 & y1).count_ones()))
            .wrapping_add(u64::from((x1 & y0).count_ones()));
        dd = dd.wrapping_add(u64::from((x1 & y1).count_ones()));
    }
    hh.wrapping_add(cross.wrapping_mul(2))
        .wrapping_add(dd.wrapping_mul(4))
}
