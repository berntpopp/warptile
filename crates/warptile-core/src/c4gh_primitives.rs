//! Pure-Rust `#![forbid(unsafe_code)]` cryptographic primitives for GA4GH `Crypt4GH` v1:
//! - RFC 7748 `X25519` Curve25519 scalar multiplication (constant-time Montgomery ladder).
//! - RFC 7693 `BLAKE2b-512` hash function (used for `Crypt4GH` shared-key derivation).

use zeroize::Zeroizing;

/// `X25519` standard basepoint (`u = 9`).
pub const X25519_BASEPOINT: [u8; 32] = {
    let mut b = [0_u8; 32];
    b[0] = 9;
    b
};

/// Field element in $\mathbb{F}_{2^{255}-19}$ stored as 5 signed 51-bit-radix limbs.
#[derive(Clone, Copy)]
struct Fe([i64; 5]);

const MASK51: i64 = (1_i64 << 51) - 1;

impl Fe {
    const ZERO: Self = Self([0, 0, 0, 0, 0]);
    const ONE: Self = Self([1, 0, 0, 0, 0]);

    fn from_bytes(bytes: &[u8; 32]) -> Self {
        let load64 = |off: usize| -> u64 {
            let mut arr = [0_u8; 8];
            if let Some(slice) = bytes.get(off..off.saturating_add(8)) {
                arr.copy_from_slice(slice);
            }
            u64::from_le_bytes(arr)
        };
        let mask = (1_u64 << 51) - 1;
        let l0 = i64::try_from(load64(0) & mask).unwrap_or(0);
        let l1 = i64::try_from((load64(6) >> 3) & mask).unwrap_or(0);
        let l2 = i64::try_from((load64(12) >> 6) & mask).unwrap_or(0);
        let l3 = i64::try_from((load64(19) >> 1) & mask).unwrap_or(0);
        // Clear bit 255 per RFC 7748 section 5.
        let l4 = i64::try_from((load64(24) >> 12) & mask).unwrap_or(0);
        Self([l0, l1, l2, l3, l4])
    }

    fn reduce(mut self) -> Self {
        for _ in 0..2 {
            let c0 = self.0[0] >> 51;
            self.0[0] &= MASK51;
            self.0[1] += c0;
            let c1 = self.0[1] >> 51;
            self.0[1] &= MASK51;
            self.0[2] += c1;
            let c2 = self.0[2] >> 51;
            self.0[2] &= MASK51;
            self.0[3] += c2;
            let c3 = self.0[3] >> 51;
            self.0[3] &= MASK51;
            self.0[4] += c3;
            let c4 = self.0[4] >> 51;
            self.0[4] &= MASK51;
            self.0[0] += c4 * 19;
        }
        self
    }

    fn to_bytes(self) -> [u8; 32] {
        let mut h = self.reduce().0;
        // Final canonical reduction mod 2^255 - 19: compute q = floor((h + 19) / 2^255).
        let mut q = (h[0] + 19) >> 51;
        q = (h[1] + q) >> 51;
        q = (h[2] + q) >> 51;
        q = (h[3] + q) >> 51;
        q = (h[4] + q) >> 51;

        h[0] += 19 * q;
        let c0 = h[0] >> 51;
        h[0] &= MASK51;
        h[1] += c0;
        let c1 = h[1] >> 51;
        h[1] &= MASK51;
        h[2] += c1;
        let c2 = h[2] >> 51;
        h[2] &= MASK51;
        h[3] += c2;
        let c3 = h[3] >> 51;
        h[3] &= MASK51;
        h[4] += c3;
        h[4] &= MASK51;

        let u = |v: i64| u64::try_from(v).unwrap_or(0);
        let t0 = u(h[0]) | (u(h[1]) << 51);
        let t1 = (u(h[1]) >> 13) | (u(h[2]) << 38);
        let t2 = (u(h[2]) >> 26) | (u(h[3]) << 25);
        let t3 = (u(h[3]) >> 39) | (u(h[4]) << 12);

        let mut out = [0_u8; 32];
        out[0..8].copy_from_slice(&t0.to_le_bytes());
        out[8..16].copy_from_slice(&t1.to_le_bytes());
        out[16..24].copy_from_slice(&t2.to_le_bytes());
        out[24..32].copy_from_slice(&t3.to_le_bytes());
        out
    }

    const fn add(self, rhs: Self) -> Self {
        Self([
            self.0[0] + rhs.0[0],
            self.0[1] + rhs.0[1],
            self.0[2] + rhs.0[2],
            self.0[3] + rhs.0[3],
            self.0[4] + rhs.0[4],
        ])
    }

    const fn sub(self, rhs: Self) -> Self {
        // Add 2*p to keep limbs strictly non-negative before subsequent multiplications.
        const P0: i64 = 0x000F_FFFF_FFFF_FFDA;
        const P1234: i64 = 0x000F_FFFF_FFFF_FFFE;
        Self([
            (self.0[0] + P0) - rhs.0[0],
            (self.0[1] + P1234) - rhs.0[1],
            (self.0[2] + P1234) - rhs.0[2],
            (self.0[3] + P1234) - rhs.0[3],
            (self.0[4] + P1234) - rhs.0[4],
        ])
    }

    fn mul(self, rhs: Self) -> Self {
        let a = self.0.map(i128::from);
        let b = rhs.0.map(i128::from);
        let b1_19 = b[1] * 19;
        let b2_19 = b[2] * 19;
        let b3_19 = b[3] * 19;
        let b4_19 = b[4] * 19;

        let mut t0 = a[0] * b[0] + a[1] * b4_19 + a[2] * b3_19 + a[3] * b2_19 + a[4] * b1_19;
        let mut t1 = a[0] * b[1] + a[1] * b[0] + a[2] * b4_19 + a[3] * b3_19 + a[4] * b2_19;
        let mut t2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0] + a[3] * b4_19 + a[4] * b3_19;
        let mut t3 = a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0] + a[4] * b4_19;
        let mut t4 = a[0] * b[4] + a[1] * b[3] + a[2] * b[2] + a[3] * b[1] + a[4] * b[0];

        let m = i128::from(MASK51);
        let c0 = t0 >> 51;
        t0 &= m;
        t1 += c0;
        let c1 = t1 >> 51;
        t1 &= m;
        t2 += c1;
        let c2 = t2 >> 51;
        t2 &= m;
        t3 += c2;
        let c3 = t3 >> 51;
        t3 &= m;
        t4 += c3;
        let c4 = t4 >> 51;
        t4 &= m;
        t0 += c4 * 19;
        let c0b = t0 >> 51;
        t0 &= m;
        t1 += c0b;

        Self([
            i64::try_from(t0).unwrap_or(0),
            i64::try_from(t1).unwrap_or(0),
            i64::try_from(t2).unwrap_or(0),
            i64::try_from(t3).unwrap_or(0),
            i64::try_from(t4).unwrap_or(0),
        ])
    }

    fn sq(self) -> Self {
        self.mul(self)
    }

    fn mul_a24(self) -> Self {
        const A24: i128 = 121_665;
        let m = i128::from(MASK51);
        let mut t0 = i128::from(self.0[0]) * A24;
        let mut t1 = i128::from(self.0[1]) * A24;
        let mut t2 = i128::from(self.0[2]) * A24;
        let mut t3 = i128::from(self.0[3]) * A24;
        let mut t4 = i128::from(self.0[4]) * A24;
        let c0 = t0 >> 51;
        t0 &= m;
        t1 += c0;
        let c1 = t1 >> 51;
        t1 &= m;
        t2 += c1;
        let c2 = t2 >> 51;
        t2 &= m;
        t3 += c2;
        let c3 = t3 >> 51;
        t3 &= m;
        t4 += c3;
        let c4 = t4 >> 51;
        t4 &= m;
        t0 += c4 * 19;
        Self([
            i64::try_from(t0).unwrap_or(0),
            i64::try_from(t1).unwrap_or(0),
            i64::try_from(t2).unwrap_or(0),
            i64::try_from(t3).unwrap_or(0),
            i64::try_from(t4).unwrap_or(0),
        ])
        .reduce()
    }

    /// Multiplicative inverse $z^{p-2} \bmod p$ via standard Curve25519 addition chain.
    fn invert(self) -> Self {
        let pow2 = self.sq();
        let pow9 = pow2.sq().sq().mul(self);
        let pow11 = pow9.mul(pow2);
        let run5 = pow11.sq().mul(pow9);

        let mut acc = run5;
        for _ in 0..5 {
            acc = acc.sq();
        }
        let run10 = acc.mul(run5);

        let mut acc = run10;
        for _ in 0..10 {
            acc = acc.sq();
        }
        let run20 = acc.mul(run10);

        let mut acc = run20;
        for _ in 0..20 {
            acc = acc.sq();
        }
        let run40 = acc.mul(run20);

        let mut acc = run40;
        for _ in 0..10 {
            acc = acc.sq();
        }
        let run50 = acc.mul(run10);

        let mut acc = run50;
        for _ in 0..50 {
            acc = acc.sq();
        }
        let run100 = acc.mul(run50);

        let mut acc = run100;
        for _ in 0..100 {
            acc = acc.sq();
        }
        let run200 = acc.mul(run100);

        let mut acc = run200;
        for _ in 0..50 {
            acc = acc.sq();
        }
        let chain250 = acc.mul(run50);

        let mut acc = chain250;
        for _ in 0..5 {
            acc = acc.sq();
        }
        acc.mul(pow11)
    }

    fn cswap(a: &mut Self, b: &mut Self, swap: u8) {
        let mask = -i64::from(swap & 1);
        for (x, y) in a.0.iter_mut().zip(b.0.iter_mut()) {
            let diff = mask & (*x ^ *y);
            *x ^= diff;
            *y ^= diff;
        }
    }
}

/// Computes RFC 7748 `X25519(scalar, u_coord)`, returning a zeroizing 32-byte shared secret.
#[must_use]
pub fn x25519(scalar: &[u8; 32], u_coord: &[u8; 32]) -> Zeroizing<[u8; 32]> {
    let mut clamped = Zeroizing::new(*scalar);
    if let Some(first) = clamped.get_mut(0) {
        *first &= 0xF8;
    }
    if let Some(last) = clamped.get_mut(31) {
        *last = (*last & 0x7F) | 0x40;
    }

    let x1 = Fe::from_bytes(u_coord);
    let mut x2 = Zeroizing::new(Fe::ONE.0);
    let mut z2 = Zeroizing::new(Fe::ZERO.0);
    let mut x3 = Zeroizing::new(x1.0);
    let mut z3 = Zeroizing::new(Fe::ONE.0);
    let mut swap = 0_u8;

    for bit_idx in (0_usize..255).rev() {
        let byte = clamped.get(bit_idx / 8).copied().unwrap_or(0);
        let kt = (byte >> (bit_idx % 8)) & 1;
        swap ^= kt;
        let (mut fx2, mut fx3) = (Fe(*x2), Fe(*x3));
        let (mut fz2, mut fz3) = (Fe(*z2), Fe(*z3));
        Fe::cswap(&mut fx2, &mut fx3, swap);
        Fe::cswap(&mut fz2, &mut fz3, swap);
        swap = kt;

        let sum_a = fx2.add(fz2);
        let sq_a = sum_a.sq();
        let diff_b = fx2.sub(fz2);
        let sq_b = diff_b.sq();
        let delta_e = sq_a.sub(sq_b);
        let sum_c = fx3.add(fz3);
        let diff_d = fx3.sub(fz3);
        let da = diff_d.mul(sum_a);
        let cb = sum_c.mul(diff_b);
        *x3 = da.add(cb).sq().0;
        *z3 = x1.mul(da.sub(cb).sq()).0;
        *x2 = sq_a.mul(sq_b).0;
        *z2 = delta_e.mul(sq_a.add(delta_e.mul_a24())).0;
    }
    let (mut fx2, mut fx3) = (Fe(*x2), Fe(*x3));
    let (mut fz2, mut fz3) = (Fe(*z2), Fe(*z3));
    Fe::cswap(&mut fx2, &mut fx3, swap);
    Fe::cswap(&mut fz2, &mut fz3, swap);
    *x2 = fx2.0;
    *z2 = fz2.0;

    Zeroizing::new(Fe(*x2).mul(Fe(*z2).invert()).to_bytes())
}

/// Derives the 32-byte `X25519` public key for `secret_key`.
#[must_use]
pub fn x25519_public_key(secret_key: &[u8; 32]) -> [u8; 32] {
    *x25519(secret_key, &X25519_BASEPOINT)
}

const BLAKE2B_IV: [u64; 8] = [
    0x6a09_e667_f3bc_c908,
    0xbb67_ae85_84ca_a73b,
    0x3c6e_f372_fe94_f82b,
    0xa54f_f53a_5f1d_36f1,
    0x510e_527f_ade6_82d1,
    0x9b05_688c_2b3e_6c1f,
    0x1f83_d9ab_fb41_bd6b,
    0x5be0_cd19_137e_2179,
];

const BLAKE2B_SIGMA: [[usize; 16]; 12] = [
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15],
    [14, 10, 4, 8, 9, 15, 13, 6, 1, 12, 0, 2, 11, 7, 5, 3],
    [11, 8, 12, 0, 5, 2, 15, 13, 10, 14, 3, 6, 7, 1, 9, 4],
    [7, 9, 3, 1, 13, 12, 11, 14, 2, 6, 5, 10, 4, 0, 15, 8],
    [9, 0, 5, 7, 2, 4, 10, 15, 14, 1, 11, 12, 6, 8, 3, 13],
    [2, 12, 6, 10, 0, 11, 8, 3, 4, 13, 7, 5, 15, 14, 1, 9],
    [12, 5, 1, 15, 14, 13, 4, 10, 0, 7, 6, 3, 9, 2, 8, 11],
    [13, 11, 7, 14, 12, 1, 3, 9, 5, 0, 15, 4, 8, 6, 2, 10],
    [6, 15, 14, 9, 11, 3, 0, 8, 12, 2, 13, 7, 1, 4, 10, 5],
    [10, 2, 8, 4, 7, 6, 1, 5, 15, 11, 9, 14, 3, 12, 13, 0],
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15],
    [14, 10, 4, 8, 9, 15, 13, 6, 1, 12, 0, 2, 11, 7, 5, 3],
];

fn blake2b_g(state: &mut [u64; 16], ia: usize, ib: usize, ic: usize, id: usize, mx: u64, my: u64) {
    let mut va = state.get(ia).copied().unwrap_or(0);
    let mut vb = state.get(ib).copied().unwrap_or(0);
    let mut vc = state.get(ic).copied().unwrap_or(0);
    let mut vd = state.get(id).copied().unwrap_or(0);
    va = va.wrapping_add(vb).wrapping_add(mx);
    vd = (vd ^ va).rotate_right(32);
    vc = vc.wrapping_add(vd);
    vb = (vb ^ vc).rotate_right(24);
    va = va.wrapping_add(vb).wrapping_add(my);
    vd = (vd ^ va).rotate_right(16);
    vc = vc.wrapping_add(vd);
    vb = (vb ^ vc).rotate_right(63);
    if let Some(s) = state.get_mut(ia) {
        *s = va;
    }
    if let Some(s) = state.get_mut(ib) {
        *s = vb;
    }
    if let Some(s) = state.get_mut(ic) {
        *s = vc;
    }
    if let Some(s) = state.get_mut(id) {
        *s = vd;
    }
}

fn blake2b_compress(h: &mut [u64; 8], block: &[u8; 128], counter: u128, last: bool) {
    let mut m = Zeroizing::new([0_u64; 16]);
    for (slot, chunk) in m.iter_mut().zip(block.as_chunks::<8>().0) {
        *slot = u64::from_le_bytes(*chunk);
    }
    let mut v = Zeroizing::new([0_u64; 16]);
    if let Some(dst) = v.get_mut(0..8) {
        dst.copy_from_slice(h);
    }
    if let Some(dst) = v.get_mut(8..16) {
        dst.copy_from_slice(&BLAKE2B_IV);
    }
    let t_lo = u64::try_from(counter & u128::from(u64::MAX)).unwrap_or(0);
    let t_hi = u64::try_from((counter >> 64) & u128::from(u64::MAX)).unwrap_or(0);
    if let Some(v12) = v.get_mut(12) {
        *v12 ^= t_lo;
    }
    if let Some(v13) = v.get_mut(13) {
        *v13 ^= t_hi;
    }
    if last && let Some(v14) = v.get_mut(14) {
        *v14 = !*v14;
    }
    for s in &BLAKE2B_SIGMA {
        let g = |idx: usize| m.get(idx).copied().unwrap_or(0);
        blake2b_g(&mut v, 0, 4, 8, 12, g(s[0]), g(s[1]));
        blake2b_g(&mut v, 1, 5, 9, 13, g(s[2]), g(s[3]));
        blake2b_g(&mut v, 2, 6, 10, 14, g(s[4]), g(s[5]));
        blake2b_g(&mut v, 3, 7, 11, 15, g(s[6]), g(s[7]));
        blake2b_g(&mut v, 0, 5, 10, 15, g(s[8]), g(s[9]));
        blake2b_g(&mut v, 1, 6, 11, 12, g(s[10]), g(s[11]));
        blake2b_g(&mut v, 2, 7, 8, 13, g(s[12]), g(s[13]));
        blake2b_g(&mut v, 3, 4, 9, 14, g(s[14]), g(s[15]));
    }
    for i in 0..8 {
        if let (Some(hi), Some(&vi), Some(&vi8)) = (h.get_mut(i), v.get(i), v.get(i + 8)) {
            *hi ^= vi ^ vi8;
        }
    }
}

/// RFC 7693 `BLAKE2b-512` unkeyed hash returning 64 digest bytes.
#[must_use]
pub fn blake2b_512(input: &[u8]) -> Zeroizing<[u8; 64]> {
    let mut h = Zeroizing::new(BLAKE2B_IV);
    // Parameter block XOR: digest_len = 64 (0x40), fanout = 1, depth = 1 -> 0x0101_0040.
    if let Some(h0) = h.get_mut(0) {
        *h0 ^= 0x0101_0040;
    }

    let mut offset = 0_usize;
    let mut counter = 0_u128;
    let mut block = Zeroizing::new([0_u8; 128]);
    while input.len().saturating_sub(offset) > 128 {
        if let Some(slice) = input.get(offset..offset.saturating_add(128)) {
            block.copy_from_slice(slice);
        }
        counter = counter.saturating_add(128);
        blake2b_compress(&mut h, &block, counter, false);
        offset = offset.saturating_add(128);
    }
    let rem = input.get(offset..).unwrap_or_default();
    let mut last_block = Zeroizing::new([0_u8; 128]);
    if let Some(dst) = last_block.get_mut(..rem.len()) {
        dst.copy_from_slice(rem);
    }
    counter = counter.saturating_add(u128::try_from(rem.len()).unwrap_or(0));
    blake2b_compress(&mut h, &last_block, counter, true);

    let mut out = Zeroizing::new([0_u8; 64]);
    for (i, word) in h.iter().enumerate() {
        let start = i.saturating_mul(8);
        if let Some(dst) = out.get_mut(start..start.saturating_add(8)) {
            dst.copy_from_slice(&word.to_le_bytes());
        }
    }
    out
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::{blake2b_512, x25519, x25519_public_key};

    fn from_hex<const N: usize>(s: &str) -> [u8; N] {
        let mut out = [0_u8; N];
        for (i, chunk) in s.as_bytes().as_chunks::<2>().0.iter().enumerate() {
            let text = std::str::from_utf8(chunk).unwrap();
            out[i] = u8::from_str_radix(text, 16).unwrap();
        }
        out
    }

    #[test]
    fn rfc7748_x25519_official_test_vectors() {
        // RFC 7748 Section 6.1 test vector (Alice & Bob).
        let alice_sk =
            from_hex::<32>("77076d0a7318a57d3c16c17251b26645df4c2f87ebc0992ab177fba51db92c2a");
        let alice_pk_expected =
            from_hex::<32>("8520f0098930a754748b7ddcb43ef75a0dbf3a0d26381af4eba4a98eaa9b4e6a");
        let bob_sk =
            from_hex::<32>("5dab087e624a8a4b79e17f8b83800ee66f3bb1292618b6fd1c2f8b27ff88e0eb");
        let bob_pk_expected =
            from_hex::<32>("de9edb7d7b7dc1b4d35b61c2ece435373f8343c85b78674dadfc7e146f882b4f");
        let shared_expected =
            from_hex::<32>("4a5d9d5ba4ce2de1728e3bf480350f25e07e21c947d19e3376f09b3c1e161742");

        assert_eq!(x25519_public_key(&alice_sk), alice_pk_expected);
        assert_eq!(x25519_public_key(&bob_sk), bob_pk_expected);
        assert_eq!(*x25519(&alice_sk, &bob_pk_expected), shared_expected);
        assert_eq!(*x25519(&bob_sk, &alice_pk_expected), shared_expected);
    }

    #[test]
    fn rfc7693_blake2b_512_official_test_vectors() {
        // RFC 7693 Appendix A ("abc").
        let expected_abc = from_hex::<64>(
            "ba80a53f981c4d0d6a2797b69f12f6e94c212f14685ac4b74b12bb6fdbffa2d1\
             7d87c5392aab792dc252d5de4533cc9518d38aa8dbf1925ab92386edd4009923",
        );
        assert_eq!(*blake2b_512(b"abc"), expected_abc);
        // Empty string vector.
        let expected_empty = from_hex::<64>(
            "786a02f742015903c6c6fd852552d272912f4740e15847618a86e217f71f5419\
             d25e1031afee585313896444934eb04b903a685b1448b755d56f701afe9be2ce",
        );
        assert_eq!(*blake2b_512(b""), expected_empty);
    }
}
