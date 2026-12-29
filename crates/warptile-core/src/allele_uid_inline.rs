//! Versioned tagged inline short-allele [`AlleleUid`] encoding (Issue #23).
//!
//! Over 98% of human genomic variants are SNVs or short linear indels (`REF, ALT <= 14 bp` over
//! `{A, C, G, T}`). Encoding them directly into a tagged 24-byte `vrs_digest` avoids `SHA-512`
//! hashing (~1.5 ns vs ~200 ns) while preserving exact [`AlleleUid`] genomic sort order
//! (`anchor_sort_key`), fixed 64-byte wire layout, and 100% read compatibility with v0.2–v0.4
//! `SHA-512t24u` stores via [`AlleleUid::to_canonical_sha512`] and [`AlleleUid::equivalent`].
//!
//! Wire-layer scope: production ingest paths keep in-memory, tile, and catalog [`AlleleUid`] keys
//! as canonical `SHA-512t24u` digests (computed via a zero-allocation stack path in
//! [`AlleleUid::compute_linear`]) so mixed v0.2–v0.5 stores never diverge on `Eq`/`Hash`/`Ord`.
//! `InlineShortV2` is an opt-in wire/codec encoding (`GFLAG_INLINE_UIDS` in `.warp` v2 capsules)
//! that preserves exact inline [`AlleleUid`] round-trips; callers needing canonical SHA-512 keys
//! convert via [`AlleleUid::to_canonical_sha512`] or compare with [`AlleleUid::equivalent`].
//!
//! Wire layout of `vrs_digest: [u8; 24]` when tagged inline:
//! - `0..8`: versioned sentinel tag [`INLINE_ALLELE_TAG`] (`[0x00, b'W', b'T', b'I', b'A', 1, 0, 0]`)
//! - `8..10`: big-endian `contig: u16`
//! - `10..14`: big-endian `pos_0based: u32`
//! - `14`: `(ref_len << 4) | alt_len` (`1..=14` each)
//! - `15`: `flags` (`0` in v1)
//! - `16..24`: big-endian `u64` packing `ref_bases` followed by `alt_bases` at 2 bits/base
//!   (`A=0, C=1, G=2, T=3`, `<= 56` bits, upper unused bits zero).

use serde::{Deserialize, Serialize};

use crate::allele::{AllelePayload, AlleleUid, CoordSystemDigest, LocusAnchor};
use crate::ids::ContigId;

/// Versioned 8-byte sentinel prefix identifying an inline short-allele `vrs_digest` (v1).
///
/// Probability of accidental collision with a random `SHA-512t24u` digest is `2^-64`.
pub const INLINE_ALLELE_TAG: [u8; 8] = [0x00, b'W', b'T', b'I', b'A', 0x01, 0x00, 0x00];

/// Maximum bases per allele (`REF` and `ALT` independently) eligible for inline encoding.
///
/// `14 + 14 = 28` bases × `2` bits/base = `56` bits, fitting inside the trailing 8-byte word.
pub const MAX_INLINE_BASES_PER_SIDE: usize = 14;

/// Selects how [`AlleleUid`] digests are encoded for short linear alleles.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum AlleleUidEncoding {
    /// Classic GA4GH VRS-style `SHA-512t24u` digest for every allele (v0.2–v0.4 compatible).
    #[default]
    Sha512V1 = 0,
    /// Tagged inline encoding for linear `{A,C,G,T}` alleles with `REF, ALT <= 14 bp`, falling
    /// back to `SHA-512t24u` for longer indels, symbolic SVs, IUPAC codes, and graph/repeat alleles.
    InlineShortV2 = 1,
}

/// Decoded stack-resident linear allele recovered from a tagged inline [`AlleleUid`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct InlineLinearAllele {
    /// Contig identifier.
    pub contig: ContigId,
    /// Zero-based inclusive start coordinate.
    pub pos_0based: u32,
    ref_len: u8,
    alt_len: u8,
    ref_buf: [u8; MAX_INLINE_BASES_PER_SIDE],
    alt_buf: [u8; MAX_INLINE_BASES_PER_SIDE],
}

impl InlineLinearAllele {
    /// Uppercase ASCII `REF` bases (`1..=14` bytes).
    #[must_use]
    pub fn ref_bases(&self) -> &[u8] {
        self.ref_buf
            .get(..usize::from(self.ref_len))
            .unwrap_or_default()
    }

    /// Uppercase ASCII `ALT` bases (`1..=14` bytes).
    #[must_use]
    pub fn alt_bases(&self) -> &[u8] {
        self.alt_buf
            .get(..usize::from(self.alt_len))
            .unwrap_or_default()
    }
}

#[inline]
const fn encode_base(b: u8) -> Option<u64> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

#[inline]
const fn decode_base(code: u64) -> u8 {
    match code & 0x03 {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        _ => b'T',
    }
}

impl AlleleUid {
    /// Attempts to encode a short linear `{A, C, G, T}` allele (`1 <= ref_len, alt_len <= 14`)
    /// directly into a tagged inline [`AlleleUid`] without running `SHA-512`.
    ///
    /// Returns `None` if either allele is empty, exceeds [`MAX_INLINE_BASES_PER_SIDE`], or
    /// contains any byte outside uppercase `{A, C, G, T}`.
    #[must_use]
    pub fn try_encode_inline(
        coord_system: CoordSystemDigest,
        contig: ContigId,
        pos_0based: u32,
        ref_bases: &[u8],
        alt_bases: &[u8],
    ) -> Option<Self> {
        let r_len = ref_bases.len();
        let a_len = alt_bases.len();
        if r_len == 0
            || a_len == 0
            || r_len > MAX_INLINE_BASES_PER_SIDE
            || a_len > MAX_INLINE_BASES_PER_SIDE
        {
            return None;
        }
        let mut packed = 0_u64;
        let mut shift = 0_u32;
        for &b in ref_bases {
            let code = encode_base(b)?;
            packed |= code << shift;
            shift += 2;
        }
        for &b in alt_bases {
            let code = encode_base(b)?;
            packed |= code << shift;
            shift += 2;
        }
        let r_u8 = u8::try_from(r_len).ok()?;
        let a_u8 = u8::try_from(a_len).ok()?;
        let mut digest = [0_u8; 24];
        digest.get_mut(0..8)?.copy_from_slice(&INLINE_ALLELE_TAG);
        digest
            .get_mut(8..10)?
            .copy_from_slice(&contig.0.to_be_bytes());
        digest
            .get_mut(10..14)?
            .copy_from_slice(&pos_0based.to_be_bytes());
        *digest.get_mut(14)? = (r_u8 << 4) | a_u8;
        *digest.get_mut(15)? = 0;
        digest
            .get_mut(16..24)?
            .copy_from_slice(&packed.to_be_bytes());

        let anchor = LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len: u32::from(r_u8),
        };
        Some(Self {
            coord_system,
            anchor_sort_key: anchor.sort_key(),
            vrs_digest: digest,
        })
    }

    /// Computes an [`AlleleUid`] using tagged inline encoding for short linear `{A,C,G,T}` alleles
    /// (`REF, ALT <= 14 bp`) and falling back to `SHA-512t24u` for all other alleles.
    #[must_use]
    pub fn compute_inline(
        coord_system: CoordSystemDigest,
        anchor: &LocusAnchor,
        payload: &AllelePayload,
    ) -> Self {
        if let (
            LocusAnchor::Linear {
                contig,
                pos_0based,
                ref_len,
            },
            AllelePayload::LinearAlt {
                ref_bases,
                alt_bases,
            },
        ) = (anchor, payload)
            && usize::try_from(*ref_len).ok() == Some(ref_bases.len())
            && let Some(inline) =
                Self::try_encode_inline(coord_system, *contig, *pos_0based, ref_bases, alt_bases)
        {
            return inline;
        }
        Self::compute(coord_system, anchor, payload)
    }

    /// Same as [`Self::compute_inline`] for a linear allele without allocating `LocusAnchor` or
    /// `AllelePayload`.
    #[must_use]
    pub fn compute_linear_inline(
        coord_system: CoordSystemDigest,
        contig: ContigId,
        pos_0based: u32,
        ref_bases: &[u8],
        alt_bases: &[u8],
    ) -> Self {
        Self::try_encode_inline(coord_system, contig, pos_0based, ref_bases, alt_bases)
            .unwrap_or_else(|| {
                Self::compute_linear(coord_system, contig, pos_0based, ref_bases, alt_bases)
            })
    }

    /// Computes an [`AlleleUid`] under the requested [`AlleleUidEncoding`].
    #[must_use]
    pub fn compute_with_encoding(
        encoding: AlleleUidEncoding,
        coord_system: CoordSystemDigest,
        anchor: &LocusAnchor,
        payload: &AllelePayload,
    ) -> Self {
        match encoding {
            AlleleUidEncoding::Sha512V1 => Self::compute(coord_system, anchor, payload),
            AlleleUidEncoding::InlineShortV2 => Self::compute_inline(coord_system, anchor, payload),
        }
    }

    /// Returns `true` if `self` carries the versioned [`INLINE_ALLELE_TAG`] prefix.
    #[must_use]
    pub fn is_inline(&self) -> bool {
        self.vrs_digest.get(0..8) == Some(INLINE_ALLELE_TAG.as_slice())
    }

    /// Decodes a tagged inline [`AlleleUid`] back into its exact `(contig, pos_0based, REF, ALT)`.
    ///
    /// Returns `None` if `self` is a `SHA-512t24u` digest or if any invariant (length bounds,
    /// reserved byte, unused trailing bits, or `anchor_sort_key` consistency) is violated.
    #[must_use]
    pub fn decode_inline(&self) -> Option<InlineLinearAllele> {
        if !self.is_inline() {
            return None;
        }
        let flags = *self.vrs_digest.get(15)?;
        if flags != 0 {
            return None;
        }
        let contig = ContigId(u16::from_be_bytes(
            self.vrs_digest.get(8..10)?.try_into().ok()?,
        ));
        let pos_0based = u32::from_be_bytes(self.vrs_digest.get(10..14)?.try_into().ok()?);
        let lens = *self.vrs_digest.get(14)?;
        let r_len = lens >> 4;
        let a_len = lens & 0x0F;
        let max_len = u8::try_from(MAX_INLINE_BASES_PER_SIDE).ok()?;
        if r_len == 0 || a_len == 0 || r_len > max_len || a_len > max_len {
            return None;
        }
        let expected_anchor = LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len: u32::from(r_len),
        };
        if self.anchor_sort_key != expected_anchor.sort_key() {
            return None;
        }
        let packed = u64::from_be_bytes(self.vrs_digest.get(16..24)?.try_into().ok()?);
        let total_bits = u32::from(r_len.saturating_add(a_len)).saturating_mul(2);
        if total_bits < 64 && (packed >> total_bits) != 0 {
            return None;
        }
        let mut ref_buf = [0_u8; MAX_INLINE_BASES_PER_SIDE];
        let mut alt_buf = [0_u8; MAX_INLINE_BASES_PER_SIDE];
        let mut shift = 0_u32;
        for slot in ref_buf.iter_mut().take(usize::from(r_len)) {
            *slot = decode_base(packed >> shift);
            shift += 2;
        }
        for slot in alt_buf.iter_mut().take(usize::from(a_len)) {
            *slot = decode_base(packed >> shift);
            shift += 2;
        }
        Some(InlineLinearAllele {
            contig,
            pos_0based,
            ref_len: r_len,
            alt_len: a_len,
            ref_buf,
            alt_buf,
        })
    }

    /// Materializes the canonical v0.2–v0.4 `SHA-512t24u` [`AlleleUid`] for an inline short-allele
    /// UID, or returns `*self` unchanged if already `SHA-512t24u`.
    #[must_use]
    pub fn to_canonical_sha512(self) -> Self {
        match self.decode_inline() {
            Some(inline) => Self::compute_linear(
                self.coord_system,
                inline.contig,
                inline.pos_0based,
                inline.ref_bases(),
                inline.alt_bases(),
            ),
            None => self,
        }
    }

    /// Returns `true` if `self` and `other` identify the same allele, even when one uses
    /// [`AlleleUidEncoding::InlineShortV2`] and the other uses [`AlleleUidEncoding::Sha512V1`].
    #[must_use]
    pub fn equivalent(&self, other: &Self) -> bool {
        if self == other {
            return true;
        }
        if self.coord_system != other.coord_system || self.anchor_sort_key != other.anchor_sort_key
        {
            return false;
        }
        if self.is_inline() == other.is_inline() {
            return false;
        }
        self.to_canonical_sha512() == other.to_canonical_sha512()
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn coord() -> CoordSystemDigest {
        CoordSystemDigest::from_descriptor("GRCh38")
    }

    #[test]
    fn inline_snvs_and_short_indels_roundtrip_and_match_sha512() {
        let cases: &[(&[u8], &[u8])] = &[
            (b"A", b"G"),
            (b"C", b"T"),
            (b"G", b"A"),
            (b"T", b"C"),
            (b"ACGT", b"A"),
            (b"A", b"ACGTACGTACGTAC"),
            (b"ACGTACGTACGTAC", b"TGCATGCATGCATG"),
        ];
        for (idx, &(ref_b, alt_b)) in cases.iter().enumerate() {
            let pos = 10_000_u32 + u32::try_from(idx).unwrap() * 17;
            let contig = ContigId(1);
            let inline = AlleleUid::compute_linear_inline(coord(), contig, pos, ref_b, alt_b);
            let sha = AlleleUid::compute_linear(coord(), contig, pos, ref_b, alt_b);
            assert!(inline.is_inline());
            assert!(!sha.is_inline());
            assert_eq!(inline.anchor_sort_key, sha.anchor_sort_key);
            assert_eq!(inline.coord_system, sha.coord_system);
            let decoded = inline.decode_inline().unwrap();
            assert_eq!(decoded.contig, contig);
            assert_eq!(decoded.pos_0based, pos);
            assert_eq!(decoded.ref_bases(), ref_b);
            assert_eq!(decoded.alt_bases(), alt_b);
            assert_eq!(inline.to_canonical_sha512(), sha);
            assert!(inline.equivalent(&sha));
            assert!(sha.equivalent(&inline));
            assert_eq!(AlleleUid::from_bytes(inline.to_bytes()).unwrap(), inline);
        }
    }

    #[test]
    fn non_eligible_alleles_fall_back_to_sha512() {
        let long_ref = b"ACGTACGTACGTACG"; // 15 bp > 14
        let cases: &[(&[u8], &[u8])] = &[
            (long_ref, b"A"),
            (b"A", long_ref),
            (b"N", b"A"),
            (b"A", b"*"),
            (b"A", b"<DEL>"),
            (b"a", b"g"),
        ];
        for &(ref_b, alt_b) in cases {
            assert!(
                AlleleUid::try_encode_inline(coord(), ContigId(1), 500, ref_b, alt_b).is_none()
            );
            let fast = AlleleUid::compute_linear_inline(coord(), ContigId(1), 500, ref_b, alt_b);
            let sha = AlleleUid::compute_linear(coord(), ContigId(1), 500, ref_b, alt_b);
            assert!(!fast.is_inline());
            assert_eq!(fast, sha);
        }
    }

    #[test]
    fn distinct_inline_alleles_never_collide_and_preserve_genomic_order() {
        let a1 = AlleleUid::compute_linear_inline(coord(), ContigId(1), 100, b"A", b"C");
        let a2 = AlleleUid::compute_linear_inline(coord(), ContigId(1), 100, b"A", b"G");
        let a3 = AlleleUid::compute_linear_inline(coord(), ContigId(1), 101, b"A", b"C");
        let a4 = AlleleUid::compute_linear_inline(coord(), ContigId(2), 10, b"A", b"C");
        assert_ne!(a1, a2);
        assert!(!a1.equivalent(&a2));
        assert!(a1 < a3);
        assert!(a3 < a4);
    }

    #[test]
    fn tampered_inline_uid_fails_decode() {
        let uid = AlleleUid::compute_linear_inline(coord(), ContigId(1), 100, b"A", b"G");
        let mut bad_flags = uid;
        bad_flags.vrs_digest[15] = 1;
        assert!(bad_flags.decode_inline().is_none());

        let mut bad_trailing = uid;
        bad_trailing.vrs_digest[16] |= 0x80;
        assert!(bad_trailing.decode_inline().is_none());

        let mut bad_sort = uid;
        bad_sort.anchor_sort_key[7] ^= 1;
        assert!(bad_sort.decode_inline().is_none());
    }
}
