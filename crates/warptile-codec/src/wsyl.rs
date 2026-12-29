//! `WSYL`: 64-site biological haplotype syllable dictionary codec (Issue #22 prototype).
//!
//! Groups up to 64 consecutive phased sites in a `(WindowId, SubjectStripeId)` section into
//! `u64` biological haplotype syllables (adaptively splitting when unique haplotype patterns
//! exceed [`WSYL_SPLIT_DICT_LIMIT`] = `4,096`):
//! * **Gray-rank ordered, XOR-delta Zstd dictionary** `D: Vec<u64>` (`D[0] == 0` reserved for
//!   zero/scrubbed haplotypes).
//! * **Bit-packed haplotype syllable IDs** `h0_syl: Vec<u16>`, `h1_syl: Vec<u16>` (`ceil(log2 U)`
//!   bits per haplotype) + lightweight sparse unphased-het exception list.
//! * **$O(1)$ point & `--samples` subset dosage lookup** with zero PBWT prefix scan.
//! * **$O(W + U)$ GDPR subject scrub** with zero-refcount dictionary compaction.
//! * **L1D dictionary-factored Mailman matmul (`X^T Y`)** in `O((2W + popcnt(D)) * T)`.
//!
//! Wire-compatible behind opt-in versioned flag [`WSYL_WSTP_FLAG`]; existing `.wtl` readers
//! remain 100% unchanged.

use std::collections::{HashMap, HashSet};

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use crate::zstd_block::{compress_flagged_zstd, decompress_flagged_zstd};

/// Wire magic identifying a `WSYL` haplotype syllable block.
pub const WSYL_TAG: [u8; 4] = *b"WSYL";
/// Current wire format version for `WSYL` blocks.
pub const WSYL_VERSION: u8 = 1;
/// Wire flag bit inside a `WSYL` block indicating a trailing sparse `FILTER != PASS` exception list.
pub const WSYL_FLAG_PASS_FAIL: u8 = 1 << 0;
/// Opt-in `WSTP` flag bit for production `WSYL` haplotype syllable sections.
pub const WSYL_WSTP_FLAG: u8 = 1 << 3;
/// Minimum stripe carrier count for routing phased GQ-less sites into `WSYL` blocks.
pub const WSYL_MIN_CARRIERS: u64 = 16;
/// Default number of phased sites packed per `u64` biological haplotype syllable.
pub const WSYL_MAX_SITES: usize = 64;
/// Fallback syllable width when unique haplotypes in a 64-site block exceed [`WSYL_SPLIT_DICT_LIMIT`].
pub const WSYL_SPLIT_SITES: usize = 32;
/// Unique-syllable threshold triggering automatic adaptive split (64 -> 32 -> ...).
pub const WSYL_SPLIT_DICT_LIMIT: usize = 4_096;

/// Input haplotype bitplanes for one site to be packed into a [`WsylBlock`].
#[derive(Debug, Clone)]
pub struct WsylSiteInput<'a> {
    /// Super-Tile allele index (`site_key`).
    pub site_key: u32,
    /// Bitset (`[u64]`, bit `s` = subject `s`) of ALT alleles on haplotype 0.
    pub hap0: &'a [u64],
    /// Bitset (`[u64]`, bit `s` = subject `s`) of ALT alleles on haplotype 1.
    pub hap1: &'a [u64],
    /// Local subject IDs (`< universe`) whose genotype at this site is unphased.
    pub unphased: &'a [u16],
}

/// Decoded/in-memory `WSYL` biological haplotype syllable block covering `1..=64` sites.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WsylBlock {
    pub(crate) universe: u32,
    pub(crate) site_keys: Vec<u32>,
    /// Gray-rank ordered unique haplotype bit-patterns (`dict[0] == 0`).
    pub(crate) dict: Vec<u64>,
    /// Per-subject haplotype-0 syllable IDs (`len == universe`).
    pub(crate) h0_syl: Vec<u16>,
    /// Per-subject haplotype-1 syllable IDs (`len == universe`).
    pub(crate) h1_syl: Vec<u16>,
    /// Strictly ascending `(site_bit, subject)` records for unphased genotypes.
    pub(crate) unphased: Vec<(u8, u16)>,
    /// Strictly ascending `(site_bit, subject)` records for carriers with `FILTER != PASS`.
    pub(crate) pass_fail: Vec<(u8, u16)>,
}

fn codec_err(msg: impl Into<String>) -> CoreError {
    CoreError::Codec(msg.into())
}

/// Inverse Reflected Binary Gray Code (Gray rank via prefix-XOR).
///
/// Sorting patterns by `gray_rank(pat)` arranges them along the Gray-code Hamiltonian path so
/// consecutive entries minimize XOR Hamming weight (distance 1 across complete hypercubes).
#[inline]
pub(crate) const fn gray_rank(mut x: u64) -> u64 {
    x ^= x >> 1;
    x ^= x >> 2;
    x ^= x >> 4;
    x ^= x >> 8;
    x ^= x >> 16;
    x ^= x >> 32;
    x
}

#[inline]
const fn bits_needed(dict_len: usize) -> u8 {
    if dict_len <= 1 {
        0
    } else {
        let max_id = dict_len - 1;
        #[allow(
            clippy::cast_possible_truncation,
            reason = "usize::BITS <= 64, leading_zeros difference fits in u8"
        )]
        {
            (usize::BITS - max_id.leading_zeros()) as u8
        }
    }
}

#[inline]
fn word_bit(words: &[u64], subject: usize) -> bool {
    words
        .get(subject >> 6)
        .is_some_and(|&w| (w >> (subject & 63)) & 1 != 0)
}

fn pack_u16_bits(ids: &[u16], bits: u8) -> Vec<u8> {
    if bits == 0 || ids.is_empty() {
        return Vec::new();
    }
    let total_bits = ids.len().saturating_mul(usize::from(bits));
    let mut out = Vec::with_capacity(total_bits.div_ceil(8));
    let mut acc = 0_u64;
    let mut filled = 0_u32;
    let width = u32::from(bits);
    for &id in ids {
        acc |= u64::from(id) << filled;
        filled += width;
        while filled >= 8 {
            out.push((acc & 0xFF) as u8);
            acc >>= 8;
            filled -= 8;
        }
    }
    if filled > 0 {
        out.push((acc & 0xFF) as u8);
    }
    out
}

fn unpack_u16_bits(bytes: &[u8], count: usize, bits: u8) -> Result<Vec<u16>, CoreError> {
    if bits == 0 {
        if !bytes.is_empty() {
            return Err(codec_err("WSYL non-empty ID stream with 0 bits/id"));
        }
        return Ok(vec![0_u16; count]);
    }
    if bits > 16 {
        return Err(codec_err("WSYL bits_per_id exceeds 16"));
    }
    let expected = count.saturating_mul(usize::from(bits)).div_ceil(8);
    if bytes.len() != expected {
        return Err(codec_err("WSYL packed ID byte length mismatch"));
    }
    let mut out = Vec::with_capacity(count);
    let mut acc = 0_u64;
    let mut filled = 0_u32;
    let mut cursor = 0_usize;
    let width = u32::from(bits);
    let mask = (1_u64 << width) - 1;
    for _ in 0..count {
        while filled < width {
            let byte = *bytes
                .get(cursor)
                .ok_or_else(|| codec_err("WSYL truncated packed IDs"))?;
            cursor += 1;
            acc |= u64::from(byte) << filled;
            filled += 8;
        }
        let val = u16::try_from(acc & mask).map_err(|_| codec_err("WSYL ID overflow"))?;
        out.push(val);
        acc >>= width;
        filled -= width;
    }
    Ok(out)
}

impl WsylBlock {
    /// Encodes `1..=64` sites into a single [`WsylBlock`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `sites` is empty, exceeds 64 sites, has non-ascending
    /// `site_key`s, has out-of-range `unphased` subject IDs, `universe > 65,536`, or unique
    /// syllables exceed `65,535`.
    pub fn encode(universe: u32, sites: &[WsylSiteInput<'_>]) -> Result<Self, CoreError> {
        Self::encode_with_limit(universe, sites, None, usize::from(u16::MAX))?
            .ok_or_else(|| codec_err("WSYL unique haplotype dictionary exceeds 65535"))
    }

    /// Encodes `sites` if unique dictionary size (including `0u64`) is `<= max_dict`, returning
    /// `Ok(None)` early if the limit is exceeded (so adaptive split never fails on `> 65,535`).
    fn encode_with_limit(
        universe: u32,
        sites: &[WsylSiteInput<'_>],
        pass_fail_in: Option<&[&[u16]]>,
        max_dict: usize,
    ) -> Result<Option<Self>, CoreError> {
        if sites.is_empty() || sites.len() > WSYL_MAX_SITES {
            return Err(codec_err("WSYL block requires 1..=64 sites"));
        }
        if let Some(pf) = pass_fail_in
            && pf.len() != sites.len()
        {
            return Err(codec_err("WSYL pass_fail length does not match sites"));
        }
        if universe == 0 || universe > 65_536 {
            return Err(codec_err("WSYL universe must be in 1..=65536"));
        }
        if !sites
            .windows(2)
            .all(|w| matches!(w, [a, b] if a.site_key < b.site_key))
        {
            return Err(codec_err("WSYL site keys must be strictly ascending"));
        }
        let n = usize::try_from(universe).map_err(|_| codec_err("WSYL universe overflow"))?;
        let mut h0_raw = vec![0_u64; n];
        let mut h1_raw = vec![0_u64; n];
        let mut unphased = Vec::new();
        let mut pass_fail = Vec::new();
        for (bit_idx, site) in sites.iter().enumerate() {
            let bit = 1_u64 << bit_idx;
            let bit_u8 = u8::try_from(bit_idx).map_err(|_| codec_err("WSYL bit index overflow"))?;
            for (s, (w0, w1)) in h0_raw.iter_mut().zip(&mut h1_raw).enumerate() {
                if word_bit(site.hap0, s) {
                    *w0 |= bit;
                }
                if word_bit(site.hap1, s) {
                    *w1 |= bit;
                }
            }
            for &subj in site.unphased {
                if u32::from(subj) >= universe {
                    return Err(codec_err("WSYL unphased subject exceeds universe"));
                }
                unphased.push((bit_u8, subj));
            }
            if let Some(pf_list) = pass_fail_in.and_then(|all| all.get(bit_idx)) {
                for &subj in *pf_list {
                    if u32::from(subj) >= universe {
                        return Err(codec_err("WSYL pass_fail subject exceeds universe"));
                    }
                    pass_fail.push((bit_u8, subj));
                }
            }
        }
        unphased.sort_unstable();
        unphased.dedup();
        pass_fail.sort_unstable();
        pass_fail.dedup();

        let limit = max_dict.min(usize::from(u16::MAX));
        let mut unique: Vec<u64> = Vec::with_capacity(256);
        let mut seen: HashSet<u64> = HashSet::with_capacity(256);
        seen.insert(0);
        for &pat in h0_raw.iter().chain(&h1_raw) {
            if seen.insert(pat) {
                if unique.len().saturating_add(2) > limit {
                    return Ok(None);
                }
                unique.push(pat);
            }
        }
        unique.sort_unstable_by_key(|&pat| gray_rank(pat));
        let mut dict = Vec::with_capacity(unique.len() + 1);
        dict.push(0_u64);
        dict.extend(unique);

        let mut lookup: HashMap<u64, u16> = HashMap::with_capacity(dict.len());
        for (idx, &pat) in dict.iter().enumerate() {
            let id = u16::try_from(idx).map_err(|_| codec_err("WSYL dict index overflow"))?;
            lookup.insert(pat, id);
        }
        let h0_syl: Vec<u16> = h0_raw
            .into_iter()
            .map(|p| lookup.get(&p).copied().unwrap_or(0))
            .collect();
        let h1_syl: Vec<u16> = h1_raw
            .into_iter()
            .map(|p| lookup.get(&p).copied().unwrap_or(0))
            .collect();
        let site_keys = sites.iter().map(|s| s.site_key).collect();

        Ok(Some(Self {
            universe,
            site_keys,
            dict,
            h0_syl,
            h1_syl,
            unphased,
            pass_fail,
        }))
    }

    fn encode_chunk_adaptive(
        universe: u32,
        chunk: &[WsylSiteInput<'_>],
        pf_chunk: Option<&[&[u16]]>,
        out: &mut Vec<Self>,
    ) -> Result<(), CoreError> {
        let limit = if chunk.len() > WSYL_SPLIT_SITES {
            WSYL_SPLIT_DICT_LIMIT
        } else {
            usize::from(u16::MAX)
        };
        if let Some(block) = Self::encode_with_limit(universe, chunk, pf_chunk, limit)? {
            out.push(block);
            return Ok(());
        }
        if chunk.len() <= 1 {
            return Err(codec_err(
                "WSYL single-site block exceeded dictionary limit",
            ));
        }
        let mid = if chunk.len() > WSYL_SPLIT_SITES {
            WSYL_SPLIT_SITES
        } else {
            chunk.len() / 2
        };
        let (left, right) = chunk.split_at(mid);
        let (pf_left, pf_right) = match pf_chunk {
            Some(pf) => {
                let (l, r) = pf.split_at(mid);
                (Some(l), Some(r))
            }
            None => (None, None),
        };
        Self::encode_chunk_adaptive(universe, left, pf_left, out)?;
        Self::encode_chunk_adaptive(universe, right, pf_right, out)
    }

    /// Adaptively encodes `sites` into 64-site `WSYL` blocks, automatically splitting any chunk
    /// whose unique haplotype dictionary exceeds [`WSYL_SPLIT_DICT_LIMIT`] into 32-site blocks
    /// (and further halving any 32-site block that would still exceed `u16::MAX` unique patterns).
    ///
    /// # Errors
    /// Propagates validation errors from [`Self::encode`].
    pub fn encode_adaptive(
        universe: u32,
        sites: &[WsylSiteInput<'_>],
    ) -> Result<Vec<Self>, CoreError> {
        let mut out = Vec::new();
        for chunk in sites.chunks(WSYL_MAX_SITES) {
            Self::encode_chunk_adaptive(universe, chunk, None, &mut out)?;
        }
        Ok(out)
    }

    /// Same as [`Self::encode_adaptive`], also recording sparse `FILTER != PASS` carriers per site.
    ///
    /// # Errors
    /// Propagates validation errors from [`Self::encode`] or if `pass_fail.len() != sites.len()`.
    pub fn encode_adaptive_with_pass_fail(
        universe: u32,
        sites: &[WsylSiteInput<'_>],
        pass_fail: &[&[u16]],
    ) -> Result<Vec<Self>, CoreError> {
        if pass_fail.len() != sites.len() {
            return Err(codec_err("WSYL pass_fail length does not match sites"));
        }
        let mut out = Vec::new();
        for (chunk, pf_chunk) in sites
            .chunks(WSYL_MAX_SITES)
            .zip(pass_fail.chunks(WSYL_MAX_SITES))
        {
            Self::encode_chunk_adaptive(universe, chunk, Some(pf_chunk), &mut out)?;
        }
        Ok(out)
    }

    /// Serializes this block to its compact wire representation (`WSYL` v1).
    ///
    /// # Errors
    /// Returns [`CoreError`] on Zstd compression or length overflow errors.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        let bits = bits_needed(self.dict.len());
        let mut w = WireWriter::new();
        w.write_raw(&WSYL_TAG);
        w.write_u8(WSYL_VERSION);
        let flags = if self.pass_fail.is_empty() {
            0
        } else {
            WSYL_FLAG_PASS_FAIL
        };
        w.write_u8(flags);
        w.write_u32(self.universe);
        w.write_u8(u8::try_from(self.site_keys.len()).map_err(|_| codec_err("WSYL site count"))?);
        w.write_u16(
            u16::try_from(self.dict.len()).map_err(|_| codec_err("WSYL dict len overflow"))?,
        );
        w.write_u8(bits);

        let mut prev_key = 0_u32;
        for (i, &key) in self.site_keys.iter().enumerate() {
            let gap = if i == 0 { key } else { key - prev_key };
            w.write_varint_u64(u64::from(gap));
            prev_key = key;
        }

        let dict_width = if self.site_keys.len() <= 32 { 4 } else { 8 };
        let mut dict_raw = Vec::with_capacity(self.dict.len() * dict_width);
        let mut prev = 0_u64;
        for &pat in &self.dict {
            let delta = pat ^ prev;
            prev = pat;
            if dict_width == 4 {
                dict_raw.extend_from_slice(&u32::try_from(delta).unwrap_or(0).to_le_bytes());
            } else {
                dict_raw.extend_from_slice(&delta.to_le_bytes());
            }
        }
        let dict_z = compress_flagged_zstd(&dict_raw)?;
        w.write_bytes_u32(&dict_z)?;

        let mut id_raw = pack_u16_bits(&self.h0_syl, bits);
        id_raw.extend_from_slice(&pack_u16_bits(&self.h1_syl, bits));
        let id_z = compress_flagged_zstd(&id_raw)?;
        w.write_bytes_u32(&id_z)?;

        w.write_varint_u64(u64::try_from(self.unphased.len()).unwrap_or(u64::MAX));
        for &(bit, subj) in &self.unphased {
            w.write_u8(bit);
            w.write_u16(subj);
        }
        if !self.pass_fail.is_empty() {
            w.write_varint_u64(u64::try_from(self.pass_fail.len()).unwrap_or(u64::MAX));
            for &(bit, subj) in &self.pass_fail {
                w.write_u8(bit);
                w.write_u16(subj);
            }
        }
        Ok(w.into_bytes())
    }

    /// Decodes a `WSYL` v1 wire block, validating all wire and GDPR invariants.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on malformed header, invalid version, bad `bits_per_id`,
    /// non-zero `dict[0]`, stray high bits, unsorted `unphased`, or corrupt streams.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(bytes);
        if cur.read_array::<4>()? != WSYL_TAG {
            return Err(codec_err("invalid WSYL tag"));
        }
        let version = cur.read_u8()?;
        if version != WSYL_VERSION {
            return Err(codec_err(format!("unsupported WSYL version {version}")));
        }
        let flags = cur.read_u8()?;
        if flags & !WSYL_FLAG_PASS_FAIL != 0 {
            return Err(codec_err(format!("unknown WSYL flags {flags:#04x}")));
        }
        let universe = cur.read_u32()?;
        if universe == 0 || universe > 65_536 {
            return Err(codec_err("invalid WSYL universe"));
        }
        let site_count = usize::from(cur.read_u8()?);
        if site_count == 0 || site_count > WSYL_MAX_SITES {
            return Err(codec_err("invalid WSYL site count"));
        }
        let dict_len = usize::from(cur.read_u16()?);
        if dict_len == 0 {
            return Err(codec_err("empty WSYL dictionary"));
        }
        let bits = cur.read_u8()?;
        if bits != bits_needed(dict_len) {
            return Err(codec_err("WSYL bits_per_id mismatch"));
        }

        let site_keys = decode_site_keys(&mut cur, site_count)?;
        let dict = decode_dict(&mut cur, site_count, dict_len)?;

        let n = usize::try_from(universe).map_err(|_| codec_err("WSYL universe overflow"))?;
        let id_z = cur.read_bytes_u32()?;
        let half_bytes = n.saturating_mul(usize::from(bits)).div_ceil(8);
        let expected_id_bytes = half_bytes.saturating_mul(2);
        let id_raw = decompress_flagged_zstd(id_z, expected_id_bytes)?;
        if id_raw.len() != expected_id_bytes {
            return Err(codec_err("WSYL ID stream length mismatch"));
        }
        let (b0, b1) = id_raw.split_at(half_bytes);
        let h0_syl = unpack_u16_bits(b0, n, bits)?;
        let h1_syl = unpack_u16_bits(b1, n, bits)?;
        if h0_syl
            .iter()
            .chain(&h1_syl)
            .any(|&id| usize::from(id) >= dict_len)
        {
            return Err(codec_err("WSYL syllable ID out of dictionary range"));
        }

        let unphased = decode_unphased(&mut cur, site_count, universe)?;
        let pass_fail = if flags & WSYL_FLAG_PASS_FAIL != 0 {
            decode_unphased(&mut cur, site_count, universe)?
        } else {
            Vec::new()
        };
        if !cur.is_eof() {
            return Err(codec_err("trailing bytes after WSYL block"));
        }
        Ok(Self {
            universe,
            site_keys,
            dict,
            h0_syl,
            h1_syl,
            unphased,
            pass_fail,
        })
    }
}

fn decode_site_keys(cur: &mut WireCursor<'_>, site_count: usize) -> Result<Vec<u32>, CoreError> {
    let mut site_keys = Vec::with_capacity(site_count);
    let mut prev_key = 0_u32;
    for i in 0..site_count {
        let gap = u32::try_from(cur.read_varint_u64()?)
            .map_err(|_| codec_err("WSYL site key overflow"))?;
        let key = if i == 0 {
            gap
        } else {
            if gap == 0 {
                return Err(codec_err("WSYL zero site key gap"));
            }
            prev_key
                .checked_add(gap)
                .ok_or_else(|| codec_err("WSYL site key accumulation overflow"))?
        };
        site_keys.push(key);
        prev_key = key;
    }
    Ok(site_keys)
}

fn decode_dict(
    cur: &mut WireCursor<'_>,
    site_count: usize,
    dict_len: usize,
) -> Result<Vec<u64>, CoreError> {
    let dict_z = cur.read_bytes_u32()?;
    let dict_width = if site_count <= 32 { 4 } else { 8 };
    let expected_bytes = dict_len
        .checked_mul(dict_width)
        .ok_or_else(|| codec_err("WSYL dictionary size overflow"))?;
    let dict_raw = decompress_flagged_zstd(dict_z, expected_bytes)?;
    if dict_raw.len() != expected_bytes {
        return Err(codec_err("WSYL dictionary length mismatch"));
    }
    let allowed_mask = if site_count == 64 {
        u64::MAX
    } else {
        (1_u64 << site_count) - 1
    };
    let mut dict = Vec::with_capacity(dict_len);
    let mut prev = 0_u64;
    if dict_width == 4 {
        for chunk in dict_raw.as_chunks::<4>().0 {
            let pat = prev ^ u64::from(u32::from_le_bytes(*chunk));
            if pat & !allowed_mask != 0 {
                return Err(codec_err("WSYL dictionary pattern has high bits set"));
            }
            dict.push(pat);
            prev = pat;
        }
    } else {
        for chunk in dict_raw.as_chunks::<8>().0 {
            let pat = prev ^ u64::from_le_bytes(*chunk);
            if pat & !allowed_mask != 0 {
                return Err(codec_err("WSYL dictionary pattern has high bits set"));
            }
            dict.push(pat);
            prev = pat;
        }
    }
    if dict.first() != Some(&0) {
        return Err(codec_err("WSYL dictionary entry 0 must be 0"));
    }
    Ok(dict)
}

fn decode_unphased(
    cur: &mut WireCursor<'_>,
    site_count: usize,
    universe: u32,
) -> Result<Vec<(u8, u16)>, CoreError> {
    let exc_count = usize::try_from(cur.read_varint_u64()?)
        .map_err(|_| codec_err("WSYL exception count overflow"))?;
    let mut unphased = Vec::with_capacity(exc_count.min(cur.remaining() / 3));
    let mut prev: Option<(u8, u16)> = None;
    for _ in 0..exc_count {
        let bit = cur.read_u8()?;
        let subj = cur.read_u16()?;
        if usize::from(bit) >= site_count || u32::from(subj) >= universe {
            return Err(codec_err("WSYL exception out of bounds"));
        }
        let pair = (bit, subj);
        if prev.is_some_and(|p| pair <= p) {
            return Err(codec_err("WSYL unphased exceptions not strictly ascending"));
        }
        prev = Some(pair);
        unphased.push(pair);
    }
    Ok(unphased)
}
