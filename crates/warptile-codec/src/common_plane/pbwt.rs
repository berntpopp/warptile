//! `2W` (`2 × universe`, up to `131,072`) phased-haplotype PBWT state and L1d `8 KiB` bitset
//! helpers for [`super::CommonPlaneBlock`].

use croaring::Bitmap;
use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use crate::bitmap_from_u16s;
use crate::is_subset_plane;
use crate::wire_ext::{
    codec_err, portable_bytes, read_subject_bitmap, read_varint_u32, read_varint_usize,
    varint_len_u64, write_len,
};

const STRIPE_WORDS: usize = 1024;
pub(super) const SUBSET_EMPTY: u8 = 0;
pub(super) const SUBSET_FULL: u8 = 1;
pub(super) const SUBSET_DEFICIT: u8 = 2;
pub(super) const SUBSET_DIRECT: u8 = 3;
pub(super) const SUBSET_RANK_BITS: u8 = 4;

#[inline]
fn set_word_bit(words: &mut [u64], bit_idx: u32) {
    let w = usize::try_from(bit_idx / 64).unwrap_or(0);
    let s = bit_idx % 64;
    if let Some(slot) = words.get_mut(w) {
        *slot |= 1_u64 << s;
    }
}

#[inline]
fn get_word_bit(words: &[u64], bit_idx: u32) -> bool {
    let w = usize::try_from(bit_idx / 64).unwrap_or(0);
    let s = bit_idx % 64;
    words.get(w).is_some_and(|&word| ((word >> s) & 1) == 1)
}

fn words_to_bitmap(words: &[u64; STRIPE_WORDS], scratch: &mut Vec<u16>) -> Bitmap {
    scratch.clear();
    for (base, &word_init) in (0..=u16::MAX).step_by(64).zip(words) {
        let mut word = word_init;
        while word != 0 {
            // Below 64, so the sum stays inside the stripe.
            let bit = u16::try_from(word.trailing_zeros()).unwrap_or(0);
            scratch.push(base | bit);
            word &= word - 1;
        }
    }
    bitmap_from_u16s(scratch)
}

/// Lengths of the alternating runs of a bit sequence that starts with a (possibly empty) run of
/// zeros. Bits are gathered in a word and the word is searched for changes.
struct RunCounter {
    runs: Vec<u32>,
    word: u64,
    used: u32,
    last: u64,
    len: u32,
}

impl RunCounter {
    fn new(capacity: usize) -> Self {
        Self {
            runs: Vec::with_capacity(capacity),
            word: 0,
            used: 0,
            last: 0,
            len: 0,
        }
    }

    /// Appends `bit` if `take` is set.
    #[inline]
    fn push(&mut self, bit: bool, take: bool) {
        self.word |= u64::from(bit && take) << self.used;
        self.used += u32::from(take);
        if self.used == 64 {
            self.flush();
        }
    }

    fn flush(&mut self) {
        let valid = if self.used == 64 {
            u64::MAX
        } else {
            (1_u64 << self.used) - 1
        };
        let mut changes = (self.word ^ ((self.word << 1) | self.last)) & valid;
        let mut done = 0;
        while changes != 0 {
            let at = changes.trailing_zeros();
            self.runs.push(self.len + at - done);
            self.len = 0;
            done = at;
            changes &= changes - 1;
        }
        self.len += self.used - done;
        if self.used > 0 {
            self.last = (self.word >> (self.used - 1)) & 1;
        }
        self.word = 0;
        self.used = 0;
    }

    fn finish(mut self) -> Vec<u32> {
        self.flush();
        self.runs.push(self.len);
        self.runs
    }
}

/// `2W` (`2 × universe`, up to `131,072`) haplotype positional prefix order for PBWT RLE.
pub(super) struct PbwtState {
    universe: u32,
    perm: Vec<u32>,
    ones_scratch: Vec<u32>,
    bits: Vec<u64>,
    decode_ids: Vec<u16>,
}

impl PbwtState {
    pub(super) fn identity(universe: u32) -> Result<Self, CoreError> {
        let two_w = universe.checked_mul(2).ok_or(CoreError::IntegerOverflow {
            context: "PBWT 2W universe",
        })?;
        let len = usize::try_from(two_w).map_err(|_| CoreError::IntegerOverflow {
            context: "PBWT 2W universe",
        })?;
        Ok(Self {
            universe,
            perm: (0..two_w).collect(),
            ones_scratch: vec![0_u32; len],
            bits: vec![0_u64; len.div_ceil(64)],
            decode_ids: Vec::new(),
        })
    }

    fn load_site(&mut self, carriers: &Bitmap, hom_alt: &Bitmap) {
        self.bits.fill(0);
        for s in carriers.to_vec() {
            if s < self.universe {
                set_word_bit(&mut self.bits, s);
            }
        }
        for s in hom_alt.to_vec() {
            if s < self.universe {
                set_word_bit(&mut self.bits, self.universe + s);
            }
        }
    }

    /// Single-pass fused PBWT step: computes `(runs_1w, runs_2w)` AND advances the `2W`
    /// haplotype permutation in place with zero heap allocations for the permutation.
    ///
    /// Bits and first haplotypes come in no predictable order, so the loop does not branch on them.
    pub(super) fn runs_and_advance(
        &mut self,
        carriers: &Bitmap,
        hom_alt: &Bitmap,
    ) -> (Vec<u32>, Vec<u32>) {
        self.load_site(carriers, hom_alt);
        let mut runs_1w = RunCounter::new(64);
        let mut runs_2w = RunCounter::new(128);
        let mut zero_pos = 0_usize;
        let mut ones_pos = 0_usize;

        for read_pos in 0..self.perm.len() {
            let col = self.perm.get(read_pos).copied().unwrap_or(0);
            let bit = get_word_bit(&self.bits, col);
            runs_2w.push(bit, true);
            runs_1w.push(bit, col < self.universe);
            if let Some(dst) = self.ones_scratch.get_mut(ones_pos) {
                *dst = col;
            }
            // Never ahead of `read_pos`, so this overwrites only what has been read.
            if let Some(dst) = self.perm.get_mut(zero_pos) {
                *dst = col;
            }
            ones_pos += usize::from(bit);
            zero_pos += usize::from(!bit);
        }
        if let (Some(tail), Some(ones)) = (
            self.perm.get_mut(zero_pos..zero_pos + ones_pos),
            self.ones_scratch.get(..ones_pos),
        ) {
            tail.copy_from_slice(ones);
        }
        (runs_1w.finish(), runs_2w.finish())
    }

    pub(super) fn advance(&mut self, carriers: &Bitmap, hom_alt: &Bitmap) {
        self.load_site(carriers, hom_alt);
        let mut zero_pos = 0_usize;
        let mut ones_pos = 0_usize;
        for read_pos in 0..self.perm.len() {
            let col = self.perm.get(read_pos).copied().unwrap_or(0);
            if get_word_bit(&self.bits, col) {
                if let Some(dst) = self.ones_scratch.get_mut(ones_pos) {
                    *dst = col;
                }
                ones_pos += 1;
            } else {
                if let Some(dst) = self.perm.get_mut(zero_pos) {
                    *dst = col;
                }
                zero_pos += 1;
            }
        }
        if let (Some(tail), Some(ones)) = (
            self.perm.get_mut(zero_pos..zero_pos + ones_pos),
            self.ones_scratch.get(..ones_pos),
        ) {
            tail.copy_from_slice(ones);
        }
    }

    /// Decodes `(carriers, hom_alt)` from the alternating runs of a site and advances the
    /// permutation past that site, so [`Self::advance`] must not be called for it.
    pub(super) fn decode_2w_and_advance(
        &mut self,
        runs: &[u32],
    ) -> Result<(Bitmap, Bitmap), CoreError> {
        let mut car_words = [0_u64; STRIPE_WORDS];
        let mut hom_words = [0_u64; STRIPE_WORDS];
        let (mut start, mut zeros, mut ones) = (0_usize, 0_usize, 0_usize);
        for (&len, bit) in runs.iter().zip([false, true].into_iter().cycle()) {
            let exceeded = || codec_err("2W PBWT runs exceed haplotype universe");
            let len = usize::try_from(len).map_err(|_| exceeded())?;
            let end = start.checked_add(len).ok_or_else(exceeded)?;
            let run = self.perm.get(start..end).ok_or_else(exceeded)?;
            if bit {
                for &col in run {
                    match col.checked_sub(self.universe) {
                        None => set_word_bit(&mut car_words, col),
                        Some(subject) => set_word_bit(&mut hom_words, subject),
                    }
                }
                if let Some(dst) = self.ones_scratch.get_mut(ones..ones + len) {
                    dst.copy_from_slice(run);
                }
                ones += len;
            } else {
                self.perm.copy_within(start..end, zeros);
                zeros += len;
            }
            start = end;
        }
        if start != self.perm.len() {
            return Err(codec_err("2W PBWT runs do not cover haplotype universe"));
        }
        if let (Some(tail), Some(moved)) =
            (self.perm.get_mut(zeros..), self.ones_scratch.get(..ones))
        {
            tail.copy_from_slice(moved);
        }
        if hom_words
            .iter()
            .zip(car_words.iter())
            .any(|(&h, &c)| (h & !c) != 0)
        {
            return Err(codec_err(
                "HOM_ALT haplotype plane in 2W PBWT is not a subset of carriers",
            ));
        }
        let carriers = words_to_bitmap(&car_words, &mut self.decode_ids);
        let hom_alt = words_to_bitmap(&hom_words, &mut self.decode_ids);
        Ok((carriers, hom_alt))
    }

    pub(super) fn decode_1w(&mut self, runs: &[u32]) -> Result<Bitmap, CoreError> {
        let mut car_words = [0_u64; STRIPE_WORDS];
        let mut iter = self.perm.iter().copied().filter(|&col| col < self.universe);
        let mut bit = false;
        for &len in runs {
            for _ in 0..len {
                let subject = iter
                    .next()
                    .ok_or_else(|| codec_err("PBWT runs exceed universe"))?;
                if bit {
                    set_word_bit(&mut car_words, subject);
                }
            }
            bit = !bit;
        }
        if iter.next().is_some() {
            return Err(codec_err("PBWT runs do not cover universe"));
        }
        Ok(words_to_bitmap(&car_words, &mut self.decode_ids))
    }
}

pub(super) fn pbwt_payload(runs: &[u32], inline_hom_alt: bool) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    let tagged = runs
        .len()
        .checked_shl(1)
        .ok_or(CoreError::IntegerOverflow {
            context: "PBWT run count tag",
        })?
        | usize::from(inline_hom_alt);
    write_len(&mut w, tagged, "PBWT run count")?;
    let explicit = runs.len().saturating_sub(1);
    for &len in runs.iter().take(explicit) {
        w.write_varint_u64(u64::from(len));
    }
    Ok(w.into_bytes())
}

pub(super) fn decode_pbwt_runs(
    payload: &[u8],
    universe: u32,
) -> Result<(bool, Vec<u32>), CoreError> {
    let mut cur = WireCursor::new(payload);
    let tagged = read_varint_usize(&mut cur, "PBWT run count")?;
    let inline_hom_alt = (tagged & 1) == 1;
    let count = tagged >> 1;
    if count == 0 {
        return Err(codec_err("PBWT posting without runs"));
    }
    let span = if inline_hom_alt {
        universe.checked_mul(2).ok_or(CoreError::IntegerOverflow {
            context: "PBWT 2W span",
        })?
    } else {
        universe
    };
    let explicit = count - 1;
    if explicit > cur.remaining() {
        return Err(codec_err("PBWT run count exceeds payload"));
    }
    let mut runs = Vec::with_capacity(count);
    let mut total: u32 = 0;
    for idx in 0..explicit {
        let len = read_varint_u32(&mut cur, "PBWT run length")?;
        if idx > 0 && len == 0 {
            return Err(codec_err("non-canonical empty PBWT run"));
        }
        total = total
            .checked_add(len)
            .filter(|&t| t <= span)
            .ok_or_else(|| codec_err("PBWT runs exceed span"))?;
        runs.push(len);
    }
    let last = span - total;
    if count > 1 && last == 0 {
        return Err(codec_err("non-canonical empty trailing PBWT run"));
    }
    runs.push(last);
    if !cur.is_eof() {
        return Err(codec_err("trailing bytes in PBWT payload"));
    }
    Ok((inline_hom_alt, runs))
}

fn pack_rank_subset(carriers: &Bitmap, plane: &Bitmap, carrier_count: usize) -> Vec<u8> {
    let mut plane_words = [0_u64; STRIPE_WORDS];
    for s in plane.to_vec() {
        set_word_bit(&mut plane_words, s);
    }
    let rank_bytes = carrier_count.div_ceil(8);
    let mut out = Vec::with_capacity(1 + rank_bytes);
    out.push(SUBSET_RANK_BITS);
    out.resize(1 + rank_bytes, 0);
    if let Some(packed) = out.get_mut(1..) {
        for (rank, s) in carriers.to_vec().into_iter().enumerate() {
            if get_word_bit(&plane_words, s)
                && let Some(byte) = packed.get_mut(rank / 8)
            {
                *byte |= 1_u8 << (rank % 8);
            }
        }
    }
    out
}

/// Encodes a subset bitmap (`plane ⊆ carriers`) using the smallest of:
/// empty (`1 B`), full (`1 B`), rank-aligned 1-bit/carrier slice (`1 + ceil(k/8) B`),
/// deficit `carriers \ plane` (e.g. `fail = carriers \ pass`), or direct portable Roaring.
pub(super) fn encode_subset_plane(carriers: &Bitmap, plane: &Bitmap) -> Result<Vec<u8>, CoreError> {
    let plane_card = plane.cardinality();
    if plane_card == 0 {
        return Ok(vec![SUBSET_EMPTY]);
    }
    let carrier_card = carriers.cardinality();
    if plane_card == carrier_card {
        return Ok(vec![SUBSET_FULL]);
    }
    let deficit_card = carrier_card - plane_card;
    let (mode, roaring_raw) = if deficit_card <= plane_card {
        (SUBSET_DEFICIT, portable_bytes(&carriers.andnot(plane)))
    } else {
        (SUBSET_DIRECT, portable_bytes(plane))
    };
    let k = usize::try_from(carrier_card).unwrap_or(0);
    let rank_total = 1 + k.div_ceil(8);
    let roaring_total =
        1 + varint_len_u64(u64::try_from(roaring_raw.len()).unwrap_or(0)) + roaring_raw.len();
    if rank_total < roaring_total {
        return Ok(pack_rank_subset(carriers, plane, k));
    }
    let mut w = WireWriter::with_capacity(roaring_total);
    w.write_u8(mode);
    write_len(&mut w, roaring_raw.len(), "subset bitmap length")?;
    w.write_raw(&roaring_raw);
    Ok(w.into_bytes())
}

pub(super) fn read_subset_plane(
    cur: &mut WireCursor<'_>,
    carriers: &Bitmap,
    bound: u32,
    name: &str,
) -> Result<Bitmap, CoreError> {
    match cur.read_u8()? {
        SUBSET_EMPTY => Ok(Bitmap::new()),
        SUBSET_FULL => Ok(carriers.clone()),
        SUBSET_DEFICIT => {
            let deficit = read_subject_bitmap(cur, bound)?;
            if deficit.is_empty() || !is_subset_plane(&deficit, carriers) {
                return Err(codec_err(format!(
                    "{name} deficit plane is invalid or not a subset of its carriers"
                )));
            }
            Ok(carriers.andnot(&deficit))
        }
        SUBSET_DIRECT => {
            let direct = read_subject_bitmap(cur, bound)?;
            if direct.is_empty() || !is_subset_plane(&direct, carriers) {
                return Err(codec_err(format!(
                    "{name} plane is invalid or not a subset of its carriers"
                )));
            }
            Ok(direct)
        }
        SUBSET_RANK_BITS => {
            let k = usize::try_from(carriers.cardinality()).unwrap_or(0);
            let raw = cur.read_slice(k.div_ceil(8))?;
            let rem = k % 8;
            if rem != 0 && raw.last().is_some_and(|&b| (b >> rem) != 0) {
                return Err(codec_err(format!(
                    "non-zero padding bits in {name} rank plane"
                )));
            }
            let carrier_ids = carriers.to_vec();
            let mut selected = Vec::with_capacity(k / 2);
            for (rank, &id) in carrier_ids.iter().enumerate() {
                if raw
                    .get(rank / 8)
                    .is_some_and(|&b| ((b >> (rank % 8)) & 1) == 1)
                {
                    selected.push(id);
                }
            }
            let bm = Bitmap::of(&selected);
            if bm.is_empty() || bm.cardinality() == carriers.cardinality() {
                return Err(codec_err(format!("non-canonical {name} rank plane")));
            }
            Ok(bm)
        }
        other => Err(codec_err(format!("invalid {name} subset mode {other}"))),
    }
}

pub(super) fn decode_rank_bits_subset(
    cur: &mut WireCursor<'_>,
    carriers: &Bitmap,
    name: &str,
) -> Result<Bitmap, CoreError> {
    let k = usize::try_from(carriers.cardinality()).unwrap_or(0);
    let raw = cur.read_slice(k.div_ceil(8))?;
    let rem = k % 8;
    if rem != 0 && raw.last().is_some_and(|&b| (b >> rem) != 0) {
        return Err(codec_err(format!(
            "non-zero padding bits in {name} rank plane"
        )));
    }
    let carrier_ids = carriers.to_vec();
    let mut selected = Vec::with_capacity(k / 2);
    for (rank, &id) in carrier_ids.iter().enumerate() {
        if raw
            .get(rank / 8)
            .is_some_and(|&b| ((b >> (rank % 8)) & 1) == 1)
        {
            selected.push(id);
        }
    }
    let bm = Bitmap::of(&selected);
    if bm.is_empty() || bm.cardinality() == carriers.cardinality() {
        return Err(codec_err(format!("non-canonical {name} rank plane")));
    }
    Ok(bm)
}

pub(super) fn skip_subset_plane(
    cur: &mut WireCursor<'_>,
    carrier_count: usize,
    name: &str,
) -> Result<(), CoreError> {
    match cur.read_u8()? {
        SUBSET_EMPTY | SUBSET_FULL => Ok(()),
        SUBSET_DEFICIT | SUBSET_DIRECT => {
            let len = read_varint_usize(cur, "subset bitmap length")?;
            let _ = cur.read_slice(len)?;
            Ok(())
        }
        SUBSET_RANK_BITS => {
            let _ = cur.read_slice(carrier_count.div_ceil(8))?;
            Ok(())
        }
        other => Err(codec_err(format!("invalid {name} subset mode {other}"))),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// The decoder must follow the encoder's permutation site by site.
    #[test]
    fn runs_match_a_bit_by_bit_count() {
        let mut state = 1_u64;
        for len in [0, 1, 63, 64, 65, 127, 128, 129, 1_000] {
            for sparse in [1, 2, 9, 200, u64::MAX] {
                let mut counter = RunCounter::new(0);
                let (mut want, mut cur) = (vec![0_u32], false);
                for _ in 0..len {
                    state = state
                        .wrapping_mul(6_364_136_223_846_793_005)
                        .wrapping_add(1);
                    let bit = (state >> 33).is_multiple_of(sparse);
                    let take = !(state >> 21).is_multiple_of(3);
                    counter.push(bit, take);
                    if !take {
                        continue;
                    }
                    if bit != cur {
                        want.push(0);
                        cur = bit;
                    }
                    *want.last_mut().unwrap() += 1;
                }
                assert_eq!(counter.finish(), want, "{len} {sparse}");
            }
        }
    }

    #[test]
    fn decoding_a_site_advances_like_the_encoder() {
        const UNIVERSE: u32 = 700;
        let mut encoder = PbwtState::identity(UNIVERSE).unwrap();
        let mut decoder = PbwtState::identity(UNIVERSE).unwrap();
        for step in 1..40_u32 {
            let carriers: Vec<u32> = (0..UNIVERSE)
                .filter(|s| (s * s + 7 * step) % (step + 1) < 2)
                .collect();
            let homs: Vec<u32> = carriers.iter().copied().step_by(3).collect();
            let (carriers, homs) = (Bitmap::of(&carriers), Bitmap::of(&homs));
            let (_, runs) = encoder.runs_and_advance(&carriers, &homs);
            let planes = decoder.decode_2w_and_advance(&runs).unwrap();
            assert_eq!(planes, (carriers, homs));
            assert_eq!(decoder.perm, encoder.perm, "after site {step}");
        }
    }

    #[test]
    fn runs_must_cover_the_universe_exactly() {
        for runs in [&[3_u32][..], &[2, 2, 5], &[0, 9], &[u32::MAX, 1]] {
            let mut state = PbwtState::identity(4).unwrap();
            assert!(state.decode_2w_and_advance(runs).is_err(), "{runs:?}");
        }
    }
}
