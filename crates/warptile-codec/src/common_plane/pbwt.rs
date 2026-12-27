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
/// Words with a bit for both haplotypes of every subject of a stripe.
const HAPLOTYPE_WORDS: usize = 2 * STRIPE_WORDS;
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

/// Set of the subjects in `words`, at most [`STRIPE_WORDS`] of them.
fn words_to_bitmap(words: &[u64], scratch: &mut Vec<u16>) -> Bitmap {
    scratch.clear();
    for (index, &word_init) in (0..=u16::MAX >> 6).zip(words) {
        let base = index << 6;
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

    /// Appends the lowest `count` of `bits`, which are fewer than 64 and the only ones set.
    #[inline]
    fn push(&mut self, bits: u64, count: u32) {
        self.word |= bits << self.used;
        let free = 64 - self.used;
        if count < free {
            self.used += count;
            return;
        }
        self.used = 64;
        self.flush();
        self.word = bits.checked_shr(free).unwrap_or(0);
        self.used = count - free;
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

/// Copies `from` to both `zeros` and `ones`, starting in each behind those before it that belong there,
/// and returns how many belong to `ones`. What is behind the last of each part is overwritten too.
///
/// The values follow no pattern, so that this does not branch on them.
#[inline(always)]
#[allow(
    clippy::inline_always,
    reason = "a call would take longer than the work"
)]
fn split<const N: usize>(
    from: [u32; N],
    zeros: &mut [u32; N],
    ones: &mut [u32; N],
    is_one: impl Fn(u32) -> bool,
) -> usize {
    let (mut zero, mut one) = (0_usize, 0_usize);
    for col in from {
        let bit = usize::from(is_one(col));
        if let Some(slot) = ones.get_mut(one % N) {
            *slot = col;
        }
        if let Some(slot) = zeros.get_mut(zero % N) {
            *slot = col;
        }
        one = one.wrapping_add(bit);
        zero = zero.wrapping_add(1 - bit);
    }
    one
}

/// `2W` (`2 × universe`, up to `131,072`) haplotype positional prefix order for PBWT RLE.
///
/// The first haplotype of a subject has its number, and the second that number behind `second`.
pub(super) struct PbwtState {
    universe: u32,
    /// Multiple of 64, so that the bits of the second haplotypes begin with a word.
    second: u32,
    perm: Vec<u32>,
    ones_scratch: Vec<u32>,
    /// One bit per haplotype.
    bits: Vec<u64>,
    decode_ids: Vec<u16>,
}

impl PbwtState {
    pub(super) fn identity(universe: u32) -> Result<Self, CoreError> {
        let overflow = || CoreError::IntegerOverflow {
            context: "PBWT 2W universe",
        };
        let second = universe.checked_next_multiple_of(64).ok_or_else(overflow)?;
        let end = second.checked_add(universe).ok_or_else(overflow)?;
        let perm: Vec<u32> = (0..universe).chain(second..end).collect();
        Ok(Self {
            universe,
            second,
            ones_scratch: vec![0_u32; perm.len()],
            perm,
            bits: vec![0_u64; HAPLOTYPE_WORDS],
            decode_ids: Vec::new(),
        })
    }

    /// Words that hold one bit per subject.
    fn subject_words(&self) -> usize {
        usize::try_from(self.second / 64).unwrap_or(STRIPE_WORDS)
    }

    /// Bits of the first and of the second haplotypes.
    fn planes_mut(&mut self) -> (&mut [u64], &mut [u64]) {
        let words = self.subject_words();
        let (first, rest) = self.bits.split_at_mut(words.min(STRIPE_WORDS));
        (first, rest.get_mut(..words).unwrap_or_default())
    }

    fn load_site(&mut self, carriers: &Bitmap, hom_alt: &Bitmap) {
        let (first, second) = self.planes_mut();
        carriers.word_range_to_bitset(0, first);
        hom_alt.word_range_to_bitset(0, second);
    }

    /// Runs of the carriers in the order of their first haplotypes, and of all haplotypes that carry
    /// the allele. Advances the permutation past the site.
    pub(super) fn runs_and_advance(
        &mut self,
        carriers: &Bitmap,
        hom_alt: &Bitmap,
    ) -> (Vec<u32>, Vec<u32>) {
        const STEP: usize = 32;
        self.load_site(carriers, hom_alt);
        let mut runs_1w = RunCounter::new(64);
        let mut runs_2w = RunCounter::new(128);
        for cols in self.perm.chunks(STEP) {
            // Bits and first haplotypes come in no predictable order, so this does not branch on
            // them.
            let (mut all, mut of_first, mut count) = (0_u64, 0_u64, 0_u32);
            for (at, &col) in (0_u32..).zip(cols) {
                let bit = u64::from(get_word_bit(&self.bits, col));
                let is_first = u32::from(col < self.universe);
                all |= bit << at;
                of_first |= (bit & u64::from(is_first)) << count;
                count += is_first;
            }
            runs_2w.push(all, u32::try_from(cols.len()).unwrap_or(0));
            runs_1w.push(of_first, count);
        }
        self.move_carriers();
        (runs_1w.finish(), runs_2w.finish())
    }

    pub(super) fn advance(&mut self, carriers: &Bitmap, hom_alt: &Bitmap) {
        self.load_site(carriers, hom_alt);
        self.move_carriers();
    }

    /// Moves the haplotypes without the allele before those with it, by the bits of the site.
    fn move_carriers(&mut self) {
        const STEP: usize = 8;
        let Some(bits) = self.bits.first_chunk::<HAPLOTYPE_WORDS>() else {
            return;
        };
        let is_one = |col: u32| {
            let word = usize::try_from(col / 64).unwrap_or(0) % HAPLOTYPE_WORDS;
            bits.get(word)
                .is_some_and(|word| (word >> (col % 64)) & 1 == 1)
        };
        let (mut read, mut zeros, mut ones) = (0_usize, 0_usize, 0_usize);
        while let Some(&from) = self.perm.get(read..).and_then(<[u32]>::first_chunk::<STEP>) {
            // `zeros` is never ahead of `read`, so this overwrites only what has been read.
            let to = self.perm.get_mut(zeros..);
            let to = to.and_then(<[u32]>::first_chunk_mut::<STEP>);
            let tail = self.ones_scratch.get_mut(ones..);
            let tail = tail.and_then(<[u32]>::first_chunk_mut::<STEP>);
            let (Some(to), Some(tail)) = (to, tail) else {
                break;
            };
            let more = split(from, to, tail, is_one);
            read += STEP;
            ones += more;
            zeros += STEP - more;
        }
        while let Some(&col) = self.perm.get(read) {
            let bit = is_one(col);
            if let Some(dst) = self.ones_scratch.get_mut(ones) {
                *dst = col;
            }
            if let Some(dst) = self.perm.get_mut(zeros) {
                *dst = col;
            }
            read += 1;
            ones += usize::from(bit);
            zeros += usize::from(!bit);
        }
        if let (Some(tail), Some(ones)) =
            (self.perm.get_mut(zeros..), self.ones_scratch.get(..ones))
        {
            tail.copy_from_slice(ones);
        }
    }

    /// Decodes `(carriers, hom_alt)` from the alternating runs of a site and advances the
    /// permutation past that site, so [`Self::advance`] must not be called for it.
    pub(super) fn decode_2w_and_advance(
        &mut self,
        runs: &[u32],
    ) -> Result<(Bitmap, Bitmap), CoreError> {
        let (first, second) = self.planes_mut();
        first.fill(0);
        second.fill(0);
        let (mut start, mut zeros, mut ones) = (0_usize, 0_usize, 0_usize);
        for (&len, bit) in runs.iter().zip([false, true].into_iter().cycle()) {
            let exceeded = || codec_err("2W PBWT runs exceed haplotype universe");
            let len = usize::try_from(len).map_err(|_| exceeded())?;
            let end = start.checked_add(len).ok_or_else(exceeded)?;
            let run = self.perm.get(start..end).ok_or_else(exceeded)?;
            if bit {
                for &col in run {
                    set_word_bit(&mut self.bits, col);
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
        let mut ids = std::mem::take(&mut self.decode_ids);
        let (carriers, hom_alt) = self.planes_mut();
        if hom_alt.iter().zip(&*carriers).any(|(&h, &c)| (h & !c) != 0) {
            return Err(codec_err(
                "HOM_ALT haplotype plane in 2W PBWT is not a subset of carriers",
            ));
        }
        let planes = [carriers, hom_alt].map(|words| words_to_bitmap(words, &mut ids));
        self.decode_ids = ids;
        Ok(planes.into())
    }

    pub(super) fn decode_1w(&mut self, runs: &[u32]) -> Result<Bitmap, CoreError> {
        const STEP: usize = 8;
        // The first haplotypes in their order.
        let mut count = 0_usize;
        let (chunks, rest) = self.perm.as_chunks::<STEP>();
        let is_first = |col: u32| col < self.universe;
        for &chunk in chunks {
            let to = self.ones_scratch.get_mut(count..);
            if let Some(to) = to.and_then(<[u32]>::first_chunk_mut::<STEP>) {
                count += split(chunk, &mut [0; STEP], to, is_first);
            }
        }
        for &col in rest.iter().filter(|col| is_first(**col)) {
            if let Some(slot) = self.ones_scratch.get_mut(count) {
                *slot = col;
            }
            count += 1;
        }
        let mut car_words = vec![0_u64; self.subject_words()];
        let mut left = self.ones_scratch.get(..count).unwrap_or_default();
        for (&len, bit) in runs.iter().zip([false, true].into_iter().cycle()) {
            let run = usize::try_from(len).ok();
            let (run, later) = run
                .and_then(|len| left.split_at_checked(len))
                .ok_or_else(|| codec_err("PBWT runs exceed universe"))?;
            left = later;
            if bit {
                for &subject in run {
                    set_word_bit(&mut car_words, subject);
                }
            }
        }
        if !left.is_empty() {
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

/// Members of `carriers` whose rank has its bit set in `raw`.
fn select_ranks(carriers: &Bitmap, raw: &[u8]) -> Bitmap {
    let ids = carriers.to_vec();
    let mut selected = vec![0_u16; ids.len()];
    let mut count = 0_usize;
    for (byte, ids) in raw.iter().zip(ids.chunks(8)) {
        for (rank, &id) in (0..8).zip(ids) {
            // Not branching on the bit, which follows no pattern.
            if let Some(slot) = selected.get_mut(count) {
                *slot = u16::try_from(id).unwrap_or(u16::MAX);
            }
            count += usize::from((byte >> rank) & 1);
        }
    }
    selected.truncate(count);
    bitmap_from_u16s(&selected)
}

/// `None` stands for all carriers.
pub(super) fn read_subset_plane(
    cur: &mut WireCursor<'_>,
    carriers: &Bitmap,
    bound: u32,
    name: &str,
) -> Result<Option<Bitmap>, CoreError> {
    match cur.read_u8()? {
        SUBSET_EMPTY => Ok(Some(Bitmap::new())),
        SUBSET_FULL => Ok(None),
        SUBSET_DEFICIT => {
            let deficit = read_subject_bitmap(cur, bound)?;
            if deficit.is_empty() || !is_subset_plane(&deficit, carriers) {
                return Err(codec_err(format!(
                    "{name} deficit plane is invalid or not a subset of its carriers"
                )));
            }
            Ok(Some(carriers.andnot(&deficit)))
        }
        SUBSET_DIRECT => {
            let direct = read_subject_bitmap(cur, bound)?;
            if direct.is_empty() || !is_subset_plane(&direct, carriers) {
                return Err(codec_err(format!(
                    "{name} plane is invalid or not a subset of its carriers"
                )));
            }
            Ok(Some(direct))
        }
        SUBSET_RANK_BITS => decode_rank_bits_subset(cur, carriers, name).map(Some),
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
    let bm = select_ranks(carriers, raw);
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
                let (mut bits, mut count) = (0_u64, 0);
                for _ in 0..len {
                    state = state
                        .wrapping_mul(6_364_136_223_846_793_005)
                        .wrapping_add(1);
                    let bit = (state >> 33).is_multiple_of(sparse);
                    let take = !(state >> 21).is_multiple_of(3);
                    if count == 63 || (state >> 40).is_multiple_of(20) {
                        counter.push(std::mem::take(&mut bits), std::mem::take(&mut count));
                    }
                    if !take {
                        continue;
                    }
                    bits |= u64::from(bit) << count;
                    count += 1;
                    if bit != cur {
                        want.push(0);
                        cur = bit;
                    }
                    *want.last_mut().unwrap() += 1;
                }
                counter.push(bits, count);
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
