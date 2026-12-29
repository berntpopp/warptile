//! `2W` (`2 × universe`, up to `131,072`) phased-haplotype PBWT state and L1d `8 KiB` bitset
//! helpers for [`super::CommonPlaneBlock`].

use crate::RoaringBitmap as Bitmap;
use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use super::Words;
use crate::wire_ext::{codec_err, read_varint_usize, write_len};

pub(super) const STRIPE_WORDS: usize = 1024;
/// Words with a bit for both haplotypes of every subject of a stripe.
const HAPLOTYPE_WORDS: usize = 2 * STRIPE_WORDS;

#[inline]
pub(super) fn set_word_bit(words: &mut [u64], bit_idx: u32) {
    let w = usize::try_from(bit_idx / 64).unwrap_or(0);
    let s = bit_idx % 64;
    if let Some(slot) = words.get_mut(w) {
        *slot |= 1_u64 << s;
    }
}

#[inline]
pub(super) fn get_word_bit(words: &[u64], bit_idx: u32) -> bool {
    let w = usize::try_from(bit_idx / 64).unwrap_or(0);
    let s = bit_idx % 64;
    words.get(w).is_some_and(|&word| ((word >> s) & 1) == 1)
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

/// Copies the values of `from` whose bit in `mask` is not set to `zeros` and the others to `ones`, and
/// returns how many belong to `ones`. What is behind the last of each part is overwritten too.
///
/// Neighbours mostly have the same allele. Where they do not, the values follow no pattern, so that
/// this does not branch on them.
#[inline(always)]
#[allow(
    clippy::inline_always,
    reason = "a call would take longer than the work"
)]
fn split<const N: usize>(
    from: &[u32; N],
    zeros: &mut [u32; N],
    ones: &mut [u32; N],
    mask: u64,
) -> usize {
    let count = usize::try_from(mask.count_ones()).unwrap_or(0);
    if count == 0 {
        *zeros = *from;
        return count;
    }
    if count == N {
        *ones = *from;
        return count;
    }
    let (mut zero, mut one) = (0_usize, 0_usize);
    for (at, &col) in from.iter().enumerate() {
        let bit = usize::from((mask >> at) & 1 == 1);
        if let Some(slot) = ones.get_mut(one % N) {
            *slot = col;
        }
        if let Some(slot) = zeros.get_mut(zero % N) {
            *slot = col;
        }
        one = one.wrapping_add(bit);
        zero = zero.wrapping_add(1 - bit);
    }
    count
}

/// A bit for each of `cols` for which `is_one` holds.
#[inline(always)]
#[allow(
    clippy::inline_always,
    reason = "a call would take longer than the work"
)]
fn mask_of(cols: &[u32], is_one: impl Fn(u32) -> bool) -> u64 {
    let cols = cols.iter().zip(0_u32..);
    cols.fold(0, |mask, (&col, at)| mask | u64::from(is_one(col)) << at)
}

#[inline]
fn is_one(bits: &[u64; HAPLOTYPE_WORDS], col: u32) -> bool {
    let word = usize::try_from(col / 64).unwrap_or(0) % HAPLOTYPE_WORDS;
    bits.get(word)
        .is_some_and(|word| (word >> (col % 64)) & 1 == 1)
}

/// Copies the first `len` values and returns what follows in both slices, `None` if one is too short.
/// Steps of fixed size are faster than a copy of the length of a run: what they write too much is
/// overwritten by the next run.
#[inline]
fn copy_run<'f, 't>(
    from: &'f [u32],
    to: &'t mut [u32],
    len: usize,
) -> Option<(&'f [u32], &'t mut [u32])> {
    const STEP: usize = 16;
    let steps = len.checked_next_multiple_of(STEP)?;
    if let (Some(from), Some(to)) = (from.get(..steps), to.get_mut(..steps)) {
        let to = to.as_chunks_mut::<STEP>().0;
        for (from, to) in from.as_chunks::<STEP>().0.iter().zip(to) {
            *to = *from;
        }
    } else {
        to.get_mut(..len)?.copy_from_slice(from.get(..len)?);
    }
    Some((from.get(len..)?, to.get_mut(len..)?))
}

/// The bits of `all` that belong to first haplotypes, moved together, and their number. The values
/// follow no pattern, so that this does not branch on them.
#[inline]
fn of_first(cols: &[u32], all: u64, universe: u32) -> (u64, u32) {
    let (mut of_first, mut count) = (0_u64, 0_u32);
    for (at, &col) in (0_u32..).zip(cols) {
        let is_first = u32::from(col < universe);
        of_first |= ((all >> at) & u64::from(is_first)) << count;
        count += is_first;
    }
    (of_first, count)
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
        self.load_site(carriers, hom_alt);
        self.move_with_runs::<true>()
    }

    /// Runs of the haplotypes that carry the allele, which are the first ones of `first` and `hom_alt`
    /// and the second ones of the other `carriers` and `hom_alt`. Advances the permutation.
    pub(super) fn haplotype_runs_and_advance(
        &mut self,
        carriers: &Bitmap,
        hom_alt: &Bitmap,
        first: &Bitmap,
    ) -> Vec<u32> {
        let mut only_first = vec![0_u64; self.subject_words()];
        first.word_range_to_bitset(0, &mut only_first);
        self.load_site(hom_alt, carriers);
        let (ones, twos) = self.planes_mut();
        for ((one, two), first) in ones.iter_mut().zip(twos).zip(&only_first) {
            *one |= first;
            *two &= !first;
        }
        self.move_with_runs::<false>().1
    }

    /// [`Self::move_carriers`] with the runs of all haplotypes, and those of the first ones if
    /// `FIRST`. One pass reads the permutation from memory only once.
    fn move_with_runs<const FIRST: bool>(&mut self) -> (Vec<u32>, Vec<u32>) {
        const STEP: usize = 32;
        let mut runs_1w = RunCounter::new(if FIRST { 64 } else { 0 });
        let mut runs_2w = RunCounter::new(128);
        let universe = self.universe;
        let Some(bits) = self.bits.first_chunk::<HAPLOTYPE_WORDS>() else {
            return (Vec::new(), Vec::new());
        };
        let (mut read, mut zeros, mut ones) = (0_usize, 0_usize, 0_usize);
        while let Some(&from) = self.perm.get(read..).and_then(<[u32]>::first_chunk::<STEP>) {
            // As in `move_carriers`, nothing is overwritten before it is read.
            let to = self.perm.get_mut(zeros..);
            let to = to.and_then(<[u32]>::first_chunk_mut::<STEP>);
            let tail = self.ones_scratch.get_mut(ones..);
            let tail = tail.and_then(<[u32]>::first_chunk_mut::<STEP>);
            let (Some(to), Some(tail)) = (to, tail) else {
                break;
            };
            let all = mask_of(&from, |col| is_one(bits, col));
            let more = split(&from, to, tail, all);
            runs_2w.push(all, 32);
            if FIRST {
                let (of_first, count) = of_first(&from, all, universe);
                runs_1w.push(of_first, count);
            }
            read += STEP;
            ones += more;
            zeros += STEP - more;
        }
        while let Some(&col) = self.perm.get(read) {
            let bit = is_one(bits, col);
            if let Some(dst) = self.ones_scratch.get_mut(ones) {
                *dst = col;
            }
            if let Some(dst) = self.perm.get_mut(zeros) {
                *dst = col;
            }
            runs_2w.push(u64::from(bit), 1);
            if FIRST && col < universe {
                runs_1w.push(u64::from(bit), 1);
            }
            read += 1;
            ones += usize::from(bit);
            zeros += usize::from(!bit);
        }
        self.append_ones(zeros, ones);
        (runs_1w.finish(), runs_2w.finish())
    }

    fn append_ones(&mut self, zeros: usize, ones: usize) {
        if let (Some(tail), Some(ones)) =
            (self.perm.get_mut(zeros..), self.ones_scratch.get(..ones))
        {
            tail.copy_from_slice(ones);
        }
    }

    pub(super) fn advance(&mut self, carriers: &Bitmap, hom_alt: &Bitmap) {
        self.load_site(carriers, hom_alt);
        self.move_carriers();
    }

    /// [`Self::advance`] for sets with one bit per subject.
    pub(super) fn advance_words(&mut self, carriers: &[u64], hom_alt: &[u64]) {
        let (first, second) = self.planes_mut();
        for (to, from) in [(first, carriers), (second, hom_alt)] {
            for (to, from) in to.iter_mut().zip(from) {
                *to = *from;
            }
        }
        self.move_carriers();
    }

    /// Moves the haplotypes without the allele before those with it, by the bits of the site.
    fn move_carriers(&mut self) {
        const STEP: usize = 8;
        let Some(bits) = self.bits.first_chunk::<HAPLOTYPE_WORDS>() else {
            return;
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
            let more = split(&from, to, tail, mask_of(&from, |col| is_one(bits, col)));
            read += STEP;
            ones += more;
            zeros += STEP - more;
        }
        while let Some(&col) = self.perm.get(read) {
            let bit = is_one(bits, col);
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
        self.append_ones(zeros, ones);
    }

    /// Decodes `(carriers, hom_alt)` from the alternating runs of a site and advances the
    /// permutation past that site, so [`Self::advance`] must not be called for it.
    pub(super) fn decode_2w_and_advance(
        &mut self,
        runs: &[u32],
    ) -> Result<(Words, Words), CoreError> {
        let (carriers, hom_alt) = self.decode_planes_and_advance(runs, false)?;
        if hom_alt.iter().zip(&carriers).any(|(&h, &c)| (h & !c) != 0) {
            return Err(codec_err(
                "HOM_ALT haplotype plane in 2W PBWT is not a subset of carriers",
            ));
        }
        Ok((carriers, hom_alt))
    }

    /// Decodes the subjects whose first and whose second haplotypes are in the runs, and advances the
    /// permutation past the site, unless `is_last` tells that no other follows.
    pub(super) fn decode_planes_and_advance(
        &mut self,
        runs: &[u32],
        is_last: bool,
    ) -> Result<(Words, Words), CoreError> {
        let exceeded = || codec_err("2W PBWT runs exceed haplotype universe");
        // Those without the allele come first, so their number tells where the others go.
        let without = runs.iter().step_by(2).try_fold(0_usize, |sum, &len| {
            sum.checked_add(usize::try_from(len).ok()?)
        });
        let without = without.ok_or_else(exceeded)?;
        let next = self.ones_scratch.split_at_mut_checked(without);
        let (mut zeros, mut ones) = next.ok_or_else(exceeded)?;
        let mut left = self.perm.as_slice();
        for pair in runs.chunks(2) {
            let mut lens = pair.iter().map(|len| usize::try_from(*len).ok());
            let zero = lens.next().flatten().ok_or_else(exceeded)?;
            if is_last {
                left = left.get(zero..).ok_or_else(exceeded)?;
            } else {
                (left, zeros) = copy_run(left, zeros, zero).ok_or_else(exceeded)?;
            }
            if let Some(one) = lens.next() {
                let one = one.ok_or_else(exceeded)?;
                (left, ones) = copy_run(left, ones, one).ok_or_else(exceeded)?;
            }
        }
        if !left.is_empty() {
            return Err(codec_err("2W PBWT runs do not cover haplotype universe"));
        }
        self.bits.fill(0);
        if let Some(bits) = self.bits.first_chunk_mut::<HAPLOTYPE_WORDS>() {
            for &col in self.ones_scratch.get(without..).unwrap_or_default() {
                let word = usize::try_from(col / 64).unwrap_or(0) % HAPLOTYPE_WORDS;
                if let Some(word) = bits.get_mut(word) {
                    *word |= 1 << (col % 64);
                }
            }
        }
        std::mem::swap(&mut self.perm, &mut self.ones_scratch);
        let (first, second) = self.planes_mut();
        Ok((Words::from(&*first), Words::from(&*second)))
    }

    pub(super) fn decode_1w(&mut self, runs: &[u32]) -> Result<Words, CoreError> {
        const STEP: usize = 8;
        // The first haplotypes in their order.
        let mut count = 0_usize;
        let (chunks, rest) = self.perm.as_chunks::<STEP>();
        let is_first = |col: u32| col < self.universe;
        for &chunk in chunks {
            let to = self.ones_scratch.get_mut(count..);
            if let Some(to) = to.and_then(<[u32]>::first_chunk_mut::<STEP>) {
                count += split(&chunk, &mut [0; STEP], to, mask_of(&chunk, is_first));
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
        Ok(car_words.into())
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
    let (mut total, mut len, mut shift) = (0_u32, 0_u32, 0_u32);
    for &byte in cur.read_slice(cur.remaining())? {
        let bits = u32::from(byte & 0x7f);
        // A length has at most 18 bits.
        if shift > 14 {
            return Err(codec_err("PBWT run length exceeds span"));
        }
        len |= bits << shift;
        if byte >= 0x80 {
            shift += 7;
            continue;
        }
        if len == 0 && !runs.is_empty() {
            return Err(codec_err("non-canonical empty PBWT run"));
        }
        total += len;
        if total > span {
            return Err(codec_err("PBWT runs exceed span"));
        }
        runs.push(len);
        (len, shift) = (0, 0);
    }
    if runs.len() != explicit || shift > 0 {
        return Err(codec_err("PBWT payload does not have the stated runs"));
    }
    let last = span - total;
    if count > 1 && last == 0 {
        return Err(codec_err("non-canonical empty trailing PBWT run"));
    }
    runs.push(last);
    Ok((inline_hom_alt, runs))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::bitmap_from_words;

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
            let planes = (bitmap_from_words(&planes.0), bitmap_from_words(&planes.1));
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
