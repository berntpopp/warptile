//! Bit-packed body of a callability sub-block, an alternative to `Zstd` in `WBS5`.
//!
//! A cohort has a different set of subjects without a call at every site. The timeline stores the
//! change from site to site, which holds the subjects of both sites. Here each state is either
//! written as it is or as its difference from one of the latest states, whichever is smaller.

use std::collections::VecDeque;

use croaring::Bitmap;
use warptile_core::wire::WireWriter;
use warptile_core::{CoreError, STRIPE_WIDTH};

use super::BsiSubBlock;
use super::timeline::{SUBBLOCK_SIZE_BP, write_compact_subject_set};
use crate::bit_io::{BitReader, BitWriter, subject_set_cost};
use crate::wire_ext::codec_err;

/// Number of earlier states that a state may refer to.
const HISTORY: usize = 8;

/// Subjects as one bit each.
type Words = Vec<u64>;

fn to_words(set: &Bitmap, len: usize) -> Words {
    let mut words = vec![0_u64; len];
    for id in set.iter() {
        if let Some(word) = words.get_mut(usize::try_from(id / 64).unwrap_or(usize::MAX)) {
            *word |= 1 << (id % 64);
        }
    }
    words
}

fn to_set(words: impl Iterator<Item = u64>, ids: &mut Vec<u32>) -> Bitmap {
    ids.clear();
    for (base, mut word) in (0_u32..).step_by(64).zip(words) {
        while word != 0 {
            ids.push(base + word.trailing_zeros());
            word &= word - 1;
        }
    }
    Bitmap::of(ids)
}

fn xor_words(dst: &mut [u64], other: &[u64]) {
    for (a, b) in dst.iter_mut().zip(other) {
        *a ^= b;
    }
}

fn word_count(universe: u32) -> usize {
    usize::try_from(universe.div_ceil(64)).unwrap_or(0)
}

/// The latest states of one plane, newest first.
#[derive(Default)]
struct History(VecDeque<Words>);

impl History {
    fn push(&mut self, state: Words) {
        self.0.truncate(HISTORY - 1);
        self.0.push_front(state);
    }

    fn write(&self, bits: &mut BitWriter, state: &Words, universe: u32, ids: &mut Vec<u32>) {
        let count = |words: &mut dyn Iterator<Item = u64>| -> u64 {
            words.map(|w| u64::from(w.count_ones())).sum()
        };
        let mut best_cost = 1 + subject_set_cost(count(&mut state.iter().copied()), universe);
        let mut best = None;
        for (rank, old) in (1_u32..).zip(&self.0) {
            let diff = count(&mut state.iter().zip(old).map(|(a, b)| a ^ b));
            let cost = 2 * u64::from((rank + 1).ilog2()) + 1 + subject_set_cost(diff, universe);
            if cost < best_cost {
                best_cost = cost;
                best = Some((rank, old));
            }
        }
        let set = if let Some((rank, old)) = best {
            bits.exp_golomb(rank);
            to_set(state.iter().zip(old).map(|(a, b)| a ^ b), ids)
        } else {
            bits.exp_golomb(0);
            to_set(state.iter().copied(), ids)
        };
        bits.subject_set(&set, universe);
    }

    fn read(
        &self,
        bits: &mut BitReader<'_>,
        universe: u32,
        ids: &mut Vec<u32>,
    ) -> Result<Words, CoreError> {
        let rank = usize::try_from(bits.exp_golomb()?).unwrap_or(usize::MAX);
        let set = bits.subject_set(universe, ids)?;
        let mut state = to_words(&set, word_count(universe));
        if let Some(index) = rank.checked_sub(1) {
            let old = self.0.get(index);
            let old = old.ok_or_else(|| codec_err("callability state refers to no earlier one"))?;
            xor_words(&mut state, old);
        }
        Ok(state)
    }
}

/// Packs `block`, which starts at window offset `start`.
pub(super) fn pack(block: &BsiSubBlock, start: u32) -> Vec<u8> {
    let deltas = block.transitions.iter().flat_map(|t| &t.delta);
    let sets = block.stored.iter().chain(deltas);
    let universe = sets
        .filter_map(Bitmap::maximum)
        .max()
        .map_or(0, |max| max + 1);
    let mut bits = BitWriter::new();
    bits.flag(block.covered.is_some());
    if let Some(covered) = &block.covered {
        bits.subject_set(covered, SUBBLOCK_SIZE_BP);
    }
    let [direct_low, direct_high] = block.is_complement;
    bits.flag(direct_low);
    bits.flag(direct_high);
    bits.exp_golomb(universe);
    bits.exp_golomb(u32::try_from(block.transitions.len()).unwrap_or(u32::MAX));

    let mut ids = Vec::new();
    let mut state = block
        .stored
        .each_ref()
        .map(|s| to_words(s, word_count(universe)));
    let mut history = [History::default(), History::default()];
    let mut write = |bits: &mut BitWriter, state: &[Words; 2]| {
        let [low, high] = state;
        let [low_history, high_history] = &mut history;
        high_history.write(bits, high, universe, &mut ids);
        bits.flag(low == high);
        if low != high {
            low_history.write(bits, low, universe, &mut ids);
        }
        low_history.push(low.clone());
        high_history.push(high.clone());
    };
    write(&mut bits, &state);
    let mut previous = start;
    for t in &block.transitions {
        let offset = u32::from(t.offset);
        bits.exp_golomb(offset - previous - 1);
        previous = offset;
        for (plane, delta) in state.iter_mut().zip(&t.delta) {
            xor_words(plane, &to_words(delta, word_count(universe)));
        }
        write(&mut bits, &state);
    }
    bits.finish()
}

/// Turns the output of [`pack`] into the raw body of a `WBS4` sub-block.
pub(super) fn unpack(bytes: &[u8]) -> Result<Vec<u8>, CoreError> {
    let mut bits = BitReader::new(bytes);
    let mut ids = Vec::new();
    let mut out = WireWriter::new();
    let is_partly_covered = bits.flag()?;
    out.write_u8(u8::from(is_partly_covered));
    if is_partly_covered {
        let covered = bits.subject_set(SUBBLOCK_SIZE_BP, &mut ids)?;
        write_compact_subject_set(&mut out, &covered)?;
    }
    out.write_u8(u8::from(bits.flag()?) | (u8::from(bits.flag()?) << 1));
    let universe = bits.exp_golomb()?;
    let count = bits.exp_golomb()?;
    if universe > STRIPE_WIDTH || count >= SUBBLOCK_SIZE_BP {
        return Err(codec_err("packed callability header out of range"));
    }

    let mut read_ids = Vec::new();
    let mut history = [History::default(), History::default()];
    let mut read = |bits: &mut BitReader<'_>| -> Result<[Words; 2], CoreError> {
        let [low_history, high_history] = &mut history;
        let high = high_history.read(bits, universe, &mut read_ids)?;
        let low = if bits.flag()? {
            high.clone()
        } else {
            low_history.read(bits, universe, &mut read_ids)?
        };
        low_history.push(low.clone());
        high_history.push(high.clone());
        Ok([low, high])
    };
    let mut state = read(&mut bits)?;
    for plane in &state {
        write_compact_subject_set(&mut out, &to_set(plane.iter().copied(), &mut ids))?;
    }
    out.write_varint_u64(u64::from(count));
    let mut offset = 0_u32;
    for _ in 0..count {
        let gap = bits.exp_golomb()?;
        offset = offset.saturating_add(gap).saturating_add(1);
        if offset >= SUBBLOCK_SIZE_BP {
            return Err(codec_err("packed callability change outside sub-block"));
        }
        out.write_varint_u64(u64::from(gap) + 1);
        let next = read(&mut bits)?;
        let mask = state.iter().zip(&next).map(|(old, new)| old != new);
        let mask = mask
            .zip([1, 2])
            .map(|(changed, bit)| if changed { bit } else { 0 });
        let mask: u8 = mask.sum();
        if mask == 0 {
            return Err(codec_err("packed callability change without effect"));
        }
        out.write_u8(mask);
        for (old, new) in state.iter().zip(&next).filter(|(old, new)| old != new) {
            let delta = to_set(old.iter().zip(new).map(|(a, b)| a ^ b), &mut ids);
            write_compact_subject_set(&mut out, &delta)?;
        }
        state = next;
    }
    bits.finish()?;
    Ok(out.into_bytes())
}
