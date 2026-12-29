//! `WSD2` wire form of [`SpanningDeletionPlane`]: every change of the plane as a difference from
//! a similar earlier change.
//!
//! The carriers of a deletion switch on at its start and off at its end, so most changes repeat
//! an earlier one or differ from it by a few subjects. Checkpoints are not stored; the reader
//! derives them from the changes.

use std::collections::VecDeque;

use crate::RoaringBitmap as Bitmap;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, STRIPE_WIDTH, WINDOW_SIZE_BP};

use super::spanning::SpanningDeletionPlane;
use super::timeline::{
    PlaneTransition, SUBBLOCK_SIZE_BP, SUBBLOCKS_PER_WINDOW, empty_planes, xor_planes,
};
use crate::bit_io::{BitReader, BitWriter, subject_set_cost};
use crate::wire_ext::{codec_err, read_varint_u32, write_tag};

pub(super) const SD2_TAG: [u8; 4] = *b"WSD2";
/// Number of earlier sets that a set may refer to.
const HISTORY: usize = 64;

/// The most recent sets, newest first.
#[derive(Default)]
struct History(VecDeque<Bitmap>);

impl History {
    fn push(&mut self, set: Bitmap) {
        self.0.truncate(HISTORY - 1);
        self.0.push_front(set);
    }

    /// Returns the rank and difference of the set that makes `set` cheapest, if any helps.
    fn best(&self, set: &Bitmap, universe: u32) -> Option<(u32, Bitmap)> {
        let card = set.cardinality();
        let mut best_cost = subject_set_cost(card, universe);
        let mut best = None;
        for (rank, old) in (0_u32..).zip(&self.0) {
            let overhead = 2 * u64::from((rank + 1).ilog2()) + 1;
            // The difference has at least as many subjects as the cardinalities differ.
            let floor = card.abs_diff(old.cardinality());
            if overhead + subject_set_cost(floor, universe).min(floor) >= best_cost {
                continue;
            }
            let diff = set.xor_cardinality(old);
            let cost = overhead + subject_set_cost(diff, universe);
            if cost < best_cost {
                best_cost = cost;
                best = Some((rank, old));
                if diff == 0 {
                    break;
                }
            }
        }
        best.map(|(rank, old)| (rank, set.xor(old)))
    }
}

/// Lists the offsets at which the plane changes, with the subjects that change.
fn changes(plane: &SpanningDeletionPlane) -> Vec<(u32, [Bitmap; 2])> {
    let mut out = Vec::new();
    let mut state = empty_planes();
    let mut start = 0_u32;
    for (checkpoint, transitions) in plane.checkpoints.iter().zip(&plane.transitions) {
        let [het, hom] = checkpoint;
        let [old_het, old_hom] = &state;
        let step = [het.xor(old_het), hom.xor(old_hom)];
        if step.iter().any(|d| !d.is_empty()) {
            out.push((start, step));
        }
        state.clone_from(checkpoint);
        for t in transitions {
            xor_planes(&mut state, &t.delta);
            out.push((u32::from(t.offset), t.delta.clone()));
        }
        start += SUBBLOCK_SIZE_BP;
    }
    out
}

/// Encodes a plane that is not empty.
pub(super) fn encode(plane: &SpanningDeletionPlane) -> Result<Vec<u8>, CoreError> {
    let changes = changes(plane);
    let universe = changes
        .iter()
        .flat_map(|(_, step)| step)
        .filter_map(Bitmap::maximum)
        .max()
        .map_or(0, |max| max + 1);
    let mut w = WireWriter::new();
    write_tag(&mut w, SD2_TAG);
    w.write_varint_u64(u64::from(universe));
    let count = u32::try_from(changes.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "spanning-deletion change count",
    })?;
    w.write_varint_u64(u64::from(count));
    let mut bits = BitWriter::new();
    let mut history = History::default();
    let mut next = 0_u32;
    for (offset, step) in changes {
        bits.exp_golomb(offset - next);
        next = offset + 1;
        for set in step {
            bits.flag(!set.is_empty());
            if set.is_empty() {
                continue;
            }
            if let Some((rank, diff)) = history.best(&set, universe) {
                bits.exp_golomb(rank + 1);
                bits.subject_set(&diff, universe);
            } else {
                bits.exp_golomb(0);
                bits.subject_set(&set, universe);
            }
            history.push(set);
        }
    }
    w.write_raw(&bits.finish());
    Ok(w.into_bytes())
}

/// Decodes the bytes behind the tag.
pub(super) fn decode(cur: &mut WireCursor<'_>) -> Result<SpanningDeletionPlane, CoreError> {
    let universe = read_varint_u32(cur, "spanning-deletion universe")?;
    let count = read_varint_u32(cur, "spanning-deletion change count")?;
    if universe == 0 || universe > STRIPE_WIDTH || count == 0 || count > WINDOW_SIZE_BP {
        return Err(codec_err("spanning-deletion plane header out of range"));
    }
    let mut bits = BitReader::new(cur.read_slice(cur.remaining())?);
    let mut ids = Vec::new();
    let mut history = History::default();
    let mut state = empty_planes();
    let mut checkpoints: Vec<[Bitmap; 2]> = Vec::with_capacity(SUBBLOCKS_PER_WINDOW);
    let mut transitions: Vec<Vec<PlaneTransition>> = Vec::with_capacity(SUBBLOCKS_PER_WINDOW);
    let mut next = 0_u32;
    // First offset behind the open sub-block.
    let mut block_end = 0_u32;
    for _ in 0..count {
        let offset = next.saturating_add(bits.exp_golomb()?);
        let offset16 = u16::try_from(offset)
            .map_err(|_| codec_err("spanning-deletion change outside the window"))?;
        next = offset + 1;
        // Sub-blocks that begin before this change start with the state before it.
        while block_end < offset {
            checkpoints.push(state.clone());
            transitions.push(Vec::new());
            block_end += SUBBLOCK_SIZE_BP;
        }
        let mut delta = empty_planes();
        for plane in &mut delta {
            if bits.flag()? {
                *plane = read_set(&mut bits, &mut history, universe, &mut ids)?;
            }
        }
        if delta.iter().all(Bitmap::is_empty) {
            return Err(codec_err("spanning-deletion change without subjects"));
        }
        xor_planes(&mut state, &delta);
        let [het, hom] = &state;
        if het.intersect(hom) {
            return Err(codec_err("star_het and star_hom states overlap"));
        }
        if block_end == offset {
            checkpoints.push(state.clone());
            transitions.push(Vec::new());
            block_end += SUBBLOCK_SIZE_BP;
        } else if let Some(block) = transitions.last_mut() {
            block.push(PlaneTransition {
                offset: offset16,
                delta,
            });
        }
    }
    bits.finish()?;
    checkpoints.resize(SUBBLOCKS_PER_WINDOW, state);
    transitions.resize(SUBBLOCKS_PER_WINDOW, Vec::new());
    Ok(SpanningDeletionPlane {
        checkpoints,
        transitions,
    })
}

fn read_set(
    bits: &mut BitReader<'_>,
    history: &mut History,
    universe: u32,
    ids: &mut Vec<u32>,
) -> Result<Bitmap, CoreError> {
    let reference = bits.exp_golomb()?;
    let mut set = bits.subject_set(universe, ids)?;
    if let Some(rank) = reference.checked_sub(1) {
        let old = usize::try_from(rank).ok().and_then(|r| history.0.get(r));
        let old = old.ok_or_else(|| codec_err("reference to an unknown subject set"))?;
        if set.is_empty() {
            set.clone_from(old);
        } else {
            set.xor_inplace(old);
        }
    }
    if set.is_empty() {
        return Err(codec_err("empty subject set in a spanning-deletion change"));
    }
    history.push(set.clone());
    Ok(set)
}
