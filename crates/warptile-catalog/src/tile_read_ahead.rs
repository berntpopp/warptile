//! Reads ahead in packed objects for passes over many windows.
//!
//! Each window asks for its own small piece. A pass over a genome would thus send a request for each
//! of its 41,000 windows, although their pieces lie side by side. If somebody asks for one
//! piece after the other, the next request fetches a block, which grows while the pass goes on.
//! Whoever asks for a single locus or a few windows never causes this.

use std::collections::VecDeque;
use std::ops::Range;
use std::sync::{Arc, Mutex, OnceLock};

use bytes::Bytes;

use crate::packed::stated_length;

/// Pieces in a row before the first block.
const STEPS_BEFORE: u32 = 3;
const FIRST_BLOCK_BYTES: u64 = 256 << 10;
const MAX_BLOCK_BYTES: u64 = 4 << 20;
/// Pieces are in a row if they are at most this far apart, or twice their size.
const NEAR_BYTES: u64 = 64 << 10;
/// Blocks and rows remembered per thread that may ask.
const BLOCKS_PER_THREAD: usize = 2;
const ROWS_PER_THREAD: usize = 4;

/// A part of an object that is read once, for all who want something in it.
#[derive(Debug)]
pub(crate) struct Block {
    object: String,
    pub(crate) range: Range<u64>,
    /// `None` inside if it cannot be read; then the pieces are requested one by one.
    bytes: OnceLock<Option<Bytes>>,
}

impl Block {
    fn has(&self, object: &str, wanted: &Range<u64>) -> bool {
        self.object == object && self.range.start <= wanted.start && wanted.end <= self.range.end
    }

    /// Copies `ranges` from the block, which `read` fetches if nobody has yet. Copies, because a
    /// cached piece must not keep the whole block in memory.
    pub(crate) fn pieces(
        &self,
        ranges: &[Range<u64>],
        read: impl FnOnce() -> Option<Bytes>,
    ) -> Option<Vec<Bytes>> {
        let bytes = self.bytes.get_or_init(read).as_ref()?;
        let piece = |range: &Range<u64>| {
            let at = |n: u64| usize::try_from(n.checked_sub(self.range.start)?).ok();
            let piece = bytes.get(at(range.start)?..at(range.end)?)?;
            Some(Bytes::copy_from_slice(piece))
        };
        ranges.iter().map(piece).collect()
    }
}

/// Requests for one piece after the other.
#[derive(Debug)]
struct Row {
    object: String,
    /// End of the last piece.
    end: u64,
    steps: u32,
    next_block: u64,
}

#[derive(Debug, Default)]
struct State {
    /// The latest is the last.
    rows: VecDeque<Row>,
    blocks: VecDeque<Arc<Block>>,
}

/// Notices passes over neighbouring pieces, and keeps the blocks read for them.
#[derive(Debug)]
pub(crate) struct ReadAhead {
    state: Mutex<State>,
    /// Bound of all kept blocks together.
    pub(crate) max_bytes: u64,
}

impl Default for ReadAhead {
    fn default() -> Self {
        Self {
            state: Mutex::default(),
            max_bytes: u64::MAX,
        }
    }
}

/// Moves the item for which `is_it` holds to the end.
fn latest<T>(items: &mut VecDeque<T>, is_it: impl FnMut(&T) -> bool) -> Option<&mut T> {
    let at = items.iter().rposition(is_it)?;
    let item = items.remove(at)?;
    items.push_back(item);
    items.back_mut()
}

fn keep_latest<T>(items: &mut VecDeque<T>, per_thread: usize) {
    let most = rayon::current_num_threads()
        .max(4)
        .saturating_mul(per_thread);
    while items.len() > most {
        items.pop_front();
    }
}

fn total_bytes(blocks: &VecDeque<Arc<Block>>) -> u64 {
    let lengths = blocks.iter().map(|b| b.range.end - b.range.start);
    lengths.fold(0, u64::saturating_add)
}

impl ReadAhead {
    /// A block that has `wanted` of `object`.
    pub(crate) fn block_with(&self, object: &str, wanted: &Range<u64>) -> Option<Arc<Block>> {
        let mut state = self.state.lock().ok()?;
        latest(&mut state.blocks, |block| block.has(object, wanted)).map(|block| Arc::clone(block))
    }

    /// The block that has the piece `wanted` of `object`, or should be read now because of the pieces
    /// before. `None` if `wanted` is to be read alone.
    pub(crate) fn block_for(&self, object: &str, wanted: &Range<u64>) -> Option<Arc<Block>> {
        let length = stated_length(object).filter(|length| wanted.end <= *length)?;
        let size = wanted.end.checked_sub(wanted.start)?;
        let near = NEAR_BYTES.max(size.saturating_mul(2)).min(MAX_BLOCK_BYTES);
        let mut state = self.state.lock().ok()?;
        let row = latest(&mut state.rows, |row| {
            // Threads that share a pass may ask in a slightly different order.
            row.object == object
                && wanted.start <= row.end.saturating_add(near)
                && row.end <= wanted.end.saturating_add(near)
        });
        let ahead = if let Some(row) = row {
            if wanted.end > row.end {
                row.end = wanted.end;
                row.steps = row.steps.saturating_add(1);
            }
            (row.steps >= STEPS_BEFORE).then_some(row.next_block)
        } else {
            state.rows.push_back(Row {
                object: object.to_owned(),
                end: wanted.end,
                steps: 0,
                next_block: FIRST_BLOCK_BYTES,
            });
            keep_latest(&mut state.rows, ROWS_PER_THREAD);
            None
        };
        if let Some(block) = latest(&mut state.blocks, |block| block.has(object, wanted)) {
            return Some(Arc::clone(block));
        }
        let ahead = ahead.map(|ahead| ahead.min(self.max_bytes));
        let ahead = ahead.filter(|ahead| size.saturating_mul(2) <= *ahead)?;
        if let Some(row) = state.rows.back_mut() {
            row.next_block = ahead.saturating_mul(2).min(MAX_BLOCK_BYTES);
        }
        let block = Arc::new(Block {
            object: object.to_owned(),
            range: wanted.start..wanted.start.saturating_add(ahead).min(length),
            bytes: OnceLock::new(),
        });
        state.blocks.push_back(Arc::clone(&block));
        keep_latest(&mut state.blocks, BLOCKS_PER_THREAD);
        while total_bytes(&state.blocks) > self.max_bytes {
            state.blocks.pop_front();
        }
        Some(block)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    const OBJECT: &str = "data/tiles/s0_000100000000_ab.wtls";

    #[test]
    fn only_a_pass_over_neighbours_reads_ahead() {
        let ahead = ReadAhead::default();
        // The same piece again.
        for _ in 0..9 {
            assert!(ahead.block_for(OBJECT, &(0..100)).is_none());
        }
        assert!(ahead.block_with(OBJECT, &(0..100)).is_none());
        // Loci far from each other.
        for n in 1..50 {
            let start = n * 1_900_000;
            assert!(ahead.block_for(OBJECT, &(start..start + 900)).is_none());
        }
        // An object without a length in its name.
        for n in 0..9 {
            assert!(ahead.block_for("a.wtl", &(n..n + 1)).is_none());
        }
    }

    #[test]
    fn a_pass_gets_every_piece_with_few_requests() {
        let ahead = ReadAhead::default();
        let whole: Vec<u8> = (0..100_000_000_u32).map(|n| (n % 251) as u8).collect();
        let whole = Bytes::from(whole);
        let slice = |r: &Range<u64>| {
            whole.slice(usize::try_from(r.start).unwrap()..usize::try_from(r.end).unwrap())
        };
        let mut requests = 0_u32;
        let mut start = 0;
        while start + 3_000 <= 100_000_000 {
            let wanted = [start..start + 1_000, start + 1_000..start + 2_500];
            let all = start..start + 2_500;
            let found = if let Some(block) = ahead.block_for(OBJECT, &all) {
                let found = block.pieces(&wanted, || {
                    requests += 1;
                    Some(slice(&block.range))
                });
                found.unwrap()
            } else {
                requests += 1;
                wanted.iter().map(slice).collect()
            };
            let expected: Vec<Bytes> = wanted.iter().map(slice).collect();
            assert_eq!(found, expected);
            start += 3_000;
        }
        assert!(requests < 40, "{requests}");
    }

    #[test]
    fn blocks_stay_within_their_bound() {
        for max_bytes in [0, 100_000, 5_000_000] {
            let ahead = ReadAhead {
                max_bytes,
                ..ReadAhead::default()
            };
            let mut blocks = 0;
            for n in 0..30_000 {
                let start = n * 3_000;
                let found = ahead.block_for(OBJECT, &(start..start + 2_500));
                blocks += u32::from(found.is_some());
                let kept = total_bytes(&ahead.state.lock().unwrap().blocks);
                assert!(kept <= max_bytes, "{kept} of {max_bytes}");
            }
            assert_eq!(blocks > 29_000, max_bytes > 0, "{blocks} for {max_bytes}");
        }
    }

    #[test]
    fn a_block_that_cannot_be_read_gives_nothing() {
        let block = Block {
            object: OBJECT.to_owned(),
            range: 10..20,
            bytes: OnceLock::new(),
        };
        let piece = [12..14, 15..16];
        assert_eq!(block.pieces(&piece, || None), None);
        let short = Block {
            bytes: OnceLock::new(),
            object: OBJECT.to_owned(),
            range: 10..20,
        };
        let read = || Some(Bytes::from_static(b"abc"));
        assert_eq!(short.pieces(&piece, read), None);
    }
}
