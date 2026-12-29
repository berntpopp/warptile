//! Forward-streaming cursors over `4 kb`-checkpointed callability and spanning-deletion planes.
//!
//! Instead of cloning a `4 kb` Roaring checkpoint and replaying all preceding `XOR` deltas on
//! every locus, a cursor keeps the live planes as dense words and applies each `XOR` delta at most
//! once during monotonic window scans. Non-monotonic jumps reset to the target sub-block's
//! checkpoint. Buffers are only as wide as the highest subject they hold.

use std::sync::Arc;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::SpanningDeletionPlane;
use warptile_core::{CallabilityBand, CoreError, WindowId};

use crate::bitset::{STRIPE_WORDS, StripeBitset};
use crate::callability::{
    CallabilityPlane, SUBBLOCK_BP, SUBBLOCK_BP_U16, SUBBLOCKS_PER_WINDOW, window_offset_of,
};
use crate::wirefmt::check_local_bitmap;

const _: () = assert!(SUBBLOCK_BP == 4096);
/// Cardinality up to which toggling bits one by one beats a word-range transfer.
const SPARSE_LIMIT: u64 = 64;

#[derive(Debug)]
struct PolarSlice {
    is_complement: bool,
    stored: Option<Bitmap>,
}

#[derive(Debug)]
enum DeltaPlane {
    Empty,
    Sparse { start: usize, len: usize },
    Dense(Bitmap),
}

impl DeltaPlane {
    fn from_bitmap(bmp: &Bitmap, sparse_ids: &mut Vec<u16>) -> Self {
        let card = bmp.cardinality();
        if card == 0 {
            return Self::Empty;
        }
        if card <= SPARSE_LIMIT {
            let start = sparse_ids.len();
            sparse_ids.extend(bmp.iter().filter_map(|id| u16::try_from(id).ok()));
            let len = sparse_ids.len().saturating_sub(start);
            return if len == 0 {
                Self::Empty
            } else {
                Self::Sparse { start, len }
            };
        }
        Self::Dense(bmp.clone())
    }
}

#[derive(Debug)]
struct CursorDelta {
    offset_in_block: u16,
    slice0: DeltaPlane,
    slice1: DeltaPlane,
}

#[derive(Debug)]
struct CursorSubBlock {
    slice0: PolarSlice,
    slice1: PolarSlice,
    deltas: Vec<CursorDelta>,
    sparse_ids: Vec<u16>,
    covered: Option<Bitmap>,
}

impl CursorSubBlock {
    fn is_covered(&self, offset_in_block: u16) -> bool {
        self.covered
            .as_ref()
            .is_none_or(|c| c.contains(u32::from(offset_in_block)))
    }
}

fn words_for(bitmap: &Bitmap) -> usize {
    bitmap
        .maximum()
        .and_then(|m| usize::try_from(m / 64).ok())
        .map_or(0, |w| w.saturating_add(1).min(STRIPE_WORDS))
}

/// Toggles every subject of `delta` in `dst` (`scratch` has the same length as `dst`).
fn xor_words(dst: &mut [u64], delta: &Bitmap, scratch: &mut [u64]) {
    if delta.cardinality() <= SPARSE_LIMIT {
        for raw in delta.iter() {
            if let Some(w) = usize::try_from(raw / 64).ok().and_then(|i| dst.get_mut(i)) {
                *w ^= 1_u64 << (raw % 64);
            }
        }
        return;
    }
    delta.word_range_to_bitset(0, scratch);
    for (w, x) in dst.iter_mut().zip(scratch.iter()) {
        *w ^= *x;
    }
}

fn xor_delta(dst: &mut [u64], delta: &DeltaPlane, sparse_ids: &[u16], scratch: &mut [u64]) {
    match delta {
        DeltaPlane::Empty => {}
        DeltaPlane::Sparse { start, len } => {
            if let Some(ids) = start
                .checked_add(*len)
                .and_then(|end| sparse_ids.get(*start..end))
            {
                for &raw in ids {
                    if let Some(w) = dst.get_mut(usize::from(raw >> 6)) {
                        *w ^= 1_u64 << (raw & 63);
                    }
                }
            }
        }
        DeltaPlane::Dense(bmp) => {
            bmp.word_range_to_bitset(0, scratch);
            for (w, x) in dst.iter_mut().zip(scratch.iter()) {
                *w ^= *x;
            }
        }
    }
}

/// Writes `f(slice0, slice1) & active` into `out`, zeroing words beyond the cursor width.
fn fill_masked(out: &mut [u64], cur: &CallabilityForwardCursor, f: impl Fn(u64, u64) -> u64) {
    let width = cur.active.len().min(out.len());
    let (head, tail) = out.split_at_mut(width);
    for (((o, a), x), y) in head.iter_mut().zip(&cur.active).zip(&cur.s0).zip(&cur.s1) {
        *o = f(*x, *y) & a;
    }
    tail.fill(0);
}

fn build_cursor_blocks(plane: &CallabilityPlane) -> Vec<Option<CursorSubBlock>> {
    let bsi = plane.bsi();
    (0..SUBBLOCKS_PER_WINDOW)
        .map(|index| {
            let view = bsi.sub_block(index)?;
            let slice = |is_direct: bool, stored: &Bitmap| PolarSlice {
                is_complement: !is_direct,
                stored: (!stored.is_empty()).then(|| stored.clone()),
            };
            let ([low_direct, high_direct], [low, high]) = (view.is_direct, view.stored);
            let mut sparse_ids = Vec::new();
            let deltas = view
                .transitions
                .iter()
                .map(|t| {
                    let [d0, d1] = &t.delta;
                    CursorDelta {
                        offset_in_block: t.offset % SUBBLOCK_BP_U16,
                        slice0: DeltaPlane::from_bitmap(d0, &mut sparse_ids),
                        slice1: DeltaPlane::from_bitmap(d1, &mut sparse_ids),
                    }
                })
                .collect();
            Some(CursorSubBlock {
                slice0: slice(low_direct, low),
                slice1: slice(high_direct, high),
                deltas,
                sparse_ids,
                covered: view.covered.cloned(),
            })
        })
        .collect()
}

/// Reusable forward-streaming cursor for evaluating `SampleRefPass` masks across loci in one
/// `64 kb` [`CallabilityPlane`].
#[derive(Debug, Clone)]
pub struct CallabilityForwardCursor {
    window: WindowId,
    active: Vec<u64>,
    /// Shared by the clones of a cursor.
    blocks: Arc<Vec<Option<CursorSubBlock>>>,
    cur_block: Option<usize>,
    next_delta: usize,
    /// `false` when nobody has evidence at the current position.
    covered: bool,
    s0: Vec<u64>,
    s1: Vec<u64>,
    scratch: Vec<u64>,
}

impl CallabilityForwardCursor {
    /// Constructs a cursor for `plane`, decoding its `active` bitmap and `4 kb` sub-blocks once.
    ///
    /// # Errors
    /// Returns [`CoreError`] if the active bitmap or underlying `WBSI` sub-blocks are malformed.
    pub fn new(plane: &CallabilityPlane) -> Result<Self, CoreError> {
        let active_bmp = plane.active();
        check_local_bitmap(active_bmp, "callability active subjects")?;
        let width = words_for(active_bmp);
        let mut active = vec![0_u64; width];
        let mut blocks = Vec::new();
        if width > 0 {
            active_bmp.word_range_to_bitset(0, &mut active);
            blocks = build_cursor_blocks(plane);
        }
        Ok(Self {
            window: plane.window(),
            active,
            blocks: Arc::new(blocks),
            cur_block: None,
            next_delta: 0,
            covered: false,
            s0: vec![0; width],
            s1: vec![0; width],
            scratch: vec![0; width],
        })
    }

    /// Host `64 kb` window covered by this cursor.
    #[must_use]
    pub const fn window(&self) -> WindowId {
        self.window
    }

    /// Moves the cursor to `pos_0based`. Ascending positions apply each `XOR` delta once;
    /// backward jumps and sub-block changes reload a checkpoint.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if `pos_0based` lies outside [`Self::window`].
    pub fn seek(&mut self, pos_0based: u32) -> Result<(), CoreError> {
        let offset = window_offset_of(self.window, pos_0based)?;
        let blk_idx = usize::from(offset / SUBBLOCK_BP_U16);
        let off_in_blk = offset % SUBBLOCK_BP_U16;
        let Some(entry) = self.blocks.get(blk_idx) else {
            self.cur_block = None;
            self.covered = false;
            self.s0.fill(0);
            self.s1.fill(0);
            return Ok(());
        };
        let Some(block) = entry.as_ref() else {
            self.cur_block = Some(blk_idx);
            self.next_delta = 0;
            self.covered = true;
            self.s0.fill(0);
            self.s1.fill(0);
            return Ok(());
        };
        self.covered = block.is_covered(off_in_blk);
        let need_reset = self.cur_block != Some(blk_idx)
            || self
                .next_delta
                .checked_sub(1)
                .and_then(|prev| block.deltas.get(prev))
                .is_some_and(|d| d.offset_in_block > off_in_blk);
        if need_reset {
            load_polar(&block.slice0, &self.active, &mut self.s0);
            load_polar(&block.slice1, &self.active, &mut self.s1);
            self.cur_block = Some(blk_idx);
            self.next_delta = 0;
        }
        while let Some(d) = block.deltas.get(self.next_delta)
            && d.offset_in_block <= off_in_blk
        {
            xor_delta(
                &mut self.s0,
                &d.slice0,
                &block.sparse_ids,
                &mut self.scratch,
            );
            xor_delta(
                &mut self.s1,
                &d.slice1,
                &block.sparse_ids,
                &mut self.scratch,
            );
            self.next_delta += 1;
        }
        Ok(())
    }

    /// Writes the subjects whose band at the current position meets `min_band` into `out`.
    ///
    /// `out` holds one bit per stripe-local subject; words beyond the assayed subjects are zeroed.
    pub fn fill_words(&self, min_band: CallabilityBand, out: &mut [u64]) {
        if !self.covered {
            out.fill(0);
            return;
        }
        match min_band {
            CallabilityBand::Band0Uncallable => fill_masked(out, self, |_, _| u64::MAX),
            CallabilityBand::Band1Low => fill_masked(out, self, |a, b| a | b),
            CallabilityBand::Band2Medium => fill_masked(out, self, |_, b| b),
            CallabilityBand::Band3HighPass => fill_masked(out, self, |a, b| a & b),
        }
    }

    /// Whether the band of every subject in the bit mask `subjects` meets `min_band` at the current
    /// position.
    #[must_use]
    pub fn covers(&self, min_band: CallabilityBand, subjects: &[u64]) -> bool {
        let mut met = vec![0; subjects.len()];
        self.fill_words(min_band, &mut met);
        subjects.iter().zip(met).all(|(s, met)| s & !met == 0)
    }

    /// Advances the cursor to `pos_0based` and writes the `SampleRefPass` mask for `min_band`
    /// into `out`.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if `pos_0based` lies outside [`Self::window`].
    pub fn advance_and_fill_ref_pass(
        &mut self,
        pos_0based: u32,
        min_band: CallabilityBand,
        out: &mut StripeBitset,
    ) -> Result<(), CoreError> {
        self.seek(pos_0based)?;
        self.fill_words(min_band, out.words_mut());
        Ok(())
    }
}

fn load_polar(pb: &PolarSlice, active: &[u64], dst: &mut [u64]) {
    match &pb.stored {
        Some(bmp) => {
            bmp.word_range_to_bitset(0, dst);
            if pb.is_complement {
                for (w, a) in dst.iter_mut().zip(active) {
                    *w = a & !*w;
                }
            }
        }
        None if pb.is_complement => {
            for (w, a) in dst.iter_mut().zip(active) {
                *w = *a;
            }
        }
        None => dst.fill(0),
    }
}

/// Forward cursor over the `*/x` and `*/*` subjects of a [`SpanningDeletionPlane`].
#[derive(Debug, Clone)]
pub struct StarForwardCursor {
    het: Vec<u64>,
    hom: Vec<u64>,
    scratch: Vec<u64>,
    position: Option<(usize, usize)>,
    last_offset: u16,
    any: bool,
}

impl StarForwardCursor {
    /// Creates a cursor producing masks of `words` 64-bit words.
    #[must_use]
    pub fn new(words: usize) -> Self {
        Self {
            het: vec![0; words],
            hom: vec![0; words],
            scratch: vec![0; words],
            position: None,
            last_offset: 0,
            any: false,
        }
    }

    /// Moves to window `offset` of `plane`; returns `false` when no subject has a star there.
    pub fn seek(&mut self, plane: &SpanningDeletionPlane, offset: u16) -> bool {
        let blk_idx = usize::from(offset / SUBBLOCK_BP_U16);
        let Some(([het, hom], transitions)) = plane.sub_block(blk_idx) else {
            self.position = None;
            self.any = false;
            return false;
        };
        let mut next = match self.position {
            Some((blk, next)) if blk == blk_idx && offset >= self.last_offset => next,
            _ => {
                het.word_range_to_bitset(0, &mut self.het);
                hom.word_range_to_bitset(0, &mut self.hom);
                self.any = !het.is_empty() || !hom.is_empty();
                0
            }
        };
        let before = next;
        while let Some(t) = transitions.get(next)
            && t.offset <= offset
        {
            let [d_het, d_hom] = &t.delta;
            xor_words(&mut self.het, d_het, &mut self.scratch);
            xor_words(&mut self.hom, d_hom, &mut self.scratch);
            next += 1;
        }
        if next != before {
            self.any = self.het.iter().chain(&self.hom).any(|&w| w != 0);
        }
        self.position = Some((blk_idx, next));
        self.last_offset = offset;
        self.any
    }

    /// `*/x` subjects at the current offset.
    #[must_use]
    pub fn het_words(&self) -> &[u64] {
        &self.het
    }

    /// `*/*` subjects at the current offset.
    #[must_use]
    pub fn hom_words(&self) -> &[u64] {
        &self.hom
    }
}
