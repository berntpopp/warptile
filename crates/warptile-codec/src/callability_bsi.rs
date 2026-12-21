//! Strict `64 kb` window clipping and the 2-bit Complement-Polarity `Uncallable` Roaring
//! Bit-Sliced Index (BSI) for exact per-subject `CallabilityBand` reconstruction.
//!
//! The band of every active subject at every window offset is the 2-bit value
//! `plane1 << 1 | plane0`. The window is split into sixteen `4 kb` sub-blocks. Each sub-block
//! stores a checkpoint of both planes at its first base plus sparse `XOR` transitions at the
//! offsets where any subject's band changes, so [`ComplementBsiWindow::callable_bitmap_at`]
//! touches one checkpoint and the transitions of one sub-block only.
//!
//! Checkpoints are stored in *uncallable polarity*: plane `k` is written as the deficit set
//! `active \ plane_k` (subjects whose band lacks bit `k`). Whenever that deficit exceeds half
//! of the active subjects, the sub-block/plane flips its 1-bit `is_complement` flag and stores
//! `plane_k` directly instead, so both well-covered and poorly-covered regions stay sparse.
//! Sub-blocks (and whole windows) outside the [`AssayScope`] are written as zero bytes.

pub mod spanning;
pub mod timeline;

use std::collections::BTreeMap;

use croaring::Bitmap;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AssayScope, CallabilityBand, CoreError, LocalSubjectId, ReferenceBlockInterval, STRIPE_WIDTH,
    WINDOW_SIZE_BP, WindowId,
};

use crate::wire_ext::{
    codec_err, ensure_subject_bound, expect_tag, read_bitmap, read_subject_bitmap, write_bitmap,
    write_tag,
};
use spanning::LocusPloidyMasks;
use timeline::{
    PlaneTransition, SUBBLOCK_SIZE_BP, SUBBLOCKS_PER_WINDOW, SubjectSegments, Timeline,
    apply_plane_transitions, apply_transitions, decode_transitions, empty_planes,
    encode_transitions, subblock_of,
};

const BSI_TAG: [u8; 4] = *b"WBSI";

/// Clips a genomic `[start, end)` interval to `window`, returning window-relative offsets.
///
/// # Errors
/// Returns [`CoreError::InvalidInterval`] if `start > end`.
pub fn clip_interval_to_window(
    window: WindowId,
    start_0based: u32,
    end_0based_excl: u32,
) -> Result<Option<(u32, u32)>, CoreError> {
    if start_0based > end_0based_excl {
        return Err(CoreError::InvalidInterval {
            start: start_0based,
            end: end_0based_excl,
        });
    }
    let win_start = window.start_pos_0based();
    let win_end = window.end_pos_0based();
    let s = u64::from(start_0based).max(win_start);
    let e = u64::from(end_0based_excl).min(win_end);
    if s >= e {
        return Ok(None);
    }
    let rel = |v: u64| {
        u32::try_from(v - win_start).map_err(|_| CoreError::IntegerOverflow {
            context: "window-relative offset",
        })
    };
    Ok(Some((rel(s)?, rel(e)?)))
}

/// Returns the sorted, merged window-relative `[start, end)` ranges covered by `scope`.
///
/// # Errors
/// Returns [`CoreError::InvalidInterval`] for a scope interval with `start > end`.
pub fn scope_window_ranges(
    scope: &AssayScope,
    window: WindowId,
) -> Result<Vec<(u32, u32)>, CoreError> {
    let mut ranges = match scope {
        AssayScope::FullGenome => return Ok(vec![(0, WINDOW_SIZE_BP)]),
        AssayScope::Empty => return Ok(Vec::new()),
        AssayScope::Intervals(intervals) => {
            let mut out = Vec::new();
            for &(contig, start, end) in intervals {
                if contig == window.contig
                    && let Some(r) = clip_interval_to_window(window, start, end)?
                {
                    out.push(r);
                }
            }
            out
        }
    };
    ranges.sort_unstable();
    let mut merged: Vec<(u32, u32)> = Vec::with_capacity(ranges.len());
    for (s, e) in ranges {
        match merged.last_mut() {
            Some(last) if s <= last.1 => last.1 = last.1.max(e),
            _ => merged.push((s, e)),
        }
    }
    Ok(merged)
}

/// Resolves overlapping `(start, end, state)` pieces into disjoint segments via `resolve`,
/// which maps per-state coverage counts (`counts[s]` for state `s`) to the effective state.
pub(crate) fn resolve_segments(
    pieces: &[(u32, u32, u8)],
    resolve: impl Fn(&[u32; 4]) -> u8,
) -> Vec<(u32, u32, u8)> {
    let mut events: Vec<(u32, u8, bool)> = Vec::with_capacity(pieces.len() * 2);
    for &(s, e, st) in pieces {
        if s < e {
            events.push((s, st, true));
            events.push((e, st, false));
        }
    }
    events.sort_unstable();
    let mut counts = [0_u32; 4];
    let mut out: Vec<(u32, u32, u8)> = Vec::new();
    let mut idx = 0;
    while let Some(&(pos, _, _)) = events.get(idx) {
        while let Some(&(p, st, open)) = events.get(idx)
            && p == pos
        {
            if let Some(c) = counts.get_mut(usize::from(st)) {
                *c = if open { *c + 1 } else { c.saturating_sub(1) };
            }
            idx += 1;
        }
        let state = resolve(&counts);
        if let Some(&(next, _, _)) = events.get(idx)
            && state != 0
        {
            match out.last_mut() {
                Some(last) if last.1 == pos && last.2 == state => last.1 = next,
                _ => out.push((pos, next, state)),
            }
        }
    }
    out
}

fn intersect_ranges(s: u32, e: u32, ranges: &[(u32, u32)], mut emit: impl FnMut(u32, u32)) {
    for &(rs, re) in ranges {
        let (a, b) = (s.max(rs), e.min(re));
        if a < b {
            emit(a, b);
        }
    }
}

/// Builder collecting per-subject reference-block intervals for one window.
#[derive(Debug, Clone)]
pub struct ComplementBsiBuilder {
    window: WindowId,
    scope_ranges: Vec<(u32, u32)>,
    active: Bitmap,
    pieces: BTreeMap<u16, Vec<(u32, u32, u8)>>,
}

impl ComplementBsiBuilder {
    /// Creates a builder for `window`, restricted to `scope`, over `active` subjects.
    ///
    /// # Errors
    /// Returns an error if `active` contains ids `>= 65_536` or the scope is malformed.
    pub fn new(window: WindowId, scope: &AssayScope, active: Bitmap) -> Result<Self, CoreError> {
        ensure_subject_bound(&active, STRIPE_WIDTH)?;
        Ok(Self {
            window,
            scope_ranges: scope_window_ranges(scope, window)?,
            active,
            pieces: BTreeMap::new(),
        })
    }

    /// Adds a window-relative `[start, end)` band interval (clipped to the assay scope).
    ///
    /// # Errors
    /// Returns an error for inactive subjects or ranges outside `[0, 65_536]`.
    pub fn add_offsets(
        &mut self,
        subject: LocalSubjectId,
        start: u32,
        end: u32,
        band: CallabilityBand,
    ) -> Result<(), CoreError> {
        if start > end || end > WINDOW_SIZE_BP {
            return Err(CoreError::InvalidInterval { start, end });
        }
        if !self.active.contains(u32::from(subject.0)) {
            return Err(codec_err(format!(
                "subject {} is not active in this window",
                subject.0
            )));
        }
        if band == CallabilityBand::Band0Uncallable {
            return Ok(());
        }
        let list = self.pieces.entry(subject.0).or_default();
        intersect_ranges(start, end, &self.scope_ranges, |a, b| {
            list.push((a, b, band as u8));
        });
        Ok(())
    }

    /// Adds a genomic reference-block interval; returns `false` if it misses the window.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] for `start > end` or an inactive subject error.
    pub fn add_interval(
        &mut self,
        subject: LocalSubjectId,
        interval: &ReferenceBlockInterval,
    ) -> Result<bool, CoreError> {
        if interval.contig != self.window.contig {
            return Ok(false);
        }
        match clip_interval_to_window(self.window, interval.start_0based, interval.end_0based_excl)?
        {
            Some((s, e)) => {
                self.add_offsets(subject, s, e, interval.band)?;
                Ok(true)
            }
            None => Ok(false),
        }
    }

    /// Builds the window (maximum band wins where intervals overlap).
    ///
    /// # Errors
    /// Returns an error if internal timeline invariants are violated.
    pub fn build(self) -> Result<ComplementBsiWindow, CoreError> {
        if self.scope_ranges.is_empty() {
            return Ok(ComplementBsiWindow::out_of_scope());
        }
        let mut segments = SubjectSegments::new();
        for (subject, pieces) in &self.pieces {
            let segs = resolve_segments(pieces, |counts| {
                (1..=3_u8)
                    .rev()
                    .find(|&b| counts.get(usize::from(b)).is_some_and(|&c| c > 0))
                    .unwrap_or(0)
            });
            if !segs.is_empty() {
                segments.insert(*subject, segs);
            }
        }
        let timeline = Timeline::build(&segments)?;
        let mut sub_blocks = Vec::with_capacity(SUBBLOCKS_PER_WINDOW);
        let mut start = 0_u32;
        for (checkpoint, transitions) in timeline.checkpoints.into_iter().zip(timeline.transitions)
        {
            let end = start + SUBBLOCK_SIZE_BP;
            let present = self.scope_ranges.iter().any(|&(s, e)| s < end && e > start);
            sub_blocks.push(BsiSubBlock::from_raw(
                present,
                checkpoint,
                transitions,
                &self.active,
            ));
            start = end;
        }
        Ok(ComplementBsiWindow {
            active: self.active,
            sub_blocks,
        })
    }
}

/// One `4 kb` sub-block: polarity flags, stored checkpoint planes, and transitions.
#[derive(Debug, Clone, PartialEq, Eq)]
struct BsiSubBlock {
    present: bool,
    is_complement: [bool; 2],
    stored: [Bitmap; 2],
    transitions: Vec<PlaneTransition>,
}

impl BsiSubBlock {
    fn absent() -> Self {
        Self {
            present: false,
            is_complement: [false; 2],
            stored: empty_planes(),
            transitions: Vec::new(),
        }
    }

    fn from_raw(
        present: bool,
        raw: [Bitmap; 2],
        transitions: Vec<PlaneTransition>,
        active: &Bitmap,
    ) -> Self {
        if !present {
            return Self::absent();
        }
        let active_count = active.cardinality();
        let mut is_complement = [false; 2];
        let mut stored = raw;
        for (k, plane) in stored.iter_mut().enumerate() {
            let deficit = active.andnot(plane);
            if deficit.cardinality().saturating_mul(2) > active_count {
                if let Some(flag) = is_complement.get_mut(k) {
                    *flag = true;
                }
            } else {
                *plane = deficit;
            }
        }
        Self {
            present,
            is_complement,
            stored,
            transitions,
        }
    }

    fn raw_checkpoint(&self, active: &Bitmap) -> [Bitmap; 2] {
        [
            self.raw_checkpoint_plane(0, active),
            self.raw_checkpoint_plane(1, active),
        ]
    }

    fn raw_checkpoint_plane(&self, plane: usize, active: &Bitmap) -> Bitmap {
        let Some(stored) = self.stored.get(plane) else {
            return Bitmap::new();
        };
        if self.is_complement.get(plane).copied().unwrap_or(false) {
            stored.clone()
        } else {
            active.xor(stored)
        }
    }
}

/// Decoded Complement-Polarity BSI for one `64 kb` window of one stripe/modality.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ComplementBsiWindow {
    active: Bitmap,
    sub_blocks: Vec<BsiSubBlock>,
}

impl ComplementBsiWindow {
    /// A window entirely outside the assay scope: no active subjects and zero wire bytes.
    #[must_use]
    pub fn out_of_scope() -> Self {
        Self {
            active: Bitmap::new(),
            sub_blocks: vec![BsiSubBlock::absent(); SUBBLOCKS_PER_WINDOW],
        }
    }

    /// Returns `true` if any sub-block lies inside the assay scope.
    #[must_use]
    pub fn in_scope(&self) -> bool {
        self.sub_blocks.iter().any(|b| b.present)
    }

    /// Returns the subjects active in this window.
    #[must_use]
    pub fn active(&self) -> &Bitmap {
        &self.active
    }

    /// Returns whether sub-block `sub_block` is inside the assay scope.
    #[must_use]
    pub fn is_present(&self, sub_block: usize) -> bool {
        self.sub_blocks.get(sub_block).is_some_and(|b| b.present)
    }

    /// Returns the polarity flag of `(sub_block, plane)` (`None` if out of range).
    #[must_use]
    pub fn is_complement(&self, sub_block: usize, plane: usize) -> Option<bool> {
        self.sub_blocks
            .get(sub_block)
            .and_then(|b| b.is_complement.get(plane).copied())
    }

    /// Returns the number of `XOR` transitions stored for `sub_block`.
    #[must_use]
    pub fn transition_count(&self, sub_block: usize) -> usize {
        self.sub_blocks
            .get(sub_block)
            .map_or(0, |b| b.transitions.len())
    }

    /// Reconstructs the raw `[plane0, plane1]` band bitmaps at window offset `offset`.
    #[must_use]
    pub fn band_planes_at(&self, offset: u16) -> [Bitmap; 2] {
        let Some(block) = self.sub_blocks.get(subblock_of(offset)) else {
            return empty_planes();
        };
        if !block.present {
            return empty_planes();
        }
        let mut state = block.raw_checkpoint(&self.active);
        apply_transitions(&mut state, &block.transitions, offset);
        state
    }

    /// Returns active subjects (`∩ active_mask`) whose band at `offset` meets `min_band`.
    #[must_use]
    pub fn callable_bitmap_at(
        &self,
        offset: u16,
        min_band: CallabilityBand,
        active_mask: &Bitmap,
    ) -> Bitmap {
        if min_band == CallabilityBand::Band0Uncallable {
            return self.active.and(active_mask);
        }
        let Some(block) = self.sub_blocks.get(subblock_of(offset)) else {
            return Bitmap::new();
        };
        if !block.present {
            return Bitmap::new();
        }
        if min_band == CallabilityBand::Band2Medium {
            let mut hi = block.raw_checkpoint_plane(1, &self.active);
            apply_plane_transitions(&mut hi, 1, &block.transitions, offset);
            return hi.and(active_mask);
        }
        let mut state = block.raw_checkpoint(&self.active);
        apply_transitions(&mut state, &block.transitions, offset);
        let [lo, hi] = state;
        let selected = match min_band {
            CallabilityBand::Band1Low => lo.or(&hi),
            CallabilityBand::Band3HighPass
            | CallabilityBand::Band2Medium
            | CallabilityBand::Band0Uncallable => hi.and(&lo),
        };
        selected.and(active_mask)
    }

    /// Returns the band of `subject` at `offset` (`Band0Uncallable` if inactive).
    #[must_use]
    pub fn band_of(&self, offset: u16, subject: LocalSubjectId) -> CallabilityBand {
        let [lo, hi] = self.band_planes_at(offset);
        let id = u32::from(subject.0);
        CallabilityBand::from_bits(u8::from(lo.contains(id)) | (u8::from(hi.contains(id)) << 1))
    }

    /// Computes locus `AN` at `offset` via vectorized Roaring `and_cardinality` over `ploidy`.
    #[must_use]
    pub fn allele_number_masked_at(
        &self,
        offset: u16,
        min_band: CallabilityBand,
        active_mask: &Bitmap,
        ploidy: &LocusPloidyMasks,
    ) -> u64 {
        let callable = self.callable_bitmap_at(offset, min_band, active_mask);
        ploidy.sum_over(&callable)
    }

    /// Sums `ploidy(subject)` over callable subjects at `offset` (the locus `AN`).
    #[must_use]
    pub fn allele_number_at(
        &self,
        offset: u16,
        min_band: CallabilityBand,
        active_mask: &Bitmap,
        ploidy: impl Fn(LocalSubjectId) -> u8,
    ) -> u64 {
        self.callable_bitmap_at(offset, min_band, active_mask)
            .iter()
            .filter_map(|s| u16::try_from(s).ok())
            .map(|s| u64::from(ploidy(LocalSubjectId(s))))
            .sum()
    }

    /// Serializes the window; out-of-scope windows produce zero bytes.
    ///
    /// # Errors
    /// Returns a framing error if any length overflows.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        if !self.in_scope() {
            return Ok(Vec::new());
        }
        let mut w = WireWriter::new();
        write_tag(&mut w, BSI_TAG);
        write_bitmap(&mut w, &self.active)?;
        let mut mask = 0_u16;
        for (i, block) in self.sub_blocks.iter().enumerate() {
            if block.present {
                mask |= 1 << i;
            }
        }
        w.write_u16(mask);
        let mut start = 0_u32;
        for block in &self.sub_blocks {
            if block.present {
                let mut body = WireWriter::new();
                let [c0, c1] = block.is_complement;
                let flags = u8::from(c0) | (u8::from(c1) << 1);
                body.write_u8(flags);
                for plane in &block.stored {
                    write_bitmap(&mut body, plane)?;
                }
                encode_transitions(&mut body, &block.transitions, start)?;
                w.write_bytes_u32(body.as_slice())?;
            }
            start += SUBBLOCK_SIZE_BP;
        }
        Ok(w.into_bytes())
    }

    /// Parses a window written by [`Self::encode_wire`] (empty input = out of scope).
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        if bytes.is_empty() {
            return Ok(Self::out_of_scope());
        }
        let mut cur = WireCursor::new(bytes);
        expect_tag(&mut cur, BSI_TAG)?;
        let active = read_bitmap(&mut cur)?;
        ensure_subject_bound(&active, STRIPE_WIDTH)?;
        let mask = cur.read_u16()?;
        if mask == 0 {
            return Err(codec_err("in-scope BSI window without present sub-blocks"));
        }
        let mut sub_blocks = Vec::with_capacity(SUBBLOCKS_PER_WINDOW);
        let mut start = 0_u32;
        for i in 0..SUBBLOCKS_PER_WINDOW {
            if (mask >> i) & 1 == 1 {
                let body = cur.read_bytes_u32()?;
                sub_blocks.push(Self::decode_sub_block(body, start, &active)?);
            } else {
                sub_blocks.push(BsiSubBlock::absent());
            }
            start += SUBBLOCK_SIZE_BP;
        }
        if !cur.is_eof() {
            return Err(codec_err("trailing bytes after BSI window"));
        }
        Ok(Self { active, sub_blocks })
    }

    fn decode_sub_block(
        body: &[u8],
        start: u32,
        active: &Bitmap,
    ) -> Result<BsiSubBlock, CoreError> {
        let mut cur = WireCursor::new(body);
        let flags = cur.read_u8()?;
        if flags > 3 {
            return Err(codec_err(format!("invalid BSI polarity flags {flags}")));
        }
        let mut stored = empty_planes();
        for plane in &mut stored {
            *plane = read_subject_bitmap(&mut cur, STRIPE_WIDTH)?;
            if !plane.is_subset(active) {
                return Err(codec_err("BSI checkpoint plane exceeds active subjects"));
            }
        }
        let transitions = decode_transitions(&mut cur, start, STRIPE_WIDTH)?;
        if transitions
            .iter()
            .any(|t| t.delta.iter().any(|d| !d.is_subset(active)))
        {
            return Err(codec_err("BSI transition touches inactive subjects"));
        }
        if !cur.is_eof() {
            return Err(codec_err("trailing bytes in BSI sub-block"));
        }
        Ok(BsiSubBlock {
            present: true,
            is_complement: [flags & 1 == 1, flags & 2 == 2],
            stored,
            transitions,
        })
    }
}
