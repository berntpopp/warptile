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
    codec_err, ensure_subject_bound, read_bitmap, read_subject_bitmap, write_bitmap, write_tag,
};
use spanning::LocusPloidyMasks;
pub(crate) use timeline::resolve_segments;
use timeline::{
    PlaneTransition, SUBBLOCK_SIZE_BP, SUBBLOCKS_PER_WINDOW, SubjectSegments, Timeline,
    apply_plane_transitions, apply_transitions, decode_transitions, empty_planes,
    encode_transitions, intersect_ranges, subblock_of,
};
pub use timeline::{clip_interval_to_window, scope_window_ranges};

const BSI_TAG: [u8; 4] = *b"WBSI";
const BSI_V2_TAG: [u8; 4] = *b"WBS2";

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

    /// Removes `shredded` subjects in place from `active`, all `4 kb` complement/direct
    /// checkpoints (re-balancing polarity if needed), and all sparse `XOR` transitions.
    pub fn scrub_subjects(&mut self, shredded: &Bitmap) {
        if shredded.is_empty() || !self.in_scope() {
            return;
        }
        self.active.andnot_inplace(shredded);
        if self.active.is_empty() {
            *self = Self::out_of_scope();
            return;
        }
        let active_count = self.active.cardinality();
        for block in &mut self.sub_blocks {
            if !block.present {
                continue;
            }
            for (k, plane) in block.stored.iter_mut().enumerate() {
                plane.andnot_inplace(shredded);
                let is_direct = block.is_complement.get(k).copied().unwrap_or(false);
                let raw_count = if is_direct {
                    plane.cardinality()
                } else {
                    active_count.saturating_sub(plane.cardinality())
                };
                let deficit_count = active_count.saturating_sub(raw_count);
                let want_direct = deficit_count.saturating_mul(2) > active_count;
                if want_direct != is_direct {
                    *plane = self.active.andnot(plane);
                    if let Some(flag) = block.is_complement.get_mut(k) {
                        *flag = want_direct;
                    }
                }
            }
            for t in &mut block.transitions {
                t.delta[0].andnot_inplace(shredded);
                t.delta[1].andnot_inplace(shredded);
            }
            block
                .transitions
                .retain(|t| !t.delta[0].is_empty() || !t.delta[1].is_empty());
        }
    }

    /// Serializes the window (`WBS2` upfront sub-block length table); out-of-scope windows
    /// produce zero bytes.
    ///
    /// # Errors
    /// Returns a framing error if any length overflows.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        if !self.in_scope() {
            return Ok(Vec::new());
        }
        let mut mask = 0_u16;
        let mut bodies: Vec<Vec<u8>> = Vec::new();
        let mut start = 0_u32;
        for (i, block) in self.sub_blocks.iter().enumerate() {
            if block.present {
                mask |= 1 << i;
                let mut body = WireWriter::new();
                let [c0, c1] = block.is_complement;
                body.write_u8(u8::from(c0) | (u8::from(c1) << 1));
                for plane in &block.stored {
                    write_bitmap(&mut body, plane)?;
                }
                encode_transitions(&mut body, &block.transitions, start)?;
                bodies.push(body.into_bytes());
            }
            start += SUBBLOCK_SIZE_BP;
        }
        let mut w = WireWriter::new();
        write_tag(&mut w, BSI_V2_TAG);
        write_bitmap(&mut w, &self.active)?;
        w.write_u16(mask);
        for body in &bodies {
            let len = u32::try_from(body.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "BSI sub-block length",
            })?;
            w.write_u32(len);
        }
        for body in &bodies {
            w.write_raw(body);
        }
        Ok(w.into_bytes())
    }

    /// Parses a window written by [`Self::encode_wire`] (`WBS2` or legacy `WBSI`; empty = out of scope).
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        if bytes.is_empty() {
            return Ok(Self::out_of_scope());
        }
        let mut cur = WireCursor::new(bytes);
        let tag = cur.read_array::<4>()?;
        let is_v2 = match tag {
            t if t == BSI_V2_TAG => true,
            t if t == BSI_TAG => false,
            other => {
                return Err(codec_err(format!(
                    "BSI tag mismatch: expected WBSI/WBS2, found {other:?}"
                )));
            }
        };
        let active = read_bitmap(&mut cur)?;
        ensure_subject_bound(&active, STRIPE_WIDTH)?;
        let mask = cur.read_u16()?;
        if mask == 0 {
            return Err(codec_err("in-scope BSI window without present sub-blocks"));
        }
        let mut v2_lens = Vec::new();
        if is_v2 {
            let count = usize::try_from(mask.count_ones()).unwrap_or(0);
            v2_lens.reserve(count);
            for _ in 0..count {
                let len =
                    usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                        context: "BSI sub-block length",
                    })?;
                v2_lens.push(len);
            }
        }
        let mut lens_iter = v2_lens.into_iter();
        let mut sub_blocks = Vec::with_capacity(SUBBLOCKS_PER_WINDOW);
        let mut start = 0_u32;
        for i in 0..SUBBLOCKS_PER_WINDOW {
            if (mask >> i) & 1 == 1 {
                let body = if is_v2 {
                    let len = lens_iter
                        .next()
                        .ok_or_else(|| codec_err("missing BSI v2 sub-block length"))?;
                    cur.read_slice(len)?
                } else {
                    cur.read_bytes_u32()?
                };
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
