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
//!
//! Bands are piecewise constant only between the positions somebody has evidence for. When the
//! builder is given that set of *covered* positions ([`ComplementBsiBuilder::with_coverage`]),
//! bands run on through the gaps, which removes almost all transitions of a sparse cohort `VCF`,
//! and each sub-block also stores the covered offsets. Nobody is callable at any other offset.
//!
//! Sub-blocks (and whole windows) outside the [`AssayScope`] are written as zero bytes.

mod packed;
pub mod spanning;
mod spanning_wire;
pub mod timeline;
mod unite;
mod wire;

use croaring::Bitmap;
use warptile_core::{
    AssayScope, CallabilityBand, CoreError, LocalSubjectId, ReferenceBlockInterval, STRIPE_WIDTH,
    WINDOW_SIZE_BP, WindowId,
};

use crate::wire_ext::{codec_err, ensure_subject_bound};
use spanning::LocusPloidyMasks;
pub(crate) use timeline::resolve_segments;
pub use timeline::{
    COMPACT_SET_EMPTY, COMPACT_SET_ROARING, COMPACT_SET_SPARSE_U16, clip_interval_to_window,
    scope_window_ranges,
};
use timeline::{
    PlaneTransition, SUBBLOCK_SIZE_BP, SUBBLOCKS_PER_WINDOW, Segment, Timeline,
    apply_plane_transitions, apply_transitions, empty_planes, intersect_ranges, subblock_of,
};
pub use wire::{BSI_TAG, BSI_V2_TAG, BSI_V3_TAG, BSI_V4_TAG, BSI_V5_TAG, open_bsi_body};

/// Builder collecting per-subject reference-block intervals for one window.
#[derive(Debug, Clone)]
pub struct ComplementBsiBuilder {
    window: WindowId,
    scope_ranges: Vec<(u32, u32)>,
    active: Bitmap,
    /// Bit for every id in `active`: one test per interval in the bitmap would search its ids.
    is_active: Vec<u64>,
    coverage: Option<Bitmap>,
    pieces: Vec<(u16, Segment)>,
    /// Subjects with the same intervals, of whom `pieces` has none.
    alike: Option<(Bitmap, Vec<Segment>)>,
}

impl ComplementBsiBuilder {
    /// Creates a builder for `window`, restricted to `scope`, over `active` subjects.
    ///
    /// # Errors
    /// Returns an error if `active` contains ids `>= 65_536` or the scope is malformed.
    pub fn new(window: WindowId, scope: &AssayScope, active: Bitmap) -> Result<Self, CoreError> {
        ensure_subject_bound(&active, STRIPE_WIDTH)?;
        let mut is_active = vec![0_u64; 1024];
        for id in active.iter() {
            let word = usize::try_from(id >> 6).unwrap_or(usize::MAX);
            if let Some(word) = is_active.get_mut(word) {
                *word |= 1 << (id & 63);
            }
        }
        Ok(Self {
            window,
            scope_ranges: scope_window_ranges(scope, window)?,
            active,
            is_active,
            coverage: None,
            pieces: Vec::new(),
            alike: None,
        })
    }

    /// Declares the only window offsets at which any subject has evidence.
    ///
    /// Added intervals count at covered offsets only and are stored without breaks at the others.
    #[must_use]
    pub fn with_coverage(mut self, offsets: Bitmap) -> Self {
        self.coverage = Some(offsets);
        self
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
        let word = self.is_active.get(usize::from(subject.0 >> 6));
        if word.is_none_or(|word| (word >> (subject.0 & 63)) & 1 == 0) {
            return Err(codec_err(format!(
                "subject {} is not active in this window",
                subject.0
            )));
        }
        if band == CallabilityBand::Band0Uncallable {
            return Ok(());
        }
        let pieces = &mut self.pieces;
        intersect_ranges(start, end, &self.scope_ranges, |a, b| {
            pieces.push((subject.0, (a, b, band as u8)));
        });
        Ok(())
    }

    /// Adds window-relative band intervals that all of `subjects` have.
    ///
    /// # Errors
    /// Returns an error for inactive subjects or ranges outside `[0, 65_536]`.
    pub fn add_offsets_of_all(
        &mut self,
        subjects: Bitmap,
        intervals: &[(u32, u32, CallabilityBand)],
    ) -> Result<(), CoreError> {
        // The bands of a set are joined once for all of it, which works for one set.
        if self.alike.is_some() {
            return self.add_offsets_of_each(&subjects, intervals);
        }
        if !subjects.is_subset(&self.active) {
            return Err(codec_err("subjects are not active in this window"));
        }
        let mut segments = Vec::new();
        for &(start, end, band) in intervals {
            if start > end || end > WINDOW_SIZE_BP {
                return Err(CoreError::InvalidInterval { start, end });
            }
            if band != CallabilityBand::Band0Uncallable {
                intersect_ranges(start, end, &self.scope_ranges, |a, b| {
                    segments.push((a, b, band as u8));
                });
            }
        }
        self.alike = Some((subjects, segments));
        Ok(())
    }

    fn add_offsets_of_each(
        &mut self,
        subjects: &Bitmap,
        intervals: &[(u32, u32, CallabilityBand)],
    ) -> Result<(), CoreError> {
        for subject in subjects.iter().filter_map(|id| u16::try_from(id).ok()) {
            for &(start, end, band) in intervals {
                self.add_offsets(LocalSubjectId(subject), start, end, band)?;
            }
        }
        Ok(())
    }

    /// Gives the subjects of [`Self::alike`] who also have pieces their own ones.
    fn separate_alike(&mut self) {
        let Some((subjects, segments)) = &mut self.alike else {
            return;
        };
        let with_pieces: Vec<u32> = self.pieces.iter().map(|p| p.0.into()).collect();
        let apart = subjects.and(&Bitmap::of(&with_pieces));
        subjects.andnot_inplace(&apart);
        for id in apart.iter().filter_map(|id| u16::try_from(id).ok()) {
            self.pieces.extend(segments.iter().map(|s| (id, *s)));
        }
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
    pub fn build(mut self) -> Result<ComplementBsiWindow, CoreError> {
        if self.scope_ranges.is_empty() {
            return Ok(ComplementBsiWindow::out_of_scope());
        }
        self.separate_alike();
        let next_covered = self.coverage.as_ref().map(next_covered_table);
        let alike = self.alike.unwrap_or_default();
        let timeline = Timeline::build(self.pieces, &alike, |pieces| {
            let segs = resolve_segments(pieces, |counts| {
                (1..=3_u8)
                    .rev()
                    .find(|&b| counts.get(usize::from(b)).is_some_and(|&c| c > 0))
                    .unwrap_or(0)
            });
            match &next_covered {
                Some(next) => snap_segments(&segs, next),
                None => segs,
            }
        })?;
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
                self.coverage
                    .as_ref()
                    .and_then(|c| block_coverage(c, start)),
            ));
            start = end;
        }
        Ok(ComplementBsiWindow {
            active: self.active,
            sub_blocks,
        })
    }
}

/// For every window offset, the first covered offset at or after it (`WINDOW_SIZE_BP` if none).
fn next_covered_table(coverage: &Bitmap) -> Vec<u32> {
    let mut table = Vec::with_capacity(65_537);
    let mut from = 0_u32;
    for offset in coverage.iter().take_while(|&o| o < WINDOW_SIZE_BP) {
        table.extend((from..=offset).map(|_| offset));
        from = offset + 1;
    }
    table.extend((from..=WINDOW_SIZE_BP).map(|_| WINDOW_SIZE_BP));
    table
}

/// Moves segment borders to the next covered offset, which closes the gaps between them.
fn snap_segments(segments: &[Segment], next_covered: &[u32]) -> Vec<Segment> {
    let snap = |offset: u32| {
        usize::try_from(offset)
            .ok()
            .and_then(|i| next_covered.get(i).copied())
            .unwrap_or(WINDOW_SIZE_BP)
    };
    let mut out: Vec<Segment> = Vec::with_capacity(segments.len());
    for &(start, end, state) in segments {
        let (start, end) = (snap(start), snap(end));
        if start >= end {
            continue;
        }
        match out.last_mut() {
            Some(prev) if prev.1 == start && prev.2 == state => prev.1 = end,
            _ => out.push((start, end, state)),
        }
    }
    out
}

/// Covered offsets of the sub-block at `start`, relative to it (`None` when all are covered).
fn block_coverage(coverage: &Bitmap, start: u32) -> Option<Bitmap> {
    let block = coverage.and(&Bitmap::from_range(start..start + SUBBLOCK_SIZE_BP));
    (block.cardinality() < u64::from(SUBBLOCK_SIZE_BP)).then(|| block.add_offset(-i64::from(start)))
}

/// Contents of one `4 kb` sub-block, see [`ComplementBsiWindow::sub_block`].
#[derive(Debug, Clone, Copy)]
pub struct SubBlockView<'a> {
    /// Per plane, whether `stored` is the plane itself instead of the active subjects without it.
    pub is_direct: [bool; 2],
    /// Planes at the start of the sub-block.
    pub stored: [&'a Bitmap; 2],
    /// Changes within the sub-block, with offsets from the window start.
    pub transitions: &'a [PlaneTransition],
    /// Offsets within the sub-block that carry evidence (`None` = all).
    pub covered: Option<&'a Bitmap>,
}

/// One `4 kb` sub-block: polarity flags, stored checkpoint planes, and transitions.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct BsiSubBlock {
    pub(super) present: bool,
    pub(super) is_complement: [bool; 2],
    pub(super) stored: [Bitmap; 2],
    pub(super) transitions: Vec<PlaneTransition>,
    /// Offsets within the sub-block that carry evidence (`None` = all).
    pub(super) covered: Option<Bitmap>,
}

impl BsiSubBlock {
    pub(super) fn absent() -> Self {
        Self {
            present: false,
            is_complement: [false; 2],
            stored: empty_planes(),
            transitions: Vec::new(),
            covered: None,
        }
    }

    /// `true` when window offset `offset`, which lies in this sub-block, is stored and covered.
    fn has_evidence_at(&self, offset: u16) -> bool {
        let in_block = u32::from(offset) % SUBBLOCK_SIZE_BP;
        self.present && self.covered.as_ref().is_none_or(|c| c.contains(in_block))
    }

    fn from_raw(
        present: bool,
        raw: [Bitmap; 2],
        transitions: Vec<PlaneTransition>,
        active: &Bitmap,
        covered: Option<Bitmap>,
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
            covered,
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

    /// Contents of sub-block `index`; `None` when it is out of scope.
    #[must_use]
    pub fn sub_block(&self, index: usize) -> Option<SubBlockView<'_>> {
        let block = self.sub_blocks.get(index).filter(|b| b.present)?;
        Some(SubBlockView {
            is_direct: block.is_complement,
            stored: block.stored.each_ref(),
            transitions: &block.transitions,
            covered: block.covered.as_ref(),
        })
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

    /// Offsets within `sub_block` that carry evidence (`None` = all of them).
    #[must_use]
    pub fn covered_offsets(&self, sub_block: usize) -> Option<&Bitmap> {
        self.sub_blocks.get(sub_block)?.covered.as_ref()
    }

    /// Reconstructs the raw `[plane0, plane1]` band bitmaps at window offset `offset`.
    #[must_use]
    pub fn band_planes_at(&self, offset: u16) -> [Bitmap; 2] {
        let Some(block) = self.sub_blocks.get(subblock_of(offset)) else {
            return empty_planes();
        };
        if !block.has_evidence_at(offset) {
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
        if !block.has_evidence_at(offset) {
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
}
