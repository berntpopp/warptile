//! Complement-polarity bit-sliced (`BSI`) 4-band callability for one `(stripe, modality)`,
//! backed directly by [`warptile_codec::ComplementBsiWindow`].
//!
//! Each subject's [`CallabilityBand`] (`0..=3`) is encoded as two bit slices
//! (`slice0 = band & 1`, `slice1 = band >> 1`) across sixteen `4 kb` sub-blocks with
//! uncallable-complement polarity checkpoints and sparse `XOR` transitions.

use std::collections::BTreeMap;

use warptile_codec::RoaringBitmap as Bitmap;
pub use warptile_codec::{
    BSI_TAG, BSI_V2_TAG, BSI_V3_TAG, BSI_V4_TAG, BSI_V5_TAG, ComplementBsiBuilder,
    ComplementBsiWindow, PlaneTransition, SUBBLOCKS_PER_WINDOW, clip_interval_to_window,
    scope_window_ranges,
};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AssayScope, CallabilityBand, CoreError, LocalSubjectId, WINDOW_SIZE_BP, WindowId,
};

use crate::bitset::StripeBitset;
pub(crate) use crate::callability_wire::{
    EMPTY_PORTABLE_ROARING, decode_lazy_callability_at, eval_wbsi_subblock_into, parse_wbsi_tag,
};
use crate::wirefmt::{check_local_bitmap, read_window, write_window};

/// Width of one callability sub-block in base pairs (`4 kb`).
pub const SUBBLOCK_BP: u32 = warptile_codec::SUBBLOCK_SIZE_BP;
pub(crate) const SUBBLOCK_BP_U16: u16 = 4096;

/// One subject's reblocked reference callability interval (absolute coordinates).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BandInterval {
    /// Subject.
    pub local: LocalSubjectId,
    /// Zero-based inclusive start.
    pub start_0based: u32,
    /// Zero-based exclusive end.
    pub end_0based_excl: u32,
    /// Callability band over the interval.
    pub band: CallabilityBand,
}

/// A slice stored either directly or as its complement relative to `active`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PolarBitmap {
    /// `true` if `stored = active \ slice`.
    pub is_complement: bool,
    /// Stored bitmap.
    pub stored: Bitmap,
}

/// Slice `XOR` delta at an offset inside a sub-block.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BandDelta {
    /// Offset inside the sub-block (`1..4096`).
    pub offset_in_block: u16,
    /// Subjects whose `slice0` bit flips.
    pub slice0_xor: Bitmap,
    /// Subjects whose `slice1` bit flips.
    pub slice1_xor: Bitmap,
}

/// Checkpoint plus deltas of one `4 kb` sub-block (diagnostic projection of `WBSI`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CallabilitySubBlock {
    /// `slice0` checkpoint at the sub-block start.
    pub slice0: PolarBitmap,
    /// `slice1` checkpoint at the sub-block start.
    pub slice1: PolarBitmap,
    /// Ascending deltas inside the sub-block.
    pub deltas: Vec<BandDelta>,
    /// Offsets inside the sub-block that carry evidence (`None` = all). Nobody is callable at the
    /// others, whatever the slices say.
    pub covered: Option<Bitmap>,
}

impl CallabilitySubBlock {
    /// `true` when `offset_in_block` carries evidence.
    #[must_use]
    pub fn is_covered(&self, offset_in_block: u16) -> bool {
        self.covered
            .as_ref()
            .is_none_or(|c| c.contains(u32::from(offset_in_block)))
    }
}

/// Window-clipped `BSI` callability plane delegating storage and evaluation to
/// [`ComplementBsiWindow`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CallabilityPlane {
    window: WindowId,
    bsi: ComplementBsiWindow,
}

pub(crate) fn blank_subblock() -> CallabilitySubBlock {
    let empty = PolarBitmap {
        is_complement: false,
        stored: Bitmap::new(),
    };
    CallabilitySubBlock {
        slice0: empty.clone(),
        slice1: empty,
        deltas: Vec::new(),
        covered: None,
    }
}

pub(crate) fn window_offset_of(window: WindowId, pos_0based: u32) -> Result<u16, CoreError> {
    u64::from(pos_0based)
        .checked_sub(window.start_pos_0based())
        .filter(|&r| r < u64::from(WINDOW_SIZE_BP))
        .and_then(|r| u16::try_from(r).ok())
        .ok_or(CoreError::InvalidInterval {
            start: pos_0based,
            end: pos_0based.saturating_add(1),
        })
}

type DisjointBandPieces = BTreeMap<u16, Vec<(u32, u32, CallabilityBand)>>;

/// Clips intervals to `window` and resolves per-subject overlaps (later start wins).
fn disjoint_subject_pieces(
    window: WindowId,
    active: &Bitmap,
    intervals: &[BandInterval],
) -> Result<DisjointBandPieces, CoreError> {
    let win_start = window.start_pos_0based();
    let win_end = window.end_pos_0based();
    let mut clipped: Vec<(u16, u32, u32, u8)> = Vec::with_capacity(intervals.len());
    for iv in intervals {
        if !active.contains(u32::from(iv.local.0)) {
            return Err(CoreError::Codec(format!(
                "band interval for inactive subject {}",
                iv.local.0
            )));
        }
        let start = u64::from(iv.start_0based).max(win_start);
        let end = u64::from(iv.end_0based_excl).min(win_end);
        if start >= end {
            continue;
        }
        let s = u32::try_from(start - win_start).map_err(|_| CoreError::IntegerOverflow {
            context: "band offset",
        })?;
        let e = u32::try_from(end - win_start).map_err(|_| CoreError::IntegerOverflow {
            context: "band offset",
        })?;
        clipped.push((iv.local.0, s, e, iv.band as u8));
    }
    clipped.sort_unstable();
    let mut per_subject: BTreeMap<u16, Vec<(u32, u32, CallabilityBand)>> = BTreeMap::new();
    let mut iter = clipped.iter().peekable();
    while let Some(&(local, start, mut end, band_bits)) = iter.next() {
        if let Some(&&(next_local, next_start, _, _)) = iter.peek()
            && next_local == local
        {
            end = end.min(next_start);
        }
        if start < end && band_bits != 0 {
            per_subject.entry(local).or_default().push((
                start,
                end,
                CallabilityBand::from_bits(band_bits),
            ));
        }
    }
    Ok(per_subject)
}

impl CallabilityPlane {
    /// Plane with no assayed subjects (`0`-byte `WBSI` body).
    #[must_use]
    pub fn empty(window: WindowId) -> Self {
        Self {
            window,
            bsi: ComplementBsiWindow::out_of_scope(),
        }
    }

    /// Wraps an existing [`ComplementBsiWindow`] for `window`.
    #[must_use]
    pub const fn from_bsi(window: WindowId, bsi: ComplementBsiWindow) -> Self {
        Self { window, bsi }
    }

    /// Underlying [`ComplementBsiWindow`].
    #[must_use]
    pub const fn bsi(&self) -> &ComplementBsiWindow {
        &self.bsi
    }

    /// The underlying [`ComplementBsiWindow`] itself.
    #[must_use]
    pub fn into_bsi(self) -> ComplementBsiWindow {
        self.bsi
    }

    /// Builds the plane from per-subject band intervals via [`ComplementBsiBuilder`]; uncovered
    /// positions default to [`CallabilityBand::Band0Uncallable`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for subjects outside `active` or ids beyond the stripe.
    pub fn build(
        window: WindowId,
        active: &Bitmap,
        intervals: &[BandInterval],
    ) -> Result<Self, CoreError> {
        check_local_bitmap(active, "callability active set")?;
        let pieces = disjoint_subject_pieces(window, active, intervals)?;
        if active.is_empty() {
            return Ok(Self::empty(window));
        }
        let mut builder =
            ComplementBsiBuilder::new(window, &AssayScope::FullGenome, active.clone())?;
        for (local, segs) in pieces {
            for (s, e, band) in segs {
                builder.add_offsets(LocalSubjectId(local), s, e, band)?;
            }
        }
        Ok(Self {
            window,
            bsi: builder.build()?,
        })
    }

    /// Host window.
    #[must_use]
    pub const fn window(&self) -> WindowId {
        self.window
    }

    /// Assayed subjects.
    #[must_use]
    pub fn active(&self) -> &Bitmap {
        self.bsi.active()
    }

    /// Removes `shredded` subjects in place from `active`, checkpoints, and transitions.
    pub fn scrub_subjects(&mut self, shredded: &Bitmap) {
        self.bsi.scrub_subjects(shredded);
    }

    /// Creates a forward-streaming [`crate::CallabilityForwardCursor`] over this plane's `4 kb`
    /// sub-blocks, amortizing checkpoint decoding and `XOR` delta replay across sorted loci.
    ///
    /// # Errors
    /// Returns codec or wire errors if the active bitmap or `WBSI` sub-blocks are malformed.
    pub fn forward_cursor(&self) -> Result<crate::CallabilityForwardCursor, CoreError> {
        crate::CallabilityForwardCursor::new(self)
    }

    /// The sixteen `4 kb` sub-blocks.
    #[must_use]
    pub fn blocks(&self) -> Vec<CallabilitySubBlock> {
        let has_active = !self.active().is_empty();
        let block = |index| {
            let Some(view) = self.bsi.sub_block(index) else {
                return blank_subblock();
            };
            let slice = |is_direct: bool, stored: &Bitmap| PolarBitmap {
                is_complement: has_active && !is_direct,
                stored: stored.clone(),
            };
            let ([low_direct, high_direct], [low, high]) = (view.is_direct, view.stored);
            let deltas = view.transitions.iter().map(|t| {
                let [slice0_xor, slice1_xor] = t.delta.clone();
                BandDelta {
                    offset_in_block: t.offset % SUBBLOCK_BP_U16,
                    slice0_xor,
                    slice1_xor,
                }
            });
            CallabilitySubBlock {
                slice0: slice(low_direct, low),
                slice1: slice(high_direct, high),
                deltas: deltas.collect(),
                covered: view.covered.cloned(),
            }
        };
        (0..SUBBLOCKS_PER_WINDOW).map(block).collect()
    }

    /// Returns active subjects whose band at `pos_0based` meets `min_band` as a Roaring bitmap.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if `pos_0based` lies outside the window.
    pub fn callable_bitmap_at(
        &self,
        pos_0based: u32,
        min_band: CallabilityBand,
    ) -> Result<Bitmap, CoreError> {
        let offset = window_offset_of(self.window, pos_0based)?;
        Ok(self
            .bsi
            .callable_bitmap_at(offset, min_band, self.bsi.active()))
    }

    /// Reconstructs `(slice0, slice1)` into `s0` and `s1` at `pos_0based`.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if `pos_0based` lies outside the window.
    pub fn fill_slices_at(
        &self,
        pos_0based: u32,
        s0: &mut StripeBitset,
        s1: &mut StripeBitset,
    ) -> Result<(), CoreError> {
        let offset = window_offset_of(self.window, pos_0based)?;
        let [lo, hi] = self.bsi.band_planes_at(offset);
        s0.fill_from_roaring(&lo)?;
        s1.fill_from_roaring(&hi)?;
        Ok(())
    }

    /// Reconstructs `(slice0, slice1)` at `pos_0based`.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if `pos_0based` lies outside the window.
    pub fn slices_at(&self, pos_0based: u32) -> Result<(StripeBitset, StripeBitset), CoreError> {
        let mut s0 = StripeBitset::new();
        let mut s1 = StripeBitset::new();
        self.fill_slices_at(pos_0based, &mut s0, &mut s1)?;
        Ok((s0, s1))
    }

    /// Writes the `SampleRefPass` mask at `pos_0based` into `out`.
    ///
    /// # Errors
    /// Same as [`Self::slices_at`].
    pub fn fill_ref_pass_mask(
        &self,
        pos_0based: u32,
        min_band: CallabilityBand,
        out: &mut StripeBitset,
    ) -> Result<(), CoreError> {
        let callable = self.callable_bitmap_at(pos_0based, min_band)?;
        out.fill_from_roaring(&callable)
    }

    /// `SampleRefPass` mask: active subjects whose band meets `min_band` at `pos_0based`.
    ///
    /// # Errors
    /// Same as [`Self::slices_at`].
    pub fn ref_pass_mask(
        &self,
        pos_0based: u32,
        min_band: CallabilityBand,
    ) -> Result<StripeBitset, CoreError> {
        let mut out = StripeBitset::new();
        self.fill_ref_pass_mask(pos_0based, min_band, &mut out)?;
        Ok(out)
    }

    /// Band of `local` at `pos_0based`.
    ///
    /// # Errors
    /// Same as [`Self::slices_at`].
    pub fn band_of(
        &self,
        local: LocalSubjectId,
        pos_0based: u32,
    ) -> Result<CallabilityBand, CoreError> {
        let offset = window_offset_of(self.window, pos_0based)?;
        Ok(self.bsi.band_of(offset, local))
    }

    /// Appends the wire form (`window | u32_len(WBSI)`) to `w`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized payloads.
    pub fn encode_into(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        write_window(w, self.window);
        let payload = self.bsi.encode_wire()?;
        w.write_bytes_u32(&payload)
    }

    /// Decodes a plane written by [`Self::encode_into`].
    ///
    /// # Errors
    /// Returns wire or validation errors.
    pub fn decode_from(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        let window = read_window(cur)?;
        let raw = cur.read_bytes_u32()?;
        let bsi = ComplementBsiWindow::decode_wire(raw)?;
        Ok(Self { window, bsi })
    }

    /// As [`Self::decode_from`], but valid only at the ascending `positions`.
    pub(crate) fn decode_at(
        cur: &mut WireCursor<'_>,
        positions: &[u32],
    ) -> Result<Self, CoreError> {
        let window = read_window(cur)?;
        let raw = cur.read_bytes_u32()?;
        let offsets = positions.iter().map(|pos| window_offset_of(window, *pos));
        let offsets: Vec<u16> = offsets.collect::<Result<_, _>>()?;
        let bsi = ComplementBsiWindow::decode_subblocks_at(raw, &offsets)?;
        Ok(Self { window, bsi })
    }
}
