//! Complement-polarity bit-sliced (`BSI`) 4-band callability for one `(stripe, modality)`.
//!
//! Each subject's [`CallabilityBand`] (`0..=3`) is encoded as two bit slices
//! (`slice0 = band & 1`, `slice1 = band >> 1`). The `64 kb` window is split into sixteen
//! `4 kb` sub-blocks, each holding a checkpoint of both slices plus sorted `XOR` deltas at
//! positions where any subject changes band. A checkpoint slice whose population exceeds
//! half of the `active` (assayed) subjects is stored as its complement relative to
//! `active` with `is_complement = true`, so dense high-confidence regions store only the
//! sparse uncallable / lower-band subjects.

use croaring::Bitmap;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CallabilityBand, CoreError, LocalSubjectId, WINDOW_SIZE_BP, WindowId};

use crate::bitset::StripeBitset;
use crate::wirefmt::{
    check_local_bitmap, read_bitmap, read_bool, read_count, read_window, write_bitmap, write_count,
    write_window,
};

/// Width of one callability sub-block in base pairs.
pub const SUBBLOCK_BP: u32 = 4096;
/// Number of sub-blocks per `64 kb` window.
pub const SUBBLOCKS_PER_WINDOW: usize = 16;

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

impl PolarBitmap {
    fn encode(slice: &StripeBitset, active: &StripeBitset) -> Self {
        if slice.popcnt() > active.popcnt() / 2 {
            Self {
                is_complement: true,
                stored: active.andnot(slice).to_roaring(),
            }
        } else {
            Self {
                is_complement: false,
                stored: slice.to_roaring(),
            }
        }
    }

    fn resolve_into(&self, active: &StripeBitset, out: &mut StripeBitset) -> Result<(), CoreError> {
        if self.is_complement {
            out.fill_complement_from_roaring(active, &self.stored)
        } else {
            out.fill_from_roaring(&self.stored)
        }
    }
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

/// Checkpoint plus deltas of one `4 kb` sub-block.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CallabilitySubBlock {
    /// `slice0` checkpoint at the sub-block start.
    pub slice0: PolarBitmap,
    /// `slice1` checkpoint at the sub-block start.
    pub slice1: PolarBitmap,
    /// Ascending deltas inside the sub-block.
    pub deltas: Vec<BandDelta>,
}

/// Window-clipped `BSI` callability plane.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CallabilityPlane {
    window: WindowId,
    active: Bitmap,
    blocks: Vec<CallabilitySubBlock>,
}

/// Mutable sweep state used while building.
struct Sweep {
    s0: StripeBitset,
    s1: StripeBitset,
    x0: Bitmap,
    x1: Bitmap,
}

impl Sweep {
    fn apply(&mut self, local: u16, band: u8) {
        let id = LocalSubjectId(local);
        let want0 = band & 1 != 0;
        let want1 = band & 2 != 0;
        if self.s0.contains(id) != want0 {
            toggle(&mut self.s0, &mut self.x0, id);
        }
        if self.s1.contains(id) != want1 {
            toggle(&mut self.s1, &mut self.x1, id);
        }
    }
}

fn toggle(slice: &mut StripeBitset, xor: &mut Bitmap, id: LocalSubjectId) {
    if slice.contains(id) {
        slice.clear(id);
    } else {
        slice.set(id);
    }
    let raw = u32::from(id.0);
    if !xor.remove_checked(raw) {
        xor.add(raw);
    }
}

/// Clips intervals to the window, resolves per-subject overlaps (later start wins), and emits
/// sorted `(offset, order, local, band)` events where `order` puts ends before starts.
fn window_events(
    window: WindowId,
    active: &StripeBitset,
    intervals: &[BandInterval],
) -> Result<Vec<(u32, u8, u16, u8)>, CoreError> {
    let win_start = window.start_pos_0based();
    let win_end = window.end_pos_0based();
    let mut clipped: Vec<(u16, u32, u32, u8)> = Vec::new();
    for iv in intervals {
        if !active.contains(iv.local) {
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
    let mut events = Vec::with_capacity(clipped.len() * 2);
    let mut iter = clipped.iter().peekable();
    while let Some(&(local, start, mut end, band)) = iter.next() {
        if let Some(&&(next_local, next_start, _, _)) = iter.peek()
            && next_local == local
        {
            end = end.min(next_start);
        }
        if start >= end {
            continue;
        }
        events.push((start, 1, local, band));
        if end < WINDOW_SIZE_BP {
            events.push((end, 0, local, 0));
        }
    }
    events.sort_unstable();
    Ok(events)
}

impl CallabilityPlane {
    /// Plane with no assayed subjects.
    #[must_use]
    pub fn empty(window: WindowId) -> Self {
        Self::from_parts_unchecked(window, Bitmap::new(), &StripeBitset::new())
    }

    fn from_parts_unchecked(window: WindowId, active: Bitmap, zero: &StripeBitset) -> Self {
        let blank = CallabilitySubBlock {
            slice0: PolarBitmap::encode(zero, zero),
            slice1: PolarBitmap::encode(zero, zero),
            deltas: Vec::new(),
        };
        Self {
            window,
            active,
            blocks: vec![blank; SUBBLOCKS_PER_WINDOW],
        }
    }

    /// Builds the plane from per-subject band intervals; uncovered positions are `Band0`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for subjects outside `active` or ids beyond the stripe.
    pub fn build(
        window: WindowId,
        active: &Bitmap,
        intervals: &[BandInterval],
    ) -> Result<Self, CoreError> {
        let active_dense = StripeBitset::from_roaring(active)?;
        let events = window_events(window, &active_dense, intervals)?;
        let mut sweep = Sweep {
            s0: StripeBitset::new(),
            s1: StripeBitset::new(),
            x0: Bitmap::new(),
            x1: Bitmap::new(),
        };
        let mut iter = events.iter().peekable();
        let mut blocks = Vec::with_capacity(SUBBLOCKS_PER_WINDOW);
        for block_start in (0..WINDOW_SIZE_BP).step_by(4096) {
            let block_end = block_start + SUBBLOCK_BP;
            while let Some(&(_, _, local, band)) = iter.next_if(|e| e.0 <= block_start) {
                sweep.apply(local, band);
            }
            let slice0 = PolarBitmap::encode(&sweep.s0, &active_dense);
            let slice1 = PolarBitmap::encode(&sweep.s1, &active_dense);
            let mut deltas = Vec::new();
            while let Some(&&(offset, _, _, _)) = iter.peek().filter(|e| e.0 < block_end) {
                sweep.x0.clear();
                sweep.x1.clear();
                while let Some(&(_, _, local, band)) = iter.next_if(|e| e.0 == offset) {
                    sweep.apply(local, band);
                }
                if sweep.x0.is_empty() && sweep.x1.is_empty() {
                    continue;
                }
                let offset_in_block = u16::try_from(offset - block_start).map_err(|_| {
                    CoreError::IntegerOverflow {
                        context: "band delta offset",
                    }
                })?;
                deltas.push(BandDelta {
                    offset_in_block,
                    slice0_xor: sweep.x0.clone(),
                    slice1_xor: sweep.x1.clone(),
                });
            }
            blocks.push(CallabilitySubBlock {
                slice0,
                slice1,
                deltas,
            });
        }
        Ok(Self {
            window,
            active: active.clone(),
            blocks,
        })
    }

    /// Host window.
    #[must_use]
    pub const fn window(&self) -> WindowId {
        self.window
    }

    /// Assayed subjects.
    #[must_use]
    pub const fn active(&self) -> &Bitmap {
        &self.active
    }

    /// Sub-blocks (always sixteen).
    #[must_use]
    pub fn blocks(&self) -> &[CallabilitySubBlock] {
        &self.blocks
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
        let rel = u64::from(pos_0based)
            .checked_sub(self.window.start_pos_0based())
            .filter(|r| *r < u64::from(WINDOW_SIZE_BP))
            .and_then(|r| u32::try_from(r).ok())
            .ok_or(CoreError::InvalidInterval {
                start: pos_0based,
                end: pos_0based.saturating_add(1),
            })?;
        let block_idx = crate::wirefmt::to_usize(rel / SUBBLOCK_BP, "sub-block index")?;
        let in_block = rel % SUBBLOCK_BP;
        let block = self
            .blocks
            .get(block_idx)
            .ok_or_else(|| CoreError::Codec("missing callability sub-block".to_owned()))?;
        let mut active = Box::new(StripeBitset::new());
        active.fill_from_roaring(&self.active)?;
        block.slice0.resolve_into(&active, s0)?;
        block.slice1.resolve_into(&active, s1)?;
        for delta in block
            .deltas
            .iter()
            .take_while(|d| u32::from(d.offset_in_block) <= in_block)
        {
            s0.xor_from_roaring(&delta.slice0_xor)?;
            s1.xor_from_roaring(&delta.slice1_xor)?;
        }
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
        if min_band == CallabilityBand::Band0Uncallable {
            let _ = u64::from(pos_0based)
                .checked_sub(self.window.start_pos_0based())
                .filter(|r| *r < u64::from(WINDOW_SIZE_BP))
                .ok_or(CoreError::InvalidInterval {
                    start: pos_0based,
                    end: pos_0based.saturating_add(1),
                })?;
            return out.fill_from_roaring(&self.active);
        }
        let mut s1 = Box::new(StripeBitset::new());
        self.fill_slices_at(pos_0based, out, &mut s1)?;
        match min_band {
            CallabilityBand::Band0Uncallable => {}
            CallabilityBand::Band1Low => out.or_inplace(&s1),
            CallabilityBand::Band2Medium => *out = *s1,
            CallabilityBand::Band3HighPass => out.and_inplace(&s1),
        }
        Ok(())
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
        let (s0, s1) = self.slices_at(pos_0based)?;
        Ok(CallabilityBand::from_bits(
            u8::from(s0.contains(local)) | (u8::from(s1.contains(local)) << 1),
        ))
    }

    /// Appends the wire form to `w`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized payloads.
    pub fn encode_into(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        write_window(w, self.window);
        write_bitmap(w, &self.active)?;
        for block in &self.blocks {
            for slice in [&block.slice0, &block.slice1] {
                w.write_u8(u8::from(slice.is_complement));
                write_bitmap(w, &slice.stored)?;
            }
            write_count(w, block.deltas.len(), "band delta count")?;
            for delta in &block.deltas {
                w.write_u16(delta.offset_in_block);
                write_bitmap(w, &delta.slice0_xor)?;
                write_bitmap(w, &delta.slice1_xor)?;
            }
        }
        Ok(())
    }

    /// Decodes a plane written by [`Self::encode_into`].
    ///
    /// # Errors
    /// Returns wire or validation errors.
    pub fn decode_from(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        let window = read_window(cur)?;
        let active = read_bitmap(cur)?;
        check_local_bitmap(&active, "callability active set")?;
        let mut blocks = Vec::with_capacity(SUBBLOCKS_PER_WINDOW);
        for _ in 0..SUBBLOCKS_PER_WINDOW {
            let mut polar = Vec::with_capacity(2);
            for _ in 0..2 {
                let is_complement = read_bool(cur)?;
                let stored = read_bitmap(cur)?;
                if !stored.is_subset(&active) {
                    return Err(CoreError::Codec(
                        "callability slice exceeds active set".to_owned(),
                    ));
                }
                polar.push(PolarBitmap {
                    is_complement,
                    stored,
                });
            }
            let count = read_count(cur, 10, "band delta count")?;
            let mut deltas: Vec<BandDelta> = Vec::with_capacity(count);
            for _ in 0..count {
                let offset_in_block = cur.read_u16()?;
                let ascending = deltas
                    .last()
                    .is_none_or(|d| d.offset_in_block < offset_in_block);
                if !ascending || u32::from(offset_in_block) >= SUBBLOCK_BP {
                    return Err(CoreError::Codec(
                        "band deltas are not ascending in-block".to_owned(),
                    ));
                }
                let slice0_xor = read_bitmap(cur)?;
                let slice1_xor = read_bitmap(cur)?;
                if !slice0_xor.is_subset(&active) || !slice1_xor.is_subset(&active) {
                    return Err(CoreError::Codec("band delta exceeds active set".to_owned()));
                }
                deltas.push(BandDelta {
                    offset_in_block,
                    slice0_xor,
                    slice1_xor,
                });
            }
            let mut it = polar.into_iter();
            let (Some(slice0), Some(slice1)) = (it.next(), it.next()) else {
                return Err(CoreError::Codec("missing callability slices".to_owned()));
            };
            blocks.push(CallabilitySubBlock {
                slice0,
                slice1,
                deltas,
            });
        }
        Ok(Self {
            window,
            active,
            blocks,
        })
    }
}
