//! Complement-polarity bit-sliced (`BSI`) 4-band callability for one `(stripe, modality)`,
//! backed directly by [`warptile_codec::ComplementBsiWindow`].
//!
//! Each subject's [`CallabilityBand`] (`0..=3`) is encoded as two bit slices
//! (`slice0 = band & 1`, `slice1 = band >> 1`) across sixteen `4 kb` sub-blocks with
//! uncallable-complement polarity checkpoints and sparse `XOR` transitions.

use std::collections::BTreeMap;

use croaring::{Bitmap, Portable};
pub use warptile_codec::{
    ComplementBsiBuilder, ComplementBsiWindow, PlaneTransition, SUBBLOCKS_PER_WINDOW,
    clip_interval_to_window, scope_window_ranges,
};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AssayScope, CallabilityBand, CoreError, LocalSubjectId, STRIPE_WIDTH, WINDOW_SIZE_BP, WindowId,
};

use crate::bitset::StripeBitset;
use crate::wirefmt::{check_local_bitmap, expect_eof, read_window, to_usize, write_window};

/// Width of one callability sub-block in base pairs (`4 kb`).
pub const SUBBLOCK_BP: u32 = warptile_codec::SUBBLOCK_SIZE_BP;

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
}

/// Window-clipped `BSI` callability plane delegating storage and evaluation to
/// [`ComplementBsiWindow`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CallabilityPlane {
    window: WindowId,
    bsi: ComplementBsiWindow,
}

fn blank_subblock() -> CallabilitySubBlock {
    let empty = PolarBitmap {
        is_complement: false,
        stored: Bitmap::new(),
    };
    CallabilitySubBlock {
        slice0: empty.clone(),
        slice1: empty,
        deltas: Vec::new(),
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

    /// Decodes the sixteen `4 kb` sub-blocks from the underlying `WBSI`, propagating wire errors.
    pub(crate) fn decode_blocks(&self) -> Result<Vec<CallabilitySubBlock>, CoreError> {
        let raw = self.bsi.encode_wire()?;
        decode_wbsi_blocks(&raw)
    }

    /// Creates a forward-streaming [`crate::CallabilityForwardCursor`] over this plane's `4 kb`
    /// sub-blocks, amortizing checkpoint decoding and `XOR` delta replay across sorted loci.
    ///
    /// # Errors
    /// Returns codec or wire errors if the active bitmap or `WBSI` sub-blocks are malformed.
    pub fn forward_cursor(&self) -> Result<crate::CallabilityForwardCursor, CoreError> {
        crate::CallabilityForwardCursor::new(self)
    }

    /// Diagnostic view of the sixteen `4 kb` sub-blocks decoded from the underlying `WBSI`.
    #[must_use]
    pub fn blocks(&self) -> Vec<CallabilitySubBlock> {
        self.decode_blocks()
            .unwrap_or_else(|_| vec![blank_subblock(); SUBBLOCKS_PER_WINDOW])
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
}

/// Canonical 8-byte portable Roaring serialization of an empty bitmap.
pub(crate) const EMPTY_PORTABLE_ROARING: [u8; 8] = [0x3a, 0x30, 0, 0, 0, 0, 0, 0];

fn read_varint_slice<'a>(cur: &mut WireCursor<'a>) -> Result<&'a [u8], CoreError> {
    let len_u64 = cur.read_varint_u64()?;
    let len = usize::try_from(len_u64).map_err(|_| CoreError::IntegerOverflow {
        context: "portable bitmap length",
    })?;
    cur.read_slice(len)
}

fn fill_polar_slice(
    is_direct: bool,
    raw_portable: &[u8],
    active: &StripeBitset,
    out: &mut StripeBitset,
) -> Result<(), CoreError> {
    if raw_portable == EMPTY_PORTABLE_ROARING {
        if is_direct {
            out.clear_all();
        } else {
            *out = active.clone();
        }
        return Ok(());
    }
    let bmp = decode_portable_slice(raw_portable)?;
    if is_direct {
        out.fill_from_roaring(&bmp)
    } else {
        *out = active.clone();
        out.clear_from_roaring(&bmp)
    }
}

fn decode_portable_slice(bytes: &[u8]) -> Result<Bitmap, CoreError> {
    let bmp = Bitmap::try_deserialize::<Portable>(bytes)
        .ok_or_else(|| CoreError::Codec("invalid portable Roaring bitmap".to_owned()))?;
    if bmp.maximum().is_some_and(|m| m >= STRIPE_WIDTH) {
        return Err(CoreError::Codec(
            "BSI bitmap subject exceeds stripe width".to_owned(),
        ));
    }
    Ok(bmp)
}

fn parse_wbsi_tag(tag: [u8; 4]) -> Result<bool, CoreError> {
    if tag == *b"WBS2" {
        Ok(true)
    } else if tag == *b"WBSI" {
        Ok(false)
    } else {
        Err(CoreError::Codec("expected WBSI/WBS2 tag".to_owned()))
    }
}

fn read_v2_subblock_lens(
    cur: &mut WireCursor<'_>,
    mask: u16,
    is_v2: bool,
) -> Result<Vec<usize>, CoreError> {
    if !is_v2 {
        return Ok(Vec::new());
    }
    let count = usize::try_from(mask.count_ones()).unwrap_or(0);
    let mut lens = Vec::with_capacity(count);
    for _ in 0..count {
        lens.push(to_usize(cur.read_u32()?, "BSI sub-block length")?);
    }
    Ok(lens)
}

/// Lazily extracts `(active, ref_pass)` at `pos_0based` from a serialized [`CallabilityPlane`]
/// payload (`window | u32_len(WBSI/WBS2)`), skipping the 15 untouched `4 kb` sub-blocks and
/// evaluating directly on [`StripeBitset`] without intermediate Roaring allocations.
pub(crate) fn decode_lazy_callability_at(
    cur: &mut WireCursor<'_>,
    expected_window: WindowId,
    pos_0based: u32,
    min_band: CallabilityBand,
    active_out: &mut StripeBitset,
    ref_pass_out: &mut StripeBitset,
) -> Result<(), CoreError> {
    let window = read_window(cur)?;
    if window != expected_window {
        return Err(CoreError::Codec(
            "callability plane window mismatch".to_owned(),
        ));
    }
    let offset = window_offset_of(window, pos_0based)?;
    let raw = cur.read_bytes_u32()?;
    if raw.is_empty() {
        active_out.clear_all();
        ref_pass_out.clear_all();
        return Ok(());
    }
    let mut bcur = WireCursor::new(raw);
    let is_v2 = parse_wbsi_tag(bcur.read_array::<4>()?)?;
    let active_bytes = read_varint_slice(&mut bcur)?;
    if active_bytes == EMPTY_PORTABLE_ROARING {
        active_out.clear_all();
        ref_pass_out.clear_all();
        return Ok(());
    }
    let active = decode_portable_slice(active_bytes)?;
    active_out.fill_from_roaring(&active)?;
    if min_band == CallabilityBand::Band0Uncallable {
        *ref_pass_out = active_out.clone();
        return Ok(());
    }
    let mask = bcur.read_u16()?;
    if mask == 0 {
        return Err(CoreError::Codec(
            "in-scope BSI window without present sub-blocks".to_owned(),
        ));
    }
    let mut lens_iter = read_v2_subblock_lens(&mut bcur, mask, is_v2)?.into_iter();
    let target_idx = usize::from(offset) / 4096;
    let mut target_body: Option<&[u8]> = None;
    for i in 0..SUBBLOCKS_PER_WINDOW {
        if (mask >> i) & 1 == 1 {
            let body = if is_v2 {
                let len = lens_iter
                    .next()
                    .ok_or_else(|| CoreError::Codec("missing BSI v2 sub-block len".to_owned()))?;
                bcur.read_slice(len)?
            } else {
                bcur.read_bytes_u32()?
            };
            if i == target_idx {
                target_body = Some(body);
            }
        }
    }
    expect_eof(&bcur, "WBSI payload")?;
    let Some(body) = target_body else {
        ref_pass_out.clear_all();
        return Ok(());
    };
    eval_wbsi_subblock_into(body, target_idx, offset, min_band, active_out, ref_pass_out)
}

pub(crate) fn eval_wbsi_subblock_into(
    body: &[u8],
    target_idx: usize,
    offset: u16,
    min_band: CallabilityBand,
    active: &StripeBitset,
    out: &mut StripeBitset,
) -> Result<(), CoreError> {
    let mut sub = WireCursor::new(body);
    let flags = sub.read_u8()?;
    if flags > 3 {
        return Err(CoreError::Codec(format!(
            "invalid BSI polarity flags {flags}"
        )));
    }
    let s0_bytes = read_varint_slice(&mut sub)?;
    let s1_bytes = read_varint_slice(&mut sub)?;
    let need_s0 = min_band != CallabilityBand::Band2Medium;
    let mut s0 = Box::new(StripeBitset::new());
    if need_s0 {
        fill_polar_slice(flags & 1 != 0, s0_bytes, active, &mut s0)?;
    }
    fill_polar_slice(flags & 2 != 0, s1_bytes, active, out)?;

    let t_count = to_usize(
        u32::try_from(sub.read_varint_u64()?).unwrap_or(u32::MAX),
        "BSI transition count",
    )?;
    let mut prev = u32::try_from(target_idx)
        .unwrap_or(0)
        .saturating_mul(SUBBLOCK_BP);
    for _ in 0..t_count {
        let gap = u32::try_from(sub.read_varint_u64()?).unwrap_or(0);
        let pos = prev.saturating_add(gap);
        if pos > u32::from(offset) {
            break;
        }
        let pmask = sub.read_u8()?;
        if pmask & 1 != 0 {
            let d0 = read_varint_slice(&mut sub)?;
            if need_s0 && d0 != EMPTY_PORTABLE_ROARING {
                s0.xor_from_roaring(&decode_portable_slice(d0)?)?;
            }
        }
        if pmask & 2 != 0 {
            let d1 = read_varint_slice(&mut sub)?;
            if d1 != EMPTY_PORTABLE_ROARING {
                out.xor_from_roaring(&decode_portable_slice(d1)?)?;
            }
        }
        prev = pos;
    }
    match min_band {
        CallabilityBand::Band0Uncallable => *out = active.clone(),
        CallabilityBand::Band1Low => out.or_inplace(&s0),
        CallabilityBand::Band2Medium => {}
        CallabilityBand::Band3HighPass => out.and_inplace(&s0),
    }
    out.and_inplace(active);
    Ok(())
}

fn read_varint_portable_bitmap(cur: &mut WireCursor<'_>) -> Result<Bitmap, CoreError> {
    let len = usize::try_from(cur.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
        context: "portable bitmap length",
    })?;
    let bytes = cur.read_slice(len)?;
    let bmp = decode_portable_slice(bytes)?;
    if bmp.get_serialized_size_in_bytes::<Portable>() != bytes.len() {
        return Err(CoreError::Codec(
            "portable Roaring bitmap length mismatch".to_owned(),
        ));
    }
    Ok(bmp)
}

fn decode_wbsi_blocks(raw: &[u8]) -> Result<Vec<CallabilitySubBlock>, CoreError> {
    if raw.is_empty() {
        return Ok(vec![blank_subblock(); SUBBLOCKS_PER_WINDOW]);
    }
    let mut cur = WireCursor::new(raw);
    let is_v2 = parse_wbsi_tag(cur.read_array::<4>()?)?;
    let active = read_varint_portable_bitmap(&mut cur)?;
    let active_nonempty = !active.is_empty();
    let mask = cur.read_u16()?;
    let mut lens_iter = read_v2_subblock_lens(&mut cur, mask, is_v2)?.into_iter();
    let mut out = Vec::with_capacity(SUBBLOCKS_PER_WINDOW);
    for i in 0..SUBBLOCKS_PER_WINDOW {
        if (mask >> i) & 1 == 0 {
            out.push(blank_subblock());
            continue;
        }
        let sub_bytes = if is_v2 {
            let len = lens_iter
                .next()
                .ok_or_else(|| CoreError::Codec("missing BSI v2 sub-block len".to_owned()))?;
            cur.read_slice(len)?
        } else {
            cur.read_bytes_u32()?
        };
        let mut sub = WireCursor::new(sub_bytes);
        let flags = sub.read_u8()?;
        let s0_stored = read_varint_portable_bitmap(&mut sub)?;
        let s1_stored = read_varint_portable_bitmap(&mut sub)?;
        // In WBSI/WBS2, flag bit k == 1 means stored directly; bit k == 0 means `active \ plane`.
        let slice0 = PolarBitmap {
            is_complement: active_nonempty && (flags & 1 == 0),
            stored: s0_stored,
        };
        let slice1 = PolarBitmap {
            is_complement: active_nonempty && (flags & 2 == 0),
            stored: s1_stored,
        };
        let t_count = to_usize(
            u32::try_from(sub.read_varint_u64()?).unwrap_or(u32::MAX),
            "BSI transition count",
        )?;
        let block_start = u32::try_from(i).unwrap_or(0).saturating_mul(SUBBLOCK_BP);
        let mut prev = block_start;
        let mut deltas = Vec::with_capacity(t_count);
        for _ in 0..t_count {
            let gap = u32::try_from(sub.read_varint_u64()?).unwrap_or(0);
            let pos = prev.saturating_add(gap);
            let pmask = sub.read_u8()?;
            let slice0_xor = if pmask & 1 != 0 {
                read_varint_portable_bitmap(&mut sub)?
            } else {
                Bitmap::new()
            };
            let slice1_xor = if pmask & 2 != 0 {
                read_varint_portable_bitmap(&mut sub)?
            } else {
                Bitmap::new()
            };
            let offset_in_block = u16::try_from(pos.saturating_sub(block_start)).unwrap_or(0);
            deltas.push(BandDelta {
                offset_in_block,
                slice0_xor,
                slice1_xor,
            });
            prev = pos;
        }
        out.push(CallabilitySubBlock {
            slice0,
            slice1,
            deltas,
        });
    }
    Ok(out)
}
