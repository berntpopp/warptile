//! Wire codecs (`WBSI` and `WBS2` to `WBS5`) for [`ComplementBsiWindow`].
//!
//! * `WBSI`: legacy per-sub-block length-prefixed Portable Roaring payloads.
//! * `WBS2`: upfront sub-block byte-length table + Portable Roaring sub-block bodies.
//! * `WBS3`: upfront `WBS2` sub-block byte-length table + compact tagged `u16` gap-varint sets
//!   (`< 512` subjects) + independent per-`4 kb`-sub-block Zstd-3 compression (`0=raw, 1=zstd`).
//! * `WBS4`: `WBS3` whose sub-block bodies start with the covered offsets of the sub-block:
//!   `0` = every offset, `1` = the compact set that follows. Written only when some sub-block is
//!   not fully covered, so that readers without coverage support reject the tag.
//! * `WBS5`: `WBS4` in which bodies may also be [`packed`]. Written only when that saves space.

use std::borrow::Cow;

use crate::RoaringBitmap as Bitmap;
use rayon::prelude::*;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, STRIPE_WIDTH};

use super::packed;
use super::timeline::{
    SUBBLOCK_SIZE_BP, SUBBLOCKS_PER_WINDOW, decode_transitions, decode_transitions_v3,
    empty_planes, encode_transitions, encode_transitions_v3, read_compact_subject_set, subblock_of,
    write_compact_subject_set,
};
use super::{BsiSubBlock, ComplementBsiWindow};
use crate::is_subset_plane;
use crate::wire_ext::{
    codec_err, ensure_subject_bound, read_bitmap, read_subject_bitmap, write_bitmap, write_tag,
};
use crate::zstd_block::{
    MAX_WBS3_SUBBLOCK_RAW_BYTES, compress_flagged_zstd, decompress_flagged_zstd,
};

/// Legacy `WBSI` wire tag.
pub const BSI_TAG: [u8; 4] = *b"WBSI";
/// Indexed `WBS2` wire tag (upfront sub-block length table, Portable Roaring bodies).
pub const BSI_V2_TAG: [u8; 4] = *b"WBS2";
/// Compact + per-sub-block Zstd `WBS3` wire tag.
pub const BSI_V3_TAG: [u8; 4] = *b"WBS3";

/// `WBS3` plus covered offsets per sub-block.
pub const BSI_V4_TAG: [u8; 4] = *b"WBS4";
/// `WBS4` whose sub-block bodies may be packed.
pub const BSI_V5_TAG: [u8; 4] = *b"WBS5";

/// First byte of a packed body; `0` and `1` are those of the `Zstd` envelope.
const PACKED_BODY: u8 = 2;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BsiFormat {
    V1,
    V2,
    V3,
    V4,
    V5,
}

impl BsiFormat {
    pub(crate) fn from_tag(tag: [u8; 4]) -> Result<Self, CoreError> {
        match tag {
            t if t == BSI_V5_TAG => Ok(Self::V5),
            t if t == BSI_V4_TAG => Ok(Self::V4),
            t if t == BSI_V3_TAG => Ok(Self::V3),
            t if t == BSI_V2_TAG => Ok(Self::V2),
            t if t == BSI_TAG => Ok(Self::V1),
            other => Err(codec_err(format!(
                "BSI tag mismatch: expected WBSI or WBS2 to WBS5, found {other:?}"
            ))),
        }
    }

    const fn tag(self) -> [u8; 4] {
        match self {
            Self::V1 => BSI_TAG,
            Self::V2 => BSI_V2_TAG,
            Self::V3 => BSI_V3_TAG,
            Self::V4 => BSI_V4_TAG,
            Self::V5 => BSI_V5_TAG,
        }
    }

    pub(crate) const fn has_upfront_lens(self) -> bool {
        !matches!(self, Self::V1)
    }

    /// Compact subject sets in Zstd bodies.
    const fn is_compact(self) -> bool {
        matches!(self, Self::V3 | Self::V4 | Self::V5)
    }

    /// Bodies start with their covered offsets.
    const fn has_coverage(self) -> bool {
        matches!(self, Self::V4 | Self::V5)
    }
}

fn encode_subblock_v2(block: &BsiSubBlock, start: u32) -> Result<Vec<u8>, CoreError> {
    let mut body = WireWriter::new();
    let [c0, c1] = block.is_complement;
    body.write_u8(u8::from(c0) | (u8::from(c1) << 1));
    for plane in &block.stored {
        write_bitmap(&mut body, plane)?;
    }
    encode_transitions(&mut body, &block.transitions, start)?;
    Ok(body.into_bytes())
}

fn encode_subblock_compact(
    block: &BsiSubBlock,
    start: u32,
    with_coverage: bool,
) -> Result<Vec<u8>, CoreError> {
    compress_flagged_zstd(&raw_compact_body(block, start, with_coverage)?)
}

fn raw_compact_body(
    block: &BsiSubBlock,
    start: u32,
    with_coverage: bool,
) -> Result<Vec<u8>, CoreError> {
    let mut raw = WireWriter::new();
    if with_coverage {
        raw.write_u8(u8::from(block.covered.is_some()));
        if let Some(covered) = &block.covered {
            write_compact_subject_set(&mut raw, covered)?;
        }
    }
    let [c0, c1] = block.is_complement;
    raw.write_u8(u8::from(c0) | (u8::from(c1) << 1));
    for plane in &block.stored {
        write_compact_subject_set(&mut raw, plane)?;
    }
    encode_transitions_v3(&mut raw, &block.transitions, start)?;
    Ok(raw.into_bytes())
}

/// Bodies of all sub-blocks that are present, for `format`.
fn encode_bodies(
    window: &ComplementBsiWindow,
    format: BsiFormat,
) -> Result<Vec<Vec<u8>>, CoreError> {
    let body = |(start, block): (u32, &BsiSubBlock)| {
        if format.is_compact() {
            encode_subblock_compact(block, start, format.has_coverage())
        } else {
            encode_subblock_v2(block, start)
        }
    };
    let blocks = present_blocks(window);
    if rayon::current_thread_index().is_none() {
        blocks.into_par_iter().map(body).collect()
    } else {
        blocks.into_iter().map(body).collect()
    }
}

/// Blocks that are present, with their start. There are few, and in a large cohort each is much
/// work, so they are encoded in parallel.
fn present_blocks(window: &ComplementBsiWindow) -> Vec<(u32, &BsiSubBlock)> {
    let blocks = (0_u32..).step_by(4096).zip(&window.sub_blocks);
    blocks.filter(|(_, block)| block.present).collect()
}

fn encode_indexed_window(
    window: &ComplementBsiWindow,
    tag: [u8; 4],
    bodies: &[Vec<u8>],
) -> Result<Vec<u8>, CoreError> {
    let present = window.sub_blocks.iter().rev();
    let mask = present.fold(0_u16, |mask, b| (mask << 1) | u16::from(b.present));
    let mut w = WireWriter::new();
    write_tag(&mut w, tag);
    write_bitmap(&mut w, &window.active)?;
    w.write_u16(mask);
    for body in bodies {
        let len = u32::try_from(body.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "BSI sub-block length",
        })?;
        w.write_u32(len);
    }
    for body in bodies {
        w.write_raw(body);
    }
    Ok(w.into_bytes())
}

/// Replaces the `bodies` that are smaller when packed; `false` when there are none.
fn pack_bodies(window: &ComplementBsiWindow, bodies: &mut [Vec<u8>]) -> bool {
    let pack = |((start, block), body): ((u32, &BsiSubBlock), &mut Vec<u8>)| {
        let packed = packed::pack(block, start);
        let is_smaller = packed.len() + 1 < body.len();
        if is_smaller {
            body.clear();
            body.push(PACKED_BODY);
            body.extend_from_slice(&packed);
        }
        is_smaller
    };
    let blocks = present_blocks(window);
    if rayon::current_thread_index().is_none() {
        blocks
            .into_par_iter()
            .zip(bodies)
            .map(pack)
            .reduce(|| false, |a, b| a | b)
    } else {
        blocks
            .into_iter()
            .zip(bodies)
            .fold(false, |any, item| any | pack(item))
    }
}

/// Raw body of a `WBS3`, `WBS4`, or `WBS5` sub-block, given its tag.
///
/// # Errors
/// Returns a wire or codec error for malformed input.
pub fn open_bsi_body(tag: [u8; 4], body: &[u8]) -> Result<Cow<'_, [u8]>, CoreError> {
    match body.split_first() {
        Some((&PACKED_BODY, packed)) if tag == BSI_V5_TAG => {
            raw_compact_body(&packed::unpack(packed, 0)?, 0, true).map(Cow::Owned)
        }
        _ => decompress_flagged_zstd(body, MAX_WBS3_SUBBLOCK_RAW_BYTES),
    }
}

fn decode_sub_block_raw(
    body: &[u8],
    start: u32,
    format: BsiFormat,
) -> Result<BsiSubBlock, CoreError> {
    let is_v3 = format.is_compact();
    let mut cur = WireCursor::new(body);
    let covered = if format.has_coverage() {
        read_coverage(&mut cur)?
    } else {
        None
    };
    let flags = cur.read_u8()?;
    if flags > 3 {
        return Err(codec_err(format!("invalid BSI polarity flags {flags}")));
    }
    let mut stored = empty_planes();
    for plane in &mut stored {
        *plane = if is_v3 {
            read_compact_subject_set(&mut cur, STRIPE_WIDTH)?
        } else {
            read_subject_bitmap(&mut cur, STRIPE_WIDTH)?
        };
    }
    let transitions = if is_v3 {
        decode_transitions_v3(&mut cur, start, STRIPE_WIDTH)?
    } else {
        decode_transitions(&mut cur, start, STRIPE_WIDTH)?
    };
    if !cur.is_eof() {
        return Err(codec_err("trailing bytes in BSI sub-block"));
    }
    Ok(BsiSubBlock {
        present: true,
        is_complement: [flags & 1 == 1, flags & 2 == 2],
        stored,
        transitions,
        covered,
    })
}

fn ensure_only_active(block: &BsiSubBlock, active: &Bitmap) -> Result<(), CoreError> {
    if !block.stored.iter().all(|p| is_subset_plane(p, active)) {
        return Err(codec_err("BSI checkpoint plane exceeds active subjects"));
    }
    let mut deltas = block.transitions.iter().flat_map(|t| &t.delta);
    if !deltas.all(|d| is_subset_plane(d, active)) {
        return Err(codec_err("BSI transition touches inactive subjects"));
    }
    Ok(())
}

fn read_coverage(cur: &mut WireCursor<'_>) -> Result<Option<Bitmap>, CoreError> {
    match cur.read_u8()? {
        0 => Ok(None),
        1 => read_compact_subject_set(cur, SUBBLOCK_SIZE_BP).map(Some),
        other => Err(codec_err(format!("invalid BSI coverage flag {other}"))),
    }
}

fn decode_sub_block(
    body: &[u8],
    start: u32,
    active: &Bitmap,
    format: BsiFormat,
) -> Result<BsiSubBlock, CoreError> {
    let block = match body.split_first() {
        Some((&PACKED_BODY, packed)) if format == BsiFormat::V5 => packed::unpack(packed, start)?,
        _ if format.is_compact() => {
            let raw = decompress_flagged_zstd(body, MAX_WBS3_SUBBLOCK_RAW_BYTES)?;
            decode_sub_block_raw(&raw, start, format)?
        }
        _ => decode_sub_block_raw(body, start, format)?,
    };
    ensure_only_active(&block, active)?;
    Ok(block)
}

fn read_upfront_lens(
    cur: &mut WireCursor<'_>,
    mask: u16,
    format: BsiFormat,
) -> Result<Vec<usize>, CoreError> {
    if !format.has_upfront_lens() {
        return Ok(Vec::new());
    }
    let count = usize::try_from(mask.count_ones()).unwrap_or(0);
    let mut lens = Vec::with_capacity(count);
    for _ in 0..count {
        let len = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
            context: "BSI sub-block length",
        })?;
        lens.push(len);
    }
    Ok(lens)
}

impl ComplementBsiWindow {
    /// Serializes the window in `WBS3` format (upfront sub-block length table, compact `< 512`
    /// gap-varint transition sets, and independent per-`4 kb`-sub-block Zstd-3), in `WBS4` when
    /// some sub-block is only partly covered, or in `WBS5` when packed sub-blocks are smaller;
    /// out-of-scope windows produce zero bytes.
    ///
    /// # Errors
    /// Returns a framing or compression error if any length overflows or Zstd fails.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        if !self.in_scope() {
            return Ok(Vec::new());
        }
        let format = self.unpacked_format();
        let mut bodies = encode_bodies(self, format)?;
        if !pack_bodies(self, &mut bodies) {
            return encode_indexed_window(self, format.tag(), &bodies);
        }
        // Bodies that stay as they are need the coverage that `WBS3` leaves out.
        if !format.has_coverage() {
            bodies = encode_bodies(self, BsiFormat::V4)?;
            pack_bodies(self, &mut bodies);
        }
        encode_indexed_window(self, BSI_V5_TAG, &bodies)
    }

    /// Serializes the window without packed sub-blocks, in `WBS3` or `WBS4`, as older versions do;
    /// out-of-scope windows produce zero bytes.
    ///
    /// # Errors
    /// Same as [`Self::encode_wire`].
    pub fn encode_wire_unpacked(&self) -> Result<Vec<u8>, CoreError> {
        if !self.in_scope() {
            return Ok(Vec::new());
        }
        let format = self.unpacked_format();
        encode_indexed_window(self, format.tag(), &encode_bodies(self, format)?)
    }

    fn unpacked_format(&self) -> BsiFormat {
        if self.sub_blocks.iter().any(|b| b.covered.is_some()) {
            BsiFormat::V4
        } else {
            BsiFormat::V3
        }
    }

    /// Serializes the window in legacy `WBS2` format (upfront sub-block length table with raw
    /// Portable Roaring sub-blocks); out-of-scope windows produce zero bytes.
    ///
    /// # Errors
    /// Returns a framing error if any length overflows, or a codec error for a partly covered
    /// window, which `WBS2` cannot express.
    pub fn encode_wire_v2(&self) -> Result<Vec<u8>, CoreError> {
        if self.sub_blocks.iter().any(|b| b.covered.is_some()) {
            return Err(codec_err("WBS2 cannot store covered offsets"));
        }
        if !self.in_scope() {
            return Ok(Vec::new());
        }
        encode_indexed_window(self, BSI_V2_TAG, &encode_bodies(self, BsiFormat::V2)?)
    }

    /// Parses a window written by [`Self::encode_wire`] (`WBS2` to `WBS5`, or legacy `WBSI`;
    /// empty = out of scope).
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        Self::decode_sub_blocks(bytes, |_| true)
    }

    /// Lazily decodes only the `4 kb` sub-blocks that contain one of the window `offsets` from a
    /// serialized `WBSI` or `WBS2` to `WBS5` payload. Nobody is callable in the others.
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn decode_subblocks_at(bytes: &[u8], offsets: &[u16]) -> Result<Self, CoreError> {
        let mut wanted = [false; SUBBLOCKS_PER_WINDOW];
        for offset in offsets {
            if let Some(is_wanted) = wanted.get_mut(subblock_of(*offset)) {
                *is_wanted = true;
            }
        }
        Self::decode_sub_blocks(bytes, |i| wanted.get(i).copied().unwrap_or(false))
    }

    /// Same as [`Self::decode_subblocks_at`] for one offset.
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input.
    pub fn decode_subblock_at(bytes: &[u8], offset: u16) -> Result<Self, CoreError> {
        Self::decode_subblocks_at(bytes, &[offset])
    }

    fn decode_sub_blocks(bytes: &[u8], wanted: impl Fn(usize) -> bool) -> Result<Self, CoreError> {
        if bytes.is_empty() {
            return Ok(Self::out_of_scope());
        }
        let mut cur = WireCursor::new(bytes);
        let format = BsiFormat::from_tag(cur.read_array::<4>()?)?;
        let active = read_bitmap(&mut cur)?;
        ensure_subject_bound(&active, STRIPE_WIDTH)?;
        let mask = cur.read_u16()?;
        if mask == 0 {
            return Err(codec_err("in-scope BSI window without present sub-blocks"));
        }
        let mut lens_iter = read_upfront_lens(&mut cur, mask, format)?.into_iter();
        let mut jobs: Vec<(usize, u32, &[u8])> = Vec::with_capacity(SUBBLOCKS_PER_WINDOW);
        let mut start = 0_u32;
        for i in 0..SUBBLOCKS_PER_WINDOW {
            if (mask >> i) & 1 == 1 {
                let body = if format.has_upfront_lens() {
                    let len = lens_iter
                        .next()
                        .ok_or_else(|| codec_err("missing BSI sub-block length"))?;
                    cur.read_slice(len)?
                } else {
                    cur.read_bytes_u32()?
                };
                if wanted(i) {
                    jobs.push((i, start, body));
                }
            }
            start += SUBBLOCK_SIZE_BP;
        }
        if !cur.is_eof() {
            return Err(codec_err("trailing bytes after BSI window"));
        }
        let decode = |&(i, start, body): &(usize, u32, &[u8])| {
            decode_sub_block(body, start, &active, format).map(|block| (i, block))
        };
        let decoded: Vec<(usize, BsiSubBlock)> =
            if rayon::current_thread_index().is_none() && jobs.len() > 4 {
                jobs.par_iter().map(decode).collect::<Result<_, _>>()?
            } else {
                jobs.iter().map(decode).collect::<Result<_, _>>()?
            };
        let mut sub_blocks = vec![BsiSubBlock::absent(); SUBBLOCKS_PER_WINDOW];
        for (i, block) in decoded {
            if let Some(slot) = sub_blocks.get_mut(i) {
                *slot = block;
            }
        }
        Ok(Self { active, sub_blocks })
    }

    /// Decodes a single `4 kb` sub-block body fetched via HTTP `GetRange`, given its wire tag
    /// (`WBSI` or `WBS2` to `WBS5`), active bitmap, and `subblock_idx` (`0..16`).
    ///
    /// # Errors
    /// Returns a wire or codec error if `tag`, `subblock_idx`, `active`, or `body` is invalid.
    pub fn decode_subblock_body(
        tag: [u8; 4],
        active: Bitmap,
        subblock_idx: usize,
        body: &[u8],
    ) -> Result<Self, CoreError> {
        let format = BsiFormat::from_tag(tag)?;
        ensure_subject_bound(&active, STRIPE_WIDTH)?;
        if subblock_idx >= SUBBLOCKS_PER_WINDOW {
            return Err(codec_err(format!(
                "BSI sub-block index {subblock_idx} out of range 0..{SUBBLOCKS_PER_WINDOW}"
            )));
        }
        let start = u32::try_from(subblock_idx)
            .map_err(|_| CoreError::IntegerOverflow {
                context: "BSI sub-block start",
            })?
            .saturating_mul(SUBBLOCK_SIZE_BP);
        let mut sub_blocks = vec![BsiSubBlock::absent(); SUBBLOCKS_PER_WINDOW];
        if let Some(slot) = sub_blocks.get_mut(subblock_idx) {
            *slot = decode_sub_block(body, start, &active, format)?;
        }
        Ok(Self { active, sub_blocks })
    }
}
