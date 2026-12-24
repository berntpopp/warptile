//! Lazy single-sub-block wire evaluation and block decoding for `WBSI`, `WBS2`, `WBS3`, and
//! `WBS4` callability planes.

use croaring::{Bitmap, Portable};
use warptile_codec::{
    BSI_TAG, BSI_V2_TAG, BSI_V3_TAG, BSI_V4_TAG, BSI_V5_TAG, COMPACT_SET_EMPTY,
    COMPACT_SET_ROARING, COMPACT_SET_SPARSE_U16, SUBBLOCKS_PER_WINDOW, open_bsi_body,
};
use warptile_core::wire::WireCursor;
use warptile_core::{CallabilityBand, CoreError, LocalSubjectId, STRIPE_WIDTH, WindowId};

use crate::bitset::StripeBitset;
use crate::callability::{SUBBLOCK_BP, window_offset_of};
use crate::wirefmt::{expect_eof, read_window, to_usize};

/// Canonical 8-byte portable Roaring serialization of an empty bitmap.
pub(crate) const EMPTY_PORTABLE_ROARING: [u8; 8] = [0x3a, 0x30, 0, 0, 0, 0, 0, 0];

/// Wire format version of a serialized `ComplementBsiWindow`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BsiWireVersion {
    /// Legacy `WBSI` (inline per-sub-block `u32` lengths, Portable Roaring).
    V1,
    /// Indexed `WBS2` (upfront sub-block `u32` length table, Portable Roaring).
    V2,
    /// Compact + per-sub-block Zstd `WBS3` (upfront length table, compact sets, Zstd-3).
    V3,
    /// `WBS3` whose sub-block bodies start with their covered offsets (`WBS4`).
    V4,
    /// `WBS4` whose sub-block bodies may be packed (`WBS5`).
    V5,
}

impl BsiWireVersion {
    pub(crate) const fn has_upfront_lens(self) -> bool {
        !matches!(self, Self::V1)
    }

    const fn is_compact(self) -> bool {
        matches!(self, Self::V3 | Self::V4 | Self::V5)
    }

    const fn has_coverage(self) -> bool {
        matches!(self, Self::V4 | Self::V5)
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
}

pub(crate) fn parse_wbsi_tag(tag: [u8; 4]) -> Result<BsiWireVersion, CoreError> {
    if tag == BSI_V5_TAG {
        Ok(BsiWireVersion::V5)
    } else if tag == BSI_V4_TAG {
        Ok(BsiWireVersion::V4)
    } else if tag == BSI_V3_TAG {
        Ok(BsiWireVersion::V3)
    } else if tag == BSI_V2_TAG {
        Ok(BsiWireVersion::V2)
    } else if tag == BSI_TAG {
        Ok(BsiWireVersion::V1)
    } else {
        Err(CoreError::Codec(
            "expected WBSI or WBS2 to WBS5 tag".to_owned(),
        ))
    }
}

fn read_varint_slice<'a>(cur: &mut WireCursor<'a>) -> Result<&'a [u8], CoreError> {
    let len_u64 = cur.read_varint_u64()?;
    let len = usize::try_from(len_u64).map_err(|_| CoreError::IntegerOverflow {
        context: "portable bitmap length",
    })?;
    cur.read_slice(len)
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

fn read_u16_gap_list_apply(
    cur: &mut WireCursor<'_>,
    mut on_id: impl FnMut(u16),
) -> Result<(), CoreError> {
    let count =
        usize::try_from(cur.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
            context: "WBS3 compact set length",
        })?;
    if count > cur.remaining() {
        return Err(CoreError::WireEof {
            needed: count,
            remaining: cur.remaining(),
        });
    }
    let mut prev: Option<u16> = None;
    for _ in 0..count {
        let gap =
            u16::try_from(cur.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
                context: "WBS3 u16 gap",
            })?;
        let id = match prev {
            None => gap,
            Some(p) => {
                if gap == 0 {
                    return Err(CoreError::Codec(
                        "zero gap in WBS3 compact subject list".to_owned(),
                    ));
                }
                p.checked_add(gap).ok_or(CoreError::IntegerOverflow {
                    context: "WBS3 u16 gap accumulation",
                })?
            }
        };
        on_id(id);
        prev = Some(id);
    }
    Ok(())
}

fn read_compact_set_bitmap(cur: &mut WireCursor<'_>) -> Result<Bitmap, CoreError> {
    match cur.read_u8()? {
        COMPACT_SET_EMPTY => Ok(Bitmap::new()),
        COMPACT_SET_SPARSE_U16 => {
            let mut ids: Vec<u32> = Vec::new();
            read_u16_gap_list_apply(cur, |id| ids.push(u32::from(id)))?;
            Ok(Bitmap::of(&ids))
        }
        COMPACT_SET_ROARING => read_varint_portable_bitmap(cur),
        other => Err(CoreError::Codec(format!(
            "unknown WBS3 compact set tag {other}"
        ))),
    }
}

/// Reads the coverage prefix of a `WBS4` sub-block body (`None` = every offset).
fn read_covered_offsets(cur: &mut WireCursor<'_>) -> Result<Option<Bitmap>, CoreError> {
    match cur.read_u8()? {
        0 => Ok(None),
        1 => read_compact_set_bitmap(cur).map(Some),
        other => Err(CoreError::Codec(format!(
            "invalid BSI coverage flag {other}"
        ))),
    }
}

fn fill_polar_portable(
    is_direct: bool,
    raw_portable: &[u8],
    active: &StripeBitset,
    out: &mut StripeBitset,
) -> Result<(), CoreError> {
    if raw_portable == EMPTY_PORTABLE_ROARING {
        if is_direct {
            out.clear_all();
        } else {
            out.clone_from(active);
        }
        return Ok(());
    }
    let bmp = decode_portable_slice(raw_portable)?;
    if is_direct {
        out.fill_from_roaring(&bmp)
    } else {
        out.clone_from(active);
        out.clear_from_roaring(&bmp)
    }
}

fn fill_polar_compact(
    is_direct: bool,
    cur: &mut WireCursor<'_>,
    active: &StripeBitset,
    out: &mut StripeBitset,
    apply: bool,
) -> Result<(), CoreError> {
    match cur.read_u8()? {
        COMPACT_SET_EMPTY => {
            if apply {
                if is_direct {
                    out.clear_all();
                } else {
                    out.clone_from(active);
                }
            }
            Ok(())
        }
        COMPACT_SET_SPARSE_U16 => {
            if apply {
                if is_direct {
                    out.clear_all();
                    read_u16_gap_list_apply(cur, |id| out.set(LocalSubjectId(id)))
                } else {
                    out.clone_from(active);
                    read_u16_gap_list_apply(cur, |id| out.clear(LocalSubjectId(id)))
                }
            } else {
                read_u16_gap_list_apply(cur, |_| {})
            }
        }
        COMPACT_SET_ROARING => {
            let raw = read_varint_slice(cur)?;
            if apply {
                fill_polar_portable(is_direct, raw, active, out)
            } else {
                Ok(())
            }
        }
        other => Err(CoreError::Codec(format!(
            "unknown WBS3 compact set tag {other}"
        ))),
    }
}

fn xor_compact_delta(
    cur: &mut WireCursor<'_>,
    dst: &mut StripeBitset,
    apply: bool,
) -> Result<(), CoreError> {
    match cur.read_u8()? {
        COMPACT_SET_EMPTY => Ok(()),
        COMPACT_SET_SPARSE_U16 => {
            if apply {
                read_u16_gap_list_apply(cur, |id| dst.toggle(LocalSubjectId(id)))
            } else {
                read_u16_gap_list_apply(cur, |_| {})
            }
        }
        COMPACT_SET_ROARING => {
            let raw = read_varint_slice(cur)?;
            if apply && raw != EMPTY_PORTABLE_ROARING {
                dst.xor_from_roaring(&decode_portable_slice(raw)?)?;
            }
            Ok(())
        }
        other => Err(CoreError::Codec(format!(
            "unknown WBS3 compact set tag {other}"
        ))),
    }
}

fn read_upfront_subblock_lens(
    cur: &mut WireCursor<'_>,
    mask: u16,
    version: BsiWireVersion,
) -> Result<Vec<usize>, CoreError> {
    if !version.has_upfront_lens() {
        return Ok(Vec::new());
    }
    let count = usize::try_from(mask.count_ones()).unwrap_or(0);
    let mut lens = Vec::with_capacity(count);
    for _ in 0..count {
        lens.push(to_usize(cur.read_u32()?, "BSI sub-block length")?);
    }
    Ok(lens)
}

/// Lazily extracts `(active, ref_pass)` at `pos_0based` from a serialized [`crate::CallabilityPlane`]
/// payload (`window | u32_len(WBSI/WBS2/WBS3)`), skipping the 15 untouched `4 kb` sub-blocks and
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
    let version = parse_wbsi_tag(bcur.read_array::<4>()?)?;
    let active_bytes = read_varint_slice(&mut bcur)?;
    if active_bytes == EMPTY_PORTABLE_ROARING {
        active_out.clear_all();
        ref_pass_out.clear_all();
        return Ok(());
    }
    let active = decode_portable_slice(active_bytes)?;
    active_out.fill_from_roaring(&active)?;
    if min_band == CallabilityBand::Band0Uncallable {
        ref_pass_out.clone_from(active_out);
        return Ok(());
    }
    let mask = bcur.read_u16()?;
    if mask == 0 {
        return Err(CoreError::Codec(
            "in-scope BSI window without present sub-blocks".to_owned(),
        ));
    }
    let mut lens_iter = read_upfront_subblock_lens(&mut bcur, mask, version)?.into_iter();
    let target_idx = usize::from(offset) / 4096;
    let mut target_body: Option<&[u8]> = None;
    for i in 0..SUBBLOCKS_PER_WINDOW {
        if (mask >> i) & 1 == 1 {
            let body = if version.has_upfront_lens() {
                let len = lens_iter
                    .next()
                    .ok_or_else(|| CoreError::Codec("missing BSI sub-block len".to_owned()))?;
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
    eval_wbsi_subblock_into(
        body,
        version,
        target_idx,
        offset,
        min_band,
        active_out,
        ref_pass_out,
    )
}

pub(crate) fn eval_wbsi_subblock_into(
    body: &[u8],
    version: BsiWireVersion,
    target_idx: usize,
    offset: u16,
    min_band: CallabilityBand,
    active: &StripeBitset,
    out: &mut StripeBitset,
) -> Result<(), CoreError> {
    let raw_cow = if version.is_compact() {
        open_bsi_body(version.tag(), body)?
    } else {
        std::borrow::Cow::Borrowed(body)
    };
    let is_v3 = version.is_compact();
    let mut sub = WireCursor::new(&raw_cow);
    if version.has_coverage()
        && let Some(covered) = read_covered_offsets(&mut sub)?
        && !covered.contains(u32::from(offset) % SUBBLOCK_BP)
    {
        out.clear_all();
        return Ok(());
    }
    let flags = sub.read_u8()?;
    if flags > 3 {
        return Err(CoreError::Codec(format!(
            "invalid BSI polarity flags {flags}"
        )));
    }
    let need_s0 = min_band != CallabilityBand::Band2Medium;
    let mut s0 = Box::new(StripeBitset::new());
    if is_v3 {
        fill_polar_compact(flags & 1 != 0, &mut sub, active, &mut s0, need_s0)?;
        fill_polar_compact(flags & 2 != 0, &mut sub, active, out, true)?;
    } else {
        let s0_bytes = read_varint_slice(&mut sub)?;
        let s1_bytes = read_varint_slice(&mut sub)?;
        if need_s0 {
            fill_polar_portable(flags & 1 != 0, s0_bytes, active, &mut s0)?;
        }
        fill_polar_portable(flags & 2 != 0, s1_bytes, active, out)?;
    }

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
            if is_v3 {
                xor_compact_delta(&mut sub, &mut s0, need_s0)?;
            } else {
                let d0 = read_varint_slice(&mut sub)?;
                if need_s0 && d0 != EMPTY_PORTABLE_ROARING {
                    s0.xor_from_roaring(&decode_portable_slice(d0)?)?;
                }
            }
        }
        if pmask & 2 != 0 {
            if is_v3 {
                xor_compact_delta(&mut sub, out, true)?;
            } else {
                let d1 = read_varint_slice(&mut sub)?;
                if d1 != EMPTY_PORTABLE_ROARING {
                    out.xor_from_roaring(&decode_portable_slice(d1)?)?;
                }
            }
        }
        prev = pos;
    }
    match min_band {
        CallabilityBand::Band0Uncallable => out.clone_from(active),
        CallabilityBand::Band1Low => out.or_inplace(&s0),
        CallabilityBand::Band2Medium => {}
        CallabilityBand::Band3HighPass => out.and_inplace(&s0),
    }
    out.and_inplace(active);
    Ok(())
}
