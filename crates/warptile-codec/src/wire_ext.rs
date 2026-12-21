//! Shared panic-free wire helpers layered on [`WireWriter`] / [`WireCursor`].
//!
//! Every helper validates lengths against the remaining buffer before allocating so that
//! corrupt or adversarial inputs surface as [`CoreError`] values instead of panics or
//! unbounded allocations.

use croaring::{Bitmap, Portable};
use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

/// Builds a [`CoreError::Codec`] from any displayable message.
pub(crate) fn codec_err(message: impl Into<String>) -> CoreError {
    CoreError::Codec(message.into())
}

/// Converts a `usize` into `u64` for varint framing.
pub(crate) fn usize_to_u64(value: usize, context: &'static str) -> Result<u64, CoreError> {
    u64::try_from(value).map_err(|_| CoreError::IntegerOverflow { context })
}

/// Writes a `usize` length or count as an unsigned LEB128 varint.
pub(crate) fn write_len(
    w: &mut WireWriter,
    value: usize,
    context: &'static str,
) -> Result<(), CoreError> {
    w.write_varint_u64(usize_to_u64(value, context)?);
    Ok(())
}

/// Reads a varint and narrows it to `u32`.
pub(crate) fn read_varint_u32(
    cur: &mut WireCursor<'_>,
    context: &'static str,
) -> Result<u32, CoreError> {
    let raw = cur.read_varint_u64()?;
    u32::try_from(raw).map_err(|_| CoreError::IntegerOverflow { context })
}

/// Reads a varint and narrows it to `u16`.
pub(crate) fn read_varint_u16(
    cur: &mut WireCursor<'_>,
    context: &'static str,
) -> Result<u16, CoreError> {
    let raw = cur.read_varint_u64()?;
    u16::try_from(raw).map_err(|_| CoreError::IntegerOverflow { context })
}

/// Reads a varint and narrows it to `usize`.
pub(crate) fn read_varint_usize(
    cur: &mut WireCursor<'_>,
    context: &'static str,
) -> Result<usize, CoreError> {
    let raw = cur.read_varint_u64()?;
    usize::try_from(raw).map_err(|_| CoreError::IntegerOverflow { context })
}

/// Reads an element count whose items each occupy at least `min_item_bytes` bytes.
///
/// Rejects counts that could not possibly fit in the remaining buffer, which bounds any
/// subsequent `Vec::with_capacity` allocation by the input size.
pub(crate) fn read_count(
    cur: &mut WireCursor<'_>,
    min_item_bytes: usize,
    context: &'static str,
) -> Result<usize, CoreError> {
    let count = read_varint_usize(cur, context)?;
    let needed = count
        .checked_mul(min_item_bytes)
        .ok_or(CoreError::IntegerOverflow { context })?;
    if needed > cur.remaining() {
        return Err(CoreError::WireEof {
            needed,
            remaining: cur.remaining(),
        });
    }
    Ok(count)
}

/// Writes a 4-byte section tag.
pub(crate) fn write_tag(w: &mut WireWriter, tag: [u8; 4]) {
    w.write_raw(&tag);
}

/// Reads and verifies a 4-byte section tag.
pub(crate) fn expect_tag(cur: &mut WireCursor<'_>, tag: [u8; 4]) -> Result<(), CoreError> {
    let actual = cur.read_array::<4>()?;
    if actual != tag {
        return Err(codec_err(format!(
            "section tag mismatch: expected {tag:?}, found {actual:?}"
        )));
    }
    Ok(())
}

/// Serializes `bitmap` in run-optimized portable Roaring form.
#[must_use]
pub(crate) fn portable_bytes(bitmap: &Bitmap) -> Vec<u8> {
    let mut optimized = bitmap.clone();
    optimized.run_optimize();
    optimized.serialize::<Portable>()
}

/// Writes a varint-length-prefixed portable Roaring bitmap.
pub(crate) fn write_bitmap(w: &mut WireWriter, bitmap: &Bitmap) -> Result<(), CoreError> {
    let bytes = portable_bytes(bitmap);
    write_len(w, bytes.len(), "portable bitmap length")?;
    w.write_raw(&bytes);
    Ok(())
}

/// Deserializes an exact portable Roaring payload.
pub(crate) fn bitmap_from_portable(bytes: &[u8]) -> Result<Bitmap, CoreError> {
    let bitmap = Bitmap::try_deserialize::<Portable>(bytes)
        .ok_or_else(|| codec_err("invalid portable Roaring bitmap payload"))?;
    let consumed = bitmap.get_serialized_size_in_bytes::<Portable>();
    if consumed != bytes.len() {
        return Err(codec_err(format!(
            "portable Roaring payload length mismatch: framed {}, decoded {consumed}",
            bytes.len()
        )));
    }
    Ok(bitmap)
}

/// Reads a varint-length-prefixed portable Roaring bitmap.
pub(crate) fn read_bitmap(cur: &mut WireCursor<'_>) -> Result<Bitmap, CoreError> {
    let len = read_varint_usize(cur, "portable bitmap length")?;
    let raw = cur.read_slice(len)?;
    bitmap_from_portable(raw)
}

/// Reads a portable bitmap and verifies every member is a valid `LocalSubjectId` below `bound`.
pub(crate) fn read_subject_bitmap(
    cur: &mut WireCursor<'_>,
    bound: u32,
) -> Result<Bitmap, CoreError> {
    let bitmap = read_bitmap(cur)?;
    ensure_subject_bound(&bitmap, bound)?;
    Ok(bitmap)
}

/// Verifies that every member of `bitmap` is strictly below `bound`.
pub(crate) fn ensure_subject_bound(bitmap: &Bitmap, bound: u32) -> Result<(), CoreError> {
    if let Some(max) = bitmap.maximum()
        && max >= bound
    {
        return Err(codec_err(format!(
            "subject {max} exceeds stripe-local universe bound {bound}"
        )));
    }
    Ok(())
}

/// Returns the encoded byte length of `value` as an unsigned LEB128 varint.
#[inline]
#[must_use]
pub(crate) const fn varint_len_u64(mut value: u64) -> usize {
    let mut len = 1_usize;
    while value >= 0x80 {
        value >>= 7;
        len += 1;
    }
    len
}

/// Writes a strictly increasing `u16` sequence as LEB128 gaps without a length prefix.
pub(crate) fn write_u16_gaps_body(w: &mut WireWriter, values: &[u16]) -> Result<(), CoreError> {
    let mut prev: Option<u16> = None;
    for &value in values {
        let gap = match prev {
            None => value,
            Some(p) if value > p => value - p,
            Some(_) => return Err(codec_err("u16 gap list is not strictly increasing")),
        };
        w.write_varint_u64(u64::from(gap));
        prev = Some(value);
    }
    Ok(())
}

/// Writes a strictly increasing `u16` sequence as LEB128 gaps (first value absolute).
pub(crate) fn write_u16_gaps(w: &mut WireWriter, values: &[u16]) -> Result<(), CoreError> {
    write_len(w, values.len(), "u16 gap list length")?;
    write_u16_gaps_body(w, values)
}

/// Reads `count` strictly increasing `u16` gap-coded values into `extend`.
pub(crate) fn read_u16_gaps_count(
    cur: &mut WireCursor<'_>,
    count: usize,
    mut push: impl FnMut(u16),
) -> Result<(), CoreError> {
    if count > cur.remaining() {
        return Err(CoreError::WireEof {
            needed: count,
            remaining: cur.remaining(),
        });
    }
    let mut prev: Option<u16> = None;
    for _ in 0..count {
        let gap = read_varint_u16(cur, "u16 gap")?;
        let value = match prev {
            None => gap,
            Some(p) => {
                if gap == 0 {
                    return Err(codec_err("zero gap in strictly increasing u16 list"));
                }
                p.checked_add(gap).ok_or(CoreError::IntegerOverflow {
                    context: "u16 gap accumulation",
                })?
            }
        };
        push(value);
        prev = Some(value);
    }
    Ok(())
}

/// Reads a strictly increasing `u16` sequence written by [`write_u16_gaps`].
pub(crate) fn read_u16_gaps(cur: &mut WireCursor<'_>) -> Result<Vec<u16>, CoreError> {
    let count = read_count(cur, 1, "u16 gap list length")?;
    let mut out = Vec::with_capacity(count);
    read_u16_gaps_count(cur, count, |v| out.push(v))?;
    Ok(out)
}

/// Converts a bitmap whose members are known to be `< 65_536` into sorted `u16` values.
pub(crate) fn bitmap_to_u16s(bitmap: &Bitmap) -> Result<Vec<u16>, CoreError> {
    bitmap
        .iter()
        .map(|v| {
            u16::try_from(v).map_err(|_| CoreError::IntegerOverflow {
                context: "bitmap member to LocalSubjectId",
            })
        })
        .collect()
}

/// Builds a bitmap from sorted `u16` values.
#[must_use]
pub(crate) fn u16s_to_bitmap(values: &[u16]) -> Bitmap {
    let widened: Vec<u32> = values.iter().map(|&v| u32::from(v)).collect();
    Bitmap::of(&widened)
}
