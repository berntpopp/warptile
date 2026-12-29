//! Crate-internal wire helpers shared by every `.wtl` sub-format.
//!
//! All helpers are panic-free and avoid slice indexing; `warptile_codec::RoaringBitmap`
//! payloads are always written in the portable Roaring format.

use warptile_codec::{Portable, RoaringBitmap as Bitmap};
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{AlleleUid, ContigId, CoreError, WindowId};

/// Converts a `usize` length to a `u32` wire count.
pub(crate) fn len_u32(len: usize, context: &'static str) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}

/// Converts a `u32` wire count to a `usize`.
pub(crate) fn to_usize(value: u32, context: &'static str) -> Result<usize, CoreError> {
    usize::try_from(value).map_err(|_| CoreError::IntegerOverflow { context })
}

/// Converts a `usize` count into a `u64`.
pub(crate) fn count_u64(value: usize) -> u64 {
    u64::try_from(value).unwrap_or(u64::MAX)
}

/// Writes a `u32` element count.
pub(crate) fn write_count(
    w: &mut WireWriter,
    len: usize,
    context: &'static str,
) -> Result<(), CoreError> {
    w.write_u32(len_u32(len, context)?);
    Ok(())
}

/// Reads a `u32` element count, bounding it by the remaining bytes divided by `min_elem_bytes`.
pub(crate) fn read_count(
    cur: &mut WireCursor<'_>,
    min_elem_bytes: usize,
    context: &'static str,
) -> Result<usize, CoreError> {
    let raw = cur.read_u32()?;
    let count = to_usize(raw, context)?;
    let needed = count
        .checked_mul(min_elem_bytes.max(1))
        .ok_or(CoreError::IntegerOverflow { context })?;
    if needed > cur.remaining() {
        return Err(CoreError::WireEof {
            needed,
            remaining: cur.remaining(),
        });
    }
    Ok(count)
}

/// Writes a `u32`-length-prefixed portable Roaring bitmap (run-optimized).
pub(crate) fn write_bitmap(w: &mut WireWriter, bitmap: &Bitmap) -> Result<(), CoreError> {
    let mut opt = bitmap.clone();
    opt.run_optimize();
    let bytes = opt.serialize::<Portable>();
    w.write_bytes_u32(&bytes)
}

/// Reads a `u32`-length-prefixed portable Roaring bitmap.
pub(crate) fn read_bitmap(cur: &mut WireCursor<'_>) -> Result<Bitmap, CoreError> {
    let raw = cur.read_bytes_u32()?;
    if raw.is_empty() {
        return Err(CoreError::Codec(
            "empty portable Roaring payload".to_owned(),
        ));
    }
    Bitmap::try_deserialize::<Portable>(raw)
        .ok_or_else(|| CoreError::Codec("corrupt portable Roaring bitmap".to_owned()))
}

/// Writes a 64-byte [`AlleleUid`].
pub(crate) fn write_uid(w: &mut WireWriter, uid: AlleleUid) {
    w.write_raw(&uid.to_bytes());
}

/// Reads a 64-byte [`AlleleUid`].
pub(crate) fn read_uid(cur: &mut WireCursor<'_>) -> Result<AlleleUid, CoreError> {
    AlleleUid::from_bytes(cur.read_array::<64>()?)
}

/// Writes a [`WindowId`] as `contig: u16 | window_idx: u32`.
pub(crate) fn write_window(w: &mut WireWriter, window: WindowId) {
    w.write_u16(window.contig.0);
    w.write_u32(window.window_idx);
}

/// Reads a [`WindowId`] written by [`write_window`].
pub(crate) fn read_window(cur: &mut WireCursor<'_>) -> Result<WindowId, CoreError> {
    let contig = ContigId(cur.read_u16()?);
    let window_idx = cur.read_u32()?;
    Ok(WindowId { contig, window_idx })
}

/// Reads a boolean byte, rejecting values other than `0`/`1`.
pub(crate) fn read_bool(cur: &mut WireCursor<'_>) -> Result<bool, CoreError> {
    match cur.read_u8()? {
        0 => Ok(false),
        1 => Ok(true),
        other => Err(CoreError::Codec(format!("invalid boolean byte {other}"))),
    }
}

/// Appends an IEEE CRC32 trailer over all bytes written so far.
pub(crate) fn finish_with_crc(mut w: WireWriter) -> Vec<u8> {
    let crc = w.crc32();
    w.write_u32(crc);
    w.into_bytes()
}

/// Splits `bytes` into `(payload, crc)` and verifies the trailing CRC32.
pub(crate) fn split_verified(bytes: &[u8]) -> Result<&[u8], CoreError> {
    let body_len = bytes.len().checked_sub(4).ok_or(CoreError::WireEof {
        needed: 4,
        remaining: bytes.len(),
    })?;
    let (payload, trailer) = bytes.split_at_checked(body_len).ok_or(CoreError::WireEof {
        needed: 4,
        remaining: bytes.len(),
    })?;
    let mut cur = WireCursor::new(trailer);
    let expected = cur.read_u32()?;
    verify_crc32(payload, expected)?;
    Ok(payload)
}

/// Fails if the cursor still holds unread bytes.
pub(crate) fn expect_eof(cur: &WireCursor<'_>, context: &str) -> Result<(), CoreError> {
    if cur.is_eof() {
        Ok(())
    } else {
        Err(CoreError::Codec(format!(
            "{context}: {} trailing bytes",
            cur.remaining()
        )))
    }
}

/// Validates that every value of `bitmap` is a valid `LocalSubjectId` (`< 65,536`).
pub(crate) fn check_local_bitmap(bitmap: &Bitmap, context: &str) -> Result<(), CoreError> {
    match bitmap.maximum() {
        Some(max) if max > u32::from(u16::MAX) => Err(CoreError::Codec(format!(
            "{context}: subject id {max} exceeds stripe width"
        ))),
        _ => Ok(()),
    }
}
