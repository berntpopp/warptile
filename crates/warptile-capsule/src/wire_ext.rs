//! Crate-private compact framing helpers layered on [`WireWriter`] / [`WireCursor`].
//!
//! All helpers are panic-free and never index slices directly. Variable-length
//! integers use unsigned LEB128; signed deltas use `ZigZag` mapping.

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AlleleUid, CoreError, ExtTagValue, SpanningDeletionInterval};

/// Converts a `usize` length to `u64` for varint framing.
pub(crate) fn len_u64(len: usize) -> Result<u64, CoreError> {
    u64::try_from(len).map_err(|_| CoreError::IntegerOverflow {
        context: "length (u64)",
    })
}

/// Writes a `usize` length as an unsigned LEB128 varint.
pub(crate) fn put_len(w: &mut WireWriter, len: usize) -> Result<(), CoreError> {
    w.write_varint_u64(len_u64(len)?);
    Ok(())
}

/// Reads an unsigned LEB128 varint length bounded by the remaining cursor bytes.
///
/// `min_item_bytes` is the minimum encoded size of one element and guards against
/// hostile lengths triggering huge allocations.
pub(crate) fn get_len(cur: &mut WireCursor<'_>, min_item_bytes: usize) -> Result<usize, CoreError> {
    let raw = cur.read_varint_u64()?;
    let len = usize::try_from(raw).map_err(|_| CoreError::IntegerOverflow {
        context: "decoded length (usize)",
    })?;
    let needed = len
        .checked_mul(min_item_bytes.max(1))
        .ok_or(CoreError::IntegerOverflow {
            context: "decoded length bound",
        })?;
    if min_item_bytes > 0 && needed > cur.remaining() {
        return Err(CoreError::WireEof {
            needed,
            remaining: cur.remaining(),
        });
    }
    Ok(len)
}

/// Reads an unsigned LEB128 varint that must fit in `u32`.
pub(crate) fn get_varint_u32(cur: &mut WireCursor<'_>) -> Result<u32, CoreError> {
    u32::try_from(cur.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
        context: "varint (u32)",
    })
}

/// Reads an unsigned LEB128 varint that must fit in `u16`.
pub(crate) fn get_varint_u16(cur: &mut WireCursor<'_>) -> Result<u16, CoreError> {
    u16::try_from(cur.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
        context: "varint (u16)",
    })
}

/// Maps a signed integer onto an unsigned `ZigZag` code.
#[must_use]
pub(crate) const fn zigzag_encode(value: i64) -> u64 {
    (value.cast_unsigned() << 1) ^ (value >> 63).cast_unsigned()
}

/// Inverts [`zigzag_encode`].
#[must_use]
pub(crate) const fn zigzag_decode(code: u64) -> i64 {
    (code >> 1).cast_signed() ^ -((code & 1).cast_signed())
}

/// Writes the signed delta `current - previous` as a `ZigZag` varint.
pub(crate) fn put_delta(w: &mut WireWriter, previous: u32, current: u32) {
    let delta = i64::from(current) - i64::from(previous);
    w.write_varint_u64(zigzag_encode(delta));
}

/// Reads a `ZigZag` varint delta and applies it to `previous`.
pub(crate) fn get_delta(cur: &mut WireCursor<'_>, previous: u32) -> Result<u32, CoreError> {
    let delta = zigzag_decode(cur.read_varint_u64()?);
    let value = i64::from(previous)
        .checked_add(delta)
        .ok_or(CoreError::IntegerOverflow {
            context: "delta coordinate",
        })?;
    u32::try_from(value).map_err(|_| CoreError::IntegerOverflow {
        context: "delta coordinate (u32)",
    })
}

/// Writes a varint-length-prefixed byte string.
pub(crate) fn put_bytes(w: &mut WireWriter, bytes: &[u8]) -> Result<(), CoreError> {
    put_len(w, bytes.len())?;
    w.write_raw(bytes);
    Ok(())
}

/// Reads a varint-length-prefixed byte string.
pub(crate) fn get_bytes<'a>(cur: &mut WireCursor<'a>) -> Result<&'a [u8], CoreError> {
    let len = get_len(cur, 1)?;
    cur.read_slice(len)
}

/// Writes a varint-length-prefixed UTF-8 string.
pub(crate) fn put_str(w: &mut WireWriter, text: &str) -> Result<(), CoreError> {
    put_bytes(w, text.as_bytes())
}

/// Reads a varint-length-prefixed UTF-8 string.
pub(crate) fn get_str(cur: &mut WireCursor<'_>) -> Result<String, CoreError> {
    let raw = get_bytes(cur)?;
    std::str::from_utf8(raw)
        .map(ToOwned::to_owned)
        .map_err(|e| CoreError::Codec(format!("invalid UTF-8 string: {e}")))
}

/// Writes a list of strings.
pub(crate) fn put_str_list(w: &mut WireWriter, items: &[String]) -> Result<(), CoreError> {
    put_len(w, items.len())?;
    for item in items {
        put_str(w, item)?;
    }
    Ok(())
}

/// Reads a list of strings.
pub(crate) fn get_str_list(cur: &mut WireCursor<'_>) -> Result<Vec<String>, CoreError> {
    let n = get_len(cur, 1)?;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        out.push(get_str(cur)?);
    }
    Ok(out)
}

/// Writes ordered `(key, value)` string pairs.
pub(crate) fn put_str_pairs(
    w: &mut WireWriter,
    pairs: &[(String, String)],
) -> Result<(), CoreError> {
    put_len(w, pairs.len())?;
    for (k, v) in pairs {
        put_str(w, k)?;
        put_str(w, v)?;
    }
    Ok(())
}

/// Reads ordered `(key, value)` string pairs.
pub(crate) fn get_str_pairs(cur: &mut WireCursor<'_>) -> Result<Vec<(String, String)>, CoreError> {
    let n = get_len(cur, 2)?;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let k = get_str(cur)?;
        let v = get_str(cur)?;
        out.push((k, v));
    }
    Ok(out)
}

/// Writes a list of `u32` values as varints.
pub(crate) fn put_u32_list(w: &mut WireWriter, items: &[u32]) -> Result<(), CoreError> {
    put_len(w, items.len())?;
    for &item in items {
        w.write_varint_u64(u64::from(item));
    }
    Ok(())
}

/// Reads a list of varint `u32` values.
pub(crate) fn get_u32_list(cur: &mut WireCursor<'_>) -> Result<Vec<u32>, CoreError> {
    let n = get_len(cur, 1)?;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        out.push(get_varint_u32(cur)?);
    }
    Ok(out)
}

/// Writes a list of `u16` values as varints.
pub(crate) fn put_u16_list(w: &mut WireWriter, items: &[u16]) -> Result<(), CoreError> {
    put_len(w, items.len())?;
    for &item in items {
        w.write_varint_u64(u64::from(item));
    }
    Ok(())
}

/// Reads a list of varint `u16` values.
pub(crate) fn get_u16_list(cur: &mut WireCursor<'_>) -> Result<Vec<u16>, CoreError> {
    let n = get_len(cur, 1)?;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        out.push(get_varint_u16(cur)?);
    }
    Ok(out)
}

/// Writes a 64-byte [`AlleleUid`].
pub(crate) fn put_uid(w: &mut WireWriter, uid: AlleleUid) {
    w.write_raw(&uid.to_bytes());
}

/// Reads a 64-byte [`AlleleUid`].
pub(crate) fn get_uid(cur: &mut WireCursor<'_>) -> Result<AlleleUid, CoreError> {
    AlleleUid::from_bytes(cur.read_array::<{ AlleleUid::WIRE_LEN }>()?)
}

/// Reads a boolean byte (`0` or `1`).
pub(crate) fn get_bool(cur: &mut WireCursor<'_>) -> Result<bool, CoreError> {
    match cur.read_u8()? {
        0 => Ok(false),
        1 => Ok(true),
        other => Err(CoreError::Codec(format!("invalid boolean byte {other}"))),
    }
}

/// Writes the genotype byte of a spanning deletion: bit 0 for `*/*`, and above it one more than the
/// called ploidy, or 0 without one. Earlier capsules have 0 or 1 here.
pub(crate) fn put_span_genotype(w: &mut WireWriter, span: &SpanningDeletionInterval) {
    let ploidy = span.called_ploidy.map_or(0, |c| c.min(2).saturating_add(1));
    w.write_u8(u8::from(span.is_hom) | ploidy << 1);
}

/// Reads what [`put_span_genotype`] writes.
pub(crate) fn get_span_genotype(cur: &mut WireCursor<'_>) -> Result<(bool, Option<u8>), CoreError> {
    match cur.read_u8()? {
        byte @ 0..=7 => Ok((byte & 1 == 1, (byte >> 1).checked_sub(1))),
        other => Err(CoreError::Codec(format!(
            "invalid spanning-deletion genotype {other}"
        ))),
    }
}

/// Writes one lossless [`ExtTagValue`].
pub(crate) fn put_ext_value(w: &mut WireWriter, value: &ExtTagValue) -> Result<(), CoreError> {
    match value {
        ExtTagValue::Int(v) => {
            w.write_u8(0);
            w.write_varint_u64(zigzag_encode(*v));
        }
        ExtTagValue::Float(v) => {
            w.write_u8(1);
            w.write_f64(*v);
        }
        ExtTagValue::Str(s) => {
            w.write_u8(2);
            put_str(w, s)?;
        }
        ExtTagValue::Flag => w.write_u8(3),
        ExtTagValue::IntVec(items) => {
            w.write_u8(4);
            put_len(w, items.len())?;
            for &v in items {
                w.write_varint_u64(zigzag_encode(v));
            }
        }
        ExtTagValue::FloatVec(items) => {
            w.write_u8(5);
            put_len(w, items.len())?;
            for &v in items {
                w.write_f32(v);
            }
        }
    }
    Ok(())
}

/// Reads one lossless [`ExtTagValue`].
pub(crate) fn get_ext_value(cur: &mut WireCursor<'_>) -> Result<ExtTagValue, CoreError> {
    let tag = cur.read_u8()?;
    let value = match tag {
        0 => ExtTagValue::Int(zigzag_decode(cur.read_varint_u64()?)),
        1 => ExtTagValue::Float(cur.read_f64()?),
        2 => ExtTagValue::Str(get_str(cur)?),
        3 => ExtTagValue::Flag,
        4 => {
            let n = get_len(cur, 1)?;
            let mut items = Vec::with_capacity(n);
            for _ in 0..n {
                items.push(zigzag_decode(cur.read_varint_u64()?));
            }
            ExtTagValue::IntVec(items)
        }
        5 => {
            let n = get_len(cur, 4)?;
            let mut items = Vec::with_capacity(n);
            for _ in 0..n {
                items.push(cur.read_f32()?);
            }
            ExtTagValue::FloatVec(items)
        }
        other => {
            return Err(CoreError::Codec(format!(
                "invalid ext tag value type {other}"
            )));
        }
    };
    Ok(value)
}

/// Writes the lossless `ext_tags` passthrough sidecar.
pub(crate) fn put_ext_tags(
    w: &mut WireWriter,
    tags: &[(String, ExtTagValue)],
) -> Result<(), CoreError> {
    put_len(w, tags.len())?;
    for (key, value) in tags {
        put_str(w, key)?;
        put_ext_value(w, value)?;
    }
    Ok(())
}

/// Goes past what [`put_ext_tags`] writes.
pub(crate) fn skip_ext_tags(cur: &mut WireCursor<'_>) -> Result<(), CoreError> {
    for _ in 0..get_len(cur, 2)? {
        get_bytes(cur)?;
        match cur.read_u8()? {
            0 => {
                cur.read_varint_u64()?;
            }
            1 => {
                cur.read_f64()?;
            }
            2 => {
                get_bytes(cur)?;
            }
            3 => {}
            4 => {
                for _ in 0..get_len(cur, 1)? {
                    cur.read_varint_u64()?;
                }
            }
            5 => {
                for _ in 0..get_len(cur, 4)? {
                    cur.read_f32()?;
                }
            }
            other => {
                return Err(CoreError::Codec(format!(
                    "invalid ext tag value type {other}"
                )));
            }
        }
    }
    Ok(())
}

/// Reads the lossless `ext_tags` passthrough sidecar.
pub(crate) fn get_ext_tags(
    cur: &mut WireCursor<'_>,
) -> Result<Vec<(String, ExtTagValue)>, CoreError> {
    let n = get_len(cur, 2)?;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let key = get_str(cur)?;
        let value = get_ext_value(cur)?;
        out.push((key, value));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::{zigzag_decode, zigzag_encode};

    #[test]
    fn zigzag_round_trips_extremes() {
        for v in [0_i64, 1, -1, 63, -64, i64::MAX, i64::MIN] {
            assert_eq!(zigzag_decode(zigzag_encode(v)), v);
        }
    }
}
