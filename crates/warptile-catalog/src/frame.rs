//! CRC32 framing helpers, error adapters, and serde map adapters shared by catalog formats.
//!
//! Every catalog object (`.wcs` stripe states, detached column payloads, fact sidecars) is
//! wrapped in a frame of the form `magic (8 B) | body_len (u64) | body | crc32(body) (u32)`.

use std::collections::BTreeMap;

use serde::Serialize;
use serde::de::DeserializeOwned;
use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};

/// Magic header for compacted per-`(WindowId, SubjectStripeId)` catalog stripe states.
pub const MAGIC_STRIPE_STATE_V1: [u8; 8] = *b"WCSS\x01\x00\x00\x00";
/// Magic header for durable `MemWAL` segments.
pub const MAGIC_WAL_SEGMENT_V1: [u8; 8] = *b"WWAL\x01\x00\x00\x00";

/// Converts a `serde_json` failure into [`CoreError::Codec`].
pub(crate) fn json_err(err: &serde_json::Error) -> CoreError {
    CoreError::Codec(format!("json codec failure: {err}"))
}

/// Converts an `object_store` failure into [`CoreError::Storage`].
pub(crate) fn store_err(err: &object_store::Error) -> CoreError {
    CoreError::Storage(format!("object store failure: {err}"))
}

/// Converts a `usize` length into an explicit `u64` wire length.
pub(crate) fn len_u64(len: usize, context: &'static str) -> Result<u64, CoreError> {
    u64::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}

/// Converts a `usize` length into an explicit `u32` wire length.
pub(crate) fn len_u32(len: usize, context: &'static str) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}

/// Converts an explicit `u64` wire length into a `usize` buffer length.
pub(crate) fn to_usize(value: u64, context: &'static str) -> Result<usize, CoreError> {
    usize::try_from(value).map_err(|_| CoreError::IntegerOverflow { context })
}

/// Wraps raw `body` bytes in a `magic | len | body | crc32` frame.
///
/// # Errors
/// Returns [`CoreError::IntegerOverflow`] if `body` exceeds `u64::MAX` bytes.
pub fn encode_frame(magic: [u8; 8], body: &[u8]) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::with_capacity(body.len().saturating_add(20));
    w.write_raw(&magic);
    w.write_u64(len_u64(body.len(), "frame body length")?);
    w.write_raw(body);
    w.write_u32(crc32fast::hash(body));
    Ok(w.into_bytes())
}

/// Verifies a `magic | len | body | crc32` frame and borrows its body.
///
/// # Errors
/// Returns [`CoreError::InvalidMagic`], [`CoreError::WireEof`], [`CoreError::ChecksumMismatch`],
/// or [`CoreError::Codec`] when trailing bytes follow the frame.
pub fn decode_frame(magic: [u8; 8], bytes: &[u8]) -> Result<&[u8], CoreError> {
    let mut cur = WireCursor::new(bytes);
    cur.expect_magic(magic)?;
    let len = to_usize(cur.read_u64()?, "frame body length")?;
    let body = cur.read_slice(len)?;
    let crc = cur.read_u32()?;
    verify_crc32(body, crc)?;
    if !cur.is_eof() {
        return Err(CoreError::Codec(format!(
            "{} trailing bytes after catalog frame",
            cur.remaining()
        )));
    }
    Ok(body)
}

/// Serializes `value` as JSON and wraps it in a CRC32 frame.
///
/// # Errors
/// Returns [`CoreError::Codec`] on serialization failure.
pub fn encode_json_frame<T: Serialize>(magic: [u8; 8], value: &T) -> Result<Vec<u8>, CoreError> {
    let body = serde_json::to_vec(value).map_err(|e| json_err(&e))?;
    encode_frame(magic, &body)
}

/// Verifies a CRC32 frame and deserializes its JSON body.
///
/// # Errors
/// Returns framing errors from [`decode_frame`] or [`CoreError::Codec`] on invalid JSON.
pub fn decode_json_frame<T: DeserializeOwned>(
    magic: [u8; 8],
    bytes: &[u8],
) -> Result<T, CoreError> {
    let body = decode_frame(magic, bytes)?;
    serde_json::from_slice(body).map_err(|e| json_err(&e))
}

/// Lowercase hexadecimal encoding (used for object-store-safe key segments).
#[must_use]
pub fn hex_encode(bytes: &[u8]) -> String {
    const DIGITS: &[u8; 16] = b"0123456789abcdef";
    let mut out = String::with_capacity(bytes.len().saturating_mul(2));
    for &b in bytes {
        for nibble in [b >> 4, b & 0x0f] {
            let ch = DIGITS.get(usize::from(nibble)).copied().unwrap_or(b'0');
            out.push(char::from(ch));
        }
    }
    out
}

/// Decodes lowercase/uppercase hexadecimal text.
///
/// # Errors
/// Returns [`CoreError::Codec`] for odd-length input or non-hex characters.
pub fn hex_decode(text: &str) -> Result<Vec<u8>, CoreError> {
    fn nibble(c: u8) -> Result<u8, CoreError> {
        match c {
            b'0'..=b'9' => Ok(c - b'0'),
            b'a'..=b'f' => Ok(c - b'a' + 10),
            b'A'..=b'F' => Ok(c - b'A' + 10),
            other => Err(CoreError::Codec(format!("invalid hex digit {other:#04x}"))),
        }
    }
    let raw = text.as_bytes();
    if !raw.len().is_multiple_of(2) {
        return Err(CoreError::Codec("odd-length hex string".to_owned()));
    }
    let (pairs, _) = raw.as_chunks::<2>();
    pairs
        .iter()
        .map(|&[hi, lo]| Ok((nibble(hi)? << 4) | nibble(lo)?))
        .collect()
}

/// Serde adapter serializing a `BTreeMap` as an ordered sequence of `(key, value)` pairs.
///
/// JSON objects only admit string keys; this adapter keeps structured keys (`SuperTileId`,
/// `(WindowId, ModalitySlot)`, ...) losslessly exportable.
pub mod map_as_vec {
    use super::BTreeMap;
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    /// Serializes `map` as a sequence of pairs.
    ///
    /// # Errors
    /// Propagates serializer errors.
    pub fn serialize<K, V, S>(map: &BTreeMap<K, V>, serializer: S) -> Result<S::Ok, S::Error>
    where
        K: Serialize,
        V: Serialize,
        S: Serializer,
    {
        serializer.collect_seq(map.iter())
    }

    /// Deserializes a sequence of pairs into a `BTreeMap`.
    ///
    /// # Errors
    /// Propagates deserializer errors.
    pub fn deserialize<'de, K, V, D>(deserializer: D) -> Result<BTreeMap<K, V>, D::Error>
    where
        K: Deserialize<'de> + Ord,
        V: Deserialize<'de>,
        D: Deserializer<'de>,
    {
        let pairs = Vec::<(K, V)>::deserialize(deserializer)?;
        Ok(pairs.into_iter().collect())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn frame_roundtrip_and_error_cases() {
        let framed = encode_frame(MAGIC_STRIPE_STATE_V1, b"hello-catalog").unwrap();
        assert_eq!(
            decode_frame(MAGIC_STRIPE_STATE_V1, &framed).unwrap(),
            b"hello-catalog"
        );

        let mut bad_magic = framed.clone();
        bad_magic[0] ^= 0xFF;
        assert!(matches!(
            decode_frame(MAGIC_STRIPE_STATE_V1, &bad_magic),
            Err(CoreError::InvalidMagic { .. })
        ));

        let mut bad_crc = framed.clone();
        let mid = bad_crc.len() / 2;
        bad_crc[mid] ^= 0x01;
        assert!(matches!(
            decode_frame(MAGIC_STRIPE_STATE_V1, &bad_crc),
            Err(CoreError::ChecksumMismatch { .. })
        ));

        let mut trailing = framed;
        trailing.push(0);
        assert!(matches!(
            decode_frame(MAGIC_STRIPE_STATE_V1, &trailing),
            Err(CoreError::Codec(_))
        ));
    }

    #[test]
    fn hex_roundtrip_and_rejects_invalid() {
        let bytes = [0x00, 0x0f, 0xa5, 0xff];
        let encoded = hex_encode(&bytes);
        assert_eq!(encoded, "000fa5ff");
        assert_eq!(hex_decode(&encoded).unwrap(), bytes);
        assert_eq!(hex_decode("000FA5FF").unwrap(), bytes);
        assert!(matches!(hex_decode("abc"), Err(CoreError::Codec(_))));
        assert!(matches!(hex_decode("zz"), Err(CoreError::Codec(_))));
    }
}
