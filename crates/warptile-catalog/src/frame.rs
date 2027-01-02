//! CRC32 framing helpers, collision-free object IDs, `PutMode::Create` upload helper,
//! error adapters, and serde map adapters shared by catalog formats.

use std::collections::BTreeMap;
use std::future::Future;
use std::io::Read as _;
use std::pin::Pin;
use std::sync::Arc;
use std::task::Poll;

use object_store::path::Path;
use object_store::{ObjectStore, PutMode, PutPayload};
use serde::Serialize;
use serde::de::DeserializeOwned;
use sha2::{Digest as _, Sha256};
pub use warptile_core::wire::MAGIC_WAL_V1;
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{CoreError, crash_point};

use crate::conditional_put::put_conditional;

/// Backward-compatible alias for [`MAGIC_WAL_V1`].
pub const MAGIC_WAL_SEGMENT_V1: [u8; 8] = MAGIC_WAL_V1;
/// Magic header for CRC32-framed catalog KV partition blobs (`cs/`, `subj/`, `pack/`, `tile/`, `vec/`, `ann/`).
pub const MAGIC_KV_PARTITION_V1: [u8; 8] = *b"WKVP\x01\x00\x00\x00";
/// Magic header for optional auxiliary catalog fidelity metadata stored inside a `.wtl.col` cell (v1 JSON).
pub const MAGIC_TILE_AUX_V1: [u8; 8] = *b"WAUX\x01\x00\x00\x00";
/// Magic header for compact Zstd-compressed binary `TileAuxData` stored inside a `.wtl.col` cell (v2).
pub const MAGIC_TILE_AUX_V2: [u8; 8] = *b"WAUX\x02\x00\x00\x00";
/// Magic header for byte-shuffled columnar Zstd-compressed `TileAuxData` inside `.wtl.col` (v3).
pub const MAGIC_TILE_AUX_V3: [u8; 8] = *b"WAUX\x03\x00\x00\x00";
/// Magic header for compact binary `TileAuxData` (per-group flags + 1-bit `hom` + binary `star_facts`) (v4).
pub const MAGIC_TILE_AUX_V4: [u8; 8] = *b"WAUX\x04\x00\x00\x00";

/// Decompresses a `Zstd` frame of a store file. Fails if the content is larger than 1 GiB and more than
/// 1024 times the size of the frame: no writer makes such a file, and it could take all memory.
///
/// # Errors
/// Returns [`CoreError::Codec`] then, and for a damaged frame.
pub fn unpack(packed: &[u8], what: &str) -> Result<Vec<u8>, CoreError> {
    let limit = len_u64(packed.len(), "compressed length")?
        .saturating_mul(1_024)
        .max(1 << 30);
    let failed = |e| CoreError::Codec(format!("decompress {what}: {e}"));
    let mut out = Vec::new();
    zstd::stream::read::Decoder::new(packed)
        .map_err(failed)?
        .take(limit.saturating_add(1))
        .read_to_end(&mut out)
        .map_err(failed)?;
    if len_u64(out.len(), "decompressed length")? > limit {
        return Err(CoreError::Codec(format!(
            "{what}: content exceeds {limit} bytes"
        )));
    }
    Ok(out)
}

/// Converts a `serde_json` failure into [`CoreError::Codec`].
pub(crate) fn json_err(err: &serde_json::Error) -> CoreError {
    CoreError::Codec(format!("json codec failure: {err}"))
}

/// Converts an `object_store` failure into [`CoreError::Storage`].
pub(crate) fn store_err(err: &object_store::Error) -> CoreError {
    if let object_store::Error::NotFound { path, .. } = err {
        return CoreError::Storage(format!(
            "{path} was not found in the store. If another command changed or cleaned up the store \
             in the meantime, repeat this one"
        ));
    }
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

/// Generates a 128-bit cryptographically random collision-free hex token for immutable object keys.
///
/// # Errors
/// Returns [`CoreError::Storage`] if the OS CSPRNG fails.
pub fn fresh_object_uid() -> Result<String, CoreError> {
    let mut raw = [0_u8; 16];
    getrandom::fill(&mut raw).map_err(|e| CoreError::Storage(format!("getrandom failure: {e}")))?;
    Ok(hex_encode(&raw))
}

/// Computes the 32-byte SHA-256 digest of `bytes`.
#[must_use]
pub fn sha256_bytes(bytes: &[u8]) -> [u8; 32] {
    let digest = Sha256::digest(bytes);
    let mut out = [0_u8; 32];
    out.copy_from_slice(&digest);
    out
}

/// Computes the 64-character lowercase hex SHA-256 digest of `bytes`.
#[must_use]
pub fn sha256_hex(bytes: &[u8]) -> String {
    hex_encode(&sha256_bytes(bytes))
}

/// Writes an immutable object to `store` strictly using `PutMode::Create` (`put_if_absent`).
///
/// # Errors
/// Returns [`CoreError::CasConflict`] if `key` already exists, or [`CoreError::Storage`] on I/O failure.
pub(crate) async fn put_create_bytes(
    store: &Arc<dyn ObjectStore>,
    key: &str,
    bytes: impl Into<PutPayload>,
) -> Result<(), CoreError> {
    match put_conditional(store, &Path::from(key), bytes.into(), PutMode::Create).await {
        Ok(_) => Ok(()),
        Err(object_store::Error::AlreadyExists { .. }) => Err(CoreError::CasConflict {
            expected: 0,
            actual: 1,
        }),
        Err(e) => Err(store_err(&e)),
    }
}

/// Maximum object-store or catalog KV requests kept in flight by [`run_bounded`] callers.
pub(crate) const MAX_CONCURRENT_IO: usize = 16;

/// Runs one future per item with at most `max_in_flight` active, returning results in completion
/// order and stopping at the first error.
pub(crate) async fn run_bounded<'a, I, Fut, T>(
    items: I,
    max_in_flight: usize,
    mut make_fut: impl FnMut(I::Item) -> Fut,
) -> Result<Vec<T>, CoreError>
where
    I: IntoIterator,
    Fut: Future<Output = Result<T, CoreError>> + 'a,
{
    let mut pending = items.into_iter();
    let limit = max_in_flight.max(1);
    let mut active: Vec<Pin<Box<Fut>>> = Vec::with_capacity(limit);
    let mut results = Vec::new();
    loop {
        while active.len() < limit {
            let Some(item) = pending.next() else {
                break;
            };
            active.push(Box::pin(make_fut(item)));
        }
        if active.is_empty() {
            return Ok(results);
        }
        let (idx, res) = std::future::poll_fn(|cx| {
            for (i, fut) in active.iter_mut().enumerate() {
                if let Poll::Ready(res) = fut.as_mut().poll(cx) {
                    return Poll::Ready((i, res));
                }
            }
            Poll::Pending
        })
        .await;
        drop(active.swap_remove(idx));
        results.push(res?);
    }
}

/// Deletes `keys` concurrently, treating already-absent objects as deleted, and returns how many
/// objects this call removed.
pub(crate) async fn delete_objects(
    store: &Arc<dyn ObjectStore>,
    keys: impl IntoIterator<Item = Path>,
) -> Result<u64, CoreError> {
    use object_store::ObjectStoreExt as _;
    let removed = run_bounded(keys, MAX_CONCURRENT_IO, |key| async move {
        crash_point();
        match store.delete(&key).await {
            Ok(()) => Ok(true),
            Err(object_store::Error::NotFound { .. }) => Ok(false),
            Err(e) => Err(store_err(&e)),
        }
    })
    .await?;
    len_u64(
        removed.into_iter().filter(|r| *r).count(),
        "deleted objects",
    )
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
        let framed = encode_frame(MAGIC_KV_PARTITION_V1, b"hello-catalog").unwrap();
        assert_eq!(
            decode_frame(MAGIC_KV_PARTITION_V1, &framed).unwrap(),
            b"hello-catalog"
        );

        let mut bad_magic = framed.clone();
        bad_magic[0] ^= 0xFF;
        assert!(matches!(
            decode_frame(MAGIC_KV_PARTITION_V1, &bad_magic),
            Err(CoreError::InvalidMagic { .. })
        ));

        let mut bad_crc = framed.clone();
        let mid = bad_crc.len() / 2;
        bad_crc[mid] ^= 0x01;
        assert!(matches!(
            decode_frame(MAGIC_KV_PARTITION_V1, &bad_crc),
            Err(CoreError::ChecksumMismatch { .. })
        ));

        let mut trailing = framed;
        trailing.push(0);
        assert!(matches!(
            decode_frame(MAGIC_KV_PARTITION_V1, &trailing),
            Err(CoreError::Codec(_))
        ));
    }

    #[test]
    fn hex_and_uid_roundtrip() {
        let bytes = [0x00, 0x0f, 0xa5, 0xff];
        let encoded = hex_encode(&bytes);
        assert_eq!(encoded, "000fa5ff");
        assert_eq!(hex_decode(&encoded).unwrap(), bytes);
        assert_eq!(hex_decode("000FA5FF").unwrap(), bytes);
        assert!(matches!(hex_decode("abc"), Err(CoreError::Codec(_))));
        assert!(matches!(hex_decode("zz"), Err(CoreError::Codec(_))));
        let uid = fresh_object_uid().unwrap();
        assert_eq!(uid.len(), 32);
    }
}
