//! Thread-local Zstd-3 block compression and bounded decompression helpers.
//!
//! Provides two wire envelopes shared between `warptile-codec` (`WBS3` `4 kb` callability
//! sub-blocks) and `warptile-stripe` (`FLAG_BLOCK_ZSTD` `WCMP` / `WRAR` blocks):
//!
//! * **Flagged sub-block envelope** (`compress_flagged_zstd` / `decompress_flagged_zstd`):
//!   `[0u8, raw...]` when uncompressed or `[1u8, raw_len: u32 LE, zstd_payload...]` when Zstd-3
//!   shrinks the payload.
//! * **Self-identifying plane-block envelope** (`compress_plane_block` / `decompress_plane_block`):
//!   `[b'W', b'Z', b'B', 1u8, raw_len: u32 LE, zstd_payload...]` when Zstd-3 shrinks the payload,
//!   or the raw block bytes directly (zero overhead) when incompressible. The 3-byte `WZB` prefix
//!   cannot collide with `WCMP` (`b"WCMP"`) or any valid `< 32 KiB` `RareMiniBlock` (whose `u16`
//!   `site_count` is always `< 16_384`, whereas `u16::from_le_bytes(*b"WZ") == 23_127`).

use std::borrow::Cow;
use std::cell::RefCell;

use warptile_core::CoreError;

use crate::wire_ext::codec_err;

/// Default Zstd compression level for per-block `.wtl` payloads.
pub const BLOCK_ZSTD_LEVEL: i32 = 3;

/// Compression flag for raw (uncompressed) flagged payloads.
pub const COMP_FLAG_RAW: u8 = 0;
/// Compression flag for Zstd-compressed flagged payloads.
pub const COMP_FLAG_ZSTD: u8 = 1;

/// 3-byte magic prefix for self-identifying Zstd-compressed plane blocks (`WCMP` / `RareMiniBlock`).
pub const PLANE_BLOCK_ZSTD_MAGIC: [u8; 3] = *b"WZB";
/// Header length of a compressed `WZB` plane block (`3B magic + 1B flag + 4B raw_len`).
const PLANE_BLOCK_ZSTD_HEADER_LEN: usize = 8;

/// Upper bound on the decompressed byte length of one `WBS3` `4 kb` callability sub-block (`64 MiB`).
pub const MAX_WBS3_SUBBLOCK_RAW_BYTES: usize = 64 * 1024 * 1024;
/// Upper bound on the decompressed byte length of one `CommonPlaneBlock` (`16 MiB`).
pub const MAX_COMMON_BLOCK_RAW_BYTES: usize = 16 * 1024 * 1024;

thread_local! {
    static ZSTD_COMPRESSOR: RefCell<Option<zstd::bulk::Compressor<'static>>> =
        const { RefCell::new(None) };
    static ZSTD_DECOMPRESSOR: RefCell<Option<zstd::bulk::Decompressor<'static>>> =
        const { RefCell::new(None) };
}

fn zstd_compress_level3(raw: &[u8]) -> Result<Vec<u8>, CoreError> {
    ZSTD_COMPRESSOR.with(|cell| {
        let mut guard = cell.borrow_mut();
        if guard.is_none() {
            let comp = zstd::bulk::Compressor::new(BLOCK_ZSTD_LEVEL)
                .map_err(|e| codec_err(format!("zstd compressor init failed: {e}")))?;
            *guard = Some(comp);
        }
        let Some(comp) = guard.as_mut() else {
            return Err(codec_err("zstd compressor unavailable"));
        };
        comp.compress(raw)
            .map_err(|e| codec_err(format!("zstd block compress failed: {e}")))
    })
}

/// Decompresses to `raw_len` bytes with the context of this thread. To make one for every small block
/// takes longer than to decompress it.
///
/// # Errors
/// Returns [`CoreError::Codec`] for malformed input, for another length, and if `raw_len` is 0 or
/// above `max_raw_bytes`.
pub fn zstd_decompress_exact(
    compressed: &[u8],
    raw_len: usize,
    max_raw_bytes: usize,
    context: &str,
) -> Result<Vec<u8>, CoreError> {
    if raw_len == 0 || raw_len > max_raw_bytes {
        return Err(codec_err(format!(
            "{context}: raw length {raw_len} outside 1..={max_raw_bytes}"
        )));
    }
    let decoded = ZSTD_DECOMPRESSOR.with(|cell| {
        let mut guard = cell.borrow_mut();
        if guard.is_none() {
            let dec = zstd::bulk::Decompressor::new()
                .map_err(|e| codec_err(format!("zstd decompressor init failed: {e}")))?;
            *guard = Some(dec);
        }
        let Some(dec) = guard.as_mut() else {
            return Err(codec_err("zstd decompressor unavailable"));
        };
        dec.decompress(compressed, raw_len)
            .map_err(|e| codec_err(format!("{context}: zstd decompress failed: {e}")))
    })?;
    if decoded.len() != raw_len {
        return Err(codec_err(format!(
            "{context}: decompressed length {} != declared {raw_len}",
            decoded.len()
        )));
    }
    Ok(decoded)
}

/// Compresses `raw` using the flagged envelope (`[0, raw...]` or `[1, raw_len: u32, zstd...]`).
///
/// Only emits Zstd when the compressed envelope is strictly smaller than `[0, raw...]`.
///
/// # Errors
/// Returns [`CoreError::IntegerOverflow`] if `raw.len() > u32::MAX` or [`CoreError::Codec`] on
/// Zstd initialization/compression failure.
pub fn compress_flagged_zstd(raw: &[u8]) -> Result<Vec<u8>, CoreError> {
    if !raw.is_empty() {
        let compressed = zstd_compress_level3(raw)?;
        if compressed.len().saturating_add(4) < raw.len() {
            let raw_len = u32::try_from(raw.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "zstd flagged raw length",
            })?;
            let mut out = Vec::with_capacity(5_usize.saturating_add(compressed.len()));
            out.push(COMP_FLAG_ZSTD);
            out.extend_from_slice(&raw_len.to_le_bytes());
            out.extend_from_slice(&compressed);
            return Ok(out);
        }
    }
    let mut out = Vec::with_capacity(1_usize.saturating_add(raw.len()));
    out.push(COMP_FLAG_RAW);
    out.extend_from_slice(raw);
    Ok(out)
}

/// Decodes a payload produced by [`compress_flagged_zstd`] with a strict `max_raw_bytes` ceiling.
///
/// # Errors
/// Returns [`CoreError::WireEof`] or [`CoreError::Codec`] on truncated, malformed, or oversized
/// payloads.
pub fn decompress_flagged_zstd(
    encoded: &[u8],
    max_raw_bytes: usize,
) -> Result<Cow<'_, [u8]>, CoreError> {
    let Some(&flag) = encoded.first() else {
        return Err(CoreError::WireEof {
            needed: 1,
            remaining: 0,
        });
    };
    let rest = encoded.get(1..).unwrap_or_default();
    match flag {
        COMP_FLAG_RAW => Ok(Cow::Borrowed(rest)),
        COMP_FLAG_ZSTD => {
            let len_bytes: [u8; 4] =
                rest.get(..4)
                    .and_then(|s| s.try_into().ok())
                    .ok_or(CoreError::WireEof {
                        needed: 4,
                        remaining: rest.len(),
                    })?;
            let raw_len = usize::try_from(u32::from_le_bytes(len_bytes)).map_err(|_| {
                CoreError::IntegerOverflow {
                    context: "zstd flagged raw length",
                }
            })?;
            let payload = rest.get(4..).unwrap_or_default();
            let decoded =
                zstd_decompress_exact(payload, raw_len, max_raw_bytes, "flagged zstd block")?;
            Ok(Cow::Owned(decoded))
        }
        other => Err(codec_err(format!("unknown zstd compression flag {other}"))),
    }
}

/// Returns `true` if `bytes` starts with the self-identifying `WZB` plane-block envelope prefix.
#[must_use]
pub fn is_compressed_plane_block(bytes: &[u8]) -> bool {
    bytes.get(..3) == Some(&PLANE_BLOCK_ZSTD_MAGIC)
}

/// Compresses a `WCMP` or `RareMiniBlock` payload with Zstd-3 when doing so strictly shrinks it.
///
/// When Zstd-3 does not save space, returns `raw` unchanged (zero wrapper bytes).
///
/// # Errors
/// Returns [`CoreError::IntegerOverflow`] if `raw.len() > u32::MAX` or [`CoreError::Codec`] on
/// Zstd failure.
pub fn compress_plane_block(raw: &[u8]) -> Result<Vec<u8>, CoreError> {
    if raw.len() > PLANE_BLOCK_ZSTD_HEADER_LEN {
        let compressed = zstd_compress_level3(raw)?;
        if compressed.len().saturating_add(PLANE_BLOCK_ZSTD_HEADER_LEN) < raw.len() {
            let raw_len = u32::try_from(raw.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "plane block raw length",
            })?;
            let mut out =
                Vec::with_capacity(PLANE_BLOCK_ZSTD_HEADER_LEN.saturating_add(compressed.len()));
            out.extend_from_slice(&PLANE_BLOCK_ZSTD_MAGIC);
            out.push(COMP_FLAG_ZSTD);
            out.extend_from_slice(&raw_len.to_le_bytes());
            out.extend_from_slice(&compressed);
            return Ok(out);
        }
    }
    Ok(raw.to_vec())
}

/// Transparently decompresses a `WZB`-wrapped plane block, or borrows `bytes` unchanged if raw.
///
/// # Errors
/// Returns [`CoreError::WireEof`] or [`CoreError::Codec`] on malformed or oversized `WZB` blocks.
pub fn decompress_plane_block(
    bytes: &[u8],
    max_raw_bytes: usize,
) -> Result<Cow<'_, [u8]>, CoreError> {
    if !is_compressed_plane_block(bytes) {
        return Ok(Cow::Borrowed(bytes));
    }
    let header = bytes
        .get(..PLANE_BLOCK_ZSTD_HEADER_LEN)
        .ok_or(CoreError::WireEof {
            needed: PLANE_BLOCK_ZSTD_HEADER_LEN,
            remaining: bytes.len(),
        })?;
    let flag = header.get(3).copied().unwrap_or(u8::MAX);
    if flag != COMP_FLAG_ZSTD {
        return Err(codec_err(format!("invalid WZB compression flag {flag}")));
    }
    let len_bytes: [u8; 4] =
        header
            .get(4..8)
            .and_then(|s| s.try_into().ok())
            .ok_or(CoreError::WireEof {
                needed: 4,
                remaining: 0,
            })?;
    let raw_len =
        usize::try_from(u32::from_le_bytes(len_bytes)).map_err(|_| CoreError::IntegerOverflow {
            context: "WZB raw length",
        })?;
    let payload = bytes.get(PLANE_BLOCK_ZSTD_HEADER_LEN..).unwrap_or_default();
    let decoded = zstd_decompress_exact(payload, raw_len, max_raw_bytes, "WZB plane block")?;
    Ok(Cow::Owned(decoded))
}
