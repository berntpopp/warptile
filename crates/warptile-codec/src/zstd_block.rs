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
/// Threshold (`1 MiB`) above which [`zstd_decompress_exact`] uses bounded streaming decompression
/// so an untrusted header cannot trigger a multi-megabyte pre-allocation.
const STREAMING_DECODE_THRESHOLD: usize = 1024 * 1024;
/// Buffer size (`64 KiB`) for bounded streaming decompression.
const STREAMING_CHUNK_BYTES: usize = 64 * 1024;
/// Maximum Zstd window log (`23` = `8 MiB`) accepted by bounded streaming decompression.
/// Level 3 Zstd (`BLOCK_ZSTD_LEVEL`) uses `windowLog <= 21` (`2 MiB`), so `8 MiB` accepts
/// standard blocks up to `64 MiB` while preventing forged headers from allocating `128 MiB` windows.
const MAX_STREAMING_WINDOW_LOG: u32 = 23;

thread_local! {
    static ZSTD_COMPRESSOR: RefCell<Option<zstd::bulk::Compressor<'static>>> =
        const { RefCell::new(None) };
    static ZSTD_DECOMPRESSOR: RefCell<Option<zstd::bulk::Decompressor<'static>>> =
        const { RefCell::new(None) };
    static ZSTD_STREAM_DCTX: RefCell<Option<(zstd::zstd_safe::DCtx<'static>, Vec<u8>)>> =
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

fn zstd_decompress_streaming_bounded(
    compressed: &[u8],
    raw_len: usize,
    context: &str,
) -> Result<Vec<u8>, CoreError> {
    let window_log = raw_len
        .checked_next_power_of_two()
        .map_or(MAX_STREAMING_WINDOW_LOG, usize::trailing_zeros)
        .clamp(10, MAX_STREAMING_WINDOW_LOG);
    ZSTD_STREAM_DCTX.with(|cell| {
        let mut guard = cell.borrow_mut();
        if guard.is_none() {
            let dctx = zstd::zstd_safe::DCtx::try_create()
                .ok_or_else(|| codec_err(format!("{context}: zstd stream dctx init failed")))?;
            *guard = Some((dctx, vec![0_u8; STREAMING_CHUNK_BYTES]));
        }
        let Some((dctx, buf)) = guard.as_mut() else {
            return Err(codec_err("zstd stream dctx unavailable"));
        };
        let mut decoder = zstd::stream::read::Decoder::with_context(compressed, dctx);
        decoder
            .window_log_max(window_log)
            .map_err(|e| codec_err(format!("{context}: zstd window_log_max failed: {e}")))?;
        let init_cap = compressed
            .len()
            .saturating_mul(4)
            .min(raw_len)
            .min(STREAMING_DECODE_THRESHOLD);
        let mut out = Vec::with_capacity(init_cap);
        loop {
            let n = std::io::Read::read(&mut decoder, buf)
                .map_err(|e| codec_err(format!("{context}: zstd decompress failed: {e}")))?;
            if n == 0 {
                break;
            }
            if out.len().saturating_add(n) > raw_len {
                return Err(codec_err(format!(
                    "{context}: decompressed length exceeds declared {raw_len}"
                )));
            }
            if let Some(chunk) = buf.get(..n) {
                out.extend_from_slice(chunk);
            }
        }
        if out.len() != raw_len {
            return Err(codec_err(format!(
                "{context}: decompressed length {} != declared {raw_len}",
                out.len()
            )));
        }
        Ok(out)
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
    let expected_u64 = u64::try_from(raw_len).map_err(|_| CoreError::IntegerOverflow {
        context: "zstd raw length",
    })?;
    let frame_size_unknown = match zstd::zstd_safe::get_frame_content_size(compressed) {
        Err(_) => {
            return Err(codec_err(format!("{context}: invalid zstd frame header")));
        }
        Ok(Some(frame_size)) if frame_size != expected_u64 => {
            return Err(codec_err(format!(
                "{context}: zstd frame content size {frame_size} != declared {raw_len}"
            )));
        }
        Ok(Some(_)) => false,
        Ok(None) => true,
    };
    if raw_len > STREAMING_DECODE_THRESHOLD
        && (frame_size_unknown || raw_len > compressed.len().saturating_mul(64))
    {
        return zstd_decompress_streaming_bounded(compressed, raw_len, context);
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

#[cfg(test)]
mod tests {
    use super::*;

    type TestResult = Result<(), Box<dyn std::error::Error>>;

    #[test]
    fn forged_tiny_payload_claiming_64mib_fails_without_large_allocation() -> TestResult {
        // 1. Valid single-frame zstd payload (content size = 16) claiming 64 MiB.
        let tiny_known = zstd::bulk::compress(b"0123456789abcdef", BLOCK_ZSTD_LEVEL)?;
        assert_eq!(
            zstd::zstd_safe::get_frame_content_size(&tiny_known).ok(),
            Some(Some(16))
        );
        assert!(matches!(
            zstd_decompress_exact(
                &tiny_known,
                MAX_WBS3_SUBBLOCK_RAW_BYTES,
                MAX_WBS3_SUBBLOCK_RAW_BYTES,
                "forged known-size frame",
            ),
            Err(CoreError::Codec(_))
        ));

        // 2. Garbage bytes claiming 64 MiB fail at frame-header inspection.
        assert!(matches!(
            zstd_decompress_exact(
                &[0xde, 0xad, 0xbe, 0xef],
                MAX_WBS3_SUBBLOCK_RAW_BYTES,
                MAX_WBS3_SUBBLOCK_RAW_BYTES,
                "forged garbage frame",
            ),
            Err(CoreError::Codec(_))
        ));

        // 3. Valid streaming zstd frame (unknown content size) claiming 64 MiB fails via bounded
        // streaming decode without pre-allocating 64 MiB.
        let mut enc = zstd::stream::write::Encoder::new(Vec::new(), BLOCK_ZSTD_LEVEL)?;
        std::io::Write::write_all(&mut enc, b"tiny streaming payload")?;
        std::io::Write::flush(&mut enc)?;
        let tiny_streaming = enc.finish()?;
        assert_eq!(
            zstd::zstd_safe::get_frame_content_size(&tiny_streaming).ok(),
            Some(None)
        );
        assert!(matches!(
            zstd_decompress_exact(
                &tiny_streaming,
                MAX_WBS3_SUBBLOCK_RAW_BYTES,
                MAX_WBS3_SUBBLOCK_RAW_BYTES,
                "forged streaming frame",
            ),
            Err(CoreError::Codec(_))
        ));

        // 4. Forged zstd frame header with frameContentSize = 64 MiB and truncated body.
        // Magic (4B) + FHD (0xA0 => FCS_Flag=2 => 4-byte FCS + single_segment=1) + FCS (64 MiB).
        let fcs = u32::try_from(MAX_WBS3_SUBBLOCK_RAW_BYTES)?;
        let mut forged_hdr = Vec::with_capacity(12);
        forged_hdr.extend_from_slice(&0xFD2F_B528_u32.to_le_bytes());
        forged_hdr.push(0xA0);
        forged_hdr.extend_from_slice(&fcs.to_le_bytes());
        forged_hdr.push(0x00);
        assert_eq!(
            zstd::zstd_safe::get_frame_content_size(&forged_hdr).ok(),
            Some(Some(u64::try_from(MAX_WBS3_SUBBLOCK_RAW_BYTES)?))
        );
        assert!(matches!(
            zstd_decompress_exact(
                &forged_hdr,
                MAX_WBS3_SUBBLOCK_RAW_BYTES,
                MAX_WBS3_SUBBLOCK_RAW_BYTES,
                "forged 64MiB header",
            ),
            Err(CoreError::Codec(_))
        ));
        Ok(())
    }

    #[test]
    fn large_payload_round_trips_and_rejects_oversized_stream() -> TestResult {
        let len = STREAMING_DECODE_THRESHOLD + 128 * 1024;
        let raw: Vec<u8> = (0..len)
            .map(|i| u8::try_from(i % 251).unwrap_or(0))
            .collect();

        let known = zstd::bulk::compress(&raw, BLOCK_ZSTD_LEVEL)?;
        assert_eq!(
            zstd_decompress_exact(&known, len, MAX_WBS3_SUBBLOCK_RAW_BYTES, "large bulk")?,
            raw
        );

        let streaming = zstd::stream::encode_all(raw.as_slice(), BLOCK_ZSTD_LEVEL)?;
        assert_eq!(
            zstd::zstd_safe::get_frame_content_size(&streaming).ok(),
            Some(None)
        );
        assert_eq!(
            zstd_decompress_exact(
                &streaming,
                len,
                MAX_WBS3_SUBBLOCK_RAW_BYTES,
                "large streaming"
            )?,
            raw
        );

        // Declared length smaller than actual streaming output must fail cleanly.
        assert!(matches!(
            zstd_decompress_exact(
                &streaming,
                len - 1,
                MAX_WBS3_SUBBLOCK_RAW_BYTES,
                "under-declared streaming",
            ),
            Err(CoreError::Codec(_))
        ));

        // Payloads > 8 MiB compressed at level 3 still round-trip under `MAX_STREAMING_WINDOW_LOG`.
        let big_len = 9 * 1024 * 1024;
        let big_raw: Vec<u8> = (0..big_len)
            .map(|i| u8::try_from(i % 251).unwrap_or(0))
            .collect();
        let big_comp = zstd::bulk::compress(&big_raw, BLOCK_ZSTD_LEVEL)?;
        assert_eq!(
            zstd_decompress_exact(&big_comp, big_len, MAX_WBS3_SUBBLOCK_RAW_BYTES, "9MiB")?,
            big_raw
        );

        // A frame advertising a 128 MiB window (`windowLog = 27`) is rejected by `window_log_max`.
        let mut oversized_win = Vec::new();
        oversized_win.extend_from_slice(&0xFD2F_B528_u32.to_le_bytes());
        // FHD = 0x00 (single_segment=0, FCS_Flag=0), Window_Descriptor = 0x88 -> windowLog = 27.
        oversized_win.push(0x00);
        oversized_win.push(0x88);
        oversized_win.push(0x00);
        assert!(matches!(
            zstd_decompress_exact(
                &oversized_win,
                MAX_WBS3_SUBBLOCK_RAW_BYTES,
                MAX_WBS3_SUBBLOCK_RAW_BYTES,
                "oversized window",
            ),
            Err(CoreError::Codec(_))
        ));
        Ok(())
    }
}
