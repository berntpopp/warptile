//! Sealing/opening of individually seekable capsule sections (metadata, contig groups, directory).
//!
//! Every section plaintext is prefixed with `callset_id (u64) | section_id (u32)` and, for
//! encrypted capsules, wrapped in a `WARPENC1` AEAD envelope whose Additional Authenticated Data
//! binds `callset_id || section_id` into both the DEK-wrap and per-segment Poly1305 tags.
//! Decompression uses a streaming `zstd::stream::read::Decoder` bounded by [`MAX_SECTION_BYTES`]
//! without preallocating untrusted `raw_len` capacities up front.

use std::cell::RefCell;
use std::io::Read as _;

use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{
    ByteLen, ByteOffset, CallsetId, CoreError, EnvelopeCryptor, GlobalSubjectId, PartitionKind,
};
use zeroize::Zeroizing;

use crate::format::{
    CapsuleMode, MAX_SECTION_BYTES, MetadataSection, ZSTD_LEVEL, validate_raw_and_encrypted,
    wire_u32,
};
use crate::header_store::CallsetProvenanceDiff;
use crate::record_codec::{decode_partition, partition_byte};
use crate::site_calls::SiteCalls;

thread_local! {
    static ZSTD_COMPRESSOR: RefCell<Option<(zstd::bulk::Compressor<'static>, i32)>> =
        const { RefCell::new(None) };
}

/// Compresses `plain` using a thread-local reusable Zstd `CCtx`.
pub(crate) fn compress_zstd_tl(plain: &[u8], level: i32) -> Result<Vec<u8>, CoreError> {
    ZSTD_COMPRESSOR.with(|cell| {
        if let Ok(mut guard) = cell.try_borrow_mut() {
            if guard.is_none() {
                let created = zstd::bulk::Compressor::new(level)
                    .map_err(|e| CoreError::Codec(format!("zstd compressor init failed: {e}")))?;
                *guard = Some((created, level));
            }
            if let Some((compressor, cached_level)) = guard.as_mut() {
                if *cached_level != level {
                    compressor
                        .set_compression_level(level)
                        .map_err(|e| CoreError::Codec(format!("zstd compression failed: {e}")))?;
                    *cached_level = level;
                }
                return compressor
                    .compress(plain)
                    .map_err(|e| CoreError::Codec(format!("zstd compression failed: {e}")));
            }
        }
        zstd::bulk::compress(plain, level)
            .map_err(|e| CoreError::Codec(format!("zstd compression failed: {e}")))
    })
}

/// Section identifier of the capsule metadata section.
pub(crate) const METADATA_SECTION_ID: u32 = u32::MAX;
/// Section identifier of the encrypted capsule contig directory.
pub(crate) const DIRECTORY_SECTION_ID: u32 = u32::MAX - 1;
/// Length of the `callset_id || section_id` plaintext prefix.
pub(crate) const SECTION_PREFIX_LEN: usize = 12;
const METADATA_VERSION: u8 = 1;
/// Version 1 followed by the [`SiteCalls`]. Written only if there are any.
const METADATA_VERSION_SITE_CALLS: u8 = 2;
const INIT_DECOMPRESS_CAP_MAX: usize = 64 * 1024;

/// Encodes canonical 12-byte section AAD: `callset_id (u64 LE) || section_id (u32 LE)`.
pub(crate) fn section_aad(callset: CallsetId, section_id: u32) -> [u8; 12] {
    let mut aad = [0_u8; 12];
    if let Some(dst) = aad.get_mut(..8) {
        dst.copy_from_slice(&callset.0.to_le_bytes());
    }
    if let Some(dst) = aad.get_mut(8..12) {
        dst.copy_from_slice(&section_id.to_le_bytes());
    }
    aad
}

/// Streams Zstd decompression bounded by `max_bytes` and `expected_raw_len` without preallocating
/// untrusted `expected_raw_len` upfront.
pub(crate) fn decompress_zstd_bounded(
    compressed: &[u8],
    expected_raw_len: u64,
    max_bytes: u64,
    label: &str,
) -> Result<Vec<u8>, CoreError> {
    if expected_raw_len > max_bytes {
        return Err(CoreError::Codec(format!(
            "{label} declared raw length {expected_raw_len} exceeds limit {max_bytes}"
        )));
    }
    let expected_usize =
        usize::try_from(expected_raw_len).map_err(|_| CoreError::IntegerOverflow {
            context: "decompressed section length (usize)",
        })?;
    let init_cap = compressed
        .len()
        .saturating_mul(4)
        .min(INIT_DECOMPRESS_CAP_MAX)
        .min(expected_usize);
    let decoder = zstd::stream::read::Decoder::new(compressed)
        .map_err(|e| CoreError::Codec(format!("{label} zstd decoder init failed: {e}")))?;
    let take_limit = expected_raw_len.min(max_bytes).saturating_add(1);
    let mut bounded = decoder.take(take_limit);
    let mut out = Vec::with_capacity(init_cap);
    bounded
        .read_to_end(&mut out)
        .map_err(|e| CoreError::Codec(format!("{label} zstd decompression failed: {e}")))?;
    if u64::try_from(out.len()).unwrap_or(u64::MAX) > max_bytes {
        return Err(CoreError::Codec(format!(
            "{label} decompressed payload exceeded limit {max_bytes}"
        )));
    }
    if out.len() != expected_usize {
        return Err(CoreError::Codec(format!(
            "{label} length mismatch: expected {expected_usize}, got {}",
            out.len()
        )));
    }
    Ok(out)
}

/// Encryption and compression context for sealing/opening sections.
#[derive(Clone, Copy)]
pub(crate) struct SectionCtx<'a> {
    pub callset: CallsetId,
    pub subject: GlobalSubjectId,
    pub cryptor: Option<&'a dyn EnvelopeCryptor>,
    pub raw_sections: bool,
    /// Stored header bytes when [`crate::MODE_FLAG_HEADER_BOUND`] is set.
    pub bound_header: Option<&'a [u8]>,
    /// Compression level of sections written with this context.
    pub zstd_level: i32,
}

impl SectionCtx<'_> {
    /// Returns the AAD of `section_id`. Contig groups are sealed before the header exists, so
    /// only the metadata and directory envelopes bind it.
    fn aad(&self, section_id: u32) -> Vec<u8> {
        let mut aad = section_aad(self.callset, section_id).to_vec();
        if matches!(section_id, METADATA_SECTION_ID | DIRECTORY_SECTION_ID)
            && let Some(header) = self.bound_header
        {
            aad.extend_from_slice(header);
        }
        aad
    }
}

/// Stored section bytes plus their uncompressed length and CRC32.
pub(crate) struct SealedSection {
    pub stored: Vec<u8>,
    pub raw_len: u32,
    pub crc32: u32,
}

/// Prefixes, optionally Zstd-compresses (unless `ctx.raw_sections` is set), and optionally
/// AEAD-encrypts a section payload with AAD binding.
pub(crate) fn seal_section(
    ctx: SectionCtx<'_>,
    section_id: u32,
    payload: &[u8],
) -> Result<SealedSection, CoreError> {
    validate_raw_and_encrypted(ctx.raw_sections, ctx.cryptor.is_some())?;
    let mut w = WireWriter::with_capacity(payload.len().saturating_add(12));
    w.write_u64(ctx.callset.0);
    w.write_u32(section_id);
    w.write_raw(payload);
    if u64::try_from(w.len()).unwrap_or(u64::MAX) > MAX_SECTION_BYTES {
        return Err(CoreError::Codec(format!(
            "capsule section length {} exceeds limit {MAX_SECTION_BYTES}",
            w.len()
        )));
    }
    let raw_len = wire_u32(w.len(), "section raw length")?;
    let stored = if ctx.raw_sections {
        w.into_bytes()
    } else {
        let plain = Zeroizing::new(w.into_bytes());
        let compressed = compress_zstd_tl(&plain, ctx.zstd_level)?;
        let aad = ctx.aad(section_id);
        match ctx.cryptor {
            Some(cryptor) => cryptor.encrypt_with_aad(ctx.subject, &compressed, &aad)?,
            None => compressed,
        }
    };
    let crc32 = crc32fast::hash(&stored);
    Ok(SealedSection {
        stored,
        raw_len,
        crc32,
    })
}

/// Verifies CRC32, optionally AEAD-decrypts with AAD binding, bounded-decompresses (unless
/// `ctx.raw_sections` is set), and strips the section binding prefix.
pub(crate) fn open_section(
    ctx: SectionCtx<'_>,
    encrypted: bool,
    section_id: u32,
    stored: &[u8],
    raw_len: u32,
    crc32: u32,
) -> Result<Vec<u8>, CoreError> {
    validate_raw_and_encrypted(ctx.raw_sections, encrypted)?;
    verify_crc32(stored, crc32)?;
    if ctx.raw_sections {
        let expected_u64 = u64::from(raw_len);
        if expected_u64 > MAX_SECTION_BYTES {
            return Err(CoreError::Codec(format!(
                "raw section declared raw length {expected_u64} exceeds limit {MAX_SECTION_BYTES}"
            )));
        }
        let expected_usize =
            usize::try_from(expected_u64).map_err(|_| CoreError::IntegerOverflow {
                context: "raw section length (usize)",
            })?;
        if stored.len() != expected_usize {
            return Err(CoreError::Codec(format!(
                "raw section length mismatch: expected {expected_usize}, got {}",
                stored.len()
            )));
        }
        return strip_section_prefix(stored, ctx.callset, section_id);
    }
    let aad = ctx.aad(section_id);
    let decrypted;
    let compressed = if encrypted {
        let cryptor = ctx.cryptor.ok_or_else(|| {
            CoreError::DecryptionFailed("capsule is encrypted but no cryptor was supplied".into())
        })?;
        decrypted = Zeroizing::new(cryptor.decrypt_with_aad(ctx.subject, stored, &aad)?);
        decrypted.as_slice()
    } else {
        stored
    };
    let plain = Zeroizing::new(decompress_zstd_bounded(
        compressed,
        u64::from(raw_len),
        MAX_SECTION_BYTES,
        "section",
    )?);
    strip_section_prefix(&plain, ctx.callset, section_id)
}

/// Seals the contig directory: raw bytes when unencrypted, or Zstd + `WARPENC1` AEAD envelope
/// bound to [`DIRECTORY_SECTION_ID`] when `ctx.cryptor` is set so contig presence (`chrY`) and
/// per-contig record counts never appear in cleartext.
pub(crate) fn seal_directory(ctx: SectionCtx<'_>, raw_dir: &[u8]) -> Result<Vec<u8>, CoreError> {
    validate_raw_and_encrypted(ctx.raw_sections, ctx.cryptor.is_some())?;
    let Some(cryptor) = ctx.cryptor else {
        return Ok(raw_dir.to_vec());
    };
    let mut w = WireWriter::with_capacity(raw_dir.len().saturating_add(12));
    w.write_u64(ctx.callset.0);
    w.write_u32(DIRECTORY_SECTION_ID);
    w.write_raw(raw_dir);
    let raw_len = wire_u32(w.len(), "directory raw length")?;
    let plain = Zeroizing::new(w.into_bytes());
    let compressed = compress_zstd_tl(&plain, ZSTD_LEVEL)?;
    let mut framed = Zeroizing::new(Vec::with_capacity(compressed.len().saturating_add(4)));
    framed.extend_from_slice(&raw_len.to_le_bytes());
    framed.extend_from_slice(&compressed);
    let aad = ctx.aad(DIRECTORY_SECTION_ID);
    cryptor.encrypt_with_aad(ctx.subject, &framed, &aad)
}

/// Opens the contig directory sealed by [`seal_directory`].
pub(crate) fn open_directory(
    ctx: SectionCtx<'_>,
    encrypted: bool,
    stored_dir: &[u8],
) -> Result<Zeroizing<Vec<u8>>, CoreError> {
    validate_raw_and_encrypted(ctx.raw_sections, encrypted)?;
    if !encrypted {
        return Ok(Zeroizing::new(stored_dir.to_vec()));
    }
    let cryptor = ctx.cryptor.ok_or_else(|| {
        CoreError::DecryptionFailed("capsule is encrypted but no cryptor was supplied".into())
    })?;
    let aad = ctx.aad(DIRECTORY_SECTION_ID);
    let framed = Zeroizing::new(cryptor.decrypt_with_aad(ctx.subject, stored_dir, &aad)?);
    let mut cur = WireCursor::new(&framed);
    let raw_len = cur.read_u32()?;
    let compressed = cur.read_slice(cur.remaining())?;
    let plain = Zeroizing::new(decompress_zstd_bounded(
        compressed,
        u64::from(raw_len),
        MAX_SECTION_BYTES,
        "directory",
    )?);
    Ok(Zeroizing::new(strip_section_prefix(
        &plain,
        ctx.callset,
        DIRECTORY_SECTION_ID,
    )?))
}

fn strip_section_prefix(
    plain: &[u8],
    expected_callset: CallsetId,
    expected_section_id: u32,
) -> Result<Vec<u8>, CoreError> {
    let mut cur = WireCursor::new(plain);
    let callset = cur.read_u64()?;
    let id = cur.read_u32()?;
    if callset != expected_callset.0 || id != expected_section_id {
        return Err(CoreError::Codec(format!(
            "section binding mismatch: callset {callset}/section {id}, expected {}/{expected_section_id}",
            expected_callset.0
        )));
    }
    let rest = cur.read_slice(cur.remaining())?;
    Ok(rest.to_vec())
}

/// Capsule-level metadata stored in the metadata section.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct CapsuleMetadata {
    pub mode: CapsuleMode,
    pub partition: PartitionKind,
    pub provenance: CallsetProvenanceDiff,
    pub spanning_total: u64,
    pub witness_total: u64,
    pub site_calls: Option<SiteCalls>,
    /// Only stored for quantized capsules; lossless ones always have them.
    pub keeps_phase_sets: bool,
}

/// Encodes the metadata section plaintext.
pub(crate) fn encode_metadata(meta: &CapsuleMetadata) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    w.write_u8(if meta.site_calls.is_some() {
        METADATA_VERSION_SITE_CALLS
    } else {
        METADATA_VERSION
    });
    w.write_u8(match meta.mode {
        CapsuleMode::LosslessClinical => 0,
        CapsuleMode::QuantizedBiobank => 1 + u8::from(meta.keeps_phase_sets),
    });
    w.write_u8(partition_byte(meta.partition));
    meta.provenance.wire_encode_into(&mut w)?;
    w.write_varint_u64(meta.spanning_total);
    w.write_varint_u64(meta.witness_total);
    if let Some(calls) = &meta.site_calls {
        calls.encode_into(&mut w)?;
    }
    Ok(w.into_bytes())
}

/// Decodes the metadata section plaintext.
pub(crate) fn decode_metadata(bytes: &[u8]) -> Result<CapsuleMetadata, CoreError> {
    let mut cur = WireCursor::new(bytes);
    let version = cur.read_u8()?;
    if !matches!(version, METADATA_VERSION | METADATA_VERSION_SITE_CALLS) {
        return Err(CoreError::Codec(
            "unsupported capsule metadata version".to_owned(),
        ));
    }
    let mode_byte = cur.read_u8()?;
    let mode = match mode_byte {
        0 => CapsuleMode::LosslessClinical,
        1 | 2 => CapsuleMode::QuantizedBiobank,
        other => return Err(CoreError::Codec(format!("invalid capsule mode {other}"))),
    };
    let partition = decode_partition(cur.read_u8()?)?;
    let provenance = CallsetProvenanceDiff::wire_decode_from(&mut cur)?;
    let spanning_total = cur.read_varint_u64()?;
    let witness_total = cur.read_varint_u64()?;
    let site_calls = if version == METADATA_VERSION_SITE_CALLS {
        Some(SiteCalls::decode_from(&mut cur)?)
    } else {
        None
    };
    if !cur.is_eof() {
        return Err(CoreError::Codec(
            "trailing bytes in capsule metadata".to_owned(),
        ));
    }
    Ok(CapsuleMetadata {
        mode,
        partition,
        provenance,
        spanning_total,
        witness_total,
        site_calls,
        keeps_phase_sets: mode_byte == 2,
    })
}

impl MetadataSection {
    pub(crate) fn encode_into(&self, w: &mut WireWriter) {
        w.write_u64(self.offset.0);
        w.write_u32(self.stored_len.0);
        w.write_u32(self.raw_len.0);
        w.write_u32(self.crc32);
    }

    pub(crate) fn decode_from(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        Ok(Self {
            offset: ByteOffset(cur.read_u64()?),
            stored_len: ByteLen(cur.read_u32()?),
            raw_len: ByteLen(cur.read_u32()?),
            crc32: cur.read_u32()?,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::decompress_zstd_bounded;
    use crate::format::{MAX_SECTION_BYTES, ZSTD_LEVEL};

    #[test]
    fn forged_huge_raw_len_fails_safely_without_oom() {
        let compressed = zstd::bulk::compress(b"tiny-payload", ZSTD_LEVEL).unwrap_or_default();
        // Exceeds MAX_SECTION_BYTES (e.g., u32::MAX / u64::MAX forged header).
        assert!(
            decompress_zstd_bounded(
                &compressed,
                u64::from(u32::MAX),
                MAX_SECTION_BYTES,
                "forged"
            )
            .is_err()
        );
        assert!(
            decompress_zstd_bounded(&compressed, u64::MAX, MAX_SECTION_BYTES, "forged").is_err()
        );
        // Within MAX_SECTION_BYTES (128 MiB) on a 12-byte payload: must not preallocate 128 MiB
        // and must reject the post-stream length mismatch cleanly.
        assert!(
            decompress_zstd_bounded(&compressed, MAX_SECTION_BYTES, MAX_SECTION_BYTES, "forged")
                .is_err()
        );
    }
}
