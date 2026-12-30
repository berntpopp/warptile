//! Multi-chunk binary `.wtr` wire codec (`WTRG\x02` writer/reader + `WTRG\x01`/`WTCE\x01` reader).
//!
//! `WTRG\x02` provides:
//! - Typed `REPCN`, `REPCI`, `AP`, `METH`/`AM`, `GQ`, flags, verbatim `tralala` metadata string,
//!   and attached `<VNTRMUT>` records.
//! - Per-chunk AEAD encryption (`EnvelopeCryptor`) when a cryptor is supplied.
//! - Trailing `(trid -> chunk_idx)` directory + chunk offset table for `O(1)` locus lookup.
//! - Fixed header `locus_count` and `call_count` for `O(1)` shard counting without chunk decode.

use std::collections::BTreeMap;
use std::io::Read as _;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, EnvelopeCryptor};

use super::codec_chunk::{decode_tr_chunk_v2, encode_tr_chunk_v2, estimate_locus_bytes};
use super::{MAGIC_TR_V1, MAGIC_TR_V2, TR_ENVELOPE_SUBJECT, TrCatalog, TrLocusRecord};

const ENC_ENVELOPE_MAGIC_V1: [u8; 8] = *b"WTCE\x01\x00\x00\x00";
const FLAG_ENCRYPTED: u32 = 1;
/// Maximum uncompressed size of any single `.wtr` chunk (enforced on both encode and decode).
const MAX_CHUNK_RAW_BYTES: u64 = 64 * 1024 * 1024;
const TARGET_CHUNK_RAW_BYTES: usize = 32 * 1024 * 1024;
/// Fixed size of the `WTRG\x02` header (`magic` + `chunk_count` + `flags` + `locus_count` + `call_count`).
pub const WTR_V2_HEADER_LEN: usize = 28;

/// Summary counts read in `O(1)` from a `WTRG\x02` header without decrypting or decompressing chunks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TrShardHeaderCounts {
    pub locus_count: u32,
    pub call_count: u64,
    pub encrypted: bool,
}

/// Reads `(locus_count, call_count, encrypted)` from the 28-byte `WTRG\x02` header, or returns
/// `None` if the prefix is not a `WTRG\x02` file (e.g. legacy `WTRG\x01` or `WTCE\x01`).
#[must_use]
pub fn peek_wtr_v2_header(prefix: &[u8]) -> Option<TrShardHeaderCounts> {
    if prefix.len() < WTR_V2_HEADER_LEN || prefix.get(..8) != Some(&MAGIC_TR_V2) {
        return None;
    }
    let flags = u32::from_le_bytes(prefix.get(12..16)?.try_into().ok()?);
    let locus_count = u32::from_le_bytes(prefix.get(16..20)?.try_into().ok()?);
    let call_count = u64::from_le_bytes(prefix.get(20..28)?.try_into().ok()?);
    Some(TrShardHeaderCounts {
        locus_count,
        call_count,
        encrypted: (flags & FLAG_ENCRYPTED) != 0,
    })
}

impl TrCatalog {
    /// Encodes the catalog into plaintext `WTRG\x02` multi-chunk binary format with trailing
    /// `(trid -> chunk_idx)` directory and CRC32 checksum.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] or [`CoreError::Codec`] if a single locus exceeds
    /// the chunk limit or compression fails.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        self.encode_v2_inner(TARGET_CHUNK_RAW_BYTES, b"", None)
    }

    /// Encodes the catalog into `WTRG\x02` with optional per-chunk AEAD encryption (`cryptor`).
    ///
    /// # Errors
    /// Returns [`CoreError`] on chunk overflow, compression, or encryption failure.
    pub fn encode_with_cryptor(
        &self,
        aad_prefix: &[u8],
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<u8>, CoreError> {
        self.encode_v2_inner(TARGET_CHUNK_RAW_BYTES, aad_prefix, cryptor)
    }

    #[cfg(test)]
    pub(crate) fn encode_with_target_chunk_bytes(
        &self,
        target_chunk_bytes: usize,
    ) -> Result<Vec<u8>, CoreError> {
        self.encode_v2_inner(target_chunk_bytes, b"", None)
    }

    /// Encodes the catalog into `WTRG\x02` with custom target chunk size and optional per-chunk AEAD.
    ///
    /// # Errors
    /// Returns [`CoreError`] on chunk overflow, compression, or encryption failure.
    pub fn encode_v2_with_chunk_bytes(
        &self,
        target_chunk_bytes: usize,
        aad_prefix: &[u8],
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<u8>, CoreError> {
        self.encode_v2_inner(target_chunk_bytes, aad_prefix, cryptor)
    }

    fn encode_v2_inner(
        &self,
        target_chunk_bytes: usize,
        aad_prefix: &[u8],
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<u8>, CoreError> {
        let mut chunks: Vec<Vec<u8>> = Vec::new();
        let mut dir_entries: Vec<(&str, u32)> = Vec::with_capacity(self.loci.len());
        let mut batch: Vec<&TrLocusRecord> = Vec::new();
        let mut est_bytes = 4_usize;

        for locus in self.loci.values() {
            let locus_est = estimate_locus_bytes(locus);
            if !batch.is_empty() && est_bytes.saturating_add(locus_est) > target_chunk_bytes {
                let cidx = len_u32(chunks.len(), "TR chunk index")?;
                chunks.push(encode_tr_chunk_v2(&batch, cidx, aad_prefix, cryptor)?);
                for l in &batch {
                    dir_entries.push((l.trid.as_str(), cidx));
                }
                batch.clear();
                est_bytes = 4;
            }
            batch.push(locus);
            est_bytes = est_bytes.saturating_add(locus_est);
        }
        if !batch.is_empty() {
            let cidx = len_u32(chunks.len(), "TR chunk index")?;
            chunks.push(encode_tr_chunk_v2(&batch, cidx, aad_prefix, cryptor)?);
            for l in &batch {
                dir_entries.push((l.trid.as_str(), cidx));
            }
        }
        dir_entries.sort_unstable_by(|a, b| a.0.cmp(b.0));

        let flags = if cryptor.is_some() { FLAG_ENCRYPTED } else { 0 };
        let locus_count = len_u32(self.loci.len(), "TR locus count")?;
        let call_count =
            u64::try_from(self.total_calls()).map_err(|_| CoreError::IntegerOverflow {
                context: "TR call count",
            })?;
        let total_cap: usize = chunks.iter().map(|c| c.len().saturating_add(4)).sum();
        let mut framed = WireWriter::with_capacity(total_cap.saturating_add(64));
        framed.write_raw(&MAGIC_TR_V2);
        framed.write_u32(len_u32(chunks.len(), "TR chunk count")?);
        framed.write_u32(flags);
        framed.write_u32(locus_count);
        framed.write_u64(call_count);

        let mut chunk_offsets: Vec<u64> = Vec::with_capacity(chunks.len());
        for chunk in &chunks {
            let off =
                u64::try_from(framed.as_slice().len()).map_err(|_| CoreError::IntegerOverflow {
                    context: "TR chunk offset",
                })?;
            chunk_offsets.push(off);
            framed.write_bytes_u32(chunk)?;
        }

        let dir_offset =
            u64::try_from(framed.as_slice().len()).map_err(|_| CoreError::IntegerOverflow {
                context: "TR directory offset",
            })?;
        let dir_payload = encode_tr_dir_v2(&chunk_offsets, &dir_entries, aad_prefix, cryptor)?;
        framed.write_bytes_u32(&dir_payload)?;
        framed.write_u64(dir_offset);
        let crc = crc32fast::hash(framed.as_slice());
        framed.write_u32(crc);
        Ok(framed.into_bytes())
    }

    /// Encodes the catalog into legacy `WTRG\x01` format (for v1 read-compatibility testing).
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] or [`CoreError::Codec`] on chunk overflow or compression failure.
    pub fn encode_v1(&self) -> Result<Vec<u8>, CoreError> {
        super::codec_v1::encode_v1_catalog(self)
    }

    /// Decodes a plaintext `WTRG\x01` or `WTRG\x02` `.wtr` payload. Fails closed if encrypted.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`], [`CoreError::ChecksumMismatch`], or [`CoreError::Storage`] on
    /// corrupt or encrypted inputs.
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        Self::decode_with_cryptor(bytes, b"", None)
    }

    /// Decodes a `WTRG\x02`, `WTRG\x01`, or legacy `WTCE\x01`-wrapped `WTRG\x01` payload.
    ///
    /// Fails closed if the payload is encrypted and `cryptor` is `None`.
    ///
    /// # Errors
    /// Returns [`CoreError`] on corrupt, truncated, checksum-mismatched, or undecryptable payloads.
    pub fn decode_with_cryptor(
        bytes: &[u8],
        aad_prefix: &[u8],
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Self, CoreError> {
        if let Some(ct) = bytes.strip_prefix(&ENC_ENVELOPE_MAGIC_V1) {
            let kr = cryptor.ok_or_else(|| {
                CoreError::Storage(
                    "encrypted clinical TR sidecar cannot be read without the store keyring"
                        .to_owned(),
                )
            })?;
            let plain = kr.decrypt_with_aad(TR_ENVELOPE_SUBJECT, ct, aad_prefix)?;
            return Self::decode_with_cryptor(&plain, aad_prefix, cryptor);
        }
        let body = verify_trailing_crc(bytes)?;
        if body.starts_with(&MAGIC_TR_V1) {
            return super::codec_v1::decode_v1_body(body);
        }
        if body.starts_with(&MAGIC_TR_V2) {
            return decode_v2_body(body, aad_prefix, cryptor);
        }
        CoreError::reject_newer(MAGIC_TR_V2, bytes)?;
        Err(CoreError::Codec("unrecognized TR catalog magic".to_owned()))
    }

    /// Looks up a single locus by exact `trid` in `O(1)` chunk decodes on `WTRG\x02` (using the
    /// trailing `(trid -> chunk_idx)` directory), falling back to full decode on `WTRG\x01`.
    ///
    /// # Errors
    /// Returns [`CoreError`] on corrupt, checksum-mismatched, or undecryptable payloads.
    pub fn decode_locus_with_cryptor(
        bytes: &[u8],
        trid: &str,
        aad_prefix: &[u8],
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Option<TrLocusRecord>, CoreError> {
        if !bytes.starts_with(&MAGIC_TR_V2) {
            let mut cat = Self::decode_with_cryptor(bytes, aad_prefix, cryptor)?;
            return Ok(cat.loci.remove(trid));
        }
        let body = verify_trailing_crc(bytes)?;
        if body.len() < WTR_V2_HEADER_LEN + 8 {
            return Err(CoreError::Codec("truncated WTRG v2 file".to_owned()));
        }
        let mut hdr = WireCursor::new(body);
        hdr.expect_magic(MAGIC_TR_V2)?;
        let chunk_count = hdr.read_u32()?;
        let flags = hdr.read_u32()?;
        let _locus_count = hdr.read_u32()?;
        let _call_count = hdr.read_u64()?;
        let encrypted = (flags & FLAG_ENCRYPTED) != 0;

        let dir_off_pos = body.len().saturating_sub(8);
        let dir_offset_u64 = u64::from_le_bytes(
            body.get(dir_off_pos..)
                .and_then(|s| s.try_into().ok())
                .ok_or_else(|| CoreError::Codec("truncated WTRG v2 footer".to_owned()))?,
        );
        let dir_offset = usize::try_from(dir_offset_u64)
            .map_err(|_| CoreError::Codec("WTRG v2 directory offset overflow".to_owned()))?;
        if dir_offset < WTR_V2_HEADER_LEN || dir_offset >= dir_off_pos {
            return Err(CoreError::Codec(
                "invalid WTRG v2 directory offset".to_owned(),
            ));
        }
        let mut dir_cur = WireCursor::new(
            body.get(dir_offset..dir_off_pos)
                .ok_or_else(|| CoreError::Codec("WTRG v2 directory out of bounds".to_owned()))?,
        );
        let dir_payload = dir_cur.read_bytes_u32()?;
        let (chunk_offsets, dir_entries) =
            decode_tr_dir_v2(dir_payload, chunk_count, encrypted, aad_prefix, cryptor)?;
        let Ok(pos) = dir_entries.binary_search_by(|(k, _)| k.as_str().cmp(trid)) else {
            return Ok(None);
        };
        let chunk_idx = dir_entries
            .get(pos)
            .map(|(_, idx)| *idx)
            .ok_or_else(|| CoreError::Codec("WTRG v2 directory index out of bounds".to_owned()))?;
        let chunk_off_u64 = chunk_offsets
            .get(usize::try_from(chunk_idx).unwrap_or(usize::MAX))
            .copied()
            .ok_or_else(|| CoreError::Codec("WTRG v2 chunk index out of bounds".to_owned()))?;
        let chunk_off = usize::try_from(chunk_off_u64)
            .map_err(|_| CoreError::Codec("WTRG v2 chunk offset overflow".to_owned()))?;
        if chunk_off < WTR_V2_HEADER_LEN || chunk_off >= dir_offset {
            return Err(CoreError::Codec("invalid WTRG v2 chunk offset".to_owned()));
        }
        let mut chunk_cur = WireCursor::new(
            body.get(chunk_off..dir_offset)
                .ok_or_else(|| CoreError::Codec("WTRG v2 chunk out of bounds".to_owned()))?,
        );
        let payload = chunk_cur.read_bytes_u32()?;
        let raw = unseal_and_decompress(
            payload,
            encrypted,
            &chunk_aad(aad_prefix, chunk_idx),
            cryptor,
            "TR v2 chunk",
        )?;
        let mut loci = BTreeMap::new();
        decode_tr_chunk_v2(&raw, &mut loci)?;
        Ok(loci.remove(trid))
    }
}

fn verify_trailing_crc(bytes: &[u8]) -> Result<&[u8], CoreError> {
    let payload_len = bytes
        .len()
        .checked_sub(4)
        .ok_or_else(|| CoreError::Codec("truncated TR catalog".to_owned()))?;
    let (body, crc_bytes) = bytes.split_at(payload_len);
    let stored_crc = u32::from_le_bytes(
        crc_bytes
            .try_into()
            .map_err(|_| CoreError::Codec("truncated TR CRC32".to_owned()))?,
    );
    let computed = crc32fast::hash(body);
    if stored_crc != computed {
        return Err(CoreError::ChecksumMismatch {
            expected: stored_crc,
            actual: computed,
        });
    }
    Ok(body)
}

pub(super) fn chunk_aad(prefix: &[u8], chunk_idx: u32) -> Vec<u8> {
    let mut out = Vec::with_capacity(prefix.len().saturating_add(16));
    out.extend_from_slice(prefix);
    out.extend_from_slice(format!(":c{chunk_idx}").as_bytes());
    out
}

fn dir_aad(prefix: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(prefix.len().saturating_add(4));
    out.extend_from_slice(prefix);
    out.extend_from_slice(b":dir");
    out
}

pub(super) fn seal_and_compress(
    raw: &[u8],
    aad: &[u8],
    cryptor: Option<&dyn EnvelopeCryptor>,
    label: &str,
) -> Result<Vec<u8>, CoreError> {
    if u64::try_from(raw.len()).unwrap_or(u64::MAX) > MAX_CHUNK_RAW_BYTES {
        return Err(CoreError::Codec(format!(
            "{label} exceeds {MAX_CHUNK_RAW_BYTES} byte uncompressed limit"
        )));
    }
    let compressed = zstd::bulk::compress(raw, 3)
        .map_err(|e| CoreError::Codec(format!("compress {label}: {e}")))?;
    if let Some(kr) = cryptor {
        kr.encrypt_with_aad(TR_ENVELOPE_SUBJECT, &compressed, aad)
    } else {
        Ok(compressed)
    }
}

fn unseal_and_decompress(
    payload: &[u8],
    encrypted: bool,
    aad: &[u8],
    cryptor: Option<&dyn EnvelopeCryptor>,
    label: &str,
) -> Result<Vec<u8>, CoreError> {
    if encrypted {
        let kr = cryptor.ok_or_else(|| {
            CoreError::Storage(
                "encrypted WTRG v2 shard cannot be read without the store keyring".to_owned(),
            )
        })?;
        let compressed = kr.decrypt_with_aad(TR_ENVELOPE_SUBJECT, payload, aad)?;
        decompress_bounded(&compressed, label)
    } else {
        decompress_bounded(payload, label)
    }
}

fn encode_tr_dir_v2(
    chunk_offsets: &[u64],
    entries: &[(&str, u32)],
    aad_prefix: &[u8],
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<u8>, CoreError> {
    let mut raw = WireWriter::new();
    for &off in chunk_offsets {
        raw.write_u64(off);
    }
    raw.write_u32(len_u32(entries.len(), "TR directory entry count")?);
    for &(trid, cidx) in entries {
        raw.write_str_u32(trid)?;
        raw.write_u32(cidx);
    }
    seal_and_compress(
        raw.as_slice(),
        &dir_aad(aad_prefix),
        cryptor,
        "TR v2 directory",
    )
}

type TrDirV2 = (Vec<u64>, Vec<(String, u32)>);

fn decode_tr_dir_v2(
    payload: &[u8],
    chunk_count: u32,
    encrypted: bool,
    aad_prefix: &[u8],
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<TrDirV2, CoreError> {
    let raw = unseal_and_decompress(
        payload,
        encrypted,
        &dir_aad(aad_prefix),
        cryptor,
        "TR v2 directory",
    )?;
    let mut cur = WireCursor::new(&raw);
    let mut offsets = Vec::with_capacity(
        usize::try_from(chunk_count)
            .unwrap_or(0)
            .min(cur.remaining() / 8),
    );
    for _ in 0..chunk_count {
        offsets.push(cur.read_u64()?);
    }
    let entry_count = cur.read_u32()?;
    let mut entries = Vec::with_capacity(
        usize::try_from(entry_count)
            .unwrap_or(0)
            .min(cur.remaining() / 8),
    );
    for _ in 0..entry_count {
        let trid = cur.read_str_u32()?;
        let cidx = cur.read_u32()?;
        entries.push((trid, cidx));
    }
    if cur.remaining() != 0 {
        return Err(CoreError::Codec(
            "trailing bytes in TR v2 directory".to_owned(),
        ));
    }
    Ok((offsets, entries))
}

fn decode_v2_body(
    body: &[u8],
    aad_prefix: &[u8],
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<TrCatalog, CoreError> {
    if body.len() < WTR_V2_HEADER_LEN + 8 {
        return Err(CoreError::Codec("truncated WTRG v2 catalog".to_owned()));
    }
    let mut outer = WireCursor::new(body);
    outer.expect_magic(MAGIC_TR_V2)?;
    let chunk_count = outer.read_u32()?;
    let flags = outer.read_u32()?;
    let _locus_count = outer.read_u32()?;
    let _call_count = outer.read_u64()?;
    let encrypted = (flags & FLAG_ENCRYPTED) != 0;

    let mut loci = BTreeMap::new();
    for cidx in 0..chunk_count {
        let payload = outer.read_bytes_u32()?;
        let raw = unseal_and_decompress(
            payload,
            encrypted,
            &chunk_aad(aad_prefix, cidx),
            cryptor,
            "TR v2 chunk",
        )?;
        decode_tr_chunk_v2(&raw, &mut loci)?;
    }
    let _dir_payload = outer.read_bytes_u32()?;
    let _dir_offset = outer.read_u64()?;
    if outer.remaining() != 0 {
        return Err(CoreError::Codec(
            "trailing bytes in WTRG v2 catalog".to_owned(),
        ));
    }
    Ok(TrCatalog { loci })
}

pub(super) fn decompress_bounded(compressed: &[u8], label: &str) -> Result<Vec<u8>, CoreError> {
    let decoder = zstd::stream::read::Decoder::new(compressed)
        .map_err(|e| CoreError::Codec(format!("decompress {label}: {e}")))?;
    let mut raw = Vec::new();
    decoder
        .take(MAX_CHUNK_RAW_BYTES.saturating_add(1))
        .read_to_end(&mut raw)
        .map_err(|e| CoreError::Codec(format!("decompress {label}: {e}")))?;
    if u64::try_from(raw.len()).unwrap_or(u64::MAX) > MAX_CHUNK_RAW_BYTES {
        return Err(CoreError::Codec(format!(
            "{label} exceeds {MAX_CHUNK_RAW_BYTES} byte limit"
        )));
    }
    Ok(raw)
}

pub(super) fn len_u32(len: usize, context: &'static str) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}

pub(super) fn len_u16(len: usize, context: &'static str) -> Result<u16, CoreError> {
    u16::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}
