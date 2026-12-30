//! Legacy `WMTH\x01` read compatibility, `c0.wmeth` v0.5 GDPR erasure guard sentinel, and
//! `warptile_meta/meth/` file discovery helpers.

use std::collections::BTreeMap;
use std::fs;
use std::io::Read as _;
use std::path::{Path, PathBuf};

use warptile_core::wire::{WireCursor, verify_crc32};
use warptile_core::{ContigId, CoreError, GlobalSubjectId};

use super::{
    MAGIC_METH_V1, MAGIC_METH_V2, MethV2Haplotype, MethV2ModKind, MethV2Site, MethV2TrackKey,
};

/// Sentinel filename written in `warptile_meta/meth/` alongside `s<sid>.wmeth` files.
///
/// Legacy v0.5 binaries run `erase_subjects` over `c<cid>.wmeth` files and decode them with
/// `MethCatalog::decode`, which calls `CoreError::reject_newer(MAGIC_METH_V1, bytes)`. Placing a
/// tiny `WMTH\x02` sentinel at `c0.wmeth` forces v0.5 binaries to fail closed instead of silently
/// skipping `s<sid>.wmeth` during GDPR erasure.
pub const METH_V2_SENTINEL_NAME: &str = "c0.wmeth";

const MAX_V1_CHUNK_RAW_BYTES: u64 = 64 * 1024 * 1024;
const MAX_MOD_BPS: u16 = 10_000;

/// Returns the fixed `WMTH\x02` sentinel payload written to `c0.wmeth`.
#[must_use]
pub fn v2_sentinel_bytes() -> [u8; 16] {
    let mut out = [0_u8; 16];
    out[..8].copy_from_slice(&MAGIC_METH_V2);
    out[8..16].copy_from_slice(b"SENTINEL");
    out
}

/// Classification of a file inside `warptile_meta/meth/`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MethFileKind {
    /// `WMTH\x02` per-person indexed file (`s<sid>.wmeth`).
    V2Subject(GlobalSubjectId),
    /// Legacy `WMTH\x01` per-(contig, subject) shard (`c<cid>_s<sid>.wmeth`).
    LegacyContigSubject(ContigId, GlobalSubjectId),
    /// Legacy `WMTH\x01` per-contig shard (`c<cid>.wmeth`) or `c0.wmeth` v2 sentinel.
    LegacyContigOrSentinel(ContigId),
}

/// Parses a filename inside `warptile_meta/meth/`.
#[must_use]
pub fn parse_meth_filename(name: &str) -> Option<MethFileKind> {
    let stem = name.strip_suffix(".wmeth")?;
    if let Some(sid_s) = stem.strip_prefix('s') {
        let sid = sid_s.parse::<u64>().ok()?;
        return Some(MethFileKind::V2Subject(GlobalSubjectId(sid)));
    }
    let rest = stem.strip_prefix('c')?;
    if let Some((cid_s, sid_s)) = rest.split_once("_s") {
        let cid = cid_s.parse::<u16>().ok()?;
        let sid = sid_s.parse::<u64>().ok()?;
        Some(MethFileKind::LegacyContigSubject(
            ContigId(cid),
            GlobalSubjectId(sid),
        ))
    } else {
        let cid = rest.parse::<u16>().ok()?;
        Some(MethFileKind::LegacyContigOrSentinel(ContigId(cid)))
    }
}

/// Lists all recognized `.wmeth` files in `meth_dir`, deterministically sorted by path.
///
/// # Errors
/// Returns [`CoreError::Storage`] on directory read failure.
pub fn list_meth_files(meth_dir: &Path) -> Result<Vec<(PathBuf, MethFileKind)>, CoreError> {
    if !meth_dir.exists() {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    for entry in fs::read_dir(meth_dir)
        .map_err(|e| CoreError::Storage(format!("read_dir {}: {e}", meth_dir.display())))?
    {
        let path = entry
            .map_err(|e| CoreError::Storage(format!("meth dir entry: {e}")))?
            .path();
        let Some(name) = path.file_name().and_then(|n| n.to_str()) else {
            continue;
        };
        if let Some(kind) = parse_meth_filename(name) {
            out.push((path, kind));
        }
    }
    out.sort_by(|a, b| a.0.cmp(&b.0));
    Ok(out)
}

/// Decodes a decrypted legacy `WMTH\x01` payload into per-subject `WMTH\x02` track maps.
///
/// Returns `Ok(empty)` if `bytes` is the `WMTH\x02` v0.5-erasure guard sentinel.
///
/// # Errors
/// Returns [`CoreError`] on corrupt magic, CRC32 mismatch, or malformed chunks.
pub fn decode_legacy_v1_payload(
    bytes: &[u8],
) -> Result<BTreeMap<GlobalSubjectId, BTreeMap<MethV2TrackKey, Vec<MethV2Site>>>, CoreError> {
    if bytes == v2_sentinel_bytes() {
        return Ok(BTreeMap::new());
    }
    CoreError::reject_newer(MAGIC_METH_V1, bytes)?;
    let payload_len = bytes
        .len()
        .checked_sub(4)
        .ok_or_else(|| CoreError::Codec("truncated WMTHv1 payload".to_owned()))?;
    let (body, crc_bytes) = bytes.split_at(payload_len);
    let stored_crc = u32::from_le_bytes(
        crc_bytes
            .try_into()
            .map_err(|_| CoreError::Codec("truncated WMTHv1 CRC32".to_owned()))?,
    );
    verify_crc32(body, stored_crc)?;

    let mut outer = WireCursor::new(body);
    outer.expect_magic(MAGIC_METH_V1)?;
    let chunk_count = outer.read_u32()?;
    let mut by_subject: BTreeMap<GlobalSubjectId, BTreeMap<MethV2TrackKey, Vec<MethV2Site>>> =
        BTreeMap::new();
    for _ in 0..chunk_count {
        let compressed = outer.read_bytes_u32()?;
        let decoder = zstd::stream::read::Decoder::new(compressed)
            .map_err(|e| CoreError::Codec(format!("decompress WMTHv1 chunk: {e}")))?;
        let mut raw = Vec::new();
        decoder
            .take(MAX_V1_CHUNK_RAW_BYTES.saturating_add(1))
            .read_to_end(&mut raw)
            .map_err(|e| CoreError::Codec(format!("decompress WMTHv1 chunk: {e}")))?;
        if u64::try_from(raw.len()).unwrap_or(u64::MAX) > MAX_V1_CHUNK_RAW_BYTES {
            return Err(CoreError::Codec(
                "WMTHv1 chunk exceeds 64 MiB limit".to_owned(),
            ));
        }
        decode_v1_chunk(&raw, &mut by_subject)?;
    }
    if outer.remaining() != 0 {
        return Err(CoreError::Codec(
            "trailing bytes in WMTHv1 catalog".to_owned(),
        ));
    }
    Ok(by_subject)
}

fn decode_v1_chunk(
    raw: &[u8],
    by_subject: &mut BTreeMap<GlobalSubjectId, BTreeMap<MethV2TrackKey, Vec<MethV2Site>>>,
) -> Result<(), CoreError> {
    let mut cur = WireCursor::new(raw);
    let slice_count = cur.read_u32()?;
    for _ in 0..slice_count {
        let subject_id = GlobalSubjectId(cur.read_u64()?);
        let _sample_name = cur.read_str_u32()?;
        let mod_kind = MethV2ModKind::from_u8(cur.read_u8()?)?;
        let haplotype = MethV2Haplotype::from_u8(cur.read_u8()?)?;
        let contig = cur.read_str_u32()?;
        let site_count = cur.read_u32()?;
        let cap = usize::try_from(site_count)
            .unwrap_or(0)
            .min(cur.remaining() / 5);
        let mut sites = Vec::with_capacity(cap);
        let mut pos = 0_u32;
        for site_idx in 0..site_count {
            let delta = u32::try_from(cur.read_varint_u64()?)
                .map_err(|_| CoreError::Codec("WMTHv1 pos overflow".to_owned()))?;
            if site_idx > 0 && delta == 0 {
                return Err(CoreError::Codec(
                    "duplicate WMTHv1 site coordinate".to_owned(),
                ));
            }
            pos = pos
                .checked_add(delta)
                .ok_or_else(|| CoreError::Codec("WMTHv1 pos overflow".to_owned()))?;
            let valid_cov = cur.read_u16()?;
            let mod_bps = cur.read_u16()?;
            if mod_bps > MAX_MOD_BPS {
                return Err(CoreError::Codec("WMTHv1 mod_bps out of range".to_owned()));
            }
            sites.push(MethV2Site::from_bps(pos, valid_cov, mod_bps));
        }
        let dst = by_subject
            .entry(subject_id)
            .or_default()
            .entry((contig, mod_kind, haplotype))
            .or_default();
        dst.extend(sites);
    }
    if cur.remaining() != 0 {
        return Err(CoreError::Codec(
            "trailing bytes in WMTHv1 chunk".to_owned(),
        ));
    }
    Ok(())
}
