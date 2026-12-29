//! Binary `.wgbz` decoding and file loading for [`super::GbzGraph`].

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, Read as _};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use warptile_core::wire::{WireCursor, verify_crc32};
use warptile_core::{CoordSystemDigest, CoreError, OrientedNodeStep};

use super::{
    GBZ_SECTION_GBWT, GBZ_SECTION_GRAPH, GBZ_VERSION, GbzGraph, GbzSegmentMeta, GbzTag,
    MAGIC_WARP_GBZ_V1, MAX_GBZ_DECOMPRESSED_BYTES, MAX_GBZ_NODES, MAX_GBZ_WALKS, VG_GBZ_MAGIC_U32,
};
use crate::rgfa::{RgfaLink, RgfaWalk};

impl GbzGraph {
    /// Decodes a Warptile `WGBZ\x01` buffer (also transparently handling gzip-wrapped `.gbz.gz`).
    ///
    /// Checks header magic BEFORE CRC so upstream VG/GBWTGraph `.gbz` (`0x205A4247`) files receive
    /// an explicit conversion error rather than a misleading checksum failure.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`], [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`],
    /// or [`CoreError::WireEof`].
    #[expect(
        clippy::too_many_lines,
        reason = "linear WGBZ header + GRPH + GBWT section wire decoder with bounded decompression"
    )]
    pub fn decode(raw: &[u8]) -> Result<Self, CoreError> {
        let owned_ungz;
        let bytes = if raw.starts_with(&[0x1f, 0x8b]) {
            let dec = MultiGzDecoder::new(raw);
            let mut buf = Vec::new();
            let cap = MAX_GBZ_DECOMPRESSED_BYTES.saturating_add(1);
            dec.take(cap)
                .read_to_end(&mut buf)
                .map_err(|e| CoreError::Codec(format!("gunzip WGBZ stream: {e}")))?;
            if u64::try_from(buf.len()).unwrap_or(u64::MAX) > MAX_GBZ_DECOMPRESSED_BYTES {
                return Err(CoreError::Codec(format!(
                    "gunzipped WGBZ stream exceeds maximum permitted size ({MAX_GBZ_DECOMPRESSED_BYTES} bytes)"
                )));
            }
            owned_ungz = buf;
            owned_ungz.as_slice()
        } else {
            raw
        };

        // Dispatch native upstream VG/GBWTGraph .gbz binary containers (`0x205A4247`).
        // Malformed or legacy SDSL VG .gbz files still include the `vg view -g` hint.
        if bytes.len() >= 4 && bytes.get(..4) == Some(&VG_GBZ_MAGIC_U32.to_le_bytes()) {
            return crate::gbz_vg::decode_vg_gbz(bytes).map_err(|err| {
                CoreError::Codec(format!(
                    "failed to decode native VG/GBWTGraph .gbz ({err}); convert via `vg view -g` to GFA v1.1 W-line or encode to Warptile WGBZ\\x01"
                ))
            });
        }
        if bytes.len() < 8 {
            return Err(CoreError::WireEof {
                needed: 8,
                remaining: bytes.len(),
            });
        }
        if bytes.get(..8) != Some(&MAGIC_WARP_GBZ_V1[..]) {
            let mut actual = [0_u8; 8];
            if let Some(s) = bytes.get(..8) {
                actual.copy_from_slice(s);
            }
            return Err(CoreError::InvalidMagic {
                expected: MAGIC_WARP_GBZ_V1,
                actual,
            });
        }
        if bytes.len() < 52 {
            return Err(CoreError::WireEof {
                needed: 52,
                remaining: bytes.len(),
            });
        }

        let body_len = bytes.len() - 4;
        let (body, crc_slice) = bytes.split_at(body_len);
        let mut crc_arr = [0_u8; 4];
        crc_arr.copy_from_slice(crc_slice);
        verify_crc32(body, u32::from_le_bytes(crc_arr))?;

        let mut cur = WireCursor::new(body);
        cur.expect_magic(MAGIC_WARP_GBZ_V1)?;
        let version = cur.read_u32()?;
        if version != GBZ_VERSION {
            return Err(CoreError::Codec(format!(
                "unsupported WGBZ version {version}"
            )));
        }
        let _flags = cur.read_u64()?;
        let coord_system = CoordSystemDigest(cur.read_array::<24>()?);
        let comp_len =
            usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                context: "WGBZ compressed body length",
            })?;
        let comp_slice = cur.read_slice(comp_len)?;
        if cur.remaining() != 0 {
            return Err(CoreError::Codec(
                "trailing bytes after WGBZ compressed payload".to_owned(),
            ));
        }

        // Bounded streaming Zstd decompression BEFORE allocating any tables.
        let zstd_dec = zstd::stream::Decoder::new(comp_slice)
            .map_err(|e| CoreError::Codec(format!("init WGBZ Zstd decoder: {e}")))?;
        let mut decompressed = Vec::new();
        zstd_dec
            .take(MAX_GBZ_DECOMPRESSED_BYTES.saturating_add(1))
            .read_to_end(&mut decompressed)
            .map_err(|e| CoreError::Codec(format!("decompress WGBZ payload: {e}")))?;
        if u64::try_from(decompressed.len()).unwrap_or(u64::MAX) > MAX_GBZ_DECOMPRESSED_BYTES {
            return Err(CoreError::Codec(format!(
                "WGBZ decompressed payload exceeds limit ({MAX_GBZ_DECOMPRESSED_BYTES} bytes)"
            )));
        }

        let mut pcur = WireCursor::new(&decompressed);
        let tag_ct = pcur.read_u32()?;
        let mut tags = Vec::with_capacity(usize::try_from(tag_ct).unwrap_or(0).min(1024));
        for _ in 0..tag_ct {
            let key = String::from_utf8(pcur.read_bytes_u32()?.to_vec())
                .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in WGBZ tag key: {e}")))?;
            let value = String::from_utf8(pcur.read_bytes_u32()?.to_vec())
                .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in WGBZ tag value: {e}")))?;
            tags.push(GbzTag { key, value });
        }

        if pcur.read_array::<4>()? != GBZ_SECTION_GRAPH {
            return Err(CoreError::Codec("missing WGBZ GRPH section".to_owned()));
        }
        let node_ct = pcur.read_u32()?;
        if node_ct > MAX_GBZ_NODES {
            return Err(CoreError::Codec(format!(
                "WGBZ node count {node_ct} exceeds limit {MAX_GBZ_NODES}"
            )));
        }
        let mut nodes = BTreeMap::new();
        let mut segment_meta = BTreeMap::new();
        for _ in 0..node_ct {
            let id = pcur.read_u64()?;
            let seq = pcur.read_bytes_u32()?.to_ascii_uppercase();
            let name = String::from_utf8(pcur.read_bytes_u32()?.to_vec()).map_err(|e| {
                CoreError::Codec(format!("invalid UTF-8 in WGBZ segment name: {e}"))
            })?;
            let stable_name = if pcur.read_u8()? != 0 {
                Some(
                    String::from_utf8(pcur.read_bytes_u32()?.to_vec()).map_err(|e| {
                        CoreError::Codec(format!("invalid UTF-8 in WGBZ stable_name: {e}"))
                    })?,
                )
            } else {
                None
            };
            let stable_offset = if pcur.read_u8()? != 0 {
                Some(pcur.read_u64()?)
            } else {
                None
            };
            let stable_rank = if pcur.read_u8()? != 0 {
                Some(pcur.read_u32()?)
            } else {
                None
            };
            nodes.insert(id, seq);
            segment_meta.insert(
                id,
                GbzSegmentMeta {
                    name,
                    stable_name,
                    stable_offset,
                    stable_rank,
                },
            );
        }

        let link_ct = pcur.read_u32()?;
        let mut links = Vec::with_capacity(usize::try_from(link_ct).unwrap_or(0).min(65_536));
        for _ in 0..link_ct {
            let from_node = pcur.read_u64()?;
            let from_reverse = pcur.read_u8()? != 0;
            let to_node = pcur.read_u64()?;
            let to_reverse = pcur.read_u8()? != 0;
            let overlap = String::from_utf8(pcur.read_bytes_u32()?.to_vec()).map_err(|e| {
                CoreError::Codec(format!("invalid UTF-8 in WGBZ link overlap: {e}"))
            })?;
            if !nodes.contains_key(&from_node) || !nodes.contains_key(&to_node) {
                return Err(CoreError::Codec(format!(
                    "WGBZ link references missing node ({from_node} -> {to_node})"
                )));
            }
            links.push(RgfaLink {
                from_node,
                from_reverse,
                to_node,
                to_reverse,
                overlap,
            });
        }

        if pcur.read_array::<4>()? != GBZ_SECTION_GBWT {
            return Err(CoreError::Codec("missing WGBZ GBWT section".to_owned()));
        }
        let walk_ct = pcur.read_u32()?;
        if walk_ct > MAX_GBZ_WALKS {
            return Err(CoreError::Codec(format!(
                "WGBZ walk count {walk_ct} exceeds limit {MAX_GBZ_WALKS}"
            )));
        }
        let mut walks = Vec::with_capacity(usize::try_from(walk_ct).unwrap_or(0).min(65_536));
        for _ in 0..walk_ct {
            let sample = String::from_utf8(pcur.read_bytes_u32()?.to_vec())
                .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in WGBZ walk sample: {e}")))?;
            let hap_index = pcur.read_u8()?;
            let seq_id = String::from_utf8(pcur.read_bytes_u32()?.to_vec())
                .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in WGBZ walk seq_id: {e}")))?;
            let raw_start = pcur.read_u64()?;
            let raw_end = pcur.read_u64()?;
            let step_ct = pcur.read_u32()?;
            let mut steps = Vec::with_capacity(usize::try_from(step_ct).unwrap_or(0).min(65_536));
            for _ in 0..step_ct {
                let node_id = pcur.read_varint_u64()?;
                let reverse = pcur.read_u8()? != 0;
                if !nodes.contains_key(&node_id) {
                    return Err(CoreError::Codec(format!(
                        "WGBZ walk {sample:?} references missing node_id {node_id}"
                    )));
                }
                steps.push(OrientedNodeStep { node_id, reverse });
            }
            walks.push(RgfaWalk {
                sample,
                hap_index,
                seq_id,
                seq_start: (raw_start != u64::MAX).then_some(raw_start),
                seq_end: (raw_end != u64::MAX).then_some(raw_end),
                steps,
            });
        }
        if pcur.remaining() != 0 {
            return Err(CoreError::Codec(format!(
                "WGBZ payload has {} unparsed trailing bytes",
                pcur.remaining()
            )));
        }

        Ok(Self {
            coord_system,
            tags,
            nodes,
            segment_meta,
            links,
            walks,
        })
    }

    /// Reads and decodes a `WGBZ\x01` (or `.gbz.gz`) file from disk.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on open/read error or [`Self::decode`] errors.
    pub fn from_path(path: &Path) -> Result<Self, CoreError> {
        let file = File::open(path)
            .map_err(|e| CoreError::Storage(format!("open WGBZ {}: {e}", path.display())))?;
        let mut reader = BufReader::new(file);
        let mut buf = Vec::new();
        reader
            .read_to_end(&mut buf)
            .map_err(|e| CoreError::Storage(format!("read WGBZ {}: {e}", path.display())))?;
        Self::decode(&buf)
    }
}
