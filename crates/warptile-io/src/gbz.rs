//! Warptile compact binary pangenome graph container (`WGBZ\x01`) and `rGFA` / HPRC GFA v1.1
//! `W`-line bridge.
//!
//! Uses a distinct, self-describing Warptile binary magic (`WGBZ\x01\0\0\0`) and explicitly
//! detects upstream VG/GBWTGraph `.gbz` files (`0x205A4247` / `"GBZ "`) with a clear diagnostic
//! pointing callers to `vg view -g` -> GFA v1.1 `W`-line ingestion or `WGBZ\x01` encoding.
//!
//! Preserves full 64-bit node IDs (no MSB handle truncation), full `rGFA` segment metadata
//! (`name`, `SN:Z:`, `SO:i:`, `SR:i:`), `RS:Z:` reference sample declarations, bounded Zstd/gzip
//! decompression (`MAX_GBZ_DECOMPRESSED_BYTES`), and referential integrity of all link/walk node
//! IDs.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufReader, Read as _};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{CapsuleVariantRecord, CoordSystemDigest, CoreError, OrientedNodeStep};

use crate::rgfa::{RgfaGraph, RgfaLink, RgfaSegment, RgfaWalk, SnarlSite};

/// Honest Warptile binary pangenome graph container magic (`"WGBZ\x01\0\0\0"`).
pub const MAGIC_WARP_GBZ_V1: [u8; 8] = *b"WGBZ\x01\x00\x00\x00";
/// Upstream VG/GBWTGraph `.gbz` header tag (`"GBZ "` LE `u32`), explicitly detected so users
/// get an actionable conversion diagnostic rather than a CRC/corruption error.
pub const VG_GBZ_MAGIC_U32: u32 = 0x205A_4247;
/// Supported Warptile `WGBZ` format version (`1`).
pub const GBZ_VERSION: u32 = 1;
/// Section tag for graph nodes, `rGFA` segment metadata, and bidirected edges (`GRPH`).
pub const GBZ_SECTION_GRAPH: [u8; 4] = *b"GRPH";
/// Section tag for haplotype walks (`GBWT`).
pub const GBZ_SECTION_GBWT: [u8; 4] = *b"GBWT";
/// Maximum permitted node count (OOM bound).
pub const MAX_GBZ_NODES: u32 = 10_000_000;
/// Maximum permitted walk/haplotype count (OOM bound).
pub const MAX_GBZ_WALKS: u32 = 1_000_000;
/// Hard ceiling on decompressed `WGBZ` payload size (`256 MiB`) to prevent decompression bombs.
pub const MAX_GBZ_DECOMPRESSED_BYTES: u64 = 256 * 1024 * 1024;

/// Metadata tag key/value pair stored in a `WGBZ` header (e.g. `reference_samples = "GRCh38"`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GbzTag {
    /// Tag key.
    pub key: String,
    /// Tag value.
    pub value: String,
}

/// Optional per-segment `rGFA` metadata preserved losslessly across `WGBZ` round-trips.
#[derive(Debug, Clone, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct GbzSegmentMeta {
    /// Original segment name from GFA/rGFA (e.g. `"s1"`, `"S1"`, `"1"`).
    pub name: String,
    /// Stable coordinate sequence name (`SN:Z:`).
    pub stable_name: Option<String>,
    /// Stable coordinate offset (`SO:i:`).
    pub stable_offset: Option<u64>,
    /// Stable rank (`SR:i:`).
    pub stable_rank: Option<u32>,
}

/// Decoded Warptile binary pangenome graph (`WGBZ\x01`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GbzGraph {
    /// `pggname` / assembly coordinate system descriptor.
    pub coord_system: CoordSystemDigest,
    /// Metadata tags (including `reference_samples` for HPRC `W`-line reference spine selection).
    pub tags: Vec<GbzTag>,
    /// Nodes keyed by full 64-bit numeric node ID.
    pub nodes: BTreeMap<u64, Vec<u8>>,
    /// Per-node `rGFA` segment metadata (`name`, `SN:Z:`, `SO:i:`, `SR:i:`).
    #[serde(default)]
    pub segment_meta: BTreeMap<u64, GbzSegmentMeta>,
    /// Bidirected links connecting `(from_node, from_rev) -> (to_node, to_rev)`.
    pub links: Vec<RgfaLink>,
    /// Haplotype walks (sample, haplotype index, `contig`/`seq_id`, oriented node steps).
    pub walks: Vec<RgfaWalk>,
}

impl GbzGraph {
    /// Builds a [`GbzGraph`] from an existing [`RgfaGraph`], preserving full segment metadata and
    /// `RS:Z:` / explicit reference sample declarations.
    ///
    /// When an explicit `reference_samples` override is supplied, clears `SR:i:` `stable_rank`
    /// markers so subsequent `gbz inspect` / snarl decomposition honors the overridden reference
    /// sample instead of falling back to the original `SR:i:0` spine.
    #[must_use]
    pub fn from_rgfa(rgfa: &RgfaGraph, reference_samples: Option<&str>) -> Self {
        let mut tags = Vec::new();
        let explicit_override = reference_samples
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned);
        let has_explicit_override = explicit_override.is_some();
        let ref_list = explicit_override.or_else(|| {
            (!rgfa.reference_samples.is_empty()).then(|| rgfa.reference_samples.join(" "))
        });
        if let Some(ref_samples) = ref_list {
            tags.push(GbzTag {
                key: "reference_samples".to_owned(),
                value: ref_samples,
            });
        }
        let nodes = rgfa
            .segments
            .iter()
            .map(|(&id, seg)| (id, seg.sequence.clone()))
            .collect();
        let segment_meta = rgfa
            .segments
            .iter()
            .map(|(&id, seg)| {
                (
                    id,
                    GbzSegmentMeta {
                        name: seg.name.clone(),
                        stable_name: seg.stable_name.clone(),
                        stable_offset: seg.stable_offset,
                        stable_rank: if has_explicit_override {
                            None
                        } else {
                            seg.stable_rank
                        },
                    },
                )
            })
            .collect();
        Self {
            coord_system: rgfa.coord_system,
            tags,
            nodes,
            segment_meta,
            links: rgfa.links.clone(),
            walks: rgfa.walks.clone(),
        }
    }

    /// Converts this `WGBZ` graph into an [`RgfaGraph`], restoring full segment metadata (`name`,
    /// `SN:Z:`, `SO:i:`, `SR:i:`) and `reference_samples` for bidirected snarl decomposition.
    #[must_use]
    pub fn to_rgfa(&self) -> RgfaGraph {
        let mut segments = BTreeMap::new();
        let mut name_to_id = BTreeMap::new();
        for (&id, seq) in &self.nodes {
            let meta = self.segment_meta.get(&id);
            let name = meta
                .map(|m| m.name.clone())
                .filter(|n| !n.is_empty())
                .unwrap_or_else(|| format!("s{id}"));
            name_to_id.insert(name.clone(), id);
            segments.insert(
                id,
                RgfaSegment {
                    id,
                    name,
                    sequence: seq.clone(),
                    stable_name: meta.and_then(|m| m.stable_name.clone()),
                    stable_offset: meta.and_then(|m| m.stable_offset),
                    stable_rank: meta.and_then(|m| m.stable_rank),
                },
            );
        }
        let mut links = self.links.clone();
        if links.is_empty() {
            let mut seen = BTreeSet::new();
            for walk in &self.walks {
                for pair in walk.steps.windows(2) {
                    if let [u, v] = pair
                        && seen.insert((*u, *v))
                    {
                        links.push(RgfaLink {
                            from_node: u.node_id,
                            from_reverse: u.reverse,
                            to_node: v.node_id,
                            to_reverse: v.reverse,
                            overlap: "0M".to_owned(),
                        });
                    }
                }
            }
        }
        let mut reference_samples = Vec::new();
        for tag in &self.tags {
            if tag.key == "reference_samples" {
                for s in tag
                    .value
                    .split(|c: char| c.is_whitespace() || c == ',')
                    .filter(|x| !x.is_empty())
                {
                    if !reference_samples.iter().any(|x| x == s) {
                        reference_samples.push(s.to_owned());
                    }
                }
            }
        }
        RgfaGraph {
            coord_system: self.coord_system,
            reference_samples,
            segments,
            name_to_id,
            links,
            walks: self.walks.clone(),
        }
    }

    /// Detects all bidirected snarl bubbles in this graph.
    #[must_use]
    pub fn detect_snarls(&self) -> Vec<SnarlSite> {
        self.to_rgfa().detect_snarls()
    }

    /// Detects all bidirected snarl bubbles, returning an error if no reference spine exists.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if no reference spine can be determined.
    pub fn detect_snarls_checked(&self) -> Result<Vec<SnarlSite>, CoreError> {
        self.to_rgfa().detect_snarls_checked()
    }

    /// Projects all haplotype walks across detected snarls into canonical Warptile
    /// [`CapsuleVariantRecord`]s carrying [`warptile_core::LocusAnchor::GraphSnarl`] and
    /// [`warptile_core::AllelePayload::GraphWalk`].
    #[must_use]
    pub fn to_capsule_records(&self) -> Vec<CapsuleVariantRecord> {
        self.to_rgfa().walks_to_records()
    }

    /// Like [`Self::to_capsule_records`], failing cleanly when no reference spine can be resolved.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if no reference spine exists.
    pub fn to_capsule_records_checked(
        &self,
        preferred_sample: Option<&str>,
    ) -> Result<(Vec<SnarlSite>, Vec<CapsuleVariantRecord>), CoreError> {
        self.to_rgfa().walks_to_records_checked(preferred_sample)
    }

    /// Encodes this [`GbzGraph`] into compact Warptile `WGBZ\x01` binary format (header + CRC32 +
    /// Zstd-compressed `GRPH` and `GBWT` sections), validating decoder invariants (`MAX_GBZ_NODES`,
    /// `MAX_GBZ_WALKS`, `MAX_GBZ_DECOMPRESSED_BYTES`, and link/walk node referential integrity)
    /// BEFORE writing.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] or [`CoreError::Codec`] on invalid or oversized inputs.
    #[expect(
        clippy::too_many_lines,
        reason = "WGBZ encode invariant validation plus GRPH and GBWT wire sections"
    )]
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let node_ct = u32::try_from(self.nodes.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "WGBZ node count",
        })?;
        if node_ct > MAX_GBZ_NODES {
            return Err(CoreError::Codec(format!(
                "WGBZ node count {node_ct} exceeds limit {MAX_GBZ_NODES}"
            )));
        }
        let walk_ct = u32::try_from(self.walks.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "WGBZ walk count",
        })?;
        if walk_ct > MAX_GBZ_WALKS {
            return Err(CoreError::Codec(format!(
                "WGBZ walk count {walk_ct} exceeds limit {MAX_GBZ_WALKS}"
            )));
        }
        for link in &self.links {
            if !self.nodes.contains_key(&link.from_node) || !self.nodes.contains_key(&link.to_node)
            {
                return Err(CoreError::Codec(format!(
                    "WGBZ encode: link references missing node ({} -> {})",
                    link.from_node, link.to_node
                )));
            }
        }
        for walk in &self.walks {
            for step in &walk.steps {
                if !self.nodes.contains_key(&step.node_id) {
                    return Err(CoreError::Codec(format!(
                        "WGBZ encode: walk {:?} references missing node_id {}",
                        walk.sample, step.node_id
                    )));
                }
            }
        }

        let mut payload = WireWriter::with_capacity(4096);
        let tag_ct = u32::try_from(self.tags.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "WGBZ tag count",
        })?;
        payload.write_u32(tag_ct);
        for tag in &self.tags {
            payload.write_bytes_u32(tag.key.as_bytes())?;
            payload.write_bytes_u32(tag.value.as_bytes())?;
        }

        // GRPH section: nodes + full rGFA segment metadata + bidirected links.
        payload.write_raw(&GBZ_SECTION_GRAPH);
        payload.write_u32(node_ct);
        for (&id, seq) in &self.nodes {
            payload.write_u64(id);
            payload.write_bytes_u32(seq)?;
            let meta = self.segment_meta.get(&id);
            let name = meta.map_or("", |m| m.name.as_str());
            payload.write_bytes_u32(name.as_bytes())?;
            match meta.and_then(|m| m.stable_name.as_deref()) {
                Some(sn) => {
                    payload.write_u8(1);
                    payload.write_bytes_u32(sn.as_bytes())?;
                }
                None => payload.write_u8(0),
            }
            match meta.and_then(|m| m.stable_offset) {
                Some(so) => {
                    payload.write_u8(1);
                    payload.write_u64(so);
                }
                None => payload.write_u8(0),
            }
            match meta.and_then(|m| m.stable_rank) {
                Some(sr) => {
                    payload.write_u8(1);
                    payload.write_u32(sr);
                }
                None => payload.write_u8(0),
            }
        }
        let link_ct = u32::try_from(self.links.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "WGBZ link count",
        })?;
        payload.write_u32(link_ct);
        for link in &self.links {
            payload.write_u64(link.from_node);
            payload.write_u8(u8::from(link.from_reverse));
            payload.write_u64(link.to_node);
            payload.write_u8(u8::from(link.to_reverse));
            payload.write_bytes_u32(link.overlap.as_bytes())?;
        }

        // GBWT section: full 64-bit node IDs + orientation byte (never truncates bit 63!).
        payload.write_raw(&GBZ_SECTION_GBWT);
        payload.write_u32(walk_ct);
        for walk in &self.walks {
            payload.write_bytes_u32(walk.sample.as_bytes())?;
            payload.write_u8(walk.hap_index);
            payload.write_bytes_u32(walk.seq_id.as_bytes())?;
            payload.write_u64(walk.seq_start.unwrap_or(u64::MAX));
            payload.write_u64(walk.seq_end.unwrap_or(u64::MAX));
            let step_ct =
                u32::try_from(walk.steps.len()).map_err(|_| CoreError::IntegerOverflow {
                    context: "WGBZ walk step count",
                })?;
            payload.write_u32(step_ct);
            for step in &walk.steps {
                payload.write_varint_u64(step.node_id);
                payload.write_u8(u8::from(step.reverse));
            }
        }

        if u64::try_from(payload.as_slice().len()).unwrap_or(u64::MAX) > MAX_GBZ_DECOMPRESSED_BYTES
        {
            return Err(CoreError::Codec(format!(
                "WGBZ encode: uncompressed payload ({} bytes) exceeds limit {MAX_GBZ_DECOMPRESSED_BYTES}",
                payload.as_slice().len()
            )));
        }
        let compressed = zstd::bulk::compress(payload.as_slice(), 3)
            .map_err(|e| CoreError::Codec(format!("compress WGBZ payload: {e}")))?;
        let comp_len = u32::try_from(compressed.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "WGBZ compressed length",
        })?;

        let mut out = WireWriter::with_capacity(48 + compressed.len());
        out.write_raw(&MAGIC_WARP_GBZ_V1);
        out.write_u32(GBZ_VERSION);
        out.write_u64(0);
        out.write_raw(&self.coord_system.0);
        out.write_u32(comp_len);
        out.write_raw(&compressed);
        let crc = out.crc32();
        out.write_u32(crc);
        Ok(out.into_bytes())
    }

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

        // Check upstream VG GBZ magic FIRST so users get an honest diagnostic.
        if bytes.len() >= 4 && bytes.get(..4) == Some(&VG_GBZ_MAGIC_U32.to_le_bytes()) {
            return Err(CoreError::Codec(
                "native VG/GBWTGraph .gbz binary decoding is not directly supported; convert via `vg view -g` to GFA v1.1 W-line or encode to Warptile WGBZ\\x01".to_owned(),
            ));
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

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
#[path = "gbz_tests.rs"]
mod tests;
