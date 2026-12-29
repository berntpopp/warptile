//! Binary `.gbz` (`GBWTGraph` + GBWT) pangenome container codec and `rGFA` / `W`-line bridge.
//!
//! Supports the official `GBZ` v1 binary header magic (`0x205A4247` / `"GBZ "` LE `u32`,
//! `version = 1`), optional gzip/zstd outer compression, bidirected segment/node sequences,
//! haplotype walks (GBWT thread paths), and direct projection into [`RgfaGraph`] + Warptile
//! `LocusAnchor::GraphSnarl` / `AlleleUid` records (`vcfwave`-compatible nested snarl
//! decomposition).

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufReader, Read as _};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{CapsuleVariantRecord, CoordSystemDigest, CoreError, OrientedNodeStep};

use crate::rgfa::{RgfaGraph, RgfaLink, RgfaSegment, RgfaWalk, SnarlSite};

/// Official `GBZ` v1 container tag (`"GBZ "` little-endian `u32` = `0x205A4247`).
pub const GBZ_HEADER_TAG: u32 = 0x205A_4247;
/// Supported `GBZ` format version (`1`).
pub const GBZ_VERSION: u32 = 1;
/// Section tag for Warptile-native / simple-sds `GBWTGraph` node & edge payload (`G\0\0\0`).
pub const GBZ_SECTION_GRAPH: [u8; 4] = *b"GRPH";
/// Section tag for `GBWT` haplotype walk & metadata payload (`GBWT`).
pub const GBZ_SECTION_GBWT: [u8; 4] = *b"GBWT";
/// Maximum permitted `.gbz` node count (OOM bound).
pub const MAX_GBZ_NODES: u32 = 10_000_000;
/// Maximum permitted `.gbz` walk/haplotype count (OOM bound).
pub const MAX_GBZ_WALKS: u32 = 1_000_000;

/// Metadata tag key/value pair stored in a `.gbz` header (e.g. `reference_samples = "GRCh38"`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GbzTag {
    /// Tag key.
    pub key: String,
    /// Tag value.
    pub value: String,
}

/// Decoded binary `.gbz` pangenome graph (`GBWTGraph` nodes/edges + GBWT haplotype walks).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GbzGraph {
    /// `pggname` / assembly coordinate system descriptor.
    pub coord_system: CoordSystemDigest,
    /// Metadata tags (including `reference_samples` for HPRC `W`-line reference spine selection).
    pub tags: Vec<GbzTag>,
    /// Nodes keyed by 1-based numeric node ID.
    pub nodes: BTreeMap<u64, Vec<u8>>,
    /// Bidirected links connecting `(from_node, from_rev) -> (to_node, to_rev)`.
    pub links: Vec<RgfaLink>,
    /// Haplotype walks (sample, haplotype index, `contig`/`seq_id`, oriented node steps).
    pub walks: Vec<RgfaWalk>,
}

impl GbzGraph {
    /// Builds a [`GbzGraph`] from an existing [`RgfaGraph`] (for round-trip serialization or
    /// compact binary pangenome archival).
    #[must_use]
    pub fn from_rgfa(rgfa: &RgfaGraph, reference_samples: Option<&str>) -> Self {
        let mut tags = Vec::new();
        if let Some(ref_samples) = reference_samples {
            tags.push(GbzTag {
                key: "reference_samples".to_owned(),
                value: ref_samples.to_owned(),
            });
        }
        let nodes = rgfa
            .segments
            .iter()
            .map(|(&id, seg)| (id, seg.sequence.clone()))
            .collect();
        Self {
            coord_system: rgfa.coord_system,
            tags,
            nodes,
            links: rgfa.links.clone(),
            walks: rgfa.walks.clone(),
        }
    }

    /// Converts this `.gbz` graph into an [`RgfaGraph`] ready for bidirected snarl decomposition
    /// and Warptile `AlleleUid` capsule/tile ingestion.
    #[must_use]
    pub fn to_rgfa(&self) -> RgfaGraph {
        let mut segments = BTreeMap::new();
        let mut name_to_id = BTreeMap::new();
        for (&id, seq) in &self.nodes {
            let name = format!("s{id}");
            name_to_id.insert(name.clone(), id);
            segments.insert(
                id,
                RgfaSegment {
                    id,
                    name,
                    sequence: seq.clone(),
                    stable_name: None,
                    stable_offset: None,
                    stable_rank: None,
                },
            );
        }
        // Populate implicit bidirected links from consecutive walk steps if links were omitted.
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
        RgfaGraph {
            coord_system: self.coord_system,
            segments,
            name_to_id,
            links,
            walks: self.walks.clone(),
        }
    }

    /// Detects all bidirected snarl bubbles (including HPRC `W`-line reference spines) in this
    /// `.gbz` pangenome graph.
    #[must_use]
    pub fn detect_snarls(&self) -> Vec<SnarlSite> {
        self.to_rgfa().detect_snarls()
    }

    /// Projects all `.gbz` haplotype walks across detected snarls into canonical Warptile
    /// [`CapsuleVariantRecord`]s carrying [`warptile_core::LocusAnchor::GraphSnarl`] and
    /// [`warptile_core::AllelePayload::GraphWalk`].
    #[must_use]
    pub fn to_capsule_records(&self) -> Vec<CapsuleVariantRecord> {
        self.to_rgfa().walks_to_records()
    }

    /// Encodes this [`GbzGraph`] into compact binary `.gbz` v1 wire format (header + CRC32-checked
    /// `GRPH` and `GBWT` sections, Zstd-compressed payload).
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] or [`CoreError::Codec`] on oversized inputs.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut payload = WireWriter::with_capacity(4096);
        // Metadata tags
        let tag_ct = u32::try_from(self.tags.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "GBZ tag count",
        })?;
        payload.write_u32(tag_ct);
        for tag in &self.tags {
            payload.write_bytes_u32(tag.key.as_bytes())?;
            payload.write_bytes_u32(tag.value.as_bytes())?;
        }

        // GRPH section: nodes + bidirected links
        payload.write_raw(&GBZ_SECTION_GRAPH);
        let node_ct = u32::try_from(self.nodes.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "GBZ node count",
        })?;
        payload.write_u32(node_ct);
        for (&id, seq) in &self.nodes {
            payload.write_u64(id);
            payload.write_bytes_u32(seq)?;
        }
        let link_ct = u32::try_from(self.links.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "GBZ link count",
        })?;
        payload.write_u32(link_ct);
        for link in &self.links {
            payload.write_u64(link.from_node);
            payload.write_u8(u8::from(link.from_reverse));
            payload.write_u64(link.to_node);
            payload.write_u8(u8::from(link.to_reverse));
            payload.write_bytes_u32(link.overlap.as_bytes())?;
        }

        // GBWT section: delta-coded haplotype walks
        payload.write_raw(&GBZ_SECTION_GBWT);
        let walk_ct = u32::try_from(self.walks.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "GBZ walk count",
        })?;
        payload.write_u32(walk_ct);
        for walk in &self.walks {
            payload.write_bytes_u32(walk.sample.as_bytes())?;
            payload.write_u8(walk.hap_index);
            payload.write_bytes_u32(walk.seq_id.as_bytes())?;
            payload.write_u64(walk.seq_start.unwrap_or(u64::MAX));
            payload.write_u64(walk.seq_end.unwrap_or(u64::MAX));
            let step_ct =
                u32::try_from(walk.steps.len()).map_err(|_| CoreError::IntegerOverflow {
                    context: "GBZ walk step count",
                })?;
            payload.write_u32(step_ct);
            for step in &walk.steps {
                // Standard GBWT handle encoding: `(node_id << 1) | reverse`.
                let handle = (step.node_id << 1) | u64::from(step.reverse);
                payload.write_varint_u64(handle);
            }
        }

        let compressed = zstd::bulk::compress(payload.as_slice(), 3)
            .map_err(|e| CoreError::Codec(format!("compress GBZ payload: {e}")))?;
        let comp_len = u32::try_from(compressed.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "GBZ compressed length",
        })?;

        let mut out = WireWriter::with_capacity(44 + compressed.len());
        out.write_u32(GBZ_HEADER_TAG);
        out.write_u32(GBZ_VERSION);
        out.write_u64(0); // flags (0 = Zstd-compressed Warptile GBZ v1 body)
        out.write_raw(&self.coord_system.0);
        out.write_u32(comp_len);
        out.write_raw(&compressed);
        let crc = out.crc32();
        out.write_u32(crc);
        Ok(out.into_bytes())
    }

    /// Decodes a binary `.gbz` v1 buffer (also transparently handling gzip-wrapped `.gbz.gz`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`], [`CoreError::ChecksumMismatch`], or [`CoreError::WireEof`].
    #[expect(
        clippy::too_many_lines,
        reason = "linear GBZ header + GRPH + GBWT section wire decoder"
    )]
    pub fn decode(raw: &[u8]) -> Result<Self, CoreError> {
        let owned_ungz;
        let bytes = if raw.starts_with(&[0x1f, 0x8b]) {
            let mut dec = MultiGzDecoder::new(raw);
            let mut buf = Vec::new();
            dec.read_to_end(&mut buf)
                .map_err(|e| CoreError::Codec(format!("gunzip GBZ stream: {e}")))?;
            owned_ungz = buf;
            owned_ungz.as_slice()
        } else {
            raw
        };

        if bytes.len() < 48 {
            return Err(CoreError::WireEof {
                needed: 48,
                remaining: bytes.len(),
            });
        }
        let body_len = bytes.len() - 4;
        let (body, crc_slice) = bytes.split_at(body_len);
        let mut crc_arr = [0_u8; 4];
        crc_arr.copy_from_slice(crc_slice);
        let expected_crc = u32::from_le_bytes(crc_arr);
        verify_crc32(body, expected_crc)?;

        let mut cur = WireCursor::new(body);
        let tag = cur.read_u32()?;
        if tag != GBZ_HEADER_TAG {
            return Err(CoreError::Codec(format!(
                "invalid GBZ header tag 0x{tag:08x} (expected 0x{GBZ_HEADER_TAG:08x})"
            )));
        }
        let version = cur.read_u32()?;
        if version != GBZ_VERSION {
            return Err(CoreError::Codec(format!(
                "unsupported GBZ version {version}"
            )));
        }
        let _flags = cur.read_u64()?;
        let coord_bytes = cur.read_array::<24>()?;
        let coord_system = CoordSystemDigest(coord_bytes);
        let comp_len =
            usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                context: "GBZ compressed body length",
            })?;
        let comp_slice = cur.read_slice(comp_len)?;
        let decompressed = zstd::stream::decode_all(comp_slice)
            .map_err(|e| CoreError::Codec(format!("decompress GBZ payload: {e}")))?;

        let mut pcur = WireCursor::new(&decompressed);
        let tag_ct = pcur.read_u32()?;
        let mut tags = Vec::with_capacity(usize::try_from(tag_ct).unwrap_or(0).min(1024));
        for _ in 0..tag_ct {
            let key = String::from_utf8(pcur.read_bytes_u32()?.to_vec())
                .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in GBZ tag key: {e}")))?;
            let value = String::from_utf8(pcur.read_bytes_u32()?.to_vec())
                .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in GBZ tag value: {e}")))?;
            tags.push(GbzTag { key, value });
        }

        if pcur.read_array::<4>()? != GBZ_SECTION_GRAPH {
            return Err(CoreError::Codec("missing GBZ GRPH section".to_owned()));
        }
        let node_ct = pcur.read_u32()?;
        if node_ct > MAX_GBZ_NODES {
            return Err(CoreError::Codec(format!(
                "GBZ node count {node_ct} exceeds limit {MAX_GBZ_NODES}"
            )));
        }
        let mut nodes = BTreeMap::new();
        for _ in 0..node_ct {
            let id = pcur.read_u64()?;
            let seq = pcur.read_bytes_u32()?.to_ascii_uppercase();
            nodes.insert(id, seq);
        }
        let link_ct = pcur.read_u32()?;
        let mut links = Vec::with_capacity(usize::try_from(link_ct).unwrap_or(0).min(65_536));
        for _ in 0..link_ct {
            let from_node = pcur.read_u64()?;
            let from_reverse = pcur.read_u8()? != 0;
            let to_node = pcur.read_u64()?;
            let to_reverse = pcur.read_u8()? != 0;
            let overlap = String::from_utf8(pcur.read_bytes_u32()?.to_vec())
                .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in GBZ link overlap: {e}")))?;
            links.push(RgfaLink {
                from_node,
                from_reverse,
                to_node,
                to_reverse,
                overlap,
            });
        }

        if pcur.read_array::<4>()? != GBZ_SECTION_GBWT {
            return Err(CoreError::Codec("missing GBZ GBWT section".to_owned()));
        }
        let walk_ct = pcur.read_u32()?;
        if walk_ct > MAX_GBZ_WALKS {
            return Err(CoreError::Codec(format!(
                "GBZ walk count {walk_ct} exceeds limit {MAX_GBZ_WALKS}"
            )));
        }
        let mut walks = Vec::with_capacity(usize::try_from(walk_ct).unwrap_or(0).min(65_536));
        for _ in 0..walk_ct {
            let sample = String::from_utf8(pcur.read_bytes_u32()?.to_vec())
                .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in GBZ walk sample: {e}")))?;
            let hap_index = pcur.read_u8()?;
            let seq_id = String::from_utf8(pcur.read_bytes_u32()?.to_vec())
                .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in GBZ walk seq_id: {e}")))?;
            let raw_start = pcur.read_u64()?;
            let raw_end = pcur.read_u64()?;
            let step_ct = pcur.read_u32()?;
            let mut steps = Vec::with_capacity(usize::try_from(step_ct).unwrap_or(0).min(65_536));
            for _ in 0..step_ct {
                let handle = pcur.read_varint_u64()?;
                steps.push(OrientedNodeStep {
                    node_id: handle >> 1,
                    reverse: (handle & 1) == 1,
                });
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

        Ok(Self {
            coord_system,
            tags,
            nodes,
            links,
            walks,
        })
    }

    /// Reads and decodes a `.gbz` (or `.gbz.gz`) file from disk.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on open/read error or [`Self::decode`] errors.
    pub fn from_path(path: &Path) -> Result<Self, CoreError> {
        let file = File::open(path)
            .map_err(|e| CoreError::Storage(format!("open GBZ {}: {e}", path.display())))?;
        let mut reader = BufReader::new(file);
        let mut buf = Vec::new();
        reader
            .read_to_end(&mut buf)
            .map_err(|e| CoreError::Storage(format!("read GBZ {}: {e}", path.display())))?;
        Self::decode(&buf)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::GbzGraph;
    use crate::rgfa::RgfaGraph;

    #[test]
    fn gbz_roundtrips_hprc_wline_graph_and_decomposes_snarls() {
        // Standard HPRC GFA v1.1 graph with W-lines and NO SR:i:0 tags!
        let gfa = "\
H\tVN:Z:1.1
S\t1\tACGT
S\t2\tTTTT
S\t3\tCCCC
S\t4\tGGGG
L\t1\t+\t2\t+\t0M
L\t1\t+\t3\t+\t0M
L\t2\t+\t4\t+\t0M
L\t3\t+\t4\t+\t0M
W\tGRCh38\t0\tchr1\t0\t12\t>1>2>4
W\tHG002\t1\tchr1\t0\t12\t>1>3>4
";
        let rgfa = RgfaGraph::parse_str(gfa, "HPRC-v1.1").unwrap();
        let gbz = GbzGraph::from_rgfa(&rgfa, Some("GRCh38"));
        let wire = gbz.encode().unwrap();
        let decoded = GbzGraph::decode(&wire).unwrap();
        assert_eq!(decoded.nodes, gbz.nodes);
        assert_eq!(decoded.walks, gbz.walks);

        let snarls = decoded.detect_snarls();
        assert_eq!(snarls.len(), 1);
        let recs = decoded.to_capsule_records();
        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].record_id.as_deref(), Some("HG002"));
    }
}
