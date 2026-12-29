//! Native pure-Rust reader for upstream VG / `GBWTGraph` binary `.gbz` containers (versions `1..=4`,
//! covering GBWT v5/v6 and `GBWTGraph` v3/v4/v5) per `jltsiren/gbwtgraph/SERIALIZATION.md` and
//! `jltsiren/gbwt/SERIALIZATION.md`.
//!
//! Converts decoded VG `.gbz` graphs directly into Warptile's [`GbzGraph`] so `warptile gbz inspect`,
//! snarl decomposition, and `warptile ingest` work seamlessly on native upstream `.gbz` files with
//! zero `unsafe` code and bounded allocations.

#[path = "gbz_vg_bwt.rs"]
mod bwt;

use std::collections::{BTreeMap, BTreeSet};

use bwt::GbwtRecord;
use warptile_core::{CoordSystemDigest, CoreError, OrientedNodeStep};

use crate::gbz::{
    GbzGraph, GbzSegmentMeta, GbzTag, MAX_GBZ_DECOMPRESSED_BYTES, MAX_GBZ_NODES, MAX_GBZ_WALKS,
    VG_GBZ_MAGIC_U32,
};
use crate::gbz_vg_sds::{
    SdsCursor, SparseVector, decode_compressed_string_array, decode_dedup_string_array,
    decode_dictionary, decode_string_array, decode_tags, decompress_zstd_sds,
};
use crate::rgfa::{RgfaLink, RgfaWalk};

/// Upstream `GBWT::Header` magic (`0x6B376B37`).
pub const VG_GBWT_MAGIC_U32: u32 = 0x6B37_6B37;
/// Upstream `Metadata::Header` magic (`0x6B375E7A`).
pub const VG_META_MAGIC_U32: u32 = 0x6B37_5E7A;
/// Upstream `GBWTGraph::Header` magic (`0x6B3764AF`).
pub const VG_GRAPH_MAGIC_U32: u32 = 0x6B37_64AF;

const GBWT_FLAG_BIDIRECTIONAL: u64 = 0x0001;
const GBWT_FLAG_METADATA: u64 = 0x0002;
const GBWT_FLAG_SIMPLE_SDS: u64 = 0x0004;
const GRAPH_FLAG_TRANSLATION: u64 = 0x0001;
const GRAPH_FLAG_SIMPLE_SDS: u64 = 0x0002;

/// Decoded GBWT path name (`16` bytes: `sample`, `contig`, `phase`, `fragment`).
#[derive(Debug, Clone, Copy)]
struct VgPathName {
    sample: u32,
    contig: u32,
    phase: u32,
    fragment: u32,
}

/// Decoded GBWT Metadata section.
#[derive(Debug, Default)]
struct VgMetadata {
    paths: Vec<VgPathName>,
    samples: Vec<String>,
    contigs: Vec<String>,
}

/// Decoded GBWT header.
#[derive(Debug, Clone, Copy)]
struct VgGbwtHeader {
    version: u32,
    sequences: u64,
    size: u64,
    offset: u64,
    alphabet_size: u64,
    flags: u64,
}

impl VgGbwtHeader {
    const fn is_bidirectional(self) -> bool {
        (self.flags & GBWT_FLAG_BIDIRECTIONAL) != 0
    }

    const fn has_metadata(self) -> bool {
        (self.flags & GBWT_FLAG_METADATA) != 0
    }

    /// Maps a GBWT node ID to its effective alphabet index (`0` -> `0`, `v > offset` -> `v - offset`).
    fn effective_index(self, node: u64) -> Option<usize> {
        if node == 0 {
            return Some(0);
        }
        if node <= self.offset || node >= self.alphabet_size {
            return None;
        }
        usize::try_from(node - self.offset).ok()
    }
}

/// Hard global path-step budget across all walks in a single VG `.gbz` file.
const MAX_TOTAL_PATH_STEPS: u64 = 64_000_000;

/// Decodes a native upstream VG / `GBWTGraph` binary `.gbz` buffer (`0x205A4247`) into [`GbzGraph`].
///
/// Supports GBZ versions `1..=4`, GBWT versions `5..=6` (uncompressed and Zstd-compressed BWT),
/// and `GBWTGraph` versions `3..=5` (`StringArray`, `CompressedStringArray`, and
/// `DeduplicatedStringArray`), plus optional node-to-segment name translation.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::WireEof`] on malformed, truncated, unsupported, or
/// oversized inputs.
#[expect(
    clippy::too_many_lines,
    reason = "sequential native VG GBZ header, GBWT, metadata, and GBWTGraph wire decoder"
)]
pub fn decode_vg_gbz(raw: &[u8]) -> Result<GbzGraph, CoreError> {
    if !raw.len().is_multiple_of(8) {
        return Err(CoreError::Codec(format!(
            "native VG .gbz byte length {} is not a multiple of 8",
            raw.len()
        )));
    }
    let mut cur = SdsCursor::new(raw);

    // 1. GBZ Header (16 bytes)
    let gbz_tag = cur.read_u32()?;
    if gbz_tag != VG_GBZ_MAGIC_U32 {
        return Err(CoreError::Codec(format!(
            "unexpected VG .gbz magic 0x{gbz_tag:08X} (expected 0x{VG_GBZ_MAGIC_U32:08X})"
        )));
    }
    let gbz_version = cur.read_u32()?;
    if !(1..=4).contains(&gbz_version) {
        return Err(CoreError::Codec(format!(
            "unsupported native VG .gbz version {gbz_version} (supported: 1..=4)"
        )));
    }
    let _gbz_flags = cur.read_u64()?;

    // 2. GBZ Tags
    let gbz_tags = decode_tags(&mut cur)?;

    // 3. GBWT
    let gbwt_header = decode_gbwt_header(&mut cur)?;
    let gbwt_tags = decode_tags(&mut cur)?;
    let records = decode_gbwt_bwt(&mut cur, gbwt_header)?;
    // Optional document array samples
    cur.skip_optional()?;
    // Optional GBWT metadata (Simple-SDS optional structure: `u64` word count prefix).
    let meta_words = cur.read_u64()?;
    let metadata = if gbwt_header.has_metadata() {
        if meta_words == 0 {
            return Err(CoreError::Codec(
                "VG GBWT metadata flag 0x0002 is set but optional metadata word length is 0"
                    .to_owned(),
            ));
        }
        let meta_bytes = usize::try_from(meta_words)
            .ok()
            .and_then(|w| w.checked_mul(8))
            .ok_or(CoreError::IntegerOverflow {
                context: "VG GBWT metadata byte length",
            })?;
        let meta_start = cur.pos();
        let meta = decode_vg_metadata(&mut cur)?;
        let consumed = cur.pos().saturating_sub(meta_start);
        if consumed != meta_bytes {
            return Err(CoreError::Codec(format!(
                "VG GBWT metadata consumed {consumed} bytes, expected {meta_bytes} ({meta_words} words)"
            )));
        }
        meta
    } else {
        if meta_words != 0 {
            return Err(CoreError::Codec(format!(
                "VG GBWT metadata flag 0x0002 is unset but optional metadata word length is {meta_words}"
            )));
        }
        VgMetadata::default()
    };

    // 4. GBWTGraph
    let graph_tag = cur.read_u32()?;
    if graph_tag != VG_GRAPH_MAGIC_U32 {
        return Err(CoreError::Codec(format!(
            "unexpected GBWTGraph magic 0x{graph_tag:08X} (expected 0x{VG_GRAPH_MAGIC_U32:08X})"
        )));
    }
    let graph_version = cur.read_u32()?;
    if !(3..=5).contains(&graph_version) {
        return Err(CoreError::Codec(format!(
            "unsupported GBWTGraph version {graph_version} (supported: 3..=5)"
        )));
    }
    let declared_nodes = cur.read_u64()?;
    if declared_nodes > u64::from(MAX_GBZ_NODES) {
        return Err(CoreError::Codec(format!(
            "VG GBWTGraph node count {declared_nodes} exceeds limit {MAX_GBZ_NODES}"
        )));
    }
    let graph_flags = cur.read_u64()?;
    if (graph_flags & GRAPH_FLAG_SIMPLE_SDS) == 0 {
        return Err(CoreError::Codec(
            "legacy SDSL GBWTGraph format is not supported (Simple-SDS flag 0x0002 not set)"
                .to_owned(),
        ));
    }
    let sequences = match graph_version {
        3 => decode_string_array(&mut cur)?,
        4 => decode_compressed_string_array(&mut cur)?,
        5 => decode_dedup_string_array(&mut cur)?,
        _ => {
            return Err(CoreError::Codec(format!(
                "unsupported GBWTGraph version {graph_version} (supported: 3..=5)"
            )));
        }
    };
    let (seg_names, seg_mapping) = if (graph_flags & GRAPH_FLAG_TRANSLATION) != 0 {
        let names = decode_string_array(&mut cur)?;
        let mapping = SparseVector::decode(&mut cur)?;
        (names, Some(mapping))
    } else {
        // Translation is always serialized (as empty structures when flag is unset).
        if cur.remaining() > 0 {
            let _ = decode_string_array(&mut cur)?;
            let _ = SparseVector::decode(&mut cur)?;
        }
        (Vec::new(), None)
    };

    // Map node sequences to original node IDs: `node_id = i + (offset / 2) + 1`.
    let base_node_id = (gbwt_header.offset / 2).saturating_add(1);
    let mut nodes: BTreeMap<u64, Vec<u8>> = BTreeMap::new();
    let mut segment_meta: BTreeMap<u64, GbzSegmentMeta> = BTreeMap::new();
    for (idx, seq) in sequences.into_iter().enumerate() {
        if seq.is_empty() {
            continue;
        }
        let node_id = base_node_id.saturating_add(u64::try_from(idx).unwrap_or(0));
        let name = translate_segment_name(node_id, &seg_names, seg_mapping.as_ref())
            .unwrap_or_else(|| node_id.to_string());
        nodes.insert(node_id, seq.to_ascii_uppercase());
        segment_meta.insert(
            node_id,
            GbzSegmentMeta {
                name,
                stable_name: None,
                stable_offset: None,
                stable_rank: None,
            },
        );
    }

    // Extract bidirected edges from GBWT records.
    let links = extract_links(&records, gbwt_header, &nodes);

    // Extract original forward haplotype walks via GBWT LF traversal.
    let walks = extract_walks(&records, gbwt_header, &metadata, &nodes)?;

    // Merge GBZ and GBWT tags (deduplicating keys, preserving `reference_samples`).
    let mut tags: Vec<GbzTag> = Vec::new();
    let mut seen_keys: BTreeSet<String> = BTreeSet::new();
    for (k, v) in gbz_tags.into_iter().chain(gbwt_tags) {
        let lower = k.to_ascii_lowercase();
        if seen_keys.insert(lower) {
            tags.push(GbzTag { key: k, value: v });
        }
    }

    Ok(GbzGraph {
        coord_system: CoordSystemDigest::from_descriptor("VG-GBZ"),
        tags,
        nodes,
        segment_meta,
        links,
        walks,
    })
}

fn decode_gbwt_header(cur: &mut SdsCursor<'_>) -> Result<VgGbwtHeader, CoreError> {
    let tag = cur.read_u32()?;
    if tag != VG_GBWT_MAGIC_U32 {
        return Err(CoreError::Codec(format!(
            "unexpected GBWT magic 0x{tag:08X} (expected 0x{VG_GBWT_MAGIC_U32:08X})"
        )));
    }
    let version = cur.read_u32()?;
    if !(5..=6).contains(&version) {
        return Err(CoreError::Codec(format!(
            "unsupported GBWT version {version} (supported: 5..=6)"
        )));
    }
    let sequences = cur.read_u64()?;
    let size = cur.read_u64()?;
    let offset = cur.read_u64()?;
    let alphabet_size = cur.read_u64()?;
    let flags = cur.read_u64()?;
    if (flags & GBWT_FLAG_SIMPLE_SDS) == 0 {
        return Err(CoreError::Codec(
            "legacy SDSL GBWT format is not supported (Simple-SDS flag 0x0004 not set)".to_owned(),
        ));
    }
    let orig_paths = if (flags & GBWT_FLAG_BIDIRECTIONAL) != 0 {
        sequences / 2
    } else {
        sequences
    };
    if orig_paths > u64::from(MAX_GBZ_WALKS) {
        return Err(CoreError::Codec(format!(
            "VG GBWT path count {orig_paths} exceeds limit {MAX_GBZ_WALKS}"
        )));
    }
    Ok(VgGbwtHeader {
        version,
        sequences,
        size,
        offset,
        alphabet_size,
        flags,
    })
}

fn decode_gbwt_bwt(
    cur: &mut SdsCursor<'_>,
    header: VgGbwtHeader,
) -> Result<Vec<GbwtRecord>, CoreError> {
    let index = SparseVector::decode(cur)?;
    let data = if header.version >= 6 {
        let compressed = cur.read_byte_vec(MAX_GBZ_DECOMPRESSED_BYTES)?;
        if index.len == 0 && compressed.is_empty() {
            Vec::new()
        } else {
            decompress_zstd_sds(&compressed, Some(index.len), "VG GBWT compressed BWT")?
        }
    } else {
        cur.read_byte_vec(MAX_GBZ_DECOMPRESSED_BYTES)?
    };
    let expected_records = header
        .alphabet_size
        .checked_sub(header.offset)
        .ok_or_else(|| {
            CoreError::Codec(format!(
                "VG GBWT offset ({}) exceeds alphabet_size ({})",
                header.offset, header.alphabet_size
            ))
        })?;
    let actual_records = u64::try_from(index.values.len()).unwrap_or(u64::MAX);
    if actual_records != expected_records {
        return Err(CoreError::Codec(format!(
            "VG GBWT BWT record count ({actual_records}) != alphabet_size - offset ({expected_records})"
        )));
    }
    let mut records = Vec::with_capacity(index.values.len());
    let mut total_edges = 0_u64;
    let mut total_runs = 0_u64;
    let mut total_entries = 0_u64;
    for (i, &start_u64) in index.values.iter().enumerate() {
        let end_u64 = index
            .values
            .get(i.saturating_add(1))
            .copied()
            .unwrap_or_else(|| u64::try_from(data.len()).unwrap_or(u64::MAX));
        let start = usize::try_from(start_u64).map_err(|_| CoreError::IntegerOverflow {
            context: "GBWT record start",
        })?;
        let end = usize::try_from(end_u64).map_err(|_| CoreError::IntegerOverflow {
            context: "GBWT record end",
        })?;
        let slice = data.get(start..end).ok_or_else(|| {
            CoreError::Codec(format!(
                "GBWT record {i} slice {start}..{end} out of bounds (len={})",
                data.len()
            ))
        })?;
        let rec = GbwtRecord::decode(slice, actual_records, &mut total_edges, &mut total_runs)?;
        total_entries =
            total_entries
                .checked_add(rec.total_len())
                .ok_or(CoreError::IntegerOverflow {
                    context: "GBWT total BWT entries",
                })?;
        records.push(rec);
    }
    if total_entries != header.size {
        return Err(CoreError::Codec(format!(
            "VG GBWT decoded BWT entry count ({total_entries}) != declared header size ({})",
            header.size
        )));
    }
    Ok(records)
}

fn decode_vg_metadata(cur: &mut SdsCursor<'_>) -> Result<VgMetadata, CoreError> {
    let tag = cur.read_u32()?;
    if tag != VG_META_MAGIC_U32 {
        return Err(CoreError::Codec(format!(
            "unexpected GBWT Metadata magic 0x{tag:08X} (expected 0x{VG_META_MAGIC_U32:08X})"
        )));
    }
    let version = cur.read_u32()?;
    if version < 2 {
        return Err(CoreError::Codec(format!(
            "unsupported GBWT Metadata version {version} (need >= 2)"
        )));
    }
    let _sample_count = cur.read_u64()?;
    let _haplotype_count = cur.read_u64()?;
    let _contig_count = cur.read_u64()?;
    let _flags = cur.read_u64()?;

    let path_count = cur.read_u64()?;
    if path_count > u64::from(MAX_GBZ_WALKS) {
        return Err(CoreError::Codec(format!(
            "VG GBWT metadata path count {path_count} exceeds limit {MAX_GBZ_WALKS}"
        )));
    }
    let count = usize::try_from(path_count).unwrap_or(0);
    let mut path_names = Vec::with_capacity(count);
    for _ in 0..count {
        let sample = cur.read_u32()?;
        let contig = cur.read_u32()?;
        let phase = cur.read_u32()?;
        let fragment = cur.read_u32()?;
        path_names.push(VgPathName {
            sample,
            contig,
            phase,
            fragment,
        });
    }
    let samples = decode_dictionary(cur)?;
    let contigs = decode_dictionary(cur)?;
    Ok(VgMetadata {
        paths: path_names,
        samples,
        contigs,
    })
}

fn translate_segment_name(
    node_id: u64,
    seg_names: &[Vec<u8>],
    mapping: Option<&SparseVector>,
) -> Option<String> {
    let mapping = mapping?;
    if seg_names.is_empty() || mapping.values.is_empty() {
        return None;
    }
    let idx = mapping.values.partition_point(|&start| start <= node_id);
    let seg_idx = idx.checked_sub(1)?;
    let raw = seg_names.get(seg_idx)?;
    if raw.is_empty() {
        return None;
    }
    String::from_utf8(raw.clone()).ok()
}

fn gbwt_to_step(gbwt_node: u64, bidirectional: bool) -> OrientedNodeStep {
    if bidirectional {
        OrientedNodeStep {
            node_id: gbwt_node / 2,
            reverse: (gbwt_node & 1) == 1,
        }
    } else {
        OrientedNodeStep {
            node_id: gbwt_node,
            reverse: false,
        }
    }
}

fn extract_links(
    records: &[GbwtRecord],
    header: VgGbwtHeader,
    nodes: &BTreeMap<u64, Vec<u8>>,
) -> Vec<RgfaLink> {
    let bidir = header.is_bidirectional();
    let mut seen: BTreeSet<(u64, bool, u64, bool)> = BTreeSet::new();
    let mut links = Vec::new();
    for (eff_idx, rec) in records.iter().enumerate() {
        if eff_idx == 0 {
            continue;
        }
        let from_gbwt = header
            .offset
            .saturating_add(u64::try_from(eff_idx).unwrap_or(0));
        let from = gbwt_to_step(from_gbwt, bidir);
        if !nodes.contains_key(&from.node_id) {
            continue;
        }
        for edge in &rec.edges {
            if edge.dest == 0 {
                continue;
            }
            let to = gbwt_to_step(edge.dest, bidir);
            if !nodes.contains_key(&to.node_id) {
                continue;
            }
            if seen.insert((from.node_id, from.reverse, to.node_id, to.reverse)) {
                links.push(RgfaLink {
                    from_node: from.node_id,
                    from_reverse: from.reverse,
                    to_node: to.node_id,
                    to_reverse: to.reverse,
                    overlap: "0M".to_owned(),
                });
            }
        }
    }
    links
}

#[expect(
    clippy::too_many_lines,
    reason = "sequential LF-mapping walk reconstruction with metadata resolution and cycle/step guards"
)]
fn extract_walks(
    records: &[GbwtRecord],
    header: VgGbwtHeader,
    metadata: &VgMetadata,
    nodes: &BTreeMap<u64, Vec<u8>>,
) -> Result<Vec<RgfaWalk>, CoreError> {
    let bidir = header.is_bidirectional();
    let step_inc: u64 = if bidir { 2 } else { 1 };
    let orig_count = header.sequences / step_inc;
    let max_steps_per_path = header.size.clamp(1, MAX_TOTAL_PATH_STEPS);
    let mut global_steps = 0_u64;
    let mut walks = Vec::with_capacity(usize::try_from(orig_count).unwrap_or(0).min(65_536));
    let Some(endmarker) = records.first() else {
        return Ok(walks);
    };

    for path_idx in 0..orig_count {
        let seq_id = path_idx.saturating_mul(step_inc);
        let mut steps = Vec::new();
        let Some((mut cur_node, mut cur_off)) = endmarker.lf(seq_id) else {
            return Err(CoreError::Codec(format!(
                "VG GBWT endmarker has no starting entry for path {path_idx}"
            )));
        };
        let mut guard = 0_u64;
        while cur_node != 0 {
            guard = guard.saturating_add(1);
            global_steps = global_steps.saturating_add(1);
            if guard > max_steps_per_path {
                return Err(CoreError::Codec(format!(
                    "VG GBWT path {path_idx} exceeded cycle guard ({max_steps_per_path} steps)"
                )));
            }
            if global_steps > MAX_TOTAL_PATH_STEPS {
                return Err(CoreError::Codec(format!(
                    "VG GBWT total decoded path steps exceeded global safety limit ({MAX_TOTAL_PATH_STEPS})"
                )));
            }
            let step = gbwt_to_step(cur_node, bidir);
            if !nodes.contains_key(&step.node_id) {
                return Err(CoreError::Codec(format!(
                    "VG GBWT path {path_idx} visits unknown node_id {}",
                    step.node_id
                )));
            }
            steps.push(step);
            let eff = header.effective_index(cur_node).ok_or_else(|| {
                CoreError::Codec(format!(
                    "VG GBWT node {cur_node} outside effective alphabet"
                ))
            })?;
            let rec = records.get(eff).ok_or_else(|| {
                CoreError::Codec(format!("VG GBWT effective node {eff} missing BWT record"))
            })?;
            let (next_node, next_off) = rec.lf(cur_off).ok_or_else(|| {
                CoreError::Codec(format!(
                    "VG GBWT LF lookup failed at node {cur_node} offset {cur_off}"
                ))
            })?;
            cur_node = next_node;
            cur_off = next_off;
        }
        let path_len_bp: u64 = steps
            .iter()
            .map(|s| {
                nodes
                    .get(&s.node_id)
                    .map_or(0, |seq| u64::try_from(seq.len()).unwrap_or(0))
            })
            .sum();
        let path_usize = usize::try_from(path_idx).unwrap_or(usize::MAX);
        let (sample, hap_index, contig, seq_start, seq_end) =
            if let Some(pn) = metadata.paths.get(path_usize) {
                let sample = metadata
                    .samples
                    .get(usize::try_from(pn.sample).unwrap_or(usize::MAX))
                    .cloned()
                    .unwrap_or_else(|| pn.sample.to_string());
                let contig = metadata
                    .contigs
                    .get(usize::try_from(pn.contig).unwrap_or(usize::MAX))
                    .cloned()
                    .unwrap_or_else(|| pn.contig.to_string());
                let hap = u8::try_from(pn.phase).unwrap_or(u8::MAX);
                let start = u64::from(pn.fragment);
                (
                    sample,
                    hap,
                    contig,
                    Some(start),
                    Some(start.saturating_add(path_len_bp)),
                )
            } else {
                (
                    format!("path_{path_idx}"),
                    0,
                    format!("path_{path_idx}"),
                    Some(0),
                    Some(path_len_bp),
                )
            };
        walks.push(RgfaWalk {
            sample,
            hap_index,
            seq_id: contig,
            seq_start,
            seq_end,
            steps,
        });
    }
    Ok(walks)
}

#[cfg(test)]
#[path = "gbz_vg_tests.rs"]
mod tests;
