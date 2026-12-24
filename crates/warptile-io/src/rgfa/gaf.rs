//! `GAF` walk parsing, reverse-strand (`-`) reverse-complement projection, `S`/`H` clip handling,
//! and streaming content-addressed novel *de novo* assembly ingestion (zero node-splitting).

use std::collections::BTreeMap;
use std::io::{BufRead, Cursor};

use serde::{Deserialize, Serialize};
use warptile_capsule::{CigarOp, parse_cg_cigar, reverse_complement};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CapsuleVariantRecord, CoordSystemDigest, CoreError,
    GenotypeCall, LocusAnchor, OrientedNodeStep, PartitionKind, PhaseInfo, sha512t24u,
};

use super::{
    MAX_RGFA_LINE_BYTES, RgfaGraph, anchor_from_steps, hash_verbatim_node_id, parse_orient_sign,
    read_bounded_line,
};

/// Maximum number of inline preview bases retained on [`AllelePayload::NovelAssemblySeq`].
pub const NOVEL_PREVIEW_MAX_BP: usize = 32;
/// Minimum novel sequence length tagged with [`AlleleFlags::IS_SV`].
const NOVEL_SV_MIN_BP: u32 = 50;

/// Parsed `GAF` alignment record over an [`RgfaGraph`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GafWalkRecord {
    /// Query contig or read name.
    pub query_name: String,
    /// Total query length.
    pub query_len: u32,
    /// 0-based inclusive query start.
    pub query_start: u32,
    /// 0-based exclusive query end.
    pub query_end: u32,
    /// `true` if aligned on the reverse strand (`-`).
    pub reverse: bool,
    /// Oriented node walk parsed from the `GAF` path column.
    pub steps: Vec<OrientedNodeStep>,
    /// Total target path length (column 6).
    pub path_len: u32,
    /// 0-based inclusive start offset on the target path (column 7).
    pub path_start: u32,
    /// 0-based exclusive end offset on the target path (column 8).
    pub path_end: u32,
    /// Mapping quality (`0..=255`).
    pub mapq: u8,
    /// Optional extended CIGAR parsed from `cg:Z:` (including `S` and `H` clips).
    pub cigar: Vec<CigarOp>,
    /// Optional explicit novel inserted sequence from an `NV:Z:` tag.
    pub novel_seq_tag: Option<Vec<u8>>,
}

/// Parses a `GAF`/`GFA-W` oriented walk string (e.g., `">s1>s2<s3>s4"` or single stable target
/// `"chr1"`) against `graph`.
///
/// # Errors
/// Returns [`CoreError::Codec`] if the path is empty or contains invalid orientation tokens.
pub fn parse_gaf_path(path: &str, graph: &RgfaGraph) -> Result<Vec<OrientedNodeStep>, CoreError> {
    let trimmed = path.trim();
    if trimmed.is_empty() {
        return Err(CoreError::Codec("empty GAF/W walk path".to_owned()));
    }
    let bytes = trimmed.as_bytes();
    if !matches!(bytes.first(), Some(b'>' | b'<')) {
        if trimmed.contains(['>', '<', ' ', '\t']) {
            return Err(CoreError::Codec(format!(
                "invalid GAF/W walk path {path:?}"
            )));
        }
        let node_id = graph
            .resolve_node_id(trimmed)
            .unwrap_or_else(|| hash_verbatim_node_id(trimmed));
        return Ok(vec![OrientedNodeStep {
            node_id,
            reverse: false,
        }]);
    }

    let mut steps = Vec::new();
    let mut idx = 0_usize;
    while idx < bytes.len() {
        let reverse = match bytes.get(idx) {
            Some(b'>') => false,
            Some(b'<') => true,
            _ => {
                return Err(CoreError::Codec(format!(
                    "invalid GAF/W walk token at offset {idx} in {path:?}"
                )));
            }
        };
        let start = idx.saturating_add(1);
        let mut end = start;
        while let Some(&b) = bytes.get(end) {
            if b == b'>' || b == b'<' {
                break;
            }
            end = end.saturating_add(1);
        }
        let seg_name = trimmed.get(start..end).unwrap_or_default();
        if seg_name.is_empty() {
            return Err(CoreError::Codec(format!(
                "empty segment name in walk {path:?}"
            )));
        }
        let node_id = graph
            .resolve_node_id(seg_name)
            .unwrap_or_else(|| hash_verbatim_node_id(seg_name));
        steps.push(OrientedNodeStep { node_id, reverse });
        idx = end;
    }
    if steps.is_empty() {
        return Err(CoreError::Codec("empty GAF/W walk path".to_owned()));
    }
    Ok(steps)
}

/// Parses one tab-separated `GAF` alignment line against an immutable [`RgfaGraph`].
///
/// # Errors
/// Returns [`CoreError::Codec`] on missing columns or invalid integer/`cg:Z:` fields.
pub fn parse_gaf_line(line: &str, graph: &RgfaGraph) -> Result<GafWalkRecord, CoreError> {
    let cols: Vec<&str> = line.trim_end_matches(['\r', '\n']).split('\t').collect();
    if cols.len() < 12 {
        return Err(CoreError::Codec(format!(
            "GAF line has {} columns, expected >= 12",
            cols.len()
        )));
    }
    let query_name = cols.first().copied().unwrap_or_default().to_owned();
    let query_len = parse_col_u32(&cols, 1, "query_len")?;
    let query_start = parse_col_u32(&cols, 2, "query_start")?;
    let query_end = parse_col_u32(&cols, 3, "query_end")?;
    if query_start > query_end {
        return Err(CoreError::InvalidInterval {
            start: query_start,
            end: query_end,
        });
    }
    let reverse = parse_orient_sign(cols.get(4).copied().unwrap_or("+"))?;
    let path_str = cols.get(5).copied().unwrap_or_default();
    let steps = parse_gaf_path(path_str, graph)?;
    let path_len = parse_col_u32(&cols, 6, "path_len")?;
    let path_start = parse_col_u32(&cols, 7, "path_start")?;
    let path_end = parse_col_u32(&cols, 8, "path_end")?;
    if path_start > path_end {
        return Err(CoreError::InvalidInterval {
            start: path_start,
            end: path_end,
        });
    }
    let mapq_u32 = parse_col_u32(&cols, 11, "mapq")?;
    let mapq = u8::try_from(mapq_u32.min(u32::from(u8::MAX))).unwrap_or(u8::MAX);

    let mut cigar = Vec::new();
    let mut novel_seq_tag = None;
    for &tag in cols.iter().skip(12) {
        if tag.starts_with("cg:Z:") {
            cigar = parse_cg_cigar(tag)?;
        } else if let Some(seq) = tag.strip_prefix("NV:Z:") {
            novel_seq_tag = Some(seq.as_bytes().to_ascii_uppercase());
        }
    }
    Ok(GafWalkRecord {
        query_name,
        query_len,
        query_start,
        query_end,
        reverse,
        steps,
        path_len,
        path_start,
        path_end,
        mapq,
        cigar,
        novel_seq_tag,
    })
}

/// Builds a content-addressed [`AllelePayload::NovelAssemblySeq`] capsule record using the GA4GH
/// VRS `sha512t24u` digest — never splitting or mutating any graph node.
///
/// # Errors
/// Returns [`CoreError::InvalidAllele`] if `novel_sequence` is empty or
/// [`CoreError::IntegerOverflow`] if its length exceeds `u32::MAX`.
pub fn novel_assembly_record(
    coord_system: CoordSystemDigest,
    anchor: LocusAnchor,
    novel_sequence: &[u8],
    gt: GenotypeCall,
    gq: u8,
    dp: u32,
    record_id: Option<String>,
) -> Result<CapsuleVariantRecord, CoreError> {
    if novel_sequence.is_empty() {
        return Err(CoreError::InvalidAllele(
            "novel assembly sequence cannot be empty".to_owned(),
        ));
    }
    let normalized: Vec<u8> = novel_sequence.iter().map(u8::to_ascii_uppercase).collect();
    let length_bp = u32::try_from(normalized.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "novel assembly sequence length (u32)",
    })?;
    let seq_vrs_digest = sha512t24u(&normalized);
    let preview_len = normalized.len().min(NOVEL_PREVIEW_MAX_BP);
    let inline_preview = normalized.get(..preview_len).unwrap_or_default().to_vec();
    let payload = AllelePayload::NovelAssemblySeq {
        seq_vrs_digest,
        length_bp,
        inline_preview,
    };
    let allele_uid = AlleleUid::compute(coord_system, &anchor, &payload);
    let mut flags = AlleleFlags::IS_NOVEL_SEQ;
    if length_bp >= NOVEL_SV_MIN_BP {
        flags |= AlleleFlags::IS_SV;
    }
    Ok(CapsuleVariantRecord {
        allele_uid,
        anchor,
        payload,
        flags,
        partition: PartitionKind::GermlineDiploid,
        gt,
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq,
        dp,
        alt_depth: None,
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id,
        qual: None,
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: warptile_core::MissingQuality::empty(),
        ext_tags: Vec::new(),
    })
}

/// Streams `GAF` walk alignments from a [`BufRead`] reader and projects any novel *de novo*
/// inserted sequences (`cg:Z:` `I` ops + `query_sequences`, reverse-complementing `-`-strand
/// queries, or explicit `NV:Z:` tags) against an immutable `&RgfaGraph`.
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::Storage`], or [`CoreError::InvalidAllele`] on
/// malformed or oversized `GAF` lines.
pub fn ingest_gaf_reader<R: BufRead>(
    graph: &RgfaGraph,
    mut reader: R,
    query_sequences: &BTreeMap<String, Vec<u8>>,
) -> Result<Vec<CapsuleVariantRecord>, CoreError> {
    let mut records = Vec::new();
    let mut line_buf = String::new();
    while read_bounded_line(&mut reader, &mut line_buf, MAX_RGFA_LINE_BYTES, "GAF")? > 0 {
        let trimmed = line_buf.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let gaf = parse_gaf_line(trimmed, graph)?;
        let walk_anchor = anchor_from_steps(&gaf.steps);
        let gq = gaf.mapq.max(1);
        records.push(graph.walk_to_record(
            walk_anchor.clone(),
            gaf.steps.clone(),
            GenotypeCall::haploid(Some(1)),
            gq,
            1,
            Some(gaf.query_name.clone()),
        ));

        if let Some(novel) = &gaf.novel_seq_tag {
            records.push(novel_assembly_record(
                graph.coord_system,
                walk_anchor.clone(),
                novel,
                GenotypeCall::haploid(Some(1)),
                gq,
                1,
                Some(gaf.query_name.clone()),
            )?);
        }

        if let Some(query_seq) = query_sequences.get(&gaf.query_name) {
            append_cigar_novel_insertions(graph, &gaf, &walk_anchor, gq, query_seq, &mut records)?;
        }
    }
    Ok(records)
}

/// Ingests `GAF` walk alignments from a string slice against an immutable `&RgfaGraph`.
///
/// # Errors
/// Propagates [`ingest_gaf_reader`] errors.
pub fn ingest_gaf_walks(
    graph: &RgfaGraph,
    gaf_text: &str,
    query_sequences: &BTreeMap<String, Vec<u8>>,
) -> Result<Vec<CapsuleVariantRecord>, CoreError> {
    ingest_gaf_reader(graph, Cursor::new(gaf_text.as_bytes()), query_sequences)
}

fn append_cigar_novel_insertions(
    graph: &RgfaGraph,
    gaf: &GafWalkRecord,
    default_anchor: &LocusAnchor,
    gq: u8,
    query_seq: &[u8],
    records: &mut Vec<CapsuleVariantRecord>,
) -> Result<(), CoreError> {
    if gaf.cigar.is_empty() {
        return Ok(());
    }
    let oriented_query = orient_gaf_query_slice(gaf, query_seq)?;
    let step_boundaries = compute_step_boundaries(graph, &gaf.steps);
    let mut q_cursor: usize = 0;
    let mut t_cursor: u64 = u64::from(gaf.path_start);

    for &op in &gaf.cigar {
        match op {
            CigarOp::Ins(len) => {
                let span = usize::try_from(len).unwrap_or(0);
                let end = q_cursor.saturating_add(span);
                let ins_bases = oriented_query.get(q_cursor..end).ok_or_else(|| {
                    CoreError::Codec(format!(
                        "GAF CIGAR insertion [{}..{}) exceeds oriented query length {}",
                        q_cursor,
                        end,
                        oriented_query.len()
                    ))
                })?;
                if !ins_bases.is_empty() {
                    let ins_anchor = step_boundaries
                        .as_deref()
                        .and_then(|bounds| anchor_at_path_offset(&gaf.steps, bounds, t_cursor))
                        .unwrap_or_else(|| default_anchor.clone());
                    records.push(novel_assembly_record(
                        graph.coord_system,
                        ins_anchor,
                        ins_bases,
                        GenotypeCall::haploid(Some(1)),
                        gq,
                        1,
                        Some(gaf.query_name.clone()),
                    )?);
                }
                q_cursor = end;
            }
            other => {
                q_cursor = q_cursor.saturating_add(usize::try_from(other.query_len()).unwrap_or(0));
                t_cursor = t_cursor.saturating_add(u64::from(other.target_len()));
            }
        }
    }
    Ok(())
}

/// Orients the query sequence to the forward direction of the GAF path, reverse-complementing
/// `-`-strand alignments before `cg:Z:` projection so VRS digests match the biological graph allele.
fn orient_gaf_query_slice(gaf: &GafWalkRecord, query_seq: &[u8]) -> Result<Vec<u8>, CoreError> {
    let cigar_q_len: usize = gaf
        .cigar
        .iter()
        .map(|op| usize::try_from(op.query_len()).unwrap_or(0))
        .fold(0_usize, usize::saturating_add);
    let qs = usize::try_from(gaf.query_start).unwrap_or(0);
    let qe = usize::try_from(gaf.query_end).unwrap_or(0);
    let aligned_span = qe.saturating_sub(qs);
    let has_soft_clips = gaf
        .cigar
        .iter()
        .any(|op| matches!(op, CigarOp::SoftClip(_)));

    // Support both PAF/GAF conventions:
    // 1. `cigar_q_len` spans `[query_start..query_end)` (soft clips included inside `[qs..qe)` or absent).
    // 2. SAM-style soft clips outside `[query_start..query_end)` where `cigar_q_len == query_seq.len()`.
    let raw_slice =
        if has_soft_clips && cigar_q_len > aligned_span && cigar_q_len == query_seq.len() {
            query_seq
        } else if qe <= query_seq.len() && qs <= qe {
            query_seq.get(qs..qe).unwrap_or(query_seq)
        } else {
            return Err(CoreError::InvalidInterval {
                start: gaf.query_start,
                end: gaf.query_end,
            });
        };

    Ok(if gaf.reverse {
        reverse_complement(raw_slice)
    } else {
        raw_slice.to_ascii_uppercase()
    })
}

fn compute_step_boundaries(
    graph: &RgfaGraph,
    steps: &[OrientedNodeStep],
) -> Option<Vec<(u64, u64)>> {
    let mut bounds = Vec::with_capacity(steps.len());
    let mut acc = 0_u64;
    for step in steps {
        let seg = graph.segments.get(&step.node_id)?;
        if seg.sequence.is_empty() || seg.sequence == b"*" {
            return None;
        }
        let len = u64::try_from(seg.sequence.len()).ok()?;
        let next = acc.saturating_add(len);
        bounds.push((acc, next));
        acc = next;
    }
    Some(bounds)
}

fn anchor_at_path_offset(
    steps: &[OrientedNodeStep],
    bounds: &[(u64, u64)],
    t_offset: u64,
) -> Option<LocusAnchor> {
    for (idx, &(start, end)) in bounds.iter().enumerate() {
        if t_offset == end
            && let (Some(&left), Some(&right)) = (steps.get(idx), steps.get(idx.saturating_add(1)))
        {
            return Some(LocusAnchor::GraphSnarl {
                start_node_id: left.node_id,
                start_orient_rev: left.reverse,
                end_node_id: right.node_id,
                end_orient_rev: right.reverse,
            });
        }
        if t_offset >= start
            && t_offset < end
            && let Some(&cur) = steps.get(idx)
        {
            let right = steps.get(idx.saturating_add(1)).copied().unwrap_or(cur);
            return Some(LocusAnchor::GraphSnarl {
                start_node_id: cur.node_id,
                start_orient_rev: cur.reverse,
                end_node_id: right.node_id,
                end_orient_rev: right.reverse,
            });
        }
    }
    None
}

fn parse_col_u32(cols: &[&str], idx: usize, name: &str) -> Result<u32, CoreError> {
    cols.get(idx)
        .copied()
        .ok_or_else(|| CoreError::Codec(format!("GAF missing column {name}")))?
        .parse::<u32>()
        .map_err(|e| CoreError::Codec(format!("GAF invalid {name}: {e}")))
}
