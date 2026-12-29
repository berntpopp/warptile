//! Remote `.tbi`/`.csi` header probing, binning-index query, and BGZF chunk coalescing helpers
//! for [`super`] (#34).

use std::io::{Cursor, Read as _};

use noodles::{bgzf, csi, tabix};
use warptile_core::CoreError;

use super::{
    COALESCE_GAP_BYTES, CoalescedChunkGroup, CountingSource, HEADER_STEP_BYTES,
    MAX_BGZF_BLOCK_BYTES, MAX_REMOTE_HEADER_BYTES, ParsedRemoteHeader, VirtualChunk,
};
use crate::vcf_ingest::IngestRegion;

pub(super) fn read_remote_header(
    counter: &CountingSource,
    total_len: u64,
    compressed: &mut Vec<u8>,
) -> Result<ParsedRemoteHeader, CoreError> {
    let mut fetched_end = u64::try_from(compressed.len()).unwrap_or(u64::MAX);
    loop {
        if let Some(parsed) = try_parse_header_from_bgzf_prefix(compressed)? {
            return Ok(parsed);
        }
        if fetched_end >= total_len || fetched_end >= MAX_REMOTE_HEADER_BYTES {
            return Err(CoreError::Codec(format!(
                "remote VCF/BCF header in {} exceeds limit or is incomplete",
                counter.inner.label()
            )));
        }
        let next_end = fetched_end
            .saturating_add(HEADER_STEP_BYTES)
            .min(total_len)
            .min(MAX_REMOTE_HEADER_BYTES);
        let more = counter.fetch_range(fetched_end..next_end, false)?;
        let expected = next_end.saturating_sub(fetched_end);
        let got = u64::try_from(more.len()).unwrap_or(u64::MAX);
        if got != expected || more.is_empty() {
            return Err(CoreError::Codec(format!(
                "short range read while reading header of {}: expected {expected}, got {got}",
                counter.inner.label()
            )));
        }
        compressed.extend_from_slice(&more);
        fetched_end = fetched_end.saturating_add(got);
    }
}

fn try_parse_header_from_bgzf_prefix(
    compressed: &[u8],
) -> Result<Option<ParsedRemoteHeader>, CoreError> {
    let complete_end = complete_bgzf_prefix_len(compressed);
    if complete_end == 0 {
        return Ok(None);
    }
    let slice = compressed.get(..complete_end).unwrap_or_default();
    let mut reader = bgzf::io::Reader::new(Cursor::new(slice));
    let mut decompressed = Vec::new();
    let _ = reader.read_to_end(&mut decompressed);
    if decompressed.len() < 9 {
        return Ok(None);
    }
    if decompressed.starts_with(b"BCF") {
        let len_bytes: [u8; 4] = decompressed
            .get(5..9)
            .and_then(|s| s.try_into().ok())
            .ok_or_else(|| CoreError::Codec("truncated BCF header length".to_owned()))?;
        let text_len = usize::try_from(u32::from_le_bytes(len_bytes)).unwrap_or(usize::MAX);
        let need = 9_usize.saturating_add(text_len);
        if decompressed.len() < need {
            return Ok(None);
        }
        let header_bytes = decompressed.get(..need).unwrap_or_default().to_vec();
        let raw_hdr = decompressed.get(9..need).unwrap_or_default();
        let trimmed_hdr = raw_hdr
            .iter()
            .rposition(|&b| b != 0)
            .map_or(&[][..], |last| raw_hdr.get(..=last).unwrap_or_default());
        let text = std::str::from_utf8(trimmed_hdr)
            .map_err(|e| CoreError::Codec(format!("invalid BCF header UTF-8: {e}")))?;
        let contigs = extract_header_contigs(text);
        return Ok(Some((true, header_bytes, contigs)));
    }
    if let Some(chrom_pos) = find_subslice(&decompressed, b"#CHROM\t")
        && let Some(rel_nl) = decompressed
            .get(chrom_pos..)
            .and_then(|s| s.iter().position(|&b| b == b'\n'))
    {
        let end = chrom_pos + rel_nl + 1;
        let header_bytes = decompressed.get(..end).unwrap_or_default().to_vec();
        let text = std::str::from_utf8(&header_bytes)
            .map_err(|e| CoreError::Codec(format!("invalid VCF header UTF-8: {e}")))?;
        let contigs = extract_header_contigs(text);
        return Ok(Some((false, header_bytes, contigs)));
    }
    Ok(None)
}

fn extract_header_contigs(header_text: &str) -> Vec<String> {
    let mut out = Vec::new();
    for line in header_text.lines() {
        if let Some(rest) = line.strip_prefix("##contig=<") {
            let inner = rest.trim_end_matches('>');
            for field in inner.split(',') {
                if let Some(id) = field.strip_prefix("ID=") {
                    out.push(id.to_owned());
                    break;
                }
            }
        }
    }
    out
}

fn complete_bgzf_prefix_len(buf: &[u8]) -> usize {
    let mut off = 0_usize;
    while let Some(bsize_bytes) = buf
        .get(off + 16..off + 18)
        .and_then(|s| <[u8; 2]>::try_from(s).ok())
    {
        let block_len = usize::from(u16::from_le_bytes(bsize_bytes)).saturating_add(1);
        if block_len < 18 || off.saturating_add(block_len) > buf.len() {
            break;
        }
        off = off.saturating_add(block_len);
    }
    off
}

fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || needle.len() > haystack.len() {
        return None;
    }
    haystack.windows(needle.len()).position(|w| w == needle)
}

pub(super) fn fetch_and_query_remote_index(
    counter: &CountingSource,
    regions: &[IngestRegion],
    header_contigs: &[String],
) -> Result<Vec<VirtualChunk>, CoreError> {
    if let Some(tbi_bytes) = counter.fetch_sibling(".tbi")? {
        let mut reader = tabix::io::Reader::new(Cursor::new(tbi_bytes));
        let index = reader
            .read_index()
            .map_err(|e| CoreError::Codec(format!("parse remote .tbi: {e}")))?;
        return query_binning_index(&index, regions, header_contigs);
    }
    if let Some(csi_bytes) = counter.fetch_sibling(".csi")? {
        let mut reader = csi::io::Reader::new(Cursor::new(csi_bytes));
        let index = reader
            .read_index()
            .map_err(|e| CoreError::Codec(format!("parse remote .csi: {e}")))?;
        return query_binning_index(&index, regions, header_contigs);
    }
    Err(CoreError::NotFound(format!(
        "no companion .tbi or .csi index found for remote source {}",
        counter.inner.label()
    )))
}

fn query_binning_index<I: csi::BinningIndex>(
    index: &I,
    regions: &[IngestRegion],
    header_contigs: &[String],
) -> Result<Vec<VirtualChunk>, CoreError> {
    use noodles::core::Position;

    let names: Vec<String> = if let Some(header) = index.header() {
        header
            .reference_sequence_names()
            .iter()
            .map(|s| String::from_utf8_lossy(s.as_ref()).into_owned())
            .collect()
    } else {
        header_contigs.to_vec()
    };
    let mut out = Vec::new();
    for r in regions {
        let Some(ref_id) = names.iter().position(|n| r.matches_contig(n)) else {
            continue;
        };
        let start_1 = usize::try_from(r.start_0based.saturating_add(1)).unwrap_or(1);
        let Some(start_pos) = Position::new(start_1) else {
            continue;
        };
        let chunks = if r.end_0based_excl == u32::MAX {
            index
                .query(ref_id, (start_pos..).into())
                .map_err(|e| CoreError::Codec(format!("remote index query: {e}")))?
        } else {
            let end_1 = usize::try_from(r.end_0based_excl).unwrap_or(usize::MAX);
            let Some(end_pos) = Position::new(end_1) else {
                continue;
            };
            index
                .query(ref_id, (start_pos..=end_pos).into())
                .map_err(|e| CoreError::Codec(format!("remote index query: {e}")))?
        };
        for c in chunks {
            out.push((c.start(), c.end()));
        }
    }
    Ok(out)
}

pub(super) fn merge_virtual_chunks(mut chunks: Vec<VirtualChunk>) -> Vec<VirtualChunk> {
    chunks.sort_unstable_by_key(|&(s, e)| (u64::from(s), u64::from(e)));
    let mut merged: Vec<VirtualChunk> = Vec::new();
    for (start, end) in chunks {
        match merged.last_mut() {
            Some((_, prev_end)) if start <= *prev_end => {
                if end > *prev_end {
                    *prev_end = end;
                }
            }
            _ => merged.push((start, end)),
        }
    }
    merged
}

pub(super) fn build_coalesced_groups(
    total_len: u64,
    chunks: &[VirtualChunk],
) -> Vec<CoalescedChunkGroup> {
    let mut groups: Vec<CoalescedChunkGroup> = Vec::new();
    for &(start, end) in chunks {
        let c_start = start.compressed();
        let c_end = if end.uncompressed() == 0 {
            end.compressed().min(total_len)
        } else {
            end.compressed()
                .saturating_add(MAX_BGZF_BLOCK_BYTES)
                .min(total_len)
        };
        match groups.last_mut() {
            Some((prev_range, prev_chunks))
                if c_start <= prev_range.end.saturating_add(COALESCE_GAP_BYTES) =>
            {
                if c_end > prev_range.end {
                    prev_range.end = c_end;
                }
                prev_chunks.push((start, end));
            }
            _ => groups.push((c_start..c_end, vec![(start, end)])),
        }
    }
    groups
}
