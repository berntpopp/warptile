//! Remote `.tbi`/`.csi` indexed BGZF header, EOF verification, and coalesced virtual-chunk slicing.

use std::io::{BufRead as _, Cursor, Read};
use std::ops::Range;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use noodles::bgzf;
use noodles::csi;
use noodles::tabix;
use warptile_core::CoreError;

use super::{RemoteByteRangeSource, RemoteSliceStats};
use crate::vcf_ingest::region::IngestRegion;
use crate::vcf_ingest::source::{BGZF_EOF, GZIP, names_bgzf};

const COALESCE_GAP_BYTES: u64 = 64 * 1024;
const HEADER_STEP_BYTES: u64 = 64 * 1024;
const MAX_REMOTE_HEADER_BYTES: u64 = 32 * 1024 * 1024;
const MAX_BGZF_BLOCK_BYTES: u64 = 65_536;

type ParsedRemoteHeader = (bool, Vec<u8>, Vec<String>);
type VirtualChunk = (bgzf::VirtualPosition, bgzf::VirtualPosition);
type CoalescedChunkGroup = (Range<u64>, Vec<VirtualChunk>);

/// Counting wrapper around any [`RemoteByteRangeSource`].
struct CountingSource {
    inner: Arc<dyn RemoteByteRangeSource>,
    bytes_fetched: AtomicU64,
    range_requests: AtomicU64,
    chunk_ranges_fetched: AtomicU64,
}

impl CountingSource {
    fn new(inner: Arc<dyn RemoteByteRangeSource>) -> Self {
        Self {
            inner,
            bytes_fetched: AtomicU64::new(0),
            range_requests: AtomicU64::new(0),
            chunk_ranges_fetched: AtomicU64::new(0),
        }
    }

    fn fetch_range(&self, range: Range<u64>, is_chunk: bool) -> Result<Vec<u8>, CoreError> {
        let data = self.inner.fetch_range(range)?;
        self.range_requests.fetch_add(1, Ordering::Relaxed);
        if is_chunk {
            self.chunk_ranges_fetched.fetch_add(1, Ordering::Relaxed);
        }
        let n = u64::try_from(data.len()).unwrap_or(u64::MAX);
        self.bytes_fetched.fetch_add(n, Ordering::Relaxed);
        Ok(data)
    }

    fn fetch_sibling(&self, suffix: &str) -> Result<Option<Vec<u8>>, CoreError> {
        let res = self.inner.fetch_sibling(suffix)?;
        self.range_requests.fetch_add(1, Ordering::Relaxed);
        if let Some(ref data) = res {
            let n = u64::try_from(data.len()).unwrap_or(u64::MAX);
            self.bytes_fetched.fetch_add(n, Ordering::Relaxed);
        }
        Ok(res)
    }

    fn stats(&self, total_file_bytes: u64) -> RemoteSliceStats {
        RemoteSliceStats {
            total_file_bytes,
            bytes_fetched: self.bytes_fetched.load(Ordering::Relaxed),
            range_requests: self.range_requests.load(Ordering::Relaxed),
            chunk_ranges_fetched: self.chunk_ranges_fetched.load(Ordering::Relaxed),
        }
    }
}

/// Result of slicing a remote `.vcf.gz` / `.bcf` via its sibling `.tbi` or `.csi` index:
/// decompressed header bytes + decompressed body bytes covering ONLY the overlapping virtual chunks,
/// ready for `VariantSource` + `RegionClipper`, alongside exact transfer statistics.
#[derive(Debug, Clone)]
pub struct RemoteSlicedBgzf {
    /// `true` when the remote BGZF stream is `BCF`, `false` for `VCF`.
    pub is_bcf: bool,
    /// Uncompressed leading bytes containing the complete VCF or BCF header.
    pub header_bytes: Vec<u8>,
    /// Uncompressed record bytes extracted strictly from the index's virtual-position chunks.
    pub body_bytes: Vec<u8>,
    /// Exact network/object-store transfer statistics.
    pub stats: RemoteSliceStats,
}

/// Fetches ONLY the sibling `.tbi`/`.csi` index, header blocks, trailing `BGZF_EOF` check, and
/// coalesced compressed BGZF ranges overlapping `regions` from `source`.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if the file or both `.tbi`/`.csi` indexes are missing,
/// [`CoreError::Codec`] if the remote file is not valid non-truncated BGZF or index parsing fails,
/// or [`CoreError::Storage`] on network/object-store errors.
pub fn slice_remote_indexed_bgzf(
    source: Arc<dyn RemoteByteRangeSource>,
    regions: &[IngestRegion],
    header_contigs_fallback: &[String],
) -> Result<RemoteSlicedBgzf, CoreError> {
    let total_len = source.content_len()?;
    if total_len < 28 {
        return Err(CoreError::Codec(format!(
            "{} is too small to be a valid BGZF file ({total_len} bytes)",
            source.label()
        )));
    }
    let counter = CountingSource::new(source);

    // 1. Probe leading 64 KiB (header + BGZF magic check) and trailing 28-byte BGZF_EOF block.
    let head_end = total_len.min(HEADER_STEP_BYTES);
    let mut prefix_compressed = counter.fetch_range(0..head_end, false)?;
    if !prefix_compressed.starts_with(&GZIP) || !names_bgzf(&prefix_compressed) {
        return Err(CoreError::Codec(format!(
            "{} is not a BGZF-compressed VCF/BCF file",
            counter.inner.label()
        )));
    }
    let eof_bytes = counter.fetch_range(total_len.saturating_sub(28)..total_len, false)?;
    if eof_bytes != BGZF_EOF {
        return Err(CoreError::Codec(format!(
            "{} is truncated: the 28-byte BGZF end-of-file block is missing",
            counter.inner.label()
        )));
    }

    // 2. Decompress leading BGZF blocks incrementally until the full VCF or BCF header is parsed.
    let (is_bcf, header_bytes, parsed_header_contigs) =
        read_remote_header(&counter, total_len, &mut prefix_compressed)?;

    // 3. Fetch companion `.tbi` (preferred) or `.csi` index.
    let contigs = if parsed_header_contigs.is_empty() {
        header_contigs_fallback.to_vec()
    } else {
        parsed_header_contigs
    };
    let chunks = fetch_and_query_remote_index(&counter, regions, &contigs)?;
    if chunks.is_empty() {
        return Ok(RemoteSlicedBgzf {
            is_bcf,
            header_bytes,
            body_bytes: Vec::new(),
            stats: counter.stats(total_len),
        });
    }

    // 4. Coalesce compressed BGZF byte spans and fetch ONLY the overlapping compressed ranges.
    let merged = merge_virtual_chunks(chunks);
    let body_bytes = fetch_and_decompress_chunks(&counter, total_len, &merged)?;

    Ok(RemoteSlicedBgzf {
        is_bcf,
        header_bytes,
        body_bytes,
        stats: counter.stats(total_len),
    })
}

fn read_remote_header(
    counter: &CountingSource,
    total_len: u64,
    compressed: &mut Vec<u8>,
) -> Result<(bool, Vec<u8>, Vec<String>), CoreError> {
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
        if more.is_empty() {
            return Err(CoreError::Codec(format!(
                "unexpected EOF while reading header of {}",
                counter.inner.label()
            )));
        }
        compressed.extend_from_slice(&more);
        fetched_end = next_end;
    }
}

/// Decompresses all complete BGZF blocks in `compressed` and checks whether the full VCF or BCF
/// header is present.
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
    // Plain VCF text header ends at the `#CHROM\t...` line followed by `\n`.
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

fn fetch_and_query_remote_index(
    counter: &CountingSource,
    regions: &[IngestRegion],
    header_contigs: &[String],
) -> Result<Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)>, CoreError> {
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
) -> Result<Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)>, CoreError> {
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

fn merge_virtual_chunks(
    mut chunks: Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)>,
) -> Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)> {
    chunks.sort_unstable_by_key(|&(s, e)| (u64::from(s), u64::from(e)));
    let mut merged: Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)> = Vec::new();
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

/// Fetches coalesced compressed BGZF byte ranges and extracts exact uncompressed slices strictly
/// bounded by each chunk's `[start, end)` virtual position.
fn fetch_and_decompress_chunks(
    counter: &CountingSource,
    total_len: u64,
    chunks: &[VirtualChunk],
) -> Result<Vec<u8>, CoreError> {
    // Group chunks into coalesced compressed byte ranges (gap <= COALESCE_GAP_BYTES).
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

    let mut out = Vec::new();
    for (byte_range, group_chunks) in groups {
        let compressed = counter.fetch_range(byte_range.clone(), true)?;
        let base_off = byte_range.start;
        for (start, end) in group_chunks {
            extract_virtual_slice(&compressed, base_off, start, end, &mut out)?;
        }
    }
    Ok(out)
}

fn extract_virtual_slice(
    compressed: &[u8],
    base_off: u64,
    start: bgzf::VirtualPosition,
    end: bgzf::VirtualPosition,
    out: &mut Vec<u8>,
) -> Result<(), CoreError> {
    use noodles::bgzf::io::Seek as _;
    let rel_start = start.compressed().checked_sub(base_off).ok_or_else(|| {
        CoreError::Codec("remote BGZF chunk start precedes fetched range".to_owned())
    })?;
    let rel_end = end.compressed().checked_sub(base_off).ok_or_else(|| {
        CoreError::Codec("remote BGZF chunk end precedes fetched range".to_owned())
    })?;
    let rel_start_vpos = bgzf::VirtualPosition::try_from((rel_start, start.uncompressed()))
        .map_err(|e| CoreError::Codec(format!("relative start vpos: {e}")))?;
    let rel_end_vpos = bgzf::VirtualPosition::try_from((rel_end, end.uncompressed()))
        .map_err(|e| CoreError::Codec(format!("relative end vpos: {e}")))?;

    let mut reader = bgzf::io::Reader::new(Cursor::new(compressed));
    reader
        .seek_to_virtual_position(rel_start_vpos)
        .map_err(|e| CoreError::Codec(format!("seek remote BGZF chunk: {e}")))?;

    loop {
        let cur = reader.virtual_position();
        if cur >= rel_end_vpos {
            break;
        }
        let avail_len = reader
            .fill_buf()
            .map_err(|e| CoreError::Codec(format!("decompress remote BGZF chunk: {e}")))?
            .len();
        if avail_len == 0 {
            break;
        }
        let after_fill = reader.virtual_position();
        if after_fill >= rel_end_vpos {
            break;
        }
        let max_in_chunk = if after_fill.compressed() == rel_end_vpos.compressed() {
            usize::from(
                rel_end_vpos
                    .uncompressed()
                    .saturating_sub(after_fill.uncompressed()),
            )
        } else {
            avail_len
        };
        let take = avail_len.min(max_in_chunk);
        if take == 0 {
            break;
        }
        let avail = reader
            .fill_buf()
            .map_err(|e| CoreError::Codec(format!("read remote BGZF chunk: {e}")))?;
        if let Some(slice) = avail.get(..take) {
            out.extend_from_slice(slice);
        }
        reader.consume(take);
    }
    Ok(())
}
