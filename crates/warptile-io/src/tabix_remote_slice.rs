//! Remote `.tbi`/`.csi` index resolution, header-only remote probing, and bounded streaming BGZF
//! chunk extraction for [`crate::tabix_remote`] (#34).

use std::io::{self, BufRead as _, Cursor, Read as _};
use std::ops::Range;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use noodles::{bgzf, csi, tabix};
use warptile_core::CoreError;

use super::{RemoteByteRangeSource, RemoteSliceStats};
use crate::vcf_ingest::IngestRegion;
use crate::vcf_ingest::source::BGZF_EOF;

/// Maximum compressed gap between adjacent BGZF chunks that will be coalesced into one Range GET.
const COALESCE_GAP_BYTES: u64 = 32 * 1024;
/// Maximum size of a single coalesced compressed range read (`4 MiB`), bounding streaming RAM.
const MAX_COALESCED_RANGE_BYTES: u64 = 4 * 1024 * 1024;
/// Upper bound of a single BGZF compressed block (`64 KiB`).
const MAX_BGZF_BLOCK_BYTES: u64 = 65_536;
/// Initial header probe size (`64 KiB`), growing up to `MAX_REMOTE_HEADER_BYTES`.
const HEADER_STEP_BYTES: u64 = 64 * 1024;
const MAX_REMOTE_HEADER_BYTES: u64 = 16 * 1024 * 1024;

type ParsedRemoteHeader = (bool, Vec<u8>, Vec<String>);
type VirtualChunk = (bgzf::VirtualPosition, bgzf::VirtualPosition);
type CoalescedChunkGroup = (Range<u64>, Vec<VirtualChunk>);

/// Shared atomic I/O counters updated as bounded remote BGZF ranges are streamed.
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
        self.bytes_fetched.fetch_add(
            u64::try_from(data.len()).unwrap_or(u64::MAX),
            Ordering::Relaxed,
        );
        Ok(data)
    }

    fn fetch_sibling(&self, suffix: &str) -> Result<Option<Vec<u8>>, CoreError> {
        let res = self.inner.fetch_sibling(suffix)?;
        self.range_requests.fetch_add(1, Ordering::Relaxed);
        if let Some(bytes) = &res {
            self.bytes_fetched.fetch_add(
                u64::try_from(bytes.len()).unwrap_or(u64::MAX),
                Ordering::Relaxed,
            );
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

/// Bounded streaming BGZF body reader over coalesced remote byte ranges.
///
/// Fetches **one** bounded compressed group (`<= 4 MiB` compressed) at a time on demand inside
/// [`std::io::Read::read`] and streams decompressed bytes directly without buffering the whole
/// region in RAM. Fails closed if any BGZF stream ends before its chunk's `end` virtual position.
pub struct RemoteBgzfBodyStream {
    counter: Arc<CountingSource>,
    total_file_bytes: u64,
    groups: std::vec::IntoIter<CoalescedChunkGroup>,
    active: Option<ActiveGroup>,
}

struct ActiveGroup {
    base_off: u64,
    chunks: std::vec::IntoIter<VirtualChunk>,
    reader: bgzf::io::Reader<Cursor<Vec<u8>>>,
    current_end: Option<bgzf::VirtualPosition>,
}

impl RemoteBgzfBodyStream {
    fn empty(counter: Arc<CountingSource>, total_file_bytes: u64) -> Self {
        Self {
            counter,
            total_file_bytes,
            groups: Vec::new().into_iter(),
            active: None,
        }
    }

    /// Snapshot of remote I/O statistics accumulated so far.
    #[must_use]
    pub fn stats(&self) -> RemoteSliceStats {
        self.counter.stats(self.total_file_bytes)
    }

    fn load_next_group(&mut self) -> io::Result<bool> {
        let Some((byte_range, group_chunks)) = self.groups.next() else {
            self.active = None;
            return Ok(false);
        };
        let compressed = self
            .counter
            .fetch_range(byte_range.clone(), true)
            .map_err(|e| io::Error::other(e.to_string()))?;
        let mut active = ActiveGroup {
            base_off: byte_range.start,
            chunks: group_chunks.into_iter(),
            reader: bgzf::io::Reader::new(Cursor::new(compressed)),
            current_end: None,
        };
        if !advance_active_chunk(&mut active)? {
            self.active = None;
            return self.load_next_group();
        }
        self.active = Some(active);
        Ok(true)
    }
}

fn advance_active_chunk(active: &mut ActiveGroup) -> io::Result<bool> {
    use noodles::bgzf::io::Seek as _;
    let Some((start, end)) = active.chunks.next() else {
        active.current_end = None;
        return Ok(false);
    };
    let rel_start = start
        .compressed()
        .checked_sub(active.base_off)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "remote BGZF chunk start precedes fetched range",
            )
        })?;
    let rel_end = end
        .compressed()
        .checked_sub(active.base_off)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "remote BGZF chunk end precedes fetched range",
            )
        })?;
    let rel_start_vpos = bgzf::VirtualPosition::try_from((rel_start, start.uncompressed()))
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("start vpos: {e}")))?;
    let rel_end_vpos = bgzf::VirtualPosition::try_from((rel_end, end.uncompressed()))
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("end vpos: {e}")))?;
    active
        .reader
        .seek_to_virtual_position(rel_start_vpos)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("seek BGZF chunk: {e}")))?;
    active.current_end = Some(rel_end_vpos);
    Ok(true)
}

impl io::Read for RemoteBgzfBodyStream {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        loop {
            if self.active.is_none() && !self.load_next_group()? {
                return Ok(0);
            }
            let Some(active) = self.active.as_mut() else {
                return Ok(0);
            };
            let Some(rel_end_vpos) = active.current_end else {
                if !advance_active_chunk(active)? {
                    self.active = None;
                }
                continue;
            };
            if active.reader.virtual_position() >= rel_end_vpos {
                if !advance_active_chunk(active)? {
                    self.active = None;
                }
                continue;
            }
            let avail_len = active.reader.fill_buf()?.len();
            if avail_len == 0 {
                if active.reader.virtual_position() < rel_end_vpos {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated remote BGZF stream ended before indexed chunk end",
                    ));
                }
                if !advance_active_chunk(active)? {
                    self.active = None;
                }
                continue;
            }
            let after_fill = active.reader.virtual_position();
            if after_fill >= rel_end_vpos {
                if !advance_active_chunk(active)? {
                    self.active = None;
                }
                continue;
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
            let take = avail_len.min(max_in_chunk).min(buf.len());
            if take == 0 {
                if !advance_active_chunk(active)? {
                    self.active = None;
                }
                continue;
            }
            let avail = active.reader.fill_buf()?;
            if let (Some(src), Some(dst)) = (avail.get(..take), buf.get_mut(..take)) {
                dst.copy_from_slice(src);
            }
            active.reader.consume(take);
            return Ok(take);
        }
    }
}

/// Opened streaming remote BGZF handle: decompressed header + bounded streaming body reader.
pub struct RemoteBgzfStream {
    /// `true` if the remote stream is BCF; `false` if VCF.
    pub is_bcf: bool,
    /// Uncompressed VCF text header or BCF binary header bytes.
    pub header_bytes: Vec<u8>,
    /// Streaming body yielding only decompressed records inside indexed chunks.
    pub body: RemoteBgzfBodyStream,
}

/// Decompressed VCF/BCF stream assembled from remote `.tbi`/`.csi` byte-range slicing.
#[derive(Debug)]
pub struct RemoteSlicedBgzf {
    /// `true` if the remote stream is BCF; `false` if VCF.
    pub is_bcf: bool,
    /// Uncompressed VCF text header or BCF binary header bytes.
    pub header_bytes: Vec<u8>,
    /// Uncompressed body bytes spanning only the indexed BGZF chunks overlapping `regions`.
    pub body_bytes: Vec<u8>,
    /// I/O observability counters.
    pub stats: RemoteSliceStats,
}

/// Fetches ONLY the trailing 28-byte `BGZF_EOF` check and the leading VCF/BCF header blocks from
/// a remote source (no index, no body ranges, no `--region` required; used by header inspection).
///
/// # Errors
/// Returns [`CoreError::Storage`], [`CoreError::NotFound`], or [`CoreError::Codec`] on truncated
/// BGZF or malformed headers.
pub fn fetch_remote_bgzf_header(
    source: Arc<dyn RemoteByteRangeSource>,
) -> Result<(bool, Vec<u8>, Vec<String>), CoreError> {
    let total_len = source.content_len()?;
    if total_len < 28 {
        return Err(CoreError::Codec(format!(
            "remote BGZF {} is truncated ({total_len} bytes < 28-byte EOF marker)",
            source.label()
        )));
    }
    let counter = CountingSource::new(source);
    let eof_probe = counter.fetch_range((total_len - 28)..total_len, false)?;
    if eof_probe.as_slice() != BGZF_EOF {
        return Err(CoreError::Codec(format!(
            "remote BGZF {} is truncated: missing the 28-byte BGZF end-of-file block",
            counter.inner.label()
        )));
    }
    let mut header_compressed = Vec::new();
    read_remote_header(&counter, total_len, &mut header_compressed)
}

/// Opens a remote BGZF VCF/BCF stream sliced to `regions` using its sibling `.tbi` (or `.csi`)
/// index, streaming body chunks through bounded (`<= 4 MiB`) compressed byte-range reads.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if neither `.tbi` nor `.csi` exists, [`CoreError::Codec`] on
/// truncated BGZF/index errors, or [`CoreError::Storage`] on remote I/O errors.
pub fn open_remote_indexed_bgzf(
    source: Arc<dyn RemoteByteRangeSource>,
    regions: &[IngestRegion],
    header_contigs: &[String],
) -> Result<RemoteBgzfStream, CoreError> {
    let total_len = source.content_len()?;
    if total_len < 28 {
        return Err(CoreError::Codec(format!(
            "remote BGZF {} is truncated ({total_len} bytes < 28-byte EOF marker)",
            source.label()
        )));
    }
    let counter = Arc::new(CountingSource::new(source));

    // 1. Fail closed on truncated remote BGZF files by verifying trailing 28-byte BGZF_EOF block.
    let eof_probe = counter.fetch_range((total_len - 28)..total_len, false)?;
    if eof_probe.as_slice() != BGZF_EOF {
        return Err(CoreError::Codec(format!(
            "remote BGZF {} is truncated: missing the 28-byte BGZF end-of-file block",
            counter.inner.label()
        )));
    }

    // 2. Fetch leading BGZF blocks incrementally until the complete VCF/BCF header is decoded.
    let mut header_compressed = Vec::new();
    let (is_bcf, header_bytes, parsed_contigs) =
        read_remote_header(&counter, total_len, &mut header_compressed)?;
    let contigs = if header_contigs.is_empty() {
        parsed_contigs
    } else {
        header_contigs.to_vec()
    };

    // 3. Fetch sibling .tbi (or fallback .csi) and compute overlapping BGZF virtual chunks.
    let chunks = fetch_and_query_remote_index(&counter, regions, &contigs)?;
    if chunks.is_empty() {
        return Ok(RemoteBgzfStream {
            is_bcf,
            header_bytes,
            body: RemoteBgzfBodyStream::empty(counter, total_len),
        });
    }

    // 4. Plan bounded coalesced compressed BGZF byte spans (streamed lazily on Read).
    let merged = merge_virtual_chunks(chunks);
    let groups = build_coalesced_groups(total_len, &merged);
    Ok(RemoteBgzfStream {
        is_bcf,
        header_bytes,
        body: RemoteBgzfBodyStream {
            counter,
            total_file_bytes: total_len,
            groups: groups.into_iter(),
            active: None,
        },
    })
}

/// Convenience helper collecting [`open_remote_indexed_bgzf`] into memory along with
/// [`RemoteSliceStats`] (used by tests and small region slices).
///
/// # Errors
/// Propagates [`open_remote_indexed_bgzf`] and streaming decompression errors.
pub fn slice_remote_indexed_bgzf(
    source: Arc<dyn RemoteByteRangeSource>,
    regions: &[IngestRegion],
    header_contigs: &[String],
) -> Result<RemoteSlicedBgzf, CoreError> {
    let mut stream = open_remote_indexed_bgzf(source, regions, header_contigs)?;
    let mut body_bytes = Vec::new();
    stream
        .body
        .read_to_end(&mut body_bytes)
        .map_err(|e| CoreError::Codec(format!("stream remote BGZF body: {e}")))?;
    let stats = stream.body.stats();
    Ok(RemoteSlicedBgzf {
        is_bcf: stream.is_bcf,
        header_bytes: stream.header_bytes,
        body_bytes,
        stats,
    })
}

fn read_remote_header(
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

fn fetch_and_query_remote_index(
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

fn merge_virtual_chunks(mut chunks: Vec<VirtualChunk>) -> Vec<VirtualChunk> {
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

fn build_coalesced_groups(total_len: u64, chunks: &[VirtualChunk]) -> Vec<CoalescedChunkGroup> {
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
                if c_start <= prev_range.end.saturating_add(COALESCE_GAP_BYTES)
                    && c_end.max(prev_range.end).saturating_sub(prev_range.start)
                        <= MAX_COALESCED_RANGE_BYTES =>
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
