//! Remote `.tbi`/`.csi` index resolution, header-only remote probing, and truly bounded streaming
//! BGZF chunk extraction for [`crate::tabix_remote`] (#34).
//!
//! Every compressed range fetch is strictly capped at `MAX_STREAM_FETCH_BYTES` (`4 MiB`), even
//! when a single indexed virtual chunk spans tens or hundreds of megabytes (`--region chr1`).

use std::io::{self, BufRead as _, Read as _};
use std::ops::Range;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use noodles::bgzf;
use warptile_core::CoreError;

#[path = "tabix_remote_index.rs"]
mod index;

use self::index::{
    build_coalesced_groups, fetch_and_query_remote_index, merge_virtual_chunks, read_remote_header,
};
use super::{RemoteByteRangeSource, RemoteSliceStats};
use crate::vcf_ingest::IngestRegion;
use crate::vcf_ingest::source::BGZF_EOF;

/// Maximum compressed gap between adjacent BGZF chunks that will be coalesced into one stream.
const COALESCE_GAP_BYTES: u64 = 32 * 1024;
/// Maximum bytes fetched in a single remote Range GET (`4 MiB`), bounding streaming RAM even for
/// single chunks spanning whole chromosomes.
const MAX_STREAM_FETCH_BYTES: u64 = 4 * 1024 * 1024;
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

/// Bounded streaming byte-range reader feeding compressed BGZF bytes into `noodles::bgzf::io::Reader`
/// in `<= MAX_STREAM_FETCH_BYTES` (`4 MiB`) increments, seamlessly carrying partial BGZF blocks
/// across HTTP/object-store Range GET boundaries.
struct RemoteRangeReader {
    counter: Arc<CountingSource>,
    next_off: u64,
    end_off: u64,
    buf: Vec<u8>,
    pos: usize,
}

impl RemoteRangeReader {
    fn new(counter: Arc<CountingSource>, range: Range<u64>) -> Self {
        Self {
            counter,
            next_off: range.start,
            end_off: range.end,
            buf: Vec::new(),
            pos: 0,
        }
    }
}

impl io::Read for RemoteRangeReader {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        if dst.is_empty() {
            return Ok(0);
        }
        if self.pos >= self.buf.len() {
            if self.next_off >= self.end_off {
                return Ok(0);
            }
            let fetch_end = self
                .next_off
                .saturating_add(MAX_STREAM_FETCH_BYTES)
                .min(self.end_off);
            let data = self
                .counter
                .fetch_range(self.next_off..fetch_end, true)
                .map_err(|e| io::Error::other(e.to_string()))?;
            let expected = usize::try_from(fetch_end.saturating_sub(self.next_off)).unwrap_or(0);
            if data.len() != expected {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!(
                        "short remote BGZF range read: expected {expected} bytes, got {}",
                        data.len()
                    ),
                ));
            }
            self.next_off = fetch_end;
            self.buf = data;
            self.pos = 0;
        }
        let avail = self.buf.get(self.pos..).unwrap_or_default();
        let take = avail.len().min(dst.len());
        if let (Some(src), Some(out)) = (avail.get(..take), dst.get_mut(..take)) {
            out.copy_from_slice(src);
        }
        self.pos = self.pos.saturating_add(take);
        Ok(take)
    }
}

/// Bounded streaming BGZF body reader over coalesced remote byte ranges.
///
/// Streams every indexed virtual chunk in `<= 4 MiB` compressed range reads without ever buffering
/// a full chromosome or large chunk in RAM. Fails closed if any BGZF stream ends before its
/// chunk's `end` virtual position.
pub struct RemoteBgzfBodyStream {
    counter: Arc<CountingSource>,
    total_file_bytes: u64,
    groups: std::vec::IntoIter<CoalescedChunkGroup>,
    active: Option<ActiveStream>,
}

struct ActiveStream {
    base_off: u64,
    chunks: std::vec::IntoIter<VirtualChunk>,
    reader: bgzf::io::Reader<RemoteRangeReader>,
    current_start: Option<bgzf::VirtualPosition>,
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
        let range_reader = RemoteRangeReader::new(Arc::clone(&self.counter), byte_range.clone());
        let mut active = ActiveStream {
            base_off: byte_range.start,
            chunks: group_chunks.into_iter(),
            reader: bgzf::io::Reader::new(range_reader),
            current_start: None,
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

fn advance_active_chunk(active: &mut ActiveStream) -> io::Result<bool> {
    let Some((start, end)) = active.chunks.next() else {
        active.current_start = None;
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
    active.current_start = Some(rel_start_vpos);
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
            let (Some(rel_start_vpos), Some(rel_end_vpos)) =
                (active.current_start, active.current_end)
            else {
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
            // Skip any leading bytes inside a coalesced gap or before chunk's uncompressed start.
            if after_fill < rel_start_vpos {
                let skip = if after_fill.compressed() == rel_start_vpos.compressed() {
                    usize::from(
                        rel_start_vpos
                            .uncompressed()
                            .saturating_sub(after_fill.uncompressed()),
                    )
                    .min(avail_len)
                } else {
                    avail_len
                };
                active.reader.consume(skip.max(1));
                continue;
            }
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

    let eof_probe = counter.fetch_range((total_len - 28)..total_len, false)?;
    if eof_probe.as_slice() != BGZF_EOF {
        return Err(CoreError::Codec(format!(
            "remote BGZF {} is truncated: missing the 28-byte BGZF end-of-file block",
            counter.inner.label()
        )));
    }

    let mut header_compressed = Vec::new();
    let (is_bcf, header_bytes, parsed_contigs) =
        read_remote_header(&counter, total_len, &mut header_compressed)?;
    let contigs = if header_contigs.is_empty() {
        parsed_contigs
    } else {
        header_contigs.to_vec()
    };

    let chunks = fetch_and_query_remote_index(&counter, regions, &contigs)?;
    if chunks.is_empty() {
        return Ok(RemoteBgzfStream {
            is_bcf,
            header_bytes,
            body: RemoteBgzfBodyStream::empty(counter, total_len),
        });
    }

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

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::io::Write as _;

    use super::*;

    struct BoundedMemorySource {
        data: Vec<u8>,
        max_seen: AtomicU64,
    }

    impl RemoteByteRangeSource for BoundedMemorySource {
        #[allow(clippy::unnecessary_literal_bound)]
        fn label(&self) -> &str {
            "bounded-mem"
        }

        fn content_len(&self) -> Result<u64, CoreError> {
            Ok(u64::try_from(self.data.len()).unwrap())
        }

        fn fetch_range(&self, range: Range<u64>) -> Result<Vec<u8>, CoreError> {
            let len = range.end.saturating_sub(range.start);
            assert!(
                len <= MAX_STREAM_FETCH_BYTES,
                "single range fetch {len} exceeded MAX_STREAM_FETCH_BYTES ({MAX_STREAM_FETCH_BYTES})"
            );
            self.max_seen.fetch_max(len, Ordering::Relaxed);
            let s = usize::try_from(range.start).unwrap();
            let e = usize::try_from(range.end).unwrap();
            Ok(self.data[s..e].to_vec())
        }

        fn fetch_sibling(&self, _suffix: &str) -> Result<Option<Vec<u8>>, CoreError> {
            Ok(None)
        }
    }

    #[test]
    fn remote_bgzf_body_stream_streams_over_4mib_single_chunk_in_bounded_fetches() {
        // Build an incompressible BGZF payload > 4.5 MiB compressed so a single chunk spans
        // multiple `MAX_STREAM_FETCH_BYTES` (4 MiB) fetches and splits a BGZF block across them.
        let mut raw = vec![0_u8; 4_800_000];
        let mut prng = 0x9E37_79B9_7F4A_7C15_u64;
        for chunk in raw.chunks_mut(8) {
            prng ^= prng << 13;
            prng ^= prng >> 7;
            prng ^= prng << 17;
            let bytes = prng.to_le_bytes();
            for (dst, &src) in chunk.iter_mut().zip(bytes.iter()) {
                *dst = src;
            }
        }
        let mut compressed = Vec::new();
        let start_vpos;
        let end_vpos;
        {
            let mut writer = bgzf::io::Writer::new(&mut compressed);
            start_vpos = writer.virtual_position();
            writer.write_all(&raw).unwrap();
            end_vpos = writer.virtual_position();
            writer.finish().unwrap();
        }
        let total_len = u64::try_from(compressed.len()).unwrap();
        assert!(
            total_len > MAX_STREAM_FETCH_BYTES,
            "compressed payload ({total_len}) must exceed MAX_STREAM_FETCH_BYTES"
        );

        let src = Arc::new(BoundedMemorySource {
            data: compressed,
            max_seen: AtomicU64::new(0),
        });
        let counter = Arc::new(CountingSource::new(
            Arc::clone(&src) as Arc<dyn RemoteByteRangeSource>
        ));
        let groups = build_coalesced_groups(total_len, &[(start_vpos, end_vpos)]);
        let mut stream = RemoteBgzfBodyStream {
            counter,
            total_file_bytes: total_len,
            groups: groups.into_iter(),
            active: None,
        };
        let mut out = Vec::new();
        stream.read_to_end(&mut out).unwrap();
        assert_eq!(out, raw);
        let stats = stream.stats();
        assert!(
            stats.chunk_ranges_fetched >= 2,
            "expected >= 2 bounded fetches, got {}",
            stats.chunk_ranges_fetched
        );
        assert!(src.max_seen.load(Ordering::Relaxed) <= MAX_STREAM_FETCH_BYTES);
    }
}
