//! Companion `.tbi`/`.csi` indexed BGZF virtual-position megachunk reader (#23, #40, #69).

use std::fs::File;
use std::io::{self, Read, Seek as _, SeekFrom};
use std::path::{Path, PathBuf};

use noodles::bgzf;
use noodles::csi;
use noodles::tabix;
use warptile_core::CoreError;

use super::pieces::decompress_bgzf_megachunk;
use super::region::IngestRegion;

/// Compressed bytes read per megachunk inside [`IndexedBgzfBody`] (~64 BGZF blocks).
const INDEXED_MEGACHUNK_BYTES: usize = 4 * 1024 * 1024;
const MIN_BGZF_BLOCK_BYTES: usize = 26;

/// Companion `.tbi` or `.csi` indexed BGZF virtual-position reader for a set of regions.
///
/// Walks 18-byte BGZF headers (`BSIZE` at bytes `16..18`) to frame up to `4 MiB` megachunks per
/// virtual-position chunk and inflates blocks in parallel via Rayon while strictly slicing exact
/// `[start.uncompressed() .. end.uncompressed()]` bounds so bytes past a chunk's end are never
/// leaked or duplicated across adjacent chunks (#23, #69).
pub(super) struct IndexedBgzfBody {
    file: File,
    chunks: Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)>,
    chunk_idx: usize,
    cur_comp: u64,
    at_chunk_start: bool,
    raw_buf: Vec<u8>,
    plain: Vec<u8>,
    plain_pos: usize,
}

impl IndexedBgzfBody {
    /// Constructs an indexed body reader directly from an open BGZF file and virtual-position
    /// chunks.
    pub(super) fn from_file_and_chunks(
        file: File,
        chunks: Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)>,
    ) -> Self {
        let first_comp = chunks.first().map_or(0, |(s, _)| s.compressed());
        Self {
            file,
            chunks,
            chunk_idx: 0,
            cur_comp: first_comp,
            at_chunk_start: true,
            raw_buf: Vec::new(),
            plain: Vec::new(),
            plain_pos: 0,
        }
    }

    /// Looks for `<path>.tbi` or `<path>.csi` and opens an indexed BGZF body reader covering only
    /// the chunks overlapping `regions`. Uses `header_contigs` when an htslib BCF `.csi` index
    /// omits its auxiliary header. Returns `Ok(None)` when no index exists or no contig map is
    /// available (falling back cleanly to linear scan).
    pub(super) fn try_open(
        path: &Path,
        regions: &[IngestRegion],
        header_contigs: &[String],
    ) -> Result<Option<Self>, CoreError> {
        if regions.is_empty() {
            return Ok(None);
        }
        let Some(raw_chunks) = query_companion_index(path, regions, header_contigs)? else {
            return Ok(None);
        };
        let chunks = merge_virtual_chunks(raw_chunks);
        let file = File::open(path)
            .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
        Ok(Some(Self::from_file_and_chunks(file, chunks)))
    }

    fn advance_chunk(&mut self) {
        self.chunk_idx = self.chunk_idx.saturating_add(1);
        self.cur_comp = self
            .chunks
            .get(self.chunk_idx)
            .map_or(0, |(s, _)| s.compressed());
        self.at_chunk_start = true;
    }

    /// Reads and parallel-inflates the next BGZF megachunk within the current virtual chunk.
    #[allow(clippy::too_many_lines)]
    fn refill(&mut self) -> io::Result<bool> {
        loop {
            let Some(&(start, end)) = self.chunks.get(self.chunk_idx) else {
                return Ok(false);
            };
            if start >= end {
                self.advance_chunk();
                continue;
            }
            let end_comp = end.compressed();
            let end_uncomp = usize::from(end.uncompressed());
            let done_chunk = if end_uncomp == 0 {
                self.cur_comp >= end_comp
            } else {
                self.cur_comp > end_comp
            };
            if done_chunk {
                self.advance_chunk();
                continue;
            }
            self.file.seek(SeekFrom::Start(self.cur_comp))?;
            // Include at least one full trailing block when `end_uncomp > 0` (<= 64 KiB + overhead).
            let max_raw = if end_uncomp == 0 {
                usize::try_from(end_comp.saturating_sub(self.cur_comp))
                    .unwrap_or(INDEXED_MEGACHUNK_BYTES)
                    .min(INDEXED_MEGACHUNK_BYTES)
            } else {
                let to_end_block = end_comp.saturating_sub(self.cur_comp);
                usize::try_from(to_end_block.saturating_add(65_536 + 64))
                    .unwrap_or(INDEXED_MEGACHUNK_BYTES)
                    .min(INDEXED_MEGACHUNK_BYTES)
            };
            self.raw_buf.clear();
            let read_len = u64::try_from(max_raw.max(65_536 + 64)).unwrap_or(u64::MAX);
            (&self.file).take(read_len).read_to_end(&mut self.raw_buf)?;
            if self.raw_buf.is_empty() {
                if self.cur_comp < end_comp || (self.cur_comp == end_comp && end_uncomp > 0) {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated BGZF file before indexed region chunk end",
                    ));
                }
                self.advance_chunk();
                continue;
            }

            let mut framed = 0_usize;
            let mut block_comp = self.cur_comp;
            let mut hit_final_block = false;
            let mut final_block_isize = 0_usize;
            while let Some(bsize_bytes) = self.raw_buf.get(framed + 16..framed + 18) {
                if self.raw_buf.get(framed..framed + 2) != Some(&[0x1f, 0x8b]) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BGZF header in indexed region chunk",
                    ));
                }
                let blen = usize::from(u16::from_le_bytes(
                    bsize_bytes.try_into().unwrap_or_default(),
                )) + 1;
                if blen < MIN_BGZF_BLOCK_BYTES {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BGZF BSIZE in indexed region chunk",
                    ));
                }
                let Some(block) = self.raw_buf.get(framed..framed + blen) else {
                    break;
                };
                if end_uncomp == 0 && block_comp >= end_comp {
                    break;
                }
                let isize_val = block.last_chunk().map_or(0, |n| u32::from_le_bytes(*n));
                framed = framed.saturating_add(blen);
                let is_end_block = end_uncomp > 0 && block_comp == end_comp;
                block_comp = block_comp.saturating_add(u64::try_from(blen).unwrap_or(0));
                if is_end_block {
                    hit_final_block = true;
                    final_block_isize = usize::try_from(isize_val).unwrap_or(0);
                    break;
                }
                if end_uncomp == 0 && block_comp >= end_comp {
                    break;
                }
            }
            if framed == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BGZF block in indexed region chunk",
                ));
            }
            let slice = self.raw_buf.get(..framed).unwrap_or_default();
            let mut plain = decompress_bgzf_megachunk(slice)?;
            if hit_final_block {
                let trim_tail = final_block_isize.saturating_sub(end_uncomp);
                let new_len = plain.len().saturating_sub(trim_tail);
                plain.truncate(new_len);
            }
            let lead = if self.at_chunk_start {
                usize::from(start.uncompressed()).min(plain.len())
            } else {
                0
            };
            self.at_chunk_start = false;
            self.cur_comp = block_comp;
            self.plain = plain;
            self.plain_pos = lead;
            if self.plain_pos < self.plain.len() {
                return Ok(true);
            }
        }
    }
}

impl Read for IndexedBgzfBody {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        if self.plain_pos >= self.plain.len() && !self.refill()? {
            return Ok(0);
        }
        let avail = self.plain.get(self.plain_pos..).unwrap_or_default();
        let take = avail.len().min(buf.len());
        if let (Some(dst), Some(src)) = (buf.get_mut(..take), avail.get(..take)) {
            dst.copy_from_slice(src);
        }
        self.plain_pos = self.plain_pos.saturating_add(take);
        Ok(take)
    }
}

fn query_companion_index(
    path: &Path,
    regions: &[IngestRegion],
    header_contigs: &[String],
) -> Result<Option<Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)>>, CoreError> {
    let tbi_path = append_ext(path, ".tbi");
    if tbi_path.exists() {
        let index = tabix::fs::read(&tbi_path)
            .map_err(|e| CoreError::Codec(format!("read {}: {e}", tbi_path.display())))?;
        return collect_chunks_from_index(&index, regions, header_contigs);
    }
    let csi_path = append_ext(path, ".csi");
    if csi_path.exists() {
        let index = csi::fs::read(&csi_path)
            .map_err(|e| CoreError::Codec(format!("read {}: {e}", csi_path.display())))?;
        return collect_chunks_from_index(&index, regions, header_contigs);
    }
    Ok(None)
}

fn collect_chunks_from_index<I>(
    index: &I,
    regions: &[IngestRegion],
    header_contigs: &[String],
) -> Result<Option<Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)>>, CoreError>
where
    I: csi::BinningIndex,
{
    use noodles::core::Position;

    let names: Vec<String> = if let Some(header) = index.header() {
        header
            .reference_sequence_names()
            .iter()
            .map(|s| String::from_utf8_lossy(s.as_ref()).into_owned())
            .collect()
    } else if !header_contigs.is_empty() {
        header_contigs.to_vec()
    } else {
        return Ok(None);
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
                .map_err(|e| CoreError::Codec(format!("index query: {e}")))?
        } else {
            let end_1 = usize::try_from(r.end_0based_excl).unwrap_or(usize::MAX);
            let Some(end_pos) = Position::new(end_1) else {
                continue;
            };
            index
                .query(ref_id, (start_pos..=end_pos).into())
                .map_err(|e| CoreError::Codec(format!("index query: {e}")))?
        };
        for chunk in chunks {
            out.push((chunk.start(), chunk.end()));
        }
    }
    Ok(Some(out))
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

fn append_ext(path: &Path, suffix: &str) -> PathBuf {
    let mut os = path.as_os_str().to_os_string();
    os.push(suffix);
    PathBuf::from(os)
}
