//! Genomic region slicing (`--region chr1:100-200`, `chr17`, etc.) for `VCF`/`GVCF`/`BCF`
//! ingestion, supporting companion `.tbi`/`.csi` indexed BGZF virtual-position chunk seeking
//! (strictly bounded at chunk end offsets) and `<NON_REF>` / `<*>` (`INFO/END` & `FORMAT/LEN`)
//! reference-block clipping across disjoint regions (#40).

use std::borrow::Cow;
use std::fs::File;
use std::io::{self, BufRead as _, Read};
use std::path::{Path, PathBuf};

use noodles::bgzf;
use noodles::csi;
use noodles::tabix;
use warptile_core::CoreError;

use crate::contig::canonical_human_contig_id;

/// One 0-based half-open genomic region filter `[start_0based, end_0based_excl)` on `contig`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IngestRegion {
    /// Target contig name as supplied by the caller (matched with `1 <-> chr1` aliasing).
    pub contig: String,
    /// Inclusive 0-based start coordinate.
    pub start_0based: u32,
    /// Exclusive 0-based end coordinate (`u32::MAX` denotes the entire contig from `start_0based`).
    pub end_0based_excl: u32,
}

impl IngestRegion {
    /// Parses a 1-based inclusive CLI region string (`"chr1"`, `"chr1:100"`, `"chr1:100-200"`,
    /// or `"chr1:100-"`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on malformed coordinates or reversed bounds (`start > end`).
    pub fn parse(raw: &str) -> Result<Self, CoreError> {
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            return Err(CoreError::Codec("empty --region specification".to_owned()));
        }
        let Some((contig, rest)) = trimmed.rsplit_once(':') else {
            return Ok(Self {
                contig: trimmed.to_owned(),
                start_0based: 0,
                end_0based_excl: u32::MAX,
            });
        };
        if contig.is_empty() {
            return Err(CoreError::Codec(format!(
                "invalid --region {raw:?}: missing contig"
            )));
        }
        let (start_1, end_1) = if let Some((s, e)) = rest.split_once('-') {
            let start: u32 = s
                .trim()
                .parse()
                .map_err(|_| CoreError::Codec(format!("invalid --region start in {raw:?}")))?;
            let end: u32 = if e.trim().is_empty() {
                u32::MAX
            } else {
                e.trim()
                    .parse()
                    .map_err(|_| CoreError::Codec(format!("invalid --region end in {raw:?}")))?
            };
            (start, end)
        } else {
            let pos: u32 = rest
                .trim()
                .parse()
                .map_err(|_| CoreError::Codec(format!("invalid --region position in {raw:?}")))?;
            (pos, pos)
        };
        if start_1 == 0 || end_1 < start_1 {
            return Err(CoreError::Codec(format!(
                "invalid --region {raw:?}: coordinates are 1-based inclusive with start <= end"
            )));
        }
        Ok(Self {
            contig: contig.to_owned(),
            start_0based: start_1.saturating_sub(1),
            end_0based_excl: end_1,
        })
    }

    /// Returns `true` if `contig_name` matches this region's contig (including `1 <-> chr1`,
    /// `X <-> chrX`, `MT <-> chrM` aliases).
    #[must_use]
    pub fn matches_contig(&self, contig_name: &str) -> bool {
        if self.contig == contig_name {
            return true;
        }
        match (
            canonical_human_contig_id(&self.contig),
            canonical_human_contig_id(contig_name),
        ) {
            (Some(a), Some(b)) => a == b,
            _ => false,
        }
    }
}

/// Validates that every requested region's contig is present in `header_contigs` when the input
/// header declares `##contig` records.
///
/// # Errors
/// Returns [`CoreError::Codec`] naming the unknown contig.
/// Verifies that every requested region's contig matches at least one declared `##contig` header
/// when the VCF/BCF header declares contigs.
///
/// # Errors
/// Returns [`CoreError::Codec`] when a region targets a contig absent from `header_contigs`.
pub fn validate_regions_against_header(
    regions: &[IngestRegion],
    header_contigs: &[String],
) -> Result<(), CoreError> {
    if regions.is_empty() || header_contigs.is_empty() {
        return Ok(());
    }
    for r in regions {
        if !header_contigs.iter().any(|c| r.matches_contig(c)) {
            return Err(CoreError::Codec(format!(
                "--region contig {:?} is not present in the input header",
                r.contig
            )));
        }
    }
    Ok(())
}

/// Filters a VCF/BCF data line against `regions`, emitting zero, one, or multiple lines.
///
/// Overlapping/adjacent regions on `chrom` are merged first. Non-ref-block variants overlapping
/// any region pass through unchanged once. Pure `<NON_REF>` / `<*>` reference blocks (`INFO/END`
/// and/or `FORMAT/LEN`) emit one strictly clipped line per disjoint overlapping region so gaps
/// between disjoint regions are never marked callable.
#[must_use]
pub(super) fn filter_and_clip_line<'a>(
    line: &'a str,
    regions: &[IngestRegion],
) -> Vec<Cow<'a, str>> {
    if regions.is_empty() {
        return vec![Cow::Borrowed(line)];
    }
    let mut cols = line.split('\t');
    let Some(chrom) = cols.next() else {
        return Vec::new();
    };
    let Some(pos_1based) = cols.next().and_then(|s| s.parse::<u32>().ok()) else {
        return Vec::new();
    };
    let Some(_id) = cols.next() else {
        return Vec::new();
    };
    let Some(ref_col) = cols.next() else {
        return Vec::new();
    };
    let Some(alt_col) = cols.next() else {
        return Vec::new();
    };
    let _qual = cols.next();
    let _filter = cols.next();
    let info_col = cols.next().unwrap_or(".");
    let format_col = cols.next();

    let Some(start_0) = pos_1based.checked_sub(1) else {
        return Vec::new();
    };
    let ref_len = u32::try_from(ref_col.len().max(1)).unwrap_or(u32::MAX);
    let len_idx = format_col.and_then(|fmt| fmt.split(':').position(|k| k == "LEN"));
    let max_format_len = len_idx.and_then(|idx| {
        cols.filter_map(|cell| {
            cell.split(':')
                .nth(idx)
                .and_then(|v| v.parse::<u32>().ok())
                .filter(|&l| l > 0)
        })
        .max()
    });
    let end_tag = parse_info_end(info_col);
    let end_0_excl = match (max_format_len, end_tag) {
        (Some(fl), _) => start_0.saturating_add(fl),
        (None, Some(e)) => e,
        (None, None) => start_0.saturating_add(ref_len),
    };
    let is_ref_block =
        is_pure_ref_block_alt(alt_col) && (end_tag.is_some() || max_format_len.is_some());

    let merged = merged_contig_intervals(chrom, regions);
    let mut out = Vec::new();
    for (r_start, r_end) in merged {
        if start_0 < r_end && end_0_excl > r_start {
            if !is_ref_block {
                return vec![Cow::Borrowed(line)];
            }
            let c_start = start_0.max(r_start);
            let c_end = end_0_excl.min(r_end);
            if c_start < c_end {
                if c_start == start_0 && c_end == end_0_excl {
                    out.push(Cow::Borrowed(line));
                } else {
                    out.push(Cow::Owned(rewrite_ref_block_bounds(
                        line, start_0, c_start, c_end, len_idx,
                    )));
                }
            }
        }
    }
    out
}

/// Returns `true` when `line` has a pure reference-block `ALT` (`.`, `<NON_REF>`, `<*>`) that
/// could need sample-level `FORMAT/LEN` inspection or bound rewriting under `--region`.
pub(super) fn is_ref_block_line_candidate(line: &str) -> bool {
    line.split('\t').nth(4).is_some_and(is_pure_ref_block_alt)
}

/// Stateful per-stream `--region` clipper that:
/// 1. Preserves BCF sample columns when clipping BCF reference blocks (`B-B1`).
/// 2. Rewrites per-sample `FORMAT/LEN` without extending shorter-`LEN` samples (`B-H1`).
/// 3. Buffers extra fragments from disjoint regions on the same contig so the emitted stream stays
///    in strictly non-decreasing genomic coordinate order across batch boundaries.
#[derive(Default)]
pub(super) struct RegionClipper {
    /// Extra clipped fragments `(chrom, pos_1based, line_number, text)` awaiting emission.
    deferred: Vec<(String, u32, u64, String)>,
}

impl RegionClipper {
    /// Filters and clips one input line, appending ready lines in genomic coordinate order to
    /// `out`.
    pub(super) fn push_line(
        &mut self,
        number: u64,
        text: &str,
        mut columns: Option<super::bcf_columns::BcfColumns>,
        regions: &[IngestRegion],
        out: &mut Vec<super::source::NumberedLine<'static>>,
    ) {
        let orig_chrom_pos = line_chrom_pos(text);
        if let Some((chrom, pos)) = orig_chrom_pos {
            self.drain_ready(Some((chrom, pos)), out);
        }
        // For BCF reference blocks (`columns.is_some()`), materialize sample text before clipping
        // so `filter_and_clip_line` sees `FORMAT/LEN` and preserves every sample column on rewrite.
        let materialized: Option<String> = if columns.is_some() && is_ref_block_line_candidate(text)
        {
            let mut full = text.to_owned();
            if let Some(ref cols) = columns {
                cols.append_sample_text(&mut full);
            }
            Some(full)
        } else {
            None
        };
        let input_str = materialized.as_deref().unwrap_or(text);
        let fragments = filter_and_clip_line(input_str, regions);
        for (idx, frag) in fragments.into_iter().enumerate() {
            let unmodified = matches!(frag, Cow::Borrowed(_));
            let moved_forward = !unmodified
                && orig_chrom_pos.is_some_and(|(_, orig_pos)| {
                    line_chrom_pos(&frag).is_some_and(|(_, new_pos)| new_pos > orig_pos)
                });
            if idx == 0 && !moved_forward {
                let (line_text, line_cols) = if unmodified && columns.is_some() {
                    (Cow::Owned(text.to_owned()), columns.take())
                } else {
                    (Cow::Owned(frag.into_owned()), None)
                };
                out.push(super::source::NumberedLine {
                    number,
                    text: line_text,
                    columns: line_cols,
                });
            } else {
                let owned = frag.into_owned();
                if let Some((c, p)) = line_chrom_pos(&owned) {
                    let c_owned = c.to_owned();
                    let insert_at = self
                        .deferred
                        .iter()
                        .position(|(dc, dp, _, _)| dc == &c_owned && *dp > p)
                        .unwrap_or(self.deferred.len());
                    self.deferred.insert(insert_at, (c_owned, p, number, owned));
                }
            }
        }
    }

    /// Flushes all remaining deferred fragments at EOF in genomic order.
    pub(super) fn finish(&mut self, out: &mut Vec<super::source::NumberedLine<'static>>) {
        self.drain_ready(None, out);
    }

    fn drain_ready(
        &mut self,
        current: Option<(&str, u32)>,
        out: &mut Vec<super::source::NumberedLine<'static>>,
    ) {
        if self.deferred.is_empty() {
            return;
        }
        let mut keep = Vec::new();
        for item in self.deferred.drain(..) {
            let ready = match current {
                None => true,
                Some((chrom, pos)) => item.0 != chrom || item.1 <= pos,
            };
            if ready {
                out.push(super::source::NumberedLine {
                    number: item.2,
                    text: Cow::Owned(item.3),
                    columns: None,
                });
            } else {
                keep.push(item);
            }
        }
        self.deferred = keep;
    }
}

fn line_chrom_pos(line: &str) -> Option<(&str, u32)> {
    let mut cols = line.split('\t');
    let chrom = cols.next()?;
    let pos = cols.next()?.parse::<u32>().ok()?;
    Some((chrom, pos))
}

fn merged_contig_intervals(chrom: &str, regions: &[IngestRegion]) -> Vec<(u32, u32)> {
    let mut intervals: Vec<(u32, u32)> = regions
        .iter()
        .filter(|r| r.matches_contig(chrom))
        .map(|r| (r.start_0based, r.end_0based_excl))
        .collect();
    if intervals.len() <= 1 {
        return intervals;
    }
    intervals.sort_unstable();
    let mut merged: Vec<(u32, u32)> = Vec::with_capacity(intervals.len());
    for (s, e) in intervals {
        match merged.last_mut() {
            Some((_, prev_e)) if s <= *prev_e => {
                if e > *prev_e {
                    *prev_e = e;
                }
            }
            _ => merged.push((s, e)),
        }
    }
    merged
}

fn is_pure_ref_block_alt(alt: &str) -> bool {
    matches!(alt, "." | "<NON_REF>" | "<*>")
}

fn parse_info_end(info: &str) -> Option<u32> {
    if info == "." || info.is_empty() {
        return None;
    }
    info.split(';')
        .find_map(|tok| tok.strip_prefix("END="))
        .and_then(|v| v.parse::<u32>().ok())
}

fn rewrite_ref_block_bounds(
    line: &str,
    orig_start_0: u32,
    new_start_0: u32,
    new_end_0_excl: u32,
    len_idx: Option<usize>,
) -> String {
    let mut parts: Vec<String> = line.split('\t').map(ToOwned::to_owned).collect();
    if let Some(pos_slot) = parts.get_mut(1) {
        *pos_slot = new_start_0.saturating_add(1).to_string();
    }
    if let Some(info_slot) = parts.get_mut(7) {
        let updated: Vec<String> = info_slot
            .split(';')
            .map(|tok| {
                if tok.starts_with("END=") {
                    format!("END={new_end_0_excl}")
                } else {
                    tok.to_owned()
                }
            })
            .collect();
        *info_slot = updated.join(";");
    }
    if let Some(idx) = len_idx {
        let gt_idx = parts
            .get(8)
            .and_then(|fmt| fmt.split(':').position(|k| k == "GT"));
        for cell in parts.iter_mut().skip(9) {
            let mut sub: Vec<String> = cell.split(':').map(ToOwned::to_owned).collect();
            let Some(sample_len) = sub
                .get(idx)
                .and_then(|s| s.parse::<u32>().ok())
                .filter(|&l| l > 0)
            else {
                continue;
            };
            let sample_end_excl = orig_start_0.saturating_add(sample_len);
            if sample_end_excl <= new_start_0 {
                // Sample's own reference block ended before clip start: turn into no-call.
                if let Some(gi) = gt_idx
                    && let Some(gt_slot) = sub.get_mut(gi)
                {
                    *gt_slot = if gt_slot.contains('|') {
                        ".|.".to_owned()
                    } else if gt_slot.contains('/') {
                        "./.".to_owned()
                    } else {
                        ".".to_owned()
                    };
                }
                if let Some(len_slot) = sub.get_mut(idx) {
                    ".".clone_into(len_slot);
                }
            } else if let Some(len_slot) = sub.get_mut(idx) {
                let clipped_len = sample_end_excl
                    .min(new_end_0_excl)
                    .saturating_sub(new_start_0);
                *len_slot = clipped_len.to_string();
            }
            *cell = sub.join(":");
        }
    }
    parts.join("\t")
}

/// Companion `.tbi` or `.csi` indexed BGZF virtual-position reader for a set of regions.
///
/// Strictly enforces chunk `end` virtual positions via `fill_buf()` + `consume()` so bytes past
/// a chunk's uncompressed end offset are never leaked or duplicated across adjacent chunks.
pub(super) struct IndexedBgzfBody {
    reader: bgzf::io::Reader<File>,
    chunks: Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)>,
    chunk_idx: usize,
    positioned: bool,
}

impl IndexedBgzfBody {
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
        Ok(Some(Self {
            reader: bgzf::io::Reader::new(file),
            chunks,
            chunk_idx: 0,
            positioned: false,
        }))
    }
}

impl Read for IndexedBgzfBody {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        use noodles::bgzf::io::Seek as _;
        if buf.is_empty() {
            return Ok(0);
        }
        loop {
            let Some(&(start, end)) = self.chunks.get(self.chunk_idx) else {
                return Ok(0);
            };
            if !self.positioned {
                self.reader.seek_to_virtual_position(start)?;
                self.positioned = true;
            }
            let cur = self.reader.virtual_position();
            if cur >= end {
                self.chunk_idx = self.chunk_idx.saturating_add(1);
                self.positioned = false;
                continue;
            }
            let avail_len = self.reader.fill_buf()?.len();
            if avail_len == 0 {
                self.chunk_idx = self.chunk_idx.saturating_add(1);
                self.positioned = false;
                continue;
            }
            let after_fill = self.reader.virtual_position();
            if after_fill >= end {
                self.chunk_idx = self.chunk_idx.saturating_add(1);
                self.positioned = false;
                continue;
            }
            let max_in_chunk = if after_fill.compressed() == end.compressed() {
                usize::from(end.uncompressed().saturating_sub(after_fill.uncompressed()))
            } else {
                avail_len
            };
            let take = avail_len.min(buf.len()).min(max_in_chunk);
            if take == 0 {
                self.chunk_idx = self.chunk_idx.saturating_add(1);
                self.positioned = false;
                continue;
            }
            let avail = self.reader.fill_buf()?;
            if let (Some(dst), Some(src)) = (buf.get_mut(..take), avail.get(..take)) {
                dst.copy_from_slice(src);
            }
            self.reader.consume(take);
            return Ok(take);
        }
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

#[cfg(test)]
#[path = "region_tests.rs"]
mod tests;
