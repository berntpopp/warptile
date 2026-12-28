//! Region slicing (`--region` / `--regions`) for `VCF`/`GVCF`/`BCF` ingestion:
//! 1-based inclusive `chr[:start[-end]]` parsing, `.tbi`/`.csi` indexed chunk lookup on `BGZF`
//! inputs, line-level overlap filtering, and `<NON_REF>` `END=` reference-block clipping so
//! coordinates outside the requested region stay uncalled (`Band0Uncallable`).

use std::borrow::Cow;
use std::fs::File;
use std::io::{self, Read};
use std::path::{Path, PathBuf};

use noodles::{bgzf, csi, tabix};
use warptile_core::CoreError;

use crate::contig::canonical_human_contig_id;

/// One requested genomic region in 0-based half-open coordinates `[start_0based, end_0based_excl)`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IngestRegion {
    /// Raw contig name supplied by the caller (matched with `1 <-> chr1` human aliasing).
    pub contig: String,
    /// Inclusive 0-based start position.
    pub start_0based: u32,
    /// Exclusive 0-based end position (`u32::MAX` for whole contig).
    pub end_0based_excl: u32,
}

impl IngestRegion {
    /// Parses a 1-based inclusive region (`chr`, `chr:pos`, or `chr:start-end`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for empty contigs, zero coordinates, or `end < start`.
    pub fn parse(raw: &str) -> Result<Self, CoreError> {
        let text = raw.trim();
        if text.is_empty() {
            return Err(CoreError::Codec("empty --region specification".to_owned()));
        }
        let bad = || {
            CoreError::Codec(format!(
                "--region: expected chr, chr:pos, or chr:start-end (1-based inclusive), got {raw:?}"
            ))
        };
        let Some((name, span)) = text.rsplit_once(':') else {
            return Ok(Self {
                contig: text.to_owned(),
                start_0based: 0,
                end_0based_excl: u32::MAX,
            });
        };
        if name.is_empty() || span.is_empty() {
            return Err(bad());
        }
        let (start_s, end_s) = span.split_once('-').unwrap_or((span, span));
        let start: u32 = start_s.parse().map_err(|_| bad())?;
        let end: u32 = if end_s.is_empty() {
            u32::MAX
        } else {
            end_s.parse().map_err(|_| bad())?
        };
        if start == 0 || end < start {
            return Err(bad());
        }
        Ok(Self {
            contig: name.to_owned(),
            start_0based: start - 1,
            end_0based_excl: end,
        })
    }

    /// Returns `true` when `contig_name` matches this region's contig (including `1 <-> chr1`,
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

/// Checks whether a VCF/BCF data line overlaps any region in `regions`, clipping `<NON_REF>` /
/// `<*>` `END=` reference blocks strictly to the overlapping region's `[start, end)` bounds.
///
/// Returns `None` when the line does not overlap any region.
#[must_use]
pub(super) fn filter_and_clip_line<'a>(
    line: &'a str,
    regions: &[IngestRegion],
) -> Option<Cow<'a, str>> {
    if regions.is_empty() {
        return Some(Cow::Borrowed(line));
    }
    let mut cols = line.split('\t');
    let chrom = cols.next()?;
    let pos_1based: u32 = cols.next()?.parse().ok()?;
    let _id = cols.next()?;
    let ref_col = cols.next()?;
    let alt_col = cols.next()?;
    let _qual = cols.next()?;
    let _filter = cols.next()?;
    let info_col = cols.next().unwrap_or(".");

    let start_0 = pos_1based.checked_sub(1)?;
    let ref_len = u32::try_from(ref_col.len().max(1)).unwrap_or(u32::MAX);
    let end_tag = parse_info_end(info_col);
    let end_0_excl = end_tag.unwrap_or_else(|| start_0.saturating_add(ref_len));

    let is_ref_block = is_pure_ref_block_alt(alt_col) && end_tag.is_some();

    let mut best_clip: Option<(u32, u32)> = None;
    for r in regions {
        if !r.matches_contig(chrom) {
            continue;
        }
        if start_0 < r.end_0based_excl && end_0_excl > r.start_0based {
            if !is_ref_block {
                return Some(Cow::Borrowed(line));
            }
            let c_start = start_0.max(r.start_0based);
            let c_end = end_0_excl.min(r.end_0based_excl);
            if c_start < c_end {
                best_clip = Some(match best_clip {
                    Some((s, e)) => (s.min(c_start), e.max(c_end)),
                    None => (c_start, c_end),
                });
            }
        }
    }

    let (c_start, c_end) = best_clip?;
    if c_start == start_0 && c_end == end_0_excl {
        return Some(Cow::Borrowed(line));
    }
    Some(Cow::Owned(rewrite_ref_block_bounds(line, c_start, c_end)))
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

fn rewrite_ref_block_bounds(line: &str, new_start_0: u32, new_end_0_excl: u32) -> String {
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
    parts.join("\t")
}

/// Companion `.tbi` or `.csi` indexed BGZF virtual-position reader for a set of regions.
///
/// Yields the decompressed bytes of only the BGZF chunks overlapping `regions` (merged and sorted
/// by virtual start offset so each chunk is read at most once).
pub(super) struct IndexedBgzfBody {
    reader: bgzf::io::Reader<File>,
    chunks: Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)>,
    chunk_idx: usize,
    positioned: bool,
}

impl IndexedBgzfBody {
    /// Looks for `<path>.tbi` or `<path>.csi` and, if present, opens an indexed BGZF body reader
    /// covering only the chunks overlapping `regions`. Returns `Ok(None)` when no index exists.
    pub(super) fn try_open(
        path: &Path,
        regions: &[IngestRegion],
    ) -> Result<Option<Self>, CoreError> {
        if regions.is_empty() {
            return Ok(None);
        }
        let Some(raw_chunks) = query_companion_index(path, regions)? else {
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
        loop {
            let Some(&(start, end)) = self.chunks.get(self.chunk_idx) else {
                return Ok(0);
            };
            if !self.positioned {
                self.reader.seek_to_virtual_position(start)?;
                self.positioned = true;
            }
            if self.reader.virtual_position() >= end {
                self.chunk_idx = self.chunk_idx.saturating_add(1);
                self.positioned = false;
                continue;
            }
            let n = self.reader.read(buf)?;
            if n == 0 {
                self.chunk_idx = self.chunk_idx.saturating_add(1);
                self.positioned = false;
                continue;
            }
            return Ok(n);
        }
    }
}

fn query_companion_index(
    path: &Path,
    regions: &[IngestRegion],
) -> Result<Option<Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)>>, CoreError> {
    let tbi_path = append_ext(path, ".tbi");
    if tbi_path.exists() {
        let index = tabix::fs::read(&tbi_path)
            .map_err(|e| CoreError::Codec(format!("read {}: {e}", tbi_path.display())))?;
        let chunks = collect_chunks_from_index(&index, regions)?;
        return Ok(Some(chunks));
    }
    let csi_path = append_ext(path, ".csi");
    if csi_path.exists() {
        let index = csi::fs::read(&csi_path)
            .map_err(|e| CoreError::Codec(format!("read {}: {e}", csi_path.display())))?;
        let chunks = collect_chunks_from_index(&index, regions)?;
        return Ok(Some(chunks));
    }
    Ok(None)
}

fn collect_chunks_from_index<I>(
    index: &I,
    regions: &[IngestRegion],
) -> Result<Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)>, CoreError>
where
    I: csi::BinningIndex,
{
    use noodles::core::Position;

    let Some(header) = index.header() else {
        return Ok(Vec::new());
    };
    let names: Vec<String> = header
        .reference_sequence_names()
        .iter()
        .map(|s| String::from_utf8_lossy(s.as_ref()).into_owned())
        .collect();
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

fn append_ext(path: &Path, suffix: &str) -> PathBuf {
    let mut os = path.as_os_str().to_os_string();
    os.push(suffix);
    PathBuf::from(os)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn region_parsing_and_ref_block_clipping() {
        let r = IngestRegion::parse("chr1:100-200").unwrap();
        assert_eq!((r.start_0based, r.end_0based_excl), (99, 200));
        assert!(r.matches_contig("1"));
        assert!(r.matches_contig("chr1"));
        assert!(!r.matches_contig("chr2"));

        // Variant inside region passes unchanged.
        let var = "1\t150\t.\tA\tG\t.\tPASS\t.\tGT\t0/1";
        assert_eq!(
            filter_and_clip_line(var, std::slice::from_ref(&r)).as_deref(),
            Some(var)
        );
        // Variant outside region is dropped.
        let outside = "1\t201\t.\tA\tG\t.\tPASS\t.\tGT\t0/1";
        assert!(filter_and_clip_line(outside, std::slice::from_ref(&r)).is_none());

        // <NON_REF> ref block spanning 50..=300 is clipped strictly to 100..=200.
        let blk = "chr1\t50\t.\tA\t<NON_REF>\t.\t.\tEND=300\tGT:GQ\t0/0:40";
        let clipped = filter_and_clip_line(blk, &[r]).unwrap();
        assert_eq!(
            clipped,
            "chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=200\tGT:GQ\t0/0:40"
        );
    }
}
