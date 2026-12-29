//! Bounded FASTA/Flagger-BED readers, PAF line filter, CIGAR query-to-reference interval lifter,
//! and reference-block interval algebra for `PAF + FASTA` assembly ingestion.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead as _, BufReader, Read as _};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use warptile_capsule::{AssemblyAlignment, MAX_ASSEMBLY_CONTIG_BYTES};
use warptile_core::{
    CallabilityBand, ContigId, CoreError, FlaggerState, HaploidQvInterval, PloidyException,
    RefBlockAttrs, ReferenceBlockInterval, SpanningDeletionInterval,
};

/// Hard cap on total decompressed bytes read from a single FASTA input (4 GiB).
pub(crate) const MAX_TOTAL_FASTA_BYTES: u64 = 4_u64 * 1024 * 1024 * 1024;
/// Hard cap on total decompressed bytes read from a PAF or Flagger BED input (2 GiB).
pub(crate) const MAX_TOTAL_TEXT_BYTES: u64 = 2_u64 * 1024 * 1024 * 1024;

/// Opens a plain or gzip-compressed text file bounded to `max_bytes + 1` decompressed bytes.
pub(crate) fn open_maybe_gz_bounded(
    path: &Path,
    max_bytes: u64,
) -> Result<Box<dyn std::io::Read>, CoreError> {
    let mut file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
    let mut magic = [0_u8; 2];
    let n = file
        .read(&mut magic)
        .map_err(|e| CoreError::Storage(format!("peek {}: {e}", path.display())))?;
    let file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("reopen {}: {e}", path.display())))?;
    let limit = max_bytes.saturating_add(1);
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(MultiGzDecoder::new(file).take(limit)))
    } else {
        Ok(Box::new(file.take(limit)))
    }
}

/// Reads all records from a plain or `.gz` FASTA file into `(contig_name, uppercase_bases)` pairs.
///
/// Uses fixed-size 64 KiB chunked streaming (resistant to single-line gzip bombs) and enforces
/// [`MAX_ASSEMBLY_CONTIG_BYTES`] per contig and `4 GiB` total decompressed size.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors or [`CoreError::Codec`] on malformed or oversized
/// FASTA inputs.
pub fn read_fasta_contigs(path: &Path) -> Result<Vec<(String, Vec<u8>)>, CoreError> {
    let mut reader = open_maybe_gz_bounded(path, MAX_TOTAL_FASTA_BYTES)?;
    let mut contigs: Vec<(String, Vec<u8>)> = Vec::new();
    let mut current_name: Option<String> = None;
    let mut current_seq: Vec<u8> = Vec::new();
    let mut header_buf: Vec<u8> = Vec::new();
    let mut in_header = false;
    let mut at_line_start = true;
    let mut total_read = 0_u64;
    let mut chunk = vec![0_u8; 65_536];

    loop {
        let n = reader
            .read(&mut chunk)
            .map_err(|e| CoreError::Storage(format!("read FASTA {}: {e}", path.display())))?;
        if n == 0 {
            break;
        }
        total_read = total_read.saturating_add(u64::try_from(n).unwrap_or(u64::MAX));
        if total_read > MAX_TOTAL_FASTA_BYTES {
            return Err(CoreError::Codec(format!(
                "FASTA {} exceeds maximum decompressed size ({MAX_TOTAL_FASTA_BYTES} bytes)",
                path.display()
            )));
        }
        for &b in chunk.get(..n).unwrap_or_default() {
            if in_header {
                if b == b'\n' {
                    current_name = Some(parse_fasta_header(&header_buf, path)?);
                    header_buf.clear();
                    in_header = false;
                    at_line_start = true;
                } else {
                    if header_buf.len() >= 1_048_576 {
                        return Err(CoreError::Codec(format!(
                            "FASTA header line exceeds 1 MiB in {}",
                            path.display()
                        )));
                    }
                    header_buf.push(b);
                }
                continue;
            }
            if at_line_start && b == b'>' {
                if let Some(name) = current_name.take() {
                    contigs.push((name, std::mem::take(&mut current_seq)));
                }
                in_header = true;
                at_line_start = false;
                continue;
            }
            if b == b'\n' {
                at_line_start = true;
                continue;
            }
            if b.is_ascii_whitespace() {
                continue;
            }
            at_line_start = false;
            if current_name.is_none() {
                return Err(CoreError::Codec(format!(
                    "FASTA {} contains sequence bases before first '>' header",
                    path.display()
                )));
            }
            current_seq.push(b.to_ascii_uppercase());
            if u64::try_from(current_seq.len()).unwrap_or(u64::MAX) > MAX_ASSEMBLY_CONTIG_BYTES {
                return Err(CoreError::Codec(format!(
                    "FASTA contig {:?} exceeds maximum length ({MAX_ASSEMBLY_CONTIG_BYTES} bp)",
                    current_name.as_deref().unwrap_or("")
                )));
            }
        }
    }
    if in_header && !header_buf.is_empty() {
        current_name = Some(parse_fasta_header(&header_buf, path)?);
    }
    if let Some(name) = current_name {
        contigs.push((name, current_seq));
    }
    if contigs.is_empty() {
        return Err(CoreError::Codec(format!(
            "FASTA {} contains no sequences",
            path.display()
        )));
    }
    Ok(contigs)
}

fn parse_fasta_header(buf: &[u8], path: &Path) -> Result<String, CoreError> {
    let hdr = std::str::from_utf8(buf)
        .map_err(|e| CoreError::Codec(format!("invalid UTF-8 FASTA header: {e}")))?;
    hdr.split_whitespace()
        .next()
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .ok_or_else(|| CoreError::Codec(format!("empty FASTA header in {}", path.display())))
}

/// Parses an optional `Flagger`/`Merqury` haploid QV BED file:
/// `contig\tstart\tend\tstate[\tmerqury_qv]`.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on malformed or oversized inputs.
pub fn parse_flagger_qv_bed(path: &Path) -> Result<Vec<HaploidQvInterval>, CoreError> {
    let mut reader = BufReader::new(open_maybe_gz_bounded(path, MAX_TOTAL_TEXT_BYTES)?);
    let mut intervals = Vec::new();
    let mut line = String::new();
    let mut line_no = 0_u64;
    let mut total_bytes = 0_u64;
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| CoreError::Storage(format!("read Flagger BED {}: {e}", path.display())))?;
        if n == 0 {
            break;
        }
        total_bytes = total_bytes.saturating_add(u64::try_from(n).unwrap_or(u64::MAX));
        if total_bytes > MAX_TOTAL_TEXT_BYTES {
            return Err(CoreError::Codec(format!(
                "Flagger BED {} exceeds maximum size ({MAX_TOTAL_TEXT_BYTES} bytes)",
                path.display()
            )));
        }
        line_no = line_no.saturating_add(1);
        let trimmed = line.trim();
        if trimmed.is_empty()
            || trimmed.starts_with('#')
            || trimmed.starts_with("track")
            || trimmed.starts_with("browser")
        {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        let Some(&[contig, start_s, end_s]) = cols.first_chunk::<3>() else {
            return Err(CoreError::Codec(format!(
                "{} line {line_no}: expected at least 3 BED columns",
                path.display()
            )));
        };
        let start_0based: u32 = start_s.parse().map_err(|e| {
            CoreError::Codec(format!(
                "{} line {line_no}: invalid start {start_s:?}: {e}",
                path.display()
            ))
        })?;
        let end_0based_excl: u32 = end_s.parse().map_err(|e| {
            CoreError::Codec(format!(
                "{} line {line_no}: invalid end {end_s:?}: {e}",
                path.display()
            ))
        })?;
        if start_0based >= end_0based_excl {
            return Err(CoreError::InvalidInterval {
                start: start_0based,
                end: end_0based_excl,
            });
        }
        let state_raw = cols.get(3).copied().unwrap_or("Hap");
        let flagger_state = parse_flagger_state(state_raw)?;
        let merqury_qv: u8 = match cols.get(4) {
            Some(qv_s) => qv_s.parse::<u8>().map_err(|e| {
                CoreError::Codec(format!(
                    "{} line {line_no}: invalid Merqury QV {qv_s:?}: {e}",
                    path.display()
                ))
            })?,
            None => match flagger_state {
                FlaggerState::Callable => 40,
                FlaggerState::Collapsed | FlaggerState::Duplicated | FlaggerState::Erroneous => 0,
            },
        };
        intervals.push(HaploidQvInterval {
            contig_name: contig.to_owned(),
            start_0based,
            end_0based_excl,
            flagger_state,
            merqury_qv,
        });
    }
    Ok(intervals)
}

fn parse_flagger_state(label: &str) -> Result<FlaggerState, CoreError> {
    match label.to_ascii_lowercase().as_str() {
        "hap" | "callable" | "pass" | "haploid" => Ok(FlaggerState::Callable),
        "col" | "collapsed" => Ok(FlaggerState::Collapsed),
        "dup" | "duplicated" => Ok(FlaggerState::Duplicated),
        "err" | "erroneous" | "unk" | "unreliable" => Ok(FlaggerState::Erroneous),
        other => Err(CoreError::Codec(format!(
            "unknown Flagger state {other:?} (expected Hap/Callable, Col/Collapsed, Dup/Duplicated, or Err/Erroneous)"
        ))),
    }
}

pub(crate) enum PafLineFilter {
    Keep,
    SkipSecondary,
    SkipLowMapq,
}

pub(crate) fn classify_paf_line(trimmed: &str, min_mapq: u8) -> PafLineFilter {
    let cols: Vec<&str> = trimmed.split('\t').collect();
    for tag in cols.get(12..).unwrap_or_default() {
        if matches!(*tag, "tp:A:S" | "tp:A:s" | "tp:A:i" | "tp:A:I") {
            return PafLineFilter::SkipSecondary;
        }
    }
    if let Some(mapq_s) = cols.get(11)
        && let Ok(mapq) = mapq_s.parse::<u8>()
        && mapq < min_mapq
    {
        return PafLineFilter::SkipLowMapq;
    }
    PafLineFilter::Keep
}

/// Lifts a query-coordinate (assembly contig) `HaploidQvInterval` into reference coordinates via
/// matching primary alignments' CIGAR operations.
pub(crate) fn lift_query_qv_interval(
    iv: &HaploidQvInterval,
    alignments: &[AssemblyAlignment],
) -> Vec<HaploidQvInterval> {
    let mut lifted = Vec::new();
    for aln in alignments {
        if aln.query_name != iv.contig_name {
            continue;
        }
        let ov_s = iv.start_0based.max(aln.query_start);
        let ov_e = iv.end_0based_excl.min(aln.query_end);
        if ov_s >= ov_e {
            continue;
        }
        let (q_lo, q_hi) = if aln.reverse {
            (
                aln.query_end.saturating_sub(ov_e),
                aln.query_end.saturating_sub(ov_s),
            )
        } else {
            (
                ov_s.saturating_sub(aln.query_start),
                ov_e.saturating_sub(aln.query_start),
            )
        };
        let mut q_pos = 0_u32;
        let mut t_pos = aln.target_start;
        let mut ref_start: Option<u32> = None;
        let mut ref_end = 0_u32;
        for &op in &aln.cigar {
            let ql = op.query_len();
            let tl = op.target_len();
            if ql > 0 && tl > 0 {
                let sub_s = q_lo.max(q_pos);
                let sub_e = q_hi.min(q_pos.saturating_add(ql));
                if sub_s < sub_e {
                    let rs = t_pos.saturating_add(sub_s.saturating_sub(q_pos));
                    let re = t_pos.saturating_add(sub_e.saturating_sub(q_pos));
                    ref_start = Some(ref_start.map_or(rs, |prev| prev.min(rs)));
                    ref_end = ref_end.max(re);
                }
            }
            q_pos = q_pos.saturating_add(ql);
            t_pos = t_pos.saturating_add(tl);
        }
        if let Some(rs) = ref_start
            && rs < ref_end
        {
            lifted.push(HaploidQvInterval {
                contig_name: aln.target_name.clone(),
                start_0based: rs,
                end_0based_excl: ref_end,
                flagger_state: iv.flagger_state,
                merqury_qv: iv.merqury_qv,
            });
        }
    }
    lifted
}

pub(crate) type SpanMap = BTreeMap<ContigId, Vec<(u32, u32)>>;

pub(crate) fn alignment_coverage_spans(
    alignments: &[AssemblyAlignment],
    ref_ids: &BTreeMap<String, ContigId>,
) -> (SpanMap, SpanMap) {
    let mut events: BTreeMap<ContigId, Vec<(u32, i32)>> = BTreeMap::new();
    for aln in alignments {
        if let Some(&contig) = ref_ids.get(&aln.target_name)
            && aln.target_start < aln.target_end
        {
            let list = events.entry(contig).or_default();
            list.push((aln.target_start, 1));
            list.push((aln.target_end, -1));
        }
    }
    let mut covered: BTreeMap<ContigId, Vec<(u32, u32)>> = BTreeMap::new();
    let mut multi: BTreeMap<ContigId, Vec<(u32, u32)>> = BTreeMap::new();
    for (contig, mut evs) in events {
        evs.sort_unstable_by_key(|&(pos, delta)| (pos, delta));
        let mut depth = 0_i32;
        let mut prev_pos = 0_u32;
        let cov_out = covered.entry(contig).or_default();
        let mul_out = multi.entry(contig).or_default();
        for (pos, delta) in evs {
            if pos > prev_pos {
                if depth >= 1 {
                    push_merged(cov_out, prev_pos, pos);
                }
                if depth >= 2 {
                    push_merged(mul_out, prev_pos, pos);
                }
            }
            depth = depth.saturating_add(delta);
            prev_pos = pos;
        }
    }
    (covered, multi)
}

fn push_merged(out: &mut Vec<(u32, u32)>, start: u32, end: u32) {
    match out.last_mut() {
        Some(last) if start <= last.1 => last.1 = last.1.max(end),
        _ => out.push((start, end)),
    }
}

pub(crate) fn overlaps_any(spans: &[(u32, u32)], start: u32, end: u32) -> bool {
    spans.iter().any(|&(s, e)| start < e && end > s)
}

pub(crate) fn intersect_ref_blocks_with_spans(
    blocks: Vec<ReferenceBlockInterval>,
    aligned: &BTreeMap<ContigId, Vec<(u32, u32)>>,
) -> Vec<ReferenceBlockInterval> {
    let mut out = Vec::with_capacity(blocks.len());
    for block in blocks {
        let Some(spans) = aligned.get(&block.contig) else {
            continue;
        };
        for &(as_, ae) in spans {
            let s = block.start_0based.max(as_);
            let e = block.end_0based_excl.min(ae);
            if s < e {
                out.push(ReferenceBlockInterval {
                    start_0based: s,
                    end_0based_excl: e,
                    ..block
                });
            }
        }
    }
    out
}

pub(crate) fn subtract_intervals_from_callable(
    ref_blocks: Vec<ReferenceBlockInterval>,
    spanning_deletions: &[SpanningDeletionInterval],
) -> Vec<ReferenceBlockInterval> {
    if spanning_deletions.is_empty() {
        return ref_blocks;
    }
    let mut holes_by_contig: BTreeMap<ContigId, Vec<(u32, u32)>> = BTreeMap::new();
    for del in spanning_deletions {
        if del.start_0based < del.end_0based_excl {
            holes_by_contig
                .entry(del.contig)
                .or_default()
                .push((del.start_0based, del.end_0based_excl));
        }
    }
    for holes in holes_by_contig.values_mut() {
        holes.sort_unstable();
    }
    subtract_sorted_holes(ref_blocks, &holes_by_contig)
}

pub(crate) fn mask_multi_covered(
    ref_blocks: Vec<ReferenceBlockInterval>,
    multi_covered: &BTreeMap<ContigId, Vec<(u32, u32)>>,
) -> Vec<ReferenceBlockInterval> {
    let mut out = subtract_sorted_holes(ref_blocks, multi_covered);
    for (&contig, spans) in multi_covered {
        for &(start_0based, end_0based_excl) in spans {
            out.push(ReferenceBlockInterval {
                contig,
                start_0based,
                end_0based_excl,
                band: CallabilityBand::Band0Uncallable,
                min_dp: 0,
                min_gq: 0,
                attrs: RefBlockAttrs {
                    ploidy: Some(PloidyException::Haploid),
                    ..RefBlockAttrs::default()
                },
            });
        }
    }
    out.sort_by_key(|b| (b.contig, b.start_0based, b.end_0based_excl));
    out
}

fn subtract_sorted_holes(
    ref_blocks: Vec<ReferenceBlockInterval>,
    holes_by_contig: &BTreeMap<ContigId, Vec<(u32, u32)>>,
) -> Vec<ReferenceBlockInterval> {
    let mut out = Vec::with_capacity(ref_blocks.len());
    for block in ref_blocks {
        if block.band == CallabilityBand::Band0Uncallable {
            out.push(block);
            continue;
        }
        let Some(holes) = holes_by_contig.get(&block.contig) else {
            out.push(block);
            continue;
        };
        let mut cursor = block.start_0based;
        for &(hs, he) in holes {
            if he <= cursor {
                continue;
            }
            if hs >= block.end_0based_excl {
                break;
            }
            if hs > cursor {
                out.push(ReferenceBlockInterval {
                    start_0based: cursor,
                    end_0based_excl: hs,
                    ..block
                });
            }
            cursor = cursor.max(he);
            if cursor >= block.end_0based_excl {
                break;
            }
        }
        if cursor < block.end_0based_excl {
            out.push(ReferenceBlockInterval {
                start_0based: cursor,
                end_0based_excl: block.end_0based_excl,
                ..block
            });
        }
    }
    out
}

pub(crate) fn synthesize_aligned_ref_blocks(
    aligned_spans: &BTreeMap<ContigId, Vec<(u32, u32)>>,
) -> Vec<ReferenceBlockInterval> {
    let mut out = Vec::new();
    for (&contig, spans) in aligned_spans {
        for &(start_0based, end_0based_excl) in spans {
            out.push(ReferenceBlockInterval {
                contig,
                start_0based,
                end_0based_excl,
                band: CallabilityBand::Band3HighPass,
                min_dp: 1,
                min_gq: 40,
                attrs: RefBlockAttrs {
                    ploidy: Some(PloidyException::Haploid),
                    ..RefBlockAttrs::default()
                },
            });
        }
    }
    out
}
