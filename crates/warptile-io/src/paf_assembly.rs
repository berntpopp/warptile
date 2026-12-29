//! `PAF + FASTA` (and linear-segment `GAF + FASTA`) *de novo* assembly ingestion via
//! [`warptile_capsule::PafGafAssemblyCapsule`].
//!
//! Streams assembly query contigs (`FASTA` / `.fa.gz`), reference contigs (`FASTA` / `.fa.gz`),
//! optional `Flagger`/`Merqury` QV callability BED intervals, and `cg:Z:`-tagged `PAF`/`GAF`
//! alignments, projecting SNVs, small indels, symbolic `<DEL>` + spanning deletions (`*`), and
//! `>= 50 bp` content-addressed [`warptile_core::AllelePayload::NovelAssemblySeq`] (VRS
//! `sha512t24u`) records into a standard [`crate::IngestedCallset`].

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead as _, BufReader, Read as _};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use warptile_capsule::{
    AlignmentFormat, CapsuleMode, MAX_ASSEMBLY_CONTIG_BYTES, PafGafAssemblyCapsule, WarpCapsuleData,
};
use warptile_core::{
    AssemblyCapsule as _, CallabilityBand, CallsetId, CoordSystemDigest, CoreError, FlaggerState,
    GlobalSubjectId, HaploidQvInterval, ModalitySlot, PartitionKind, RefBlockAttrs,
    ReferenceBlockInterval,
};

use crate::contig::ContigRegistry;

/// Options controlling `PAF + FASTA` assembly ingestion.
#[derive(Debug, Clone)]
pub struct PafAssemblyOptions {
    /// Haplotype label embedded into `ASM_HAP` extension tags (e.g. `"HG002.hap1"`).
    pub haplotype: String,
    /// Sample name registered in the catalog / sample table.
    pub sample_name: String,
    /// Coordinate system digest (`GRCh38`, `T2T-CHM13v2.0`, etc.).
    pub coord_system: CoordSystemDigest,
    /// Assigned callset identifier.
    pub callset_id: CallsetId,
    /// Assigned global subject identifier.
    pub subject: GlobalSubjectId,
    /// Sequencing/assay modality slot (typically [`ModalitySlot::DeNovoAssembly`]).
    pub modality: ModalitySlot,
    /// Capsule fidelity mode.
    pub mode: CapsuleMode,
    /// Germline vs. somatic partition.
    pub partition: PartitionKind,
    /// Alignment format (`Paf` or linear-segment `Gaf`).
    pub format: AlignmentFormat,
}

/// Summary metrics emitted after ingesting a `PAF + FASTA` assembly.
#[derive(Debug, Clone)]
pub struct PafAssemblyIngestResult {
    /// Sample name registered in the catalog / sample table.
    pub sample_name: String,
    /// Projected capsule payload (`records`, `ref_blocks`, `spanning_deletions`) ready for sealing
    /// and catalog submission.
    pub data: WarpCapsuleData,
    /// Number of assembly query contigs loaded.
    pub query_contigs: u32,
    /// Number of reference contigs loaded.
    pub ref_contigs: u32,
    /// Number of valid `PAF`/`GAF` alignments projected.
    pub alignments: u32,
    /// Number of `Flagger`/`Merqury` QV intervals applied.
    pub qv_intervals: u32,
}

/// Opens a plain or gzip-compressed text file for buffered line reading.
fn open_maybe_gz(path: &Path) -> Result<Box<dyn std::io::BufRead>, CoreError> {
    let mut file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
    let mut magic = [0_u8; 2];
    let n = file
        .read(&mut magic)
        .map_err(|e| CoreError::Storage(format!("peek {}: {e}", path.display())))?;
    let file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("reopen {}: {e}", path.display())))?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

/// Reads all records from a plain or `.gz` FASTA file into `(contig_name, uppercase_bases)` pairs.
///
/// Enforces [`MAX_ASSEMBLY_CONTIG_BYTES`] per contig to bound memory usage.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors or [`CoreError::Codec`] on malformed or oversized
/// FASTA inputs.
pub fn read_fasta_contigs(path: &Path) -> Result<Vec<(String, Vec<u8>)>, CoreError> {
    let mut reader = open_maybe_gz(path)?;
    let mut contigs: Vec<(String, Vec<u8>)> = Vec::new();
    let mut current_name: Option<String> = None;
    let mut current_seq: Vec<u8> = Vec::new();
    let mut line = String::new();
    loop {
        line.clear();
        let bytes = reader
            .read_line(&mut line)
            .map_err(|e| CoreError::Storage(format!("read FASTA {}: {e}", path.display())))?;
        if bytes == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(header) = trimmed.strip_prefix('>') {
            if let Some(name) = current_name.take() {
                contigs.push((name, std::mem::take(&mut current_seq)));
            }
            let name = header
                .split_whitespace()
                .next()
                .filter(|s| !s.is_empty())
                .ok_or_else(|| {
                    CoreError::Codec(format!("empty FASTA header in {}", path.display()))
                })?;
            current_name = Some(name.to_owned());
        } else {
            if current_name.is_none() {
                return Err(CoreError::Codec(format!(
                    "FASTA {} contains sequence bases before first '>' header",
                    path.display()
                )));
            }
            for &b in trimmed.as_bytes() {
                if !b.is_ascii_whitespace() {
                    current_seq.push(b.to_ascii_uppercase());
                }
            }
            if u64::try_from(current_seq.len()).unwrap_or(u64::MAX) > MAX_ASSEMBLY_CONTIG_BYTES {
                return Err(CoreError::Codec(format!(
                    "FASTA contig {:?} exceeds maximum length ({MAX_ASSEMBLY_CONTIG_BYTES} bp)",
                    current_name.as_deref().unwrap_or("")
                )));
            }
        }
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

/// Parses an optional `Flagger`/`Merqury` haploid QV BED file:
/// `contig\tstart\tend\tstate[\tmerqury_qv]`.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on malformed lines.
pub fn parse_flagger_qv_bed(path: &Path) -> Result<Vec<HaploidQvInterval>, CoreError> {
    let mut reader = open_maybe_gz(path)?;
    let mut intervals = Vec::new();
    let mut line = String::new();
    let mut line_no = 0_u64;
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| CoreError::Storage(format!("read Flagger BED {}: {e}", path.display())))?;
        if n == 0 {
            break;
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

/// Ingests a `PAF` (or linear-segment `GAF`) alignment file together with query assembly `FASTA`,
/// reference `FASTA`, and optional `Flagger`/`Merqury` QV BED into a [`PafAssemblyIngestResult`].
///
/// # Errors
/// Returns [`CoreError`] on I/O, FASTA/PAF/BED parsing, CIGAR validation, or projection errors.
pub fn ingest_paf_assembly(
    paf_path: &Path,
    query_fasta_path: &Path,
    ref_fasta_path: &Path,
    flagger_bed_path: Option<&Path>,
    opts: &PafAssemblyOptions,
    contigs: &mut ContigRegistry,
) -> Result<PafAssemblyIngestResult, CoreError> {
    let query_contigs = read_fasta_contigs(query_fasta_path)?;
    let ref_contigs = read_fasta_contigs(ref_fasta_path)?;
    let query_ct = u32::try_from(query_contigs.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PAF query contig count",
    })?;
    let ref_ct = u32::try_from(ref_contigs.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PAF reference contig count",
    })?;

    let mut capsule = PafGafAssemblyCapsule::from_contig_sequences(
        &opts.haplotype,
        opts.coord_system,
        &query_contigs,
    )?;
    let mut ref_name_to_id: BTreeMap<String, warptile_core::ContigId> = BTreeMap::new();
    for (name, seq) in &ref_contigs {
        let cid = contigs.register(name)?;
        capsule.add_reference_sequence(name, cid, seq);
        ref_name_to_id.insert(name.clone(), cid);
    }

    let qv_intervals = match flagger_bed_path {
        Some(bed) => parse_flagger_qv_bed(bed)?,
        None => Vec::new(),
    };
    let qv_ct = u32::try_from(qv_intervals.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "Flagger QV interval count",
    })?;
    for iv in qv_intervals {
        capsule.add_qv_interval(iv)?;
    }

    let mut reader = open_maybe_gz(paf_path)?;
    let mut line = String::new();
    let mut aln_count = 0_u32;
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| CoreError::Storage(format!("read PAF {}: {e}", paf_path.display())))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        capsule.add_alignment_line(trimmed, opts.format)?;
        aln_count = aln_count.saturating_add(1);
    }
    if aln_count == 0 {
        return Err(CoreError::Codec(format!(
            "PAF {} contains no alignment records",
            paf_path.display()
        )));
    }

    let (records, mut spanning_deletions) = capsule.project_variants()?;
    for span in &mut spanning_deletions {
        if span.called_ploidy.is_none() {
            span.called_ploidy = Some(1);
        }
    }
    let raw_ref_blocks = if capsule.flagger_qv_intervals().is_empty() {
        synthesize_aligned_ref_blocks(capsule.alignments(), &ref_name_to_id)
    } else {
        capsule.to_reference_blocks()?
    };
    let ref_blocks = subtract_spanning_deletions(raw_ref_blocks, &spanning_deletions);

    let mut data = WarpCapsuleData::new(opts.callset_id, opts.subject, opts.modality, opts.mode);
    data.partition = opts.partition;
    data.records = records;
    data.ref_blocks = ref_blocks;
    data.spanning_deletions = spanning_deletions;

    Ok(PafAssemblyIngestResult {
        sample_name: opts.sample_name.clone(),
        data,
        query_contigs: query_ct,
        ref_contigs: ref_ct,
        alignments: aln_count,
        qv_intervals: qv_ct,
    })
}

/// Removes deleted `[start, end)` intervals covered by `spanning_deletions` from reference
/// callability blocks so Axis-3 inferred spanning deletions (`*`) are not shadowed by explicit
/// HOM-REF blocks over the deleted bases.
fn subtract_spanning_deletions(
    ref_blocks: Vec<ReferenceBlockInterval>,
    spanning_deletions: &[warptile_core::SpanningDeletionInterval],
) -> Vec<ReferenceBlockInterval> {
    if spanning_deletions.is_empty() {
        return ref_blocks;
    }
    let mut holes_by_contig: BTreeMap<warptile_core::ContigId, Vec<(u32, u32)>> = BTreeMap::new();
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

/// Builds coalesced `Band3HighPass` reference blocks covering each aligned reference interval when
/// no explicit `Flagger`/`Merqury` BED track was supplied.
fn synthesize_aligned_ref_blocks(
    alignments: &[warptile_capsule::AssemblyAlignment],
    ref_ids: &BTreeMap<String, warptile_core::ContigId>,
) -> Vec<ReferenceBlockInterval> {
    let mut by_contig: BTreeMap<warptile_core::ContigId, Vec<(u32, u32)>> = BTreeMap::new();
    for aln in alignments {
        if let Some(&contig) = ref_ids.get(&aln.target_name)
            && aln.target_start < aln.target_end
        {
            by_contig
                .entry(contig)
                .or_default()
                .push((aln.target_start, aln.target_end));
        }
    }
    let mut out = Vec::new();
    for (contig, mut spans) in by_contig {
        spans.sort_unstable();
        let mut merged: Vec<(u32, u32)> = Vec::with_capacity(spans.len());
        for (s, e) in spans {
            match merged.last_mut() {
                Some(last) if s <= last.1 => last.1 = last.1.max(e),
                _ => merged.push((s, e)),
            }
        }
        for (start_0based, end_0based_excl) in merged {
            out.push(ReferenceBlockInterval {
                contig,
                start_0based,
                end_0based_excl,
                band: CallabilityBand::Band3HighPass,
                min_dp: 1,
                min_gq: 40,
                attrs: RefBlockAttrs::default(),
            });
        }
    }
    out
}
