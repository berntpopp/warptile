//! `PAF + FASTA` (and linear-segment `GAF + FASTA`) *de novo* assembly ingestion via
//! [`warptile_capsule::PafGafAssemblyCapsule`].
//!
//! Streams assembly query contigs (`FASTA` / `.fa.gz`), reference contigs (`FASTA` / `.fa.gz`),
//! optional `Flagger`/`Merqury` QV callability BED intervals (in either reference or assembly
//! contig coordinates), and `cg:Z:`-tagged `PAF`/`GAF` alignments, projecting SNVs, small indels,
//! symbolic `<DEL>` + spanning deletions (`*`), and `>= 50 bp` content-addressed
//! [`warptile_core::AllelePayload::NovelAssemblySeq`] (VRS `sha512t24u`) records into a standard
//! haploid [`WarpCapsuleData`].

#[path = "paf_assembly_io.rs"]
mod io;

use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufRead as _, BufReader};
use std::path::Path;

use io::{
    MAX_TOTAL_TEXT_BYTES, PafLineFilter, alignment_coverage_spans, classify_paf_line,
    intersect_ref_blocks_with_spans, lift_query_qv_interval, mask_multi_covered,
    open_maybe_gz_bounded, overlaps_any, subtract_intervals_from_callable,
    synthesize_aligned_ref_blocks,
};
pub use io::{parse_flagger_qv_bed, read_fasta_contigs};
use warptile_capsule::{AlignmentFormat, CapsuleMode, PafGafAssemblyCapsule, WarpCapsuleData};
use warptile_core::{
    AssemblyCapsule as _, CallsetId, ContigId, CoordSystemDigest, CoreError, GlobalSubjectId,
    LocusAnchor, ModalitySlot, PartitionKind, PloidyException,
};

use crate::contig::ContigRegistry;

/// Default minimum PAF mapping quality (`MAPQ`) required to accept a primary alignment.
pub const DEFAULT_PAF_MIN_MAPQ: u8 = 5;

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
    /// Minimum `MAPQ` required for PAF alignments (default [`DEFAULT_PAF_MIN_MAPQ`]).
    pub min_mapq: u8,
}

/// Summary metrics emitted after ingesting a `PAF + FASTA` assembly.
#[derive(Debug, Clone)]
pub struct PafAssemblyIngestResult {
    /// Sample name registered in the catalog / sample table.
    pub sample_name: String,
    /// Projected haploid capsule payload ready for sealing and catalog submission.
    pub data: WarpCapsuleData,
    /// Number of assembly query contigs loaded.
    pub query_contigs: u32,
    /// Number of reference contigs loaded.
    pub ref_contigs: u32,
    /// Number of accepted primary `PAF`/`GAF` alignments projected.
    pub alignments: u32,
    /// Number of secondary/inversion alignments skipped (`tp:A:S` / `tp:A:i`).
    pub skipped_secondary: u32,
    /// Number of alignments skipped for `MAPQ < min_mapq`.
    pub skipped_low_mapq: u32,
    /// Number of `Flagger`/`Merqury` QV intervals applied (after lifting if assembly-coord).
    pub qv_intervals: u32,
}

/// Ingests a `PAF` (or linear-segment `GAF`) alignment file together with query assembly `FASTA`,
/// reference `FASTA`, and optional `Flagger`/`Merqury` QV BED (reference or assembly coordinates)
/// into a haploid [`PafAssemblyIngestResult`].
///
/// # Errors
/// Returns [`CoreError`] on I/O, FASTA/PAF/BED parsing, CIGAR validation, or projection errors.
#[expect(
    clippy::too_many_lines,
    reason = "sequential FASTA/PAF/Flagger BED ingestion, overlap/MAPQ filtering, and haploid projection"
)]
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
    let query_names: BTreeSet<&str> = query_contigs.iter().map(|(n, _)| n.as_str()).collect();

    let mut capsule = PafGafAssemblyCapsule::from_contig_sequences(
        &opts.haplotype,
        opts.coord_system,
        &query_contigs,
    )?;
    let mut ref_name_to_id: BTreeMap<String, ContigId> = BTreeMap::new();
    for (name, seq) in &ref_contigs {
        let cid = contigs.register(name)?;
        capsule.add_reference_sequence(name, cid, seq);
        ref_name_to_id.insert(name.clone(), cid);
    }

    // 1. Read & filter PAF alignments first (skip secondary `tp:A:S` and `MAPQ < min_mapq`).
    let mut reader = BufReader::new(open_maybe_gz_bounded(paf_path, MAX_TOTAL_TEXT_BYTES)?);
    let mut line = String::new();
    let mut aln_count = 0_u32;
    let mut skipped_secondary = 0_u32;
    let mut skipped_low_mapq = 0_u32;
    let mut total_paf_bytes = 0_u64;
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| CoreError::Storage(format!("read PAF {}: {e}", paf_path.display())))?;
        if n == 0 {
            break;
        }
        total_paf_bytes = total_paf_bytes.saturating_add(u64::try_from(n).unwrap_or(u64::MAX));
        if total_paf_bytes > MAX_TOTAL_TEXT_BYTES {
            return Err(CoreError::Codec(format!(
                "PAF {} exceeds maximum size ({MAX_TOTAL_TEXT_BYTES} bytes)",
                paf_path.display()
            )));
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        match classify_paf_line(trimmed, opts.min_mapq) {
            PafLineFilter::SkipSecondary => {
                skipped_secondary = skipped_secondary.saturating_add(1);
                continue;
            }
            PafLineFilter::SkipLowMapq => {
                skipped_low_mapq = skipped_low_mapq.saturating_add(1);
                continue;
            }
            PafLineFilter::Keep => {}
        }
        capsule.add_alignment_line(trimmed, opts.format)?;
        aln_count = aln_count.saturating_add(1);
    }
    if aln_count == 0 {
        return Err(CoreError::Codec(format!(
            "PAF {} contains no accepted primary alignment records (skipped_secondary={skipped_secondary}, skipped_low_mapq={skipped_low_mapq})",
            paf_path.display()
        )));
    }

    // 2. Load optional Flagger/Merqury QV BED (accepting ref coords or lifting query coords).
    let raw_qv = match flagger_bed_path {
        Some(bed) => parse_flagger_qv_bed(bed)?,
        None => Vec::new(),
    };
    let mut resolved_qv = Vec::with_capacity(raw_qv.len());
    for iv in raw_qv {
        if ref_name_to_id.contains_key(&iv.contig_name) {
            resolved_qv.push(iv);
        } else if query_names.contains(iv.contig_name.as_str()) {
            resolved_qv.extend(lift_query_qv_interval(&iv, capsule.alignments()));
        } else {
            return Err(CoreError::Codec(format!(
                "Flagger BED contig {:?} matches neither a reference nor an assembly query contig",
                iv.contig_name
            )));
        }
    }
    let qv_ct = u32::try_from(resolved_qv.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "Flagger QV interval count",
    })?;
    for iv in resolved_qv {
        capsule.add_qv_interval(iv)?;
    }

    // 3. Project variants, cut reference blocks using original deletion spans BEFORE filtering
    //    multiply-covered spans (M-2), and honor explicit `--flagger-bed` even if 0 intervals lift (M-3).
    let (aligned_spans, multi_covered) =
        alignment_coverage_spans(capsule.alignments(), &ref_name_to_id);
    let (mut records, mut spanning_deletions) = capsule.project_variants()?;

    let raw_ref_blocks = if flagger_bed_path.is_some() {
        if qv_ct == 0 {
            Vec::new()
        } else {
            intersect_ref_blocks_with_spans(capsule.to_reference_blocks()?, &aligned_spans)
        }
    } else {
        synthesize_aligned_ref_blocks(&aligned_spans)
    };
    let mut ref_blocks = subtract_intervals_from_callable(raw_ref_blocks, &spanning_deletions);

    if multi_covered.values().any(|v| !v.is_empty()) {
        records.retain(|rec| match rec.anchor {
            LocusAnchor::Linear {
                contig,
                pos_0based,
                ref_len,
            } => multi_covered.get(&contig).is_none_or(|spans| {
                !overlaps_any(spans, pos_0based, pos_0based.saturating_add(ref_len.max(1)))
            }),
            _ => true,
        });
        spanning_deletions.retain(|del| {
            multi_covered
                .get(&del.contig)
                .is_none_or(|spans| !overlaps_any(spans, del.start_0based, del.end_0based_excl))
        });
        ref_blocks = mask_multi_covered(ref_blocks, &multi_covered);
    }
    for span in &mut spanning_deletions {
        if span.called_ploidy.is_none() {
            span.called_ploidy = Some(1);
        }
    }
    // Enforce haploid ploidy on every assembly reference block (H9).
    for block in &mut ref_blocks {
        block.attrs.ploidy = Some(PloidyException::Haploid);
    }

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
        skipped_secondary,
        skipped_low_mapq,
        qv_intervals: qv_ct,
    })
}
