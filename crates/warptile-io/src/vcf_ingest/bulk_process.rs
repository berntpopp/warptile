//! Per-sample and parallel batch genotype processing for bulk VCF ingest.

use rayon::prelude::*;
use warptile_capsule::WarpCapsuleData;
use warptile_core::{CoreError, OneCopy};

use super::super::bulk_runs::{CallabilityRun, RefEvidence};
use super::super::bulk_sparse::RefPlan;
use super::super::cells::Cell;
use super::super::fields::SampleFields;
use super::super::genotype::GtCell;
use super::super::record::{EmitMode, SampleSink, apply_site_to_sample, ploidy_override};
use super::super::source::at_line;
use super::{LineContext, ParsedLine, sample_chunk};

/// Applies `lines` to one sample, as [`process_batch`] does for all of them.
pub(in crate::vcf_ingest) fn process_one_sample(
    lines: &[ParsedLine<'_>],
    ctx: LineContext<'_>,
    sample: usize,
    capsule: &mut WarpCapsuleData,
    run: &mut CallabilityRun,
) -> Result<(), CoreError> {
    let mode = EmitMode {
        options: ctx.options,
        collapse_hom_ref: true,
        kept: &[],
    };
    let mut sink = SampleSink { capsule, run };
    for line in lines {
        process_sample(line, sample, mode, &mut sink)
            .map_err(|e| at_line(e, ctx.unit, line.number))?;
    }
    Ok(())
}

/// Converts `lines` into every sample's capsule and run state.
pub(in crate::vcf_ingest) fn process_batch(
    lines: &[ParsedLine<'_>],
    ctx: LineContext<'_>,
    collapse_hom_ref: bool,
    capsules: &mut [(String, WarpCapsuleData)],
    run_states: &mut [CallabilityRun],
) -> Result<(), CoreError> {
    let mode = EmitMode {
        options: ctx.options,
        collapse_hom_ref,
        kept: &[],
    };
    let plan = RefPlan::new(lines, run_states.first().is_some_and(|r| r.bridge));
    let chunk = sample_chunk(capsules.len());
    capsules
        .par_chunks_mut(chunk)
        .zip(run_states.par_chunks_mut(chunk))
        .enumerate()
        .try_for_each(|(chunk_idx, (cap_chunk, run_chunk))| {
            let base = chunk_idx.saturating_mul(chunk);
            // Lines applied so far, per sample. Skipped lines are hom-ref for that sample.
            let count = cap_chunk.len();
            let mut done = vec![0_usize; count];
            for (idx, line) in lines.iter().enumerate() {
                let mut apply = |sample: usize| {
                    let offset = sample.saturating_sub(base);
                    let (Some((name, capsule)), Some(run), Some(done)) = (
                        cap_chunk.get_mut(offset),
                        run_chunk.get_mut(offset),
                        done.get_mut(offset),
                    ) else {
                        return Ok(());
                    };
                    plan.extend(lines, *done..idx, capsule, run);
                    *done = idx.saturating_add(1);
                    let first_record = capsule.records.len();
                    let mut sink = SampleSink { capsule, run };
                    process_sample(line, sample, mode, &mut sink)
                        .and_then(|()| line.note_site_call(sample, first_record, capsule))
                        .map_err(|e| {
                            at_line(e, &format!("{} {}, sample", ctx.unit, line.number), name)
                        })
                };
                let samples = base..base.saturating_add(count);
                match line.samples.listed_cells().filter(|_| line.usual.is_some()) {
                    Some(cells) if collapse_hom_ref => {
                        let index = |c: &GtCell| usize::try_from(c.sample).unwrap_or(usize::MAX);
                        let from = cells.partition_point(|c| index(c) < samples.start);
                        let others = cells.iter().skip(from).map(index);
                        others
                            .take_while(|s| *s < samples.end)
                            .try_for_each(&mut apply)?;
                    }
                    _ => samples.into_iter().try_for_each(&mut apply)?,
                }
            }
            for (((_, capsule), run), done) in cap_chunk.iter_mut().zip(run_chunk).zip(done) {
                plan.extend(lines, done..lines.len(), capsule, run);
            }
            Ok(())
        })
}

fn process_sample(
    line: &ParsedLine<'_>,
    sample: usize,
    mode: EmitMode<'_>,
    sink: &mut SampleSink<'_>,
) -> Result<(), CoreError> {
    let kept = line.own_of(sample);
    let mode = EmitMode { kept, ..mode };
    // A sites-only file has one placeholder capsule and no genotype columns.
    let Some(cell) = line.samples.cell(sample) else {
        return apply_site_to_sample(&line.site, &SampleFields::missing_call(), mode, sink);
    };
    let may_be_plain = mode.collapse_hom_ref && line.fast_eligible && kept.is_empty();
    if may_be_plain && apply_plain_cell(line, cell, mode, sink)? {
        return Ok(());
    }
    process_full_sample(line, sample, mode, sink)
}

/// Applies no-calls and hom-ref calls that need no record. `false`, leaving `sink` untouched, for
/// all others.
pub(super) fn apply_plain_cell(
    line: &ParsedLine<'_>,
    cell: Cell,
    mode: EmitMode<'_>,
    sink: &mut SampleSink<'_>,
) -> Result<bool, CoreError> {
    let site = &line.site;
    let gt = cell.gt;
    if gt.is_no_call() {
        sink.run.no_call(site, gt.is_phased(), sink.capsule);
        return Ok(true);
    }
    let Some(hom_ref) = cell.plain_ref().filter(|_| line.has_plain_refs) else {
        return Ok(false);
    };
    let one_copy = if hom_ref.copies == 1 {
        OneCopy::Haploid
    } else {
        OneCopy::Unknown
    };
    let ploidy = ploidy_override(site, hom_ref.copies)?;
    let evidence = RefEvidence::new(hom_ref.gq, hom_ref.depth, ploidy, mode.options)
        .with_phased(gt.is_phased())
        .with_one_copy(one_copy);
    sink.run.push_call(site, evidence, sink.capsule, |_| false);
    Ok(true)
}

pub(super) fn process_full_sample(
    line: &ParsedLine<'_>,
    sample: usize,
    mode: EmitMode<'_>,
    sink: &mut SampleSink<'_>,
) -> Result<(), CoreError> {
    let site = &line.site;
    let notes = &mode.options.notes;
    let mut fields = line.samples.fields(sample, &line.format, notes)?;
    if line.format.has_cn() && fields.normalize_gcnv_gt(site, line.format.is_gcnv()) {
        notes.add_called_genotypes(1);
        notes.add_called_from_cn();
    }
    let allele_count = site.alts.len();
    let too_large = |a: &u16| usize::from(*a) > allele_count;
    if let Some(bad) = fields.gt.alleles.iter().flatten().find(|a| too_large(a)) {
        return Err(CoreError::Codec(format!(
            "genotype allele {bad} exceeds the {allele_count} ALT alleles"
        )));
    }
    if line.format.dp.is_none() {
        fields.dp = site.info_dp;
    }
    if let Some(remap) = &site.old_to_new_allele {
        fields.remap_alleles(remap)?;
    }
    apply_site_to_sample(site, &fields, mode, sink)
}
