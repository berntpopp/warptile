//! Parallel `VCF` line processing shared by every ingest path.
//!
//! Lines arrive in batches. Sequential contig/site state is updated once per line, sample columns
//! are split and `AlleleUid`s computed in parallel, and sample chunks are converted in parallel
//! with allocation-free fast paths for no-calls, plain hom-ref calls, and biallelic ALT calls.

use std::borrow::Cow;

use rayon::prelude::*;
use warptile_capsule::WarpCapsuleData;
use warptile_core::{CoreError, GenotypeCall, OneCopy, PartitionKind};

use super::VcfIngestOptions;
use super::bcf_columns::BcfColumns;
use super::bulk_parse::{HeaderInfo, parse_raw_info};
use super::bulk_reads::reads_of_line;
use super::bulk_runs::{CallabilityRun, RefEvidence};
use super::bulk_sparse::RefPlan;
use super::cells::{Cell, Cells, Samples};
use super::fields::SampleFields;
use super::format_fields::FormatLayout;
use super::genotype::{Gt, GtCell, ListedGts};
use super::notes::IngestNotes;
use super::own_calls::{COMPLETE, OwnCall};
use super::record::{EmitMode, SampleSink, apply_site_to_sample, ploidy_override};
use super::site::{IngestStreamState, SiteContext, StagedLine, precompute_site_alts, stage_line};
use super::source::{NumberedLine, at_line};
use super::text_cells::{TextColumns, list_genotypes};
use crate::contig::ContigRegistry;
use crate::site_list::{SiteListBuilder, SiteReads};

/// Largest number of samples that a thread takes through all lines of a batch in a row.
const MAX_SAMPLE_CHUNK: usize = 256;

/// Samples per chunk, so that all threads have work in cohorts of some thousands too.
fn sample_chunk(samples: usize) -> usize {
    let chunks = rayon::current_num_threads().saturating_mul(4);
    samples.div_ceil(chunks).clamp(16, MAX_SAMPLE_CHUNK)
}

pub(super) struct ParsedLine<'a> {
    pub(super) number: u64,
    pub(super) site: SiteContext,
    /// Raw `INFO` column.
    pub(super) info: &'a str,
    pub(super) format: FormatLayout,
    pub(super) samples: Samples<'a>,
    /// What every genotype says that is not listed.
    pub(super) usual: Option<RefEvidence>,
    /// The line can be stored as columns.
    is_columnar: bool,
    /// The line has nothing that a plain call could carry besides quality and depth.
    fast_eligible: bool,
    /// Its other fields are of no use for plain hom-ref calls.
    has_plain_refs: bool,
    /// Usual hom-ref genotype of the line, for lines of a site list.
    pub(super) usual_ref: Gt,
    /// Number of the line in the site list.
    listed: Option<u32>,
    /// Partition of all calls of the line.
    partition: PartitionKind,
    /// Of which samples the line has the reads, for a site list.
    reads: Option<SiteReads>,
    /// Calls that are less complete than others at the position of the allele, by sample.
    pub(super) own: Vec<OwnCall>,
}

/// Parsing context of one input file.
#[derive(Clone, Copy)]
pub(super) struct LineContext<'a> {
    pub(super) options: &'a VcfIngestOptions,
    pub(super) header: &'a HeaderInfo,
    /// Word used in front of line numbers in errors.
    pub(super) unit: &'static str,
    /// Keep lines of which only the genotypes are stored for columns where possible.
    pub(super) list_cells: bool,
    /// Number the lines in a site list.
    pub(super) list_sites: bool,
    /// Find out which genotypes have reads.
    pub(super) list_reads: bool,
}

impl ParsedLine<'_> {
    /// Genotype of a sample column, of any length; `None` if it is malformed.
    pub(super) fn genotype(&self, sample: usize) -> Option<GenotypeCall> {
        self.samples.genotype(sample, &self.format)
    }

    /// Called copies of the genotype of `sample`, at most [`COMPLETE`]. A malformed one, which is
    /// reported later, has none.
    pub(super) fn called_copies(&self, sample: usize) -> Option<u8> {
        let copies = self.samples.cell(sample)?.gt.called_copies();
        let of_long = || Some(self.genotype(sample)?.called_ploidy());
        Some(copies.or_else(of_long).unwrap_or(0).min(COMPLETE))
    }

    pub(super) fn is_germline(&self) -> bool {
        self.partition == PartitionKind::GermlineDiploid
    }

    /// Ascending samples whose genotype has fewer than two called copies, and their number.
    pub(super) fn incomplete_calls(&self, samples: usize) -> Vec<(u32, u8)> {
        let incomplete = |sample: u32| {
            let copies = self.called_copies(usize::try_from(sample).ok()?)?;
            (copies < COMPLETE).then_some((sample, copies))
        };
        if let Some(cells) = self.samples.listed_cells() {
            return cells.iter().filter_map(|c| incomplete(c.sample)).collect();
        }
        (0_u32..).take(samples).filter_map(incomplete).collect()
    }

    /// Whether the samples of a reference block have lengths of their own.
    pub(super) const fn has_block_lengths(&self) -> bool {
        self.format.len.is_some()
    }

    /// Exclusive end of a reference block for `sample`; just `POS` where the end is malformed.
    pub(super) fn block_end(&self, sample: usize) -> u32 {
        let len = self.format.len;
        let len = len.and_then(|at| self.samples.number(sample, at));
        let end = self.site.ref_block_end(len);
        end.unwrap_or_else(|_| self.site.pos_0based.saturating_add(1))
    }

    /// Makes [`process_batch`] look at the cell of `sample`, even if it is the usual one.
    pub(super) fn list_sample(&mut self, sample: u32) {
        // Lines for columns have no records.
        if let (Cells::Listed(list), false) = (&mut self.samples.cells, self.is_columnar) {
            list.add(sample);
        }
    }

    /// Entries of [`Self::own`] of one sample.
    fn own_of(&self, sample: usize) -> &[OwnCall] {
        let (false, Ok(sample)) = (self.own.is_empty(), u32::try_from(sample)) else {
            return &[];
        };
        let start = self.own.partition_point(|o| o.sample < sample);
        let end = self.own.partition_point(|o| o.sample <= sample);
        self.own.get(start..end).unwrap_or_default()
    }

    /// Genotypes other than the usual one of a line that can be stored as columns, but for its
    /// [`GtPlanes`](super::gt_planes::GtPlanes).
    pub(super) fn listed_cells(&self) -> Option<&[GtCell]> {
        self.samples.listed_cells().filter(|_| self.is_columnar)
    }

    /// All genotypes other than the usual one of such a line.
    pub(super) fn all_cells(&self) -> Cow<'_, [GtCell]> {
        self.samples
            .list()
            .map_or_else(Cow::default, ListedGts::all_cells)
    }

    /// The line as [`process_batch`] takes it.
    pub(super) fn without_planes(mut self) -> Self {
        if let Cells::Listed(list) = self.samples.cells {
            self.samples.cells = Cells::Listed(list.without_planes());
        }
        self
    }

    /// Whether the cells that are not listed are phased.
    pub(super) fn unlisted_phased(&self) -> bool {
        self.samples.list().is_some_and(|l| l.usual.is_phased())
    }

    /// Detaches a line that can be stored as columns from its input buffer. `INFO` is dropped.
    pub(super) fn detach(self) -> Option<ParsedLine<'static>> {
        Some(ParsedLine {
            samples: self.samples.detach()?,
            info: "",
            number: self.number,
            site: self.site,
            format: self.format,
            usual: self.usual,
            is_columnar: self.is_columnar,
            has_plain_refs: self.has_plain_refs,
            fast_eligible: self.fast_eligible,
            usual_ref: self.usual_ref,
            listed: self.listed,
            partition: self.partition,
            reads: None,
            own: Vec::new(),
        })
    }

    /// Adds the line to `list`, unless it is a reference block, which capsules keep themselves.
    pub(super) fn list_in(&mut self, list: &mut SiteListBuilder) -> Result<(), CoreError> {
        if !self.site.is_block_record() {
            let mut site = self.site.listed(self.usual_ref.is_phased());
            site.reads = self.reads.take();
            self.listed = Some(list.push(Some(&site))?);
        }
        Ok(())
    }

    /// Adds what the line says about reads to `list`, with the alleles it names.
    pub(super) fn list_reads_in(&mut self, list: &mut SiteListBuilder) -> Result<(), CoreError> {
        if self.site.is_reference_only() {
            return Ok(());
        }
        let mut site = self.site.listed(false);
        site.reads = self.reads.take();
        (site.record_id, site.qual, site.filter, site.end) = (None, None, None, None);
        // Which samples have a `*` is not to be found out from the list.
        site.alts.retain(|alt| alt.as_deref() != Some("*"));
        list.push(Some(&site)).map(|_| ())
    }

    /// Notes the genotype of `sample` and the records from `first_record` on, which it produced, in
    /// the capsule. Plain calls of the usual hom-ref genotype are left out.
    fn note_site_call(
        &self,
        sample: usize,
        first_record: usize,
        capsule: &mut WarpCapsuleData,
    ) -> Result<(), CoreError> {
        let (Some(line), Some(cell)) = (self.listed, self.samples.cell(sample)) else {
            return Ok(());
        };
        let is_usual = cell.gt == self.usual_ref;
        if is_usual && capsule.records.len() == first_record {
            return Ok(());
        }
        let (Some(calls), Some(mut gt)) = (&mut capsule.site_calls, self.genotype(sample)) else {
            return Ok(());
        };
        let new = capsule.records.get(first_record..).unwrap_or_default();
        for allele in gt.alleles.iter_mut().flatten() {
            *allele = self.site.stored_allele(*allele);
        }
        let records: Vec<u16> = new.iter().map(|r| r.source_alt_index).collect();
        calls.push(line, &gt, &records)
    }
}

/// Parses a batch of lines: contig and ordering state sequentially, everything else in parallel.
pub(super) fn parse_batch<'a>(
    lines: &'a [NumberedLine<'_>],
    ctx: LineContext<'_>,
    state: &mut IngestStreamState,
    contigs: &mut ContigRegistry,
) -> Result<Vec<ParsedLine<'a>>, CoreError> {
    let mut staged = Vec::with_capacity(lines.len());
    for line in lines {
        let item = stage_line(&line.text, state, contigs)
            .map_err(|e| at_line(e, ctx.unit, line.number))?;
        staged.push((line.number, (item, line.columns.as_ref())));
    }
    let mut parsed = staged
        .into_par_iter()
        .map(|(number, item)| {
            finish_line(number, item, ctx).map_err(|e| at_line(e, ctx.unit, number))
        })
        .collect::<Result<Vec<_>, _>>()?;
    for line in &mut parsed {
        state.note_call_positions(&mut line.site);
    }
    state
        .repeated
        .check(&parsed, ctx.header.sample_count, &ctx.options.notes);
    let samples = ctx.header.sample_count;
    record_batch_notes(&parsed, samples, &ctx.options.notes);
    state.open_blocks.note_own_calls(&mut parsed, samples);
    Ok(parsed)
}

/// Lines without `GT` that carry methylation, heteroplasmy, or per-sample somatic/VAF signals
/// rather than germline genotype calls.
fn is_non_gt_signal_line(line: &ParsedLine<'_>) -> bool {
    line.format.gt.is_none()
        && (line.format.has_special_flags
            || line.site.info_m5mc.is_some()
            || line.site.info_m5hmc.is_some()
            || (line.site.is_mito && line.format.has_reads()))
}

fn record_batch_notes(parsed: &[ParsedLine<'_>], expected_samples: usize, notes: &IngestNotes) {
    let mut data_lines = 0_u64;
    let mut called_genotypes = 0_u64;
    let mut gvcf_non_ref_lines = 0_u64;
    let mut uncalled_with_evidence = 0_u64;
    for line in parsed {
        if !line.is_germline() || is_non_gt_signal_line(line) {
            continue;
        }
        data_lines = data_lines.saturating_add(1);
        if line.site.gvcf_non_ref.is_some() {
            gvcf_non_ref_lines = gvcf_non_ref_lines.saturating_add(1);
        }
        let called = match &line.samples.cells {
            Cells::Listed(list) => {
                let missing = list.cells.iter().filter(|c| c.gt.is_no_call()).count();
                expected_samples.saturating_sub(missing)
            }
            Cells::All(cells) => cells
                .iter()
                .enumerate()
                .filter(|(i, cell)| {
                    if cell.gt.is_long() {
                        line.called_copies(*i).is_some_and(|n| n > 0)
                    } else {
                        !cell.gt.is_no_call()
                    }
                })
                .count(),
        };
        called_genotypes =
            called_genotypes.saturating_add(u64::try_from(called).unwrap_or(u64::MAX));
        if called == 0 {
            let has_evidence = line.format.has_likelihoods()
                || matches!(
                    &line.samples.cells,
                    Cells::All(cells) if cells.iter().copied().any(Cell::has_quality_or_depth)
                );
            if has_evidence {
                uncalled_with_evidence = uncalled_with_evidence.saturating_add(1);
            }
        }
    }
    notes.record_batch(
        data_lines,
        called_genotypes,
        gvcf_non_ref_lines,
        uncalled_with_evidence,
    );
}

fn finish_line<'a>(
    number: u64,
    (staged, columns): (StagedLine<'a>, Option<&'a BcfColumns>),
    ctx: LineContext<'_>,
) -> Result<ParsedLine<'a>, CoreError> {
    let StagedLine {
        mut site,
        info_str,
        format_str,
        sample_tail,
    } = staged;
    let options = ctx.options;
    parse_raw_info(info_str, options.strip_cohort_info, ctx.header, &mut site)?;
    precompute_site_alts(&mut site, options)?;

    let format = format_str.map_or_else(
        || Ok(FormatLayout::default()),
        |f| FormatLayout::parse(f, options, ctx.header),
    )?;
    let partition = if site.info_somatic {
        PartitionKind::SomaticDisjoint
    } else {
        options.partition
    };
    let fast_eligible = !site.is_reference_only()
        && options.partition == PartitionKind::GermlineDiploid
        && !site.info_somatic
        && !site.is_mito
        && site.info_m5mc.is_none()
        && site.info_m5hmc.is_none()
        && !format.has_special_flags
        && site.old_to_new_allele.is_none();
    let is_gt_only = options.storage_profile.is_gt_only();
    let has_one_field = format.gt == Some(0) && format.roles.len() == 1;
    // A profile without qualities keeps nothing of the other fields but the phase tags.
    let keeps_genotypes_only =
        ctx.list_cells && is_gt_only && format.gt == Some(0) && format.has_no_phase_tags;
    let expected = ctx.header.sample_count;
    let mut usual = None;
    let mut is_columnar = false;
    let mut samples = None;
    if fast_eligible && (has_one_field || keeps_genotypes_only) && expected > 0 {
        let ploidy = ploidy_override(&site, 2)?;
        let evidence = RefEvidence::new(None, site.info_dp, ploidy, options);
        is_columnar = ctx.list_cells
            && ploidy.is_none()
            && site.gvcf_non_ref.is_none()
            && evidence.is_high_pass();
        // Site lists hold the most frequent phase of lines with genotypes of other lengths, which
        // takes all cells.
        let is_listable = |list: &ListedGts| {
            !ctx.list_sites || list.cells.iter().all(|c| c.gt.is_short_diploid())
        };
        if (is_columnar || has_one_field)
            && let Some(list) = match (columns, sample_tail) {
                (Some(columns), _) => columns.list_genotypes(expected, site.alts.len()),
                (None, tail) => list_genotypes(tail.unwrap_or(""), expected, site.alts.len()),
            }
            .filter(is_listable)
        {
            usual = Some(evidence.with_phased(list.usual.is_phased()));
            let list = if is_columnar {
                list.with_planes(expected)
            } else {
                list.without_planes()
            };
            samples = Some(Samples::listed(list));
        }
    }
    let alleles = u32::try_from(site.alts.len()).unwrap_or(u32::MAX);
    let alleles = alleles.saturating_add(1);
    let depth = site.info_dp.filter(|_| format.dp.is_none());
    let samples = match (samples, columns, sample_tail) {
        (Some(samples), _, _) => samples,
        (None, Some(columns), _) => columns.read(&format, alleles, depth),
        (None, None, Some(tail)) => TextColumns::read(tail, &format, (expected, alleles), depth)?,
        (None, None, None) => Samples::none(),
    };
    if let Cells::All(cells) = &samples.cells
        && cells.len() != expected
    {
        return Err(CoreError::Codec(format!(
            "{} sample columns, but the header names {expected}",
            cells.len()
        )));
    }
    let usual_ref = Gt::hom_ref(ctx.list_sites && usual_phase(&samples, &format));
    let mut line = ParsedLine {
        number,
        site,
        info: info_str,
        has_plain_refs: is_gt_only || format.has_no_extra_tags,
        format,
        usual,
        is_columnar: is_columnar && usual.is_some(),
        samples,
        fast_eligible,
        usual_ref,
        listed: None,
        partition,
        reads: None,
        own: Vec::new(),
    };
    if ctx.list_reads && line.is_germline() {
        line.reads = reads_of_line(&line);
    }
    Ok(line)
}

/// Whether the plain hom-ref cells of a line, as far as they are not listed, are `0|0`.
fn usual_phase(samples: &Samples<'_>, format: &FormatLayout) -> bool {
    match &samples.cells {
        Cells::Listed(list) => list.usual.is_phased(),
        Cells::All(cells) => {
            let diploid = cells.iter().filter(|c| c.gt.ref_copies() == Some(2));
            let (count, phased) = diploid.fold((0_usize, 0_usize), |(count, phased), cell| {
                (count + 1, phased + usize::from(cell.gt.is_phased()))
            });
            format.gt == Some(0) && phased > count - phased
        }
    }
}

/// Applies `lines` to one sample, as [`process_batch`] does for all of them.
pub(super) fn process_one_sample(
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
pub(super) fn process_batch(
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
fn apply_plain_cell(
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

fn process_full_sample(
    line: &ParsedLine<'_>,
    sample: usize,
    mode: EmitMode<'_>,
    sink: &mut SampleSink<'_>,
) -> Result<(), CoreError> {
    let site = &line.site;
    let notes = &mode.options.notes;
    let mut fields = line.samples.fields(sample, &line.format, notes)?;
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

#[cfg(test)]
#[path = "bulk_tests.rs"]
mod tests;

#[cfg(test)]
mod batch_notes_tests {
    #![allow(clippy::unwrap_used)]

    use warptile_capsule::HeaderTemplateStore;

    use crate::contig::ContigRegistry;
    use crate::vcf_ingest::{VcfIngestOptions, ingest_vcf_str};

    #[test]
    fn somatic_and_non_gt_signal_lines_do_not_increment_germline_data_lines() {
        let vcf = concat!(
            "##fileformat=VCFv4.2\n",
            "##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description=\"Somatic\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n",
            "##FORMAT=<ID=M5mC,Number=1,Type=Integer,Description=\"5mC\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR\n",
            "chr1\t100\t.\tA\tG\t.\tPASS\tSOMATIC\tGT:DP\t./.:40\t./.:60\n",
            "chr1\t200\t.\tC\tT\t.\tPASS\t.\tM5mC:DP\t180:30\t200:35\n",
            "chrM\t300\t.\tG\tA\t.\tPASS\t.\tDP:AD\t100:90,10\t100:80,20\n",
        );
        let opts = VcfIngestOptions::default();
        let (mut headers, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::new());
        ingest_vcf_str(vcf, &opts, &mut headers, &mut contigs, None).unwrap();
        assert_eq!(opts.notes.data_lines(), 0);
        assert_eq!(opts.notes.called_genotypes(), 0);
        assert_eq!(opts.notes.uncalled_with_evidence(), 0);
    }
}
