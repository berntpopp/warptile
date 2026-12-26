//! Parallel `VCF` line processing shared by every ingest path.
//!
//! Lines arrive in batches. Sequential contig/site state is updated once per line, sample columns
//! are split and `AlleleUid`s computed in parallel, and sample chunks are converted in parallel
//! with allocation-free fast paths for no-calls, plain hom-ref calls, and biallelic ALT calls.

use rayon::prelude::*;
use warptile_capsule::WarpCapsuleData;
use warptile_core::{CoreError, OneCopy, PartitionKind};

use super::VcfIngestOptions;
use super::bulk_fast_alt::{
    FastAltTokens, emit_fast_biallelic_alt, is_fast_alt_eligible, parse_fast_biallelic_alt_gt,
};
use super::bulk_parse::{
    FormatLayout, HeaderInfo, parse_gq, parse_gt_str, parse_raw_info, parse_sample_token,
    parse_u32_opt,
};
use super::bulk_reads::{has_alt_witness, reads_of_line};
use super::bulk_runs::{CallabilityRun, RefEvidence};
use super::bulk_sparse::{RefPlan, SampleCells, SparseLine, scan_fixed_cells};
use super::fields::SampleFields;
use super::gt_cells::{GtCell, scan_gt_cells};
use super::own_calls::{OwnCall, called_copies};
use super::record::{EmitMode, SampleSink, apply_site_to_sample, ploidy_override};
use super::site::{IngestStreamState, SiteContext, StagedLine, precompute_site_alts, stage_line};
use super::source::{NumberedLine, at_line};
use crate::contig::ContigRegistry;
use crate::site_list::{SiteListBuilder, SiteReads};

/// Number of samples processed per `rayon` chunk.
const SAMPLE_CHUNK_SIZE: usize = 256;

pub(super) struct ParsedLine<'a> {
    pub(super) number: u64,
    pub(super) site: SiteContext,
    /// Raw `INFO` column.
    pub(super) info: &'a str,
    format: FormatLayout,
    pub(super) sparse: Option<SparseLine>,
    samples: SampleCells<'a>,
    fast_eligible: bool,
    fast_alt_eligible: bool,
    /// Usual hom-ref genotype of the line, for lines of a site list.
    phased_ref: bool,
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
    /// Keep lines of which only the genotypes are stored as [`SampleCells::Listed`] where possible.
    pub(super) list_cells: bool,
    /// Number the lines in a site list.
    pub(super) list_sites: bool,
    /// Find out which genotypes have reads.
    pub(super) list_reads: bool,
}

impl ParsedLine<'_> {
    /// Genotype text of a sample column, `.` without one.
    pub(super) fn gt_text(&self, sample: usize) -> Option<&str> {
        let cell = self.samples.get(sample)?;
        let gt = self.format.gt.and_then(|at| cell.split(':').nth(at));
        Some(gt.filter(|gt| !gt.is_empty()).unwrap_or("."))
    }

    pub(super) fn is_germline(&self) -> bool {
        self.partition == PartitionKind::GermlineDiploid
    }

    /// Ascending samples whose genotype has fewer than two called copies, and their number.
    pub(super) fn incomplete_calls(&self, samples: usize) -> Vec<(u32, u8)> {
        let copies = |sample: u32| {
            let text = self.gt_text(usize::try_from(sample).ok()?)?;
            Some((sample, called_copies(text))).filter(|(_, copies)| *copies < 2)
        };
        match (&self.samples, &self.sparse) {
            (SampleCells::Listed { cells, .. }, _) => {
                let calls = cells.iter().map(|c| (c.sample, called_copies(c.text())));
                calls.filter(|(_, copies)| *copies < 2).collect()
            }
            (_, Some(sparse)) => sparse.others.iter().filter_map(|s| copies(*s)).collect(),
            _ => (0_u32..).take(samples).filter_map(copies).collect(),
        }
    }

    /// Whether the samples of a reference block have lengths of their own.
    pub(super) const fn has_block_lengths(&self) -> bool {
        self.format.len.is_some()
    }

    /// Exclusive end of a reference block for `sample`; just `POS` where the end is malformed.
    pub(super) fn block_end(&self, sample: usize) -> u32 {
        let len = self.format.len.and_then(|at| {
            let value = self.samples.get(sample)?.split(':').nth(at)?;
            value.parse().ok()
        });
        let end = self.site.ref_block_end(len);
        end.unwrap_or_else(|_| self.site.pos_0based.saturating_add(1))
    }

    /// Makes [`process_batch`] look at the cell of `sample`, even if it is the usual one.
    pub(super) fn list_sample(&mut self, sample: u32) {
        if let Some(sparse) = &mut self.sparse
            && let Err(at) = sparse.others.binary_search(&sample)
        {
            sparse.others.insert(at, sample);
        }
    }

    /// Entries of [`Self::own`] of one sample.
    fn own_of(&self, sample: usize) -> &[OwnCall] {
        let Ok(sample) = u32::try_from(sample) else {
            return &[];
        };
        let start = self.own.partition_point(|o| o.sample < sample);
        let end = self.own.partition_point(|o| o.sample <= sample);
        self.own.get(start..end).unwrap_or_default()
    }

    /// Listed cells of a genotype-only line in compact form.
    pub(super) fn listed_cells(&self) -> Option<&[GtCell]> {
        match &self.samples {
            SampleCells::Listed { cells, .. } => Some(cells),
            _ => None,
        }
    }

    /// Whether the cells that are not listed are phased.
    pub(super) const fn unlisted_phased(&self) -> bool {
        matches!(
            self.samples,
            SampleCells::Listed {
                ref_phased: true,
                ..
            }
        )
    }

    /// Detaches a line in compact form from its input buffer. `INFO` is dropped.
    pub(super) fn detach(self) -> Option<ParsedLine<'static>> {
        let SampleCells::Listed { cells, ref_phased } = self.samples else {
            return None;
        };
        Some(ParsedLine {
            number: self.number,
            site: self.site,
            info: "",
            format: self.format,
            sparse: self.sparse,
            samples: SampleCells::Listed { cells, ref_phased },
            fast_eligible: self.fast_eligible,
            fast_alt_eligible: self.fast_alt_eligible,
            phased_ref: self.phased_ref,
            listed: self.listed,
            partition: self.partition,
            reads: None,
            own: Vec::new(),
        })
    }

    /// Adds the line to `list`, unless it is a reference block, which capsules keep themselves.
    pub(super) fn list_in(&mut self, list: &mut SiteListBuilder) -> Result<(), CoreError> {
        if !self.site.is_block_record() {
            let mut site = self.site.listed(self.phased_ref);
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

    /// Notes the genotype of `tok` and the records from `first_record` on, which it produced, in
    /// the capsule. Plain calls of the usual hom-ref genotype are left out.
    fn note_site_call(
        &self,
        tok: Option<&str>,
        first_record: usize,
        capsule: &mut WarpCapsuleData,
    ) -> Result<(), CoreError> {
        let (Some(line), Some(tok), Some(calls)) = (self.listed, tok, &mut capsule.site_calls)
        else {
            return Ok(());
        };
        let text = self.format.gt.and_then(|at| tok.split(':').nth(at));
        let text = text.filter(|gt| !gt.is_empty()).unwrap_or(".");
        let new = capsule.records.get(first_record..).unwrap_or_default();
        if new.is_empty() && text == usual_ref(self.phased_ref) {
            return Ok(());
        }
        let mut gt = parse_gt_str(text)?;
        for allele in gt.alleles.iter_mut().flatten() {
            *allele = self.site.stored_allele(*allele);
        }
        let records: Vec<u16> = new.iter().map(|r| r.source_alt_index).collect();
        calls.push(line, &gt, &records)
    }

    /// Prepares a line in compact form for [`process_batch`].
    pub(super) fn index_listed_cells(&mut self) {
        if let (SampleCells::Listed { cells, .. }, Some(sparse)) = (&self.samples, &mut self.sparse)
        {
            sparse.others = cells.iter().map(|c| c.sample).collect();
        }
    }
}

/// Parses a batch of lines: contig and ordering state sequentially, everything else in parallel.
pub(super) fn parse_batch<'a>(
    lines: &'a [NumberedLine],
    ctx: LineContext<'_>,
    state: &mut IngestStreamState,
    contigs: &mut ContigRegistry,
) -> Result<Vec<ParsedLine<'a>>, CoreError> {
    let mut staged = Vec::with_capacity(lines.len());
    for line in lines {
        let item = stage_line(&line.text, state, contigs)
            .map_err(|e| at_line(e, ctx.unit, line.number))?;
        staged.push((line.number, item));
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
    state.open_blocks.note_own_calls(&mut parsed, samples);
    Ok(parsed)
}

fn finish_line<'a>(
    number: u64,
    staged: StagedLine<'a>,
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
    let expected = ctx.header.sample_count;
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
    let fast_alt_eligible = fast_eligible && is_fast_alt_eligible(&site, &format, options);
    let gt_only = fast_eligible && format.gt == Some(0) && format.keys == 1;
    // A profile without qualities keeps nothing of the other fields but the phase tags.
    let gt_kept = gt_only
        || (fast_eligible
            && format.gt == Some(0)
            && options.storage_profile.is_gt_only()
            && format.has_no_phase_tags);
    if gt_kept
        && ctx.list_cells
        && let Some(tail) = sample_tail
        && let Some((samples, sparse)) = list_cells(&site, tail, expected, options)?
    {
        return Ok(ParsedLine {
            number,
            site,
            info: info_str,
            format,
            sparse: Some(sparse),
            samples,
            fast_eligible,
            fast_alt_eligible,
            phased_ref: false,
            listed: None,
            partition,
            reads: None,
            own: Vec::new(),
        });
    }
    let fixed = sample_tail
        .filter(|_| gt_only)
        .and_then(|tail| Some((tail, scan_fixed_cells(tail, expected)?)));
    let (samples, sparse) = if let Some((tail, (others, phased))) = fixed {
        let ploidy = ploidy_override(&site, 2)?;
        let evidence = RefEvidence::new(None, site.info_dp, ploidy, options).with_phased(phased);
        let sparse = SparseLine { evidence, others };
        (SampleCells::Fixed(tail), Some(sparse))
    } else {
        let mut cells = Vec::with_capacity(expected);
        if let Some(tail) = sample_tail {
            cells.extend(tail.split('\t'));
        }
        if cells.len() != expected {
            return Err(CoreError::Codec(format!(
                "{} sample columns, but the header names {expected}",
                cells.len()
            )));
        }
        (SampleCells::Split(cells), None)
    };
    let reads = match &samples {
        SampleCells::Split(cells)
            if ctx.list_reads && partition == PartitionKind::GermlineDiploid =>
        {
            reads_of_line(&site, &format, cells)
        }
        _ => None,
    };
    let phased_ref = ctx.list_sites && usual_phase(&samples, sparse.as_ref());
    Ok(ParsedLine {
        number,
        site,
        info: info_str,
        format,
        sparse,
        samples,
        fast_eligible,
        fast_alt_eligible,
        phased_ref,
        listed: None,
        partition,
        reads,
        own: Vec::new(),
    })
}

const fn usual_ref(phased: bool) -> &'static str {
    if phased { "0|0" } else { "0/0" }
}

/// Whether the plain hom-ref cells of a line, as far as they are not listed in `sparse`, are `0|0`.
fn usual_phase(samples: &SampleCells<'_>, sparse: Option<&SparseLine>) -> bool {
    match (samples, sparse) {
        (_, Some(sparse)) => sparse.evidence.is_phased(),
        (SampleCells::Split(cells), None) => {
            let count = |gt: &str| cells.iter().filter(|c| c.starts_with(gt)).count();
            count("0|0") > count("0/0")
        }
        _ => false,
    }
}

/// Compact cells of a line whose plain diploid calls follow the standard ploidy and pass every
/// quality filter; `None` for all other lines.
fn list_cells(
    site: &SiteContext,
    tail: &str,
    expected: usize,
    options: &VcfIngestOptions,
) -> Result<Option<(SampleCells<'static>, SparseLine)>, CoreError> {
    let ploidy = ploidy_override(site, 2)?;
    let evidence = RefEvidence::new(None, site.info_dp, ploidy, options);
    if ploidy.is_some() || site.gvcf_non_ref.is_some() || !evidence.is_high_pass() {
        return Ok(None);
    }
    let Some((cells, ref_phased)) = scan_gt_cells(tail, expected, site.alts.len()) else {
        return Ok(None);
    };
    let sparse = SparseLine {
        evidence: evidence.with_phased(ref_phased),
        others: Vec::new(),
    };
    Ok(Some((SampleCells::Listed { cells, ref_phased }, sparse)))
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
    capsules
        .par_chunks_mut(SAMPLE_CHUNK_SIZE)
        .zip(run_states.par_chunks_mut(SAMPLE_CHUNK_SIZE))
        .enumerate()
        .try_for_each(|(chunk_idx, (cap_chunk, run_chunk))| {
            let base = chunk_idx.saturating_mul(SAMPLE_CHUNK_SIZE);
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
                    let tok = line.samples.get(sample);
                    let first_record = capsule.records.len();
                    let mut sink = SampleSink { capsule, run };
                    process_sample(line, sample, mode, &mut sink)
                        .and_then(|()| line.note_site_call(tok, first_record, capsule))
                        .map_err(|e| {
                            at_line(e, &format!("{} {}, sample", ctx.unit, line.number), name)
                        })
                };
                let samples = base..base.saturating_add(count);
                match &line.sparse {
                    Some(sparse) if collapse_hom_ref => {
                        let index = |s: &u32| usize::try_from(*s).unwrap_or(usize::MAX);
                        let from = sparse.others.partition_point(|s| index(s) < samples.start);
                        let others = sparse.others.iter().skip(from).map(index);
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
    let Some(tok) = line.samples.get(sample) else {
        return apply_site_to_sample(&line.site, &SampleFields::missing_call(), mode, sink);
    };
    let fast = mode.collapse_hom_ref && line.fast_eligible && kept.is_empty();
    if fast && try_fast_sample(line, tok, mode, sink)? {
        return Ok(());
    }
    process_full_sample(line, tok, mode, sink)
}

fn process_full_sample(
    line: &ParsedLine<'_>,
    tok: &str,
    mode: EmitMode<'_>,
    sink: &mut SampleSink<'_>,
) -> Result<(), CoreError> {
    let site = &line.site;
    let mut fields = parse_sample_token(tok, &line.format, &mode.options.notes)?;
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

/// Raw values of the `FORMAT` fields the fast paths use.
#[derive(Default)]
struct FastTokens<'a> {
    gt: &'a str,
    gq: &'a str,
    dp: &'a str,
    min_dp: &'a str,
    ad: &'a str,
    pl: &'a str,
}

/// Handles no-calls, hom-ref calls, and biallelic ALT calls without building [`SampleFields`].
///
/// Returns `Ok(false)`, leaving `sink` untouched, when the sample needs the full parser.
fn try_fast_sample(
    line: &ParsedLine<'_>,
    tok: &str,
    mode: EmitMode<'_>,
    sink: &mut SampleSink<'_>,
) -> Result<bool, CoreError> {
    let format = &line.format;
    let site = &line.site;
    if format.gt != Some(0) {
        return Ok(false);
    }
    let gt_only = mode.options.storage_profile.is_gt_only();
    let mut tokens = FastTokens::default();
    if format.keys == 1 {
        tokens.gt = tok;
    } else {
        let mut count = 0_usize;
        for (idx, field) in tok.split(':').enumerate() {
            count = idx.saturating_add(1);
            let slot = match Some(idx) {
                i if i == format.gt => &mut tokens.gt,
                i if i == format.gq => &mut tokens.gq,
                i if i == format.dp => &mut tokens.dp,
                i if i == format.min_dp => &mut tokens.min_dp,
                i if i == format.ad => &mut tokens.ad,
                i if i == format.pl => &mut tokens.pl,
                _ => continue,
            };
            *slot = field;
        }
        if count > format.keys {
            return Ok(false);
        }
    }

    let hom_ref_copies = match tokens.gt {
        "." | "./." | ".|." => {
            let phased = tokens.gt == ".|.";
            sink.run.no_call(site, phased, sink.capsule);
            return Ok(true);
        }
        "0/0" | "0|0" => 2,
        "0" => 1,
        gt => {
            let Some(gt) = parse_fast_biallelic_alt_gt(gt).filter(|_| line.fast_alt_eligible)
            else {
                return Ok(false);
            };
            let fast = FastAltTokens {
                gt,
                gq: tokens.gq,
                dp: tokens.dp,
                min_dp: tokens.min_dp,
                ad: tokens.ad,
                pl: tokens.pl,
                all: tok,
            };
            return emit_fast_biallelic_alt(site, format, &fast, mode.options, sink);
        }
    };
    let dp = if format.dp.is_none() {
        site.info_dp
    } else {
        parse_u32_opt("FORMAT/DP", tokens.dp)?
    };
    if !gt_only && (!format.has_no_extra_tags || has_alt_witness(tokens.ad, dp)?) {
        return Ok(false);
    }
    let min_dp = parse_u32_opt("FORMAT/MIN_DP", tokens.min_dp)?.or(dp);
    let evidence = RefEvidence::new(
        parse_gq(tokens.gq, &mode.options.notes)?,
        min_dp,
        ploidy_override(site, hom_ref_copies)?,
        mode.options,
    )
    .with_phased(tokens.gt == "0|0")
    .with_one_copy(if tokens.gt == "0" {
        OneCopy::Haploid
    } else {
        OneCopy::Unknown
    });
    sink.run.push_call(site, evidence, sink.capsule, |_| false);
    Ok(true)
}

#[cfg(test)]
#[path = "bulk_tests.rs"]
mod tests;
