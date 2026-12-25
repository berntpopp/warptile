//! Transposes one window of genotype-only lines into per-allele columns.
//!
//! Plain diploid calls go straight from their cells into [`CallColumn`]s, and no-calls into the
//! callability runs. A sample with a haploid call or a half-call in the window is replayed through
//! the general per-sample code instead, and its facts join the columns.

use std::collections::BTreeMap;

use rayon::prelude::*;
use warptile_capsule::WarpCapsuleData;
use warptile_catalog::{
    BandFact, CallColumn, Carrier, ColumnarWindow, CoverFact, Fact, PhaseFact, StarFact,
    cut_stars_at_no_calls, explicit_star_origin, is_explicit_star, settle_phase, split_by_window,
};
use warptile_core::{
    AlleleFlags, AlleleUidHashMap, AlleleUidHashSet, CallabilityBand, CoreError, GlobalSubjectId,
    ModalitySlot, SpanningDeletionInterval, SubjectStripeId, WindowId,
};

use super::bulk::{LineContext, ParsedLine, process_one_sample};
use super::bulk_chunks::{SampleChunkBuffer, drain_sample_chunk};
use super::bulk_runs::CallabilityRun;
use super::columns_phase::add_phase;
use super::gt_cells::{GtCell, GtKind};
use super::sample_slots::SampleSlots;
use super::site::PrecomputedAlt;
use super::sv::{called_ploidy, compute_spanning_deletion};

/// Facts of windows that are still being read, by stripe.
pub(super) type StripeFacts = BTreeMap<SubjectStripeId, Vec<Fact>>;

/// All lines of one window, ready to be transposed.
pub(super) struct ListedWindow {
    pub(super) window: WindowId,
    pub(super) lines: Vec<ParsedLine<'static>>,
    /// `*` and other facts that earlier windows added to this one.
    pub(super) spilled: StripeFacts,
}

/// Result of [`transpose`].
pub(super) struct TransposedWindow {
    pub(super) window: WindowId,
    pub(super) stripes: Vec<(SubjectStripeId, ColumnarWindow)>,
    pub(super) record_count: usize,
    pub(super) ref_block_count: usize,
}

/// Whether [`transpose`] handles `lines`: every allele and call position lies in `window`, and no
/// allele is repeated.
pub(super) fn can_transpose(lines: &[ParsedLine<'_>], window: WindowId) -> bool {
    let mut seen = AlleleUidHashSet::default();
    lines.iter().all(|line| {
        let site = &line.site;
        let inside = |pos: &u32| WindowId::from_linear_pos(site.contig, *pos).0 == window;
        line.listed_cells().is_some()
            && site.call_positions.iter().all(inside)
            && site
                .precomputed_alts
                .iter()
                .all(|a| seen.insert(a.allele_uid))
    })
}

/// Deletions of `lines` that reach beyond `window`, one interval per carrier.
pub(super) fn crossing_deletions(
    lines: &[ParsedLine<'_>],
    window: WindowId,
) -> Result<Vec<(u32, SpanningDeletionInterval)>, CoreError> {
    let mut out = Vec::new();
    for line in lines {
        for alt in &line.site.precomputed_alts {
            let Some(span) = compute_spanning_deletion(&line.site, alt, false, 2) else {
                continue;
            };
            if u64::from(span.end_0based_excl) <= window.end_pos_0based() {
                continue;
            }
            for cell in line.listed_cells().unwrap_or(&[]) {
                let gt = super::bulk_parse::parse_gt_str(cell.text())?;
                if gt.alt_dosage_for(alt.alt_idx_1based) > 0 {
                    let mut span = span;
                    span.is_hom = gt.is_hom_alt(alt.alt_idx_1based);
                    span.called_ploidy = called_ploidy(&line.site, gt.called_ploidy());
                    out.push((cell.sample, span));
                }
            }
        }
    }
    Ok(out)
}

/// Sorted positions the lines of a window say something about.
struct Coverage {
    positions: Vec<u32>,
    /// Number of lines per position.
    lines: Vec<u32>,
}

impl Coverage {
    fn new(lines: &[ParsedLine<'_>]) -> Self {
        let mut all: Vec<u32> = lines
            .iter()
            .flat_map(|l| l.site.call_positions.iter().copied())
            .collect();
        all.sort_unstable();
        let groups = all.chunk_by(|a, b| a == b);
        let (positions, lines) = groups
            .filter_map(|g| Some((*g.first()?, u32::try_from(g.len()).ok()?)))
            .unzip();
        Self { positions, lines }
    }

    /// Runs of positions without the ones at which all lines are in `missing`, which holds one
    /// sorted entry per line and position.
    fn runs(&self, missing: &[u32]) -> Vec<(u32, u32)> {
        // Only the few positions in `missing` can end a run.
        let mut runs = Vec::new();
        let mut rest = self.positions.as_slice();
        let mut rest_lines = self.lines.as_slice();
        for same in missing.chunk_by(|a, b| a == b) {
            let Some(pos) = same.first() else { continue };
            let before = rest.partition_point(|p| p < pos);
            let lines = rest_lines.get(before).copied().unwrap_or(u32::MAX);
            if rest.get(before) != Some(pos) || u32::try_from(same.len()).is_ok_and(|n| n < lines) {
                continue;
            }
            runs.extend(run_over(rest.get(..before)));
            rest = rest.get(before + 1..).unwrap_or(&[]);
            rest_lines = rest_lines.get(before + 1..).unwrap_or(&[]);
        }
        runs.extend(run_over(Some(rest)));
        runs
    }

    fn facts(&self, stripe: SubjectStripeId, modality: ModalitySlot) -> Vec<Fact> {
        let touching = self.positions.chunk_by(|a, b| a.saturating_add(1) == *b);
        touching
            .filter_map(|g| Some((*g.first()?, g.last()?.saturating_add(1))))
            .map(|(start, end)| Fact::Cover(CoverFact::new(stripe, modality, start, end)))
            .collect()
    }
}

/// The interval from the first to the last of `positions`.
fn run_over(positions: Option<&[u32]>) -> Option<(u32, u32)> {
    let positions = positions?;
    Some((*positions.first()?, positions.last()?.saturating_add(1)))
}

/// Output of one stripe under construction.
pub(super) struct StripeBuilder {
    columns: Vec<CallColumn>,
    pub(super) facts: Vec<Fact>,
    /// Phase in its final form, of subjects without a phase in `facts`.
    pub(super) phase: Vec<PhaseFact>,
}

/// Transposes `input`; see the module documentation. `template` returns the empty capsule of a
/// sample.
pub(super) fn transpose(
    input: ListedWindow,
    slots: &SampleSlots,
    ctx: LineContext<'_>,
    template: &(dyn Fn(u32) -> Option<WarpCapsuleData> + Sync),
) -> Result<TransposedWindow, CoreError> {
    let ListedWindow {
        window,
        lines,
        mut spilled,
    } = input;
    let mut build: Vec<StripeBuilder> = Vec::with_capacity(slots.stripes.len());
    for stripe in &slots.stripes {
        build.push(StripeBuilder {
            columns: Vec::new(),
            facts: spilled.remove(stripe).unwrap_or_default(),
            phase: Vec::new(),
        });
    }

    let (replayed, mut no_calls) = sort_samples(&lines, slots.count());
    let is_replayed = |sample: u32| {
        let index = usize::try_from(sample).unwrap_or(usize::MAX);
        replayed.get(index).copied().unwrap_or(false)
    };
    let any_replayed = replayed.contains(&true);
    if any_replayed {
        no_calls.retain(|(sample, _)| !is_replayed(*sample));
    }
    no_calls.par_sort_unstable();
    let deleted = mark_no_calls_in_deletions(&lines, &no_calls, slots, &mut build);

    let mut out = Totals::default();
    for line in &lines {
        let listed = line.listed_cells().unwrap_or(&[]).iter();
        let listed = listed.filter(|c| !any_replayed || !is_replayed(c.sample));
        add_line(line, &listed, window, slots, &mut build, &mut out)?;
    }

    let coverage = Coverage::new(&lines);
    out.runs = add_runs(
        &lines,
        &coverage,
        &no_calls,
        &is_replayed,
        slots,
        &mut build,
    );
    add_phase(&lines, window, &is_replayed, slots, &mut build);
    let samples = (0_u32..).take(slots.count());
    for sample in samples.filter(|s| is_replayed(*s)) {
        let (Some((index, _)), Some(capsule)) = (slots.get(sample), template(sample)) else {
            continue;
        };
        let Some(builder) = build.get_mut(index) else {
            continue;
        };
        let mut run = CallabilityRun::bridging(false);
        if let Some(end) = deleted.get(&(index, capsule.subject)) {
            run.note_deletion(window.contig, *end);
        }
        let replayed = replay(&lines, ctx, sample, capsule, run)?;
        add_replayed(replayed, window, builder, &mut out)?;
    }

    let stripes = slots.stripes.iter().zip(build);
    let stripes = stripes
        .filter_map(|(stripe, b)| {
            Some((
                *stripe,
                finish(window, *stripe, b, &coverage, slots, any_replayed)?,
            ))
        })
        .collect();
    Ok(TransposedWindow {
        window,
        stripes,
        record_count: out.records,
        ref_block_count: out.runs,
    })
}

/// Counts and alleles collected by [`transpose`].
#[derive(Default)]
struct Totals {
    records: usize,
    runs: usize,
    /// Index of every allele's column.
    column_of: AlleleUidHashMap<usize>,
}

/// Finds the samples to replay and the no-calls, as sample and line, of all samples.
fn sort_samples(lines: &[ParsedLine<'_>], samples: usize) -> (Vec<bool>, Vec<(u32, usize)>) {
    let mut replayed = vec![false; samples];
    let mut no_calls = Vec::new();
    for (idx, line) in lines.iter().enumerate() {
        for cell in line.listed_cells().unwrap_or(&[]) {
            match cell.kind() {
                GtKind::Diploid { .. } => {}
                GtKind::Missing => no_calls.push((cell.sample, idx)),
                GtKind::Other => {
                    let index = usize::try_from(cell.sample).unwrap_or(usize::MAX);
                    if let Some(slot) = replayed.get_mut(index) {
                        *slot = true;
                    }
                }
            }
        }
    }
    (replayed, no_calls)
}

/// Adds the plain diploid calls among `listed` for all alleles of `line`.
fn add_line<'c>(
    line: &ParsedLine<'_>,
    listed: &(impl Iterator<Item = &'c GtCell> + Clone),
    window: WindowId,
    slots: &SampleSlots,
    build: &mut [StripeBuilder],
    out: &mut Totals,
) -> Result<(), CoreError> {
    let pass = line.site.filter.iter().all(|f| f == "PASS");
    // Usually exact, and at most what the line itself takes.
    let shares = build.len().saturating_mul(line.site.precomputed_alts.len());
    let expected = line.listed_cells().map_or(0, <[_]>::len) / shares.max(1);
    for alt in &line.site.precomputed_alts {
        out.column_of.insert(alt.allele_uid, out.column_of.len());
        for b in build.iter_mut() {
            b.columns.push(CallColumn {
                allele_uid: alt.allele_uid,
                pass,
                carriers: Vec::with_capacity(expected),
            });
        }
        let calls = listed.clone();
        let calls = calls.filter_map(|c| diploid_carrier(*c, alt.alt_idx_1based));
        let count = if alt.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) {
            add_explicit_stars(calls, line, alt, slots, build)
        } else {
            add_carriers(calls, line, alt, window, slots, build)?
        };
        out.records = out.records.saturating_add(count);
    }
    Ok(())
}

/// Moves the facts of a replayed sample to the columns.
fn add_replayed(
    replayed: Replayed,
    window: WindowId,
    builder: &mut StripeBuilder,
    out: &mut Totals,
) -> Result<(), CoreError> {
    out.records = out.records.saturating_add(replayed.records);
    out.runs = out.runs.saturating_add(replayed.blocks);
    for (at, fact) in replayed.facts {
        match fact {
            // Deletions that leave the window were passed on when it was completed.
            _ if at != window => {}
            Fact::Call(call) => {
                let column = out.column_of.get(&call.allele_uid);
                let column = column.and_then(|c| builder.columns.get_mut(*c));
                let column = column.ok_or_else(|| {
                    CoreError::Codec("replayed call of an unknown allele".to_owned())
                })?;
                let local = call.subject.local_id();
                let carrier = Carrier::new(local, call.dosage >= 2, call.hom, call.phased)
                    .with_written_first(call.written_first);
                column.carriers.push(carrier);
            }
            fact => builder.facts.push(fact),
        }
    }
    Ok(())
}

fn finish(
    window: WindowId,
    stripe: SubjectStripeId,
    builder: StripeBuilder,
    coverage: &Coverage,
    slots: &SampleSlots,
    any_replayed: bool,
) -> Option<ColumnarWindow> {
    let StripeBuilder {
        mut columns,
        mut facts,
        phase,
    } = builder;
    columns.retain(|c| !c.carriers.is_empty());
    if any_replayed || !slots.ascending {
        for column in &mut columns {
            column.carriers.sort_unstable();
        }
    }
    if facts.iter().any(|f| matches!(f, Fact::Run(_))) {
        facts.extend(coverage.facts(stripe, slots.modality));
    }
    cut_stars_at_no_calls(&mut facts);
    settle_phase(window, &mut facts);
    facts.extend(phase.into_iter().map(Fact::Phase));
    (!columns.is_empty() || !facts.is_empty()).then_some(ColumnarWindow {
        modality: slots.modality,
        columns,
        facts,
    })
}

/// A plain diploid call that carries the allele in question.
#[derive(Clone, Copy)]
struct DiploidCarrier {
    sample: u32,
    two_copies: bool,
    phased: bool,
    /// The single copy is the first allele.
    first: bool,
}

/// The call of `cell` if it is a plain diploid one that carries allele `alt`.
#[inline]
fn diploid_carrier(cell: GtCell, alt: u16) -> Option<DiploidCarrier> {
    let GtKind::Diploid {
        first,
        second,
        phased,
    } = cell.kind()
    else {
        return None;
    };
    let (first, second) = (u16::from(first) == alt, u16::from(second) == alt);
    (first || second).then_some(DiploidCarrier {
        sample: cell.sample,
        two_copies: first && second,
        phased,
        first: first && !second,
    })
}

fn add_carriers(
    calls: impl Iterator<Item = DiploidCarrier>,
    line: &ParsedLine<'_>,
    alt: &PrecomputedAlt,
    window: WindowId,
    slots: &SampleSlots,
    build: &mut [StripeBuilder],
) -> Result<usize, CoreError> {
    let ploidy = called_ploidy(&line.site, 2);
    let star = match compute_spanning_deletion(&line.site, alt, false, 2) {
        Some(d) => split_by_window(d.contig, d.start_0based, d.end_0based_excl)?
            .into_iter()
            .find(|(w, _, _)| *w == window),
        None => None,
    };
    let mut count = 0_usize;
    for call in calls {
        let sample = call.sample;
        let Some((index, local)) = slots.get(sample) else {
            continue;
        };
        let Some(builder) = build.get_mut(index) else {
            continue;
        };
        let two = call.two_copies;
        if let Some(column) = builder.columns.last_mut() {
            let carrier = Carrier::new(local, two, two, call.phased);
            column.carriers.push(carrier.with_written_first(call.first));
        }
        if let Some((_, start_0based, end_0based_excl)) = star
            && let Some(subject) = slots.subject(sample)
        {
            builder.facts.push(Fact::Star(StarFact {
                subject,
                modality: slots.modality,
                start_0based,
                end_0based_excl,
                is_hom: two,
                origin_allele: alt.allele_uid,
                written_first: false,
                called_ploidy: ploidy,
            }));
        }
        count = count.saturating_add(1);
    }
    Ok(count)
}

fn add_explicit_stars(
    calls: impl Iterator<Item = DiploidCarrier>,
    line: &ParsedLine<'_>,
    alt: &PrecomputedAlt,
    slots: &SampleSlots,
    build: &mut [StripeBuilder],
) -> usize {
    let start_0based = alt.pos_0based;
    let mut count = 0_usize;
    for call in calls {
        let builder = slots.get(call.sample).and_then(|(i, _)| build.get_mut(i));
        if let (Some(builder), Some(subject)) = (builder, slots.subject(call.sample)) {
            builder.facts.push(Fact::Star(StarFact {
                subject,
                modality: slots.modality,
                start_0based,
                end_0based_excl: start_0based.saturating_add(1),
                is_hom: call.two_copies,
                origin_allele: explicit_star_origin(line.site.contig, start_0based),
                written_first: call.first,
                called_ploidy: None,
            }));
            count = count.saturating_add(1);
        }
    }
    count
}

/// Adds the uncallable positions of no-calls inside a deletion of the same sample, so that no `*` is
/// inferred there; same rule as [`CallabilityRun::no_call`]. Returns the end of each subject's deletions from earlier windows.
fn mark_no_calls_in_deletions(
    lines: &[ParsedLine<'_>],
    no_calls: &[(u32, usize)],
    slots: &SampleSlots,
    build: &mut [StripeBuilder],
) -> BTreeMap<(usize, GlobalSubjectId), u32> {
    let mut earlier: BTreeMap<(usize, GlobalSubjectId), u32> = BTreeMap::new();
    for (index, builder) in build.iter().enumerate() {
        for fact in &builder.facts {
            if let Fact::Star(star) = fact
                && !is_explicit_star(star)
            {
                let end = earlier.entry((index, star.subject)).or_default();
                *end = star.end_0based_excl.max(*end);
            }
        }
    }
    if no_calls.is_empty() {
        return earlier;
    }
    // (sample, line, end) of the deletions in this window.
    let mut deletions: Vec<(u32, usize, u32)> = Vec::new();
    for (idx, line) in lines.iter().enumerate() {
        for alt in &line.site.precomputed_alts {
            if let Some(span) = compute_spanning_deletion(&line.site, alt, false, 2) {
                let cells = line.listed_cells().unwrap_or(&[]).iter();
                let carriers = cells.filter_map(|c| diploid_carrier(*c, alt.alt_idx_1based));
                deletions.extend(carriers.map(|c| (c.sample, idx, span.end_0based_excl)));
            }
        }
    }
    deletions.sort_unstable();
    for group in no_calls.chunk_by(|a, b| a.0 == b.0) {
        let Some(&(sample, _)) = group.first() else {
            continue;
        };
        let (Some((index, _)), Some(subject)) = (slots.get(sample), slots.subject(sample)) else {
            continue;
        };
        let Some(builder) = build.get_mut(index) else {
            continue;
        };
        let mut end = earlier.get(&(index, subject)).copied().unwrap_or(0);
        let from = deletions.partition_point(|d| d.0 < sample);
        let mut own = deletions.get(from..).unwrap_or(&[]).iter().peekable();
        for &(_, idx) in group {
            while let Some(d) = own.next_if(|d| d.0 == sample && d.1 < idx) {
                end = end.max(d.2);
            }
            let Some(site) = lines.get(idx).map(|l| &l.site) else {
                continue;
            };
            let is_kept = |pos: u32| pos < end || pos > site.pos_0based;
            for &pos in site.call_positions.iter().filter(|p| is_kept(**p)) {
                builder.facts.push(Fact::Band(BandFact {
                    subject,
                    modality: slots.modality,
                    start_0based: pos,
                    end_0based_excl: pos.saturating_add(1),
                    band: CallabilityBand::Band0Uncallable,
                }));
            }
        }
    }
    earlier
}

/// Adds the runs of called positions of all samples that are not replayed; returns their number.
fn add_runs(
    lines: &[ParsedLine<'_>],
    coverage: &Coverage,
    no_calls: &[(u32, usize)],
    is_replayed: &dyn Fn(u32) -> bool,
    slots: &SampleSlots,
    build: &mut [StripeBuilder],
) -> usize {
    let everywhere = coverage.runs(&[]);
    let mut count = 0_usize;
    let mut rest = no_calls;
    let mut missing: Vec<u32> = Vec::new();
    for sample in (0_u32..).take(slots.count()) {
        let own = rest.iter().take_while(|n| n.0 == sample).count();
        let (own, later) = rest.split_at_checked(own).unwrap_or((rest, &[]));
        rest = later;
        if is_replayed(sample) {
            continue;
        }
        let gaps;
        let runs = if own.is_empty() {
            &everywhere
        } else {
            missing.clear();
            let lines = own.iter().filter_map(|(_, idx)| lines.get(*idx));
            missing.extend(lines.flat_map(|l| l.site.call_positions.iter().copied()));
            missing.sort_unstable();
            gaps = coverage.runs(&missing);
            &gaps
        };
        let builder = slots.get(sample).and_then(|(i, _)| build.get_mut(i));
        let (Some(builder), Some(subject)) = (builder, slots.subject(sample)) else {
            continue;
        };
        count = count.saturating_add(runs.len());
        builder.facts.extend(runs.iter().map(|&(start, end)| {
            Fact::Run(BandFact {
                subject,
                modality: slots.modality,
                start_0based: start,
                end_0based_excl: end,
                band: CallabilityBand::Band3HighPass,
            })
        }));
    }
    count
}

/// What the general per-sample code makes of one sample.
struct Replayed {
    records: usize,
    blocks: usize,
    facts: Vec<(WindowId, Fact)>,
}

fn replay(
    lines: &[ParsedLine<'_>],
    ctx: LineContext<'_>,
    sample: u32,
    mut capsule: WarpCapsuleData,
    mut run: CallabilityRun,
) -> Result<Replayed, CoreError> {
    let index = usize::try_from(sample).unwrap_or(usize::MAX);
    process_one_sample(lines, ctx, index, &mut capsule, &mut run)?;
    let mut unused = SampleChunkBuffer::default();
    let min_dp = ctx.options.min_dp;
    let (_, records, blocks, facts) =
        drain_sample_chunk(&mut capsule, &mut unused, min_dp, None, false, true)?;
    Ok(Replayed {
        records,
        blocks,
        facts,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runs_end_only_where_all_lines_are_missing() {
        let (positions, lines) = (vec![3, 4, 9, 10], vec![1, 2, 1, 1]);
        let coverage = Coverage { positions, lines };
        // Every choice of up to two missing entries per position.
        for choice in 0..3_u32.pow(4) {
            let missing_at = |i: u32| choice / 3_u32.pow(i) % 3;
            let mut missing = Vec::new();
            let mut expected: Vec<(u32, u32)> = Vec::new();
            let mut open = false;
            let all = coverage.positions.iter().zip(&coverage.lines);
            for (i, (&pos, &lines)) in (0..).zip(all) {
                missing.extend((0..missing_at(i)).map(|_| pos));
                let called = missing_at(i) < lines;
                match expected.last_mut().filter(|_| open) {
                    Some(run) if called => run.1 = pos + 1,
                    None if called => expected.push((pos, pos + 1)),
                    _ => {}
                }
                open = called;
            }
            assert_eq!(coverage.runs(&missing), expected, "{missing:?}");
        }
    }
}
