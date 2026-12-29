//! Transposes one window of genotype-only lines into per-allele columns.
//!
//! Plain diploid calls go straight from their cells into [`CallColumn`]s, and no-calls into the
//! callability runs. A sample with a haploid call or a half-call in the window is replayed through
//! the general per-sample code instead, and its facts join the columns.

use std::collections::BTreeMap;

use rayon::prelude::*;
use warptile_capsule::WarpCapsuleData;
use warptile_catalog::{
    BandFact, CallColumn, Carrier, ColumnarWindow, Fact, PhaseFact, SharedFact,
    cut_stars_at_no_calls, is_explicit_star, settle_phase,
};
use warptile_codec::bitmap_from_u16s;
use warptile_core::bits::{has_bit, set_bit};
use warptile_core::{
    AlleleFlags, AlleleUidHashMap, AlleleUidHashSet, CallabilityBand, CoreError, GlobalSubjectId,
    LocalSubjectId, SubjectStripeId, WindowId,
};

use super::bulk::{LineContext, ParsedLine, process_one_sample};
use super::bulk_chunks::{SampleChunkBuffer, drain_sample_chunk};
use super::bulk_runs::CallabilityRun;
use super::columns_calls::{Plain, add_line, diploid_carrier};
use super::columns_coverage::Coverage;
use super::columns_phase::add_phase;
use super::genotype::GtKind;
use super::held_capsules::HeldParts;
use super::sample_slots::SampleSlots;
use super::sv::compute_spanning_deletion;
use super::swar_transpose::sort_samples_swar;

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

/// Lines of a window that one task turns into columns.
pub(super) const LINES_AT_ONCE: usize = 256;
/// Samples that are replayed before their facts are added to the others.
const SAMPLES_AT_ONCE: usize = 1024;

/// Output of one stripe under construction.
pub(super) struct StripeBuilder {
    pub(super) columns: Vec<CallColumn>,
    pub(super) facts: Vec<Fact>,
    /// Facts of many subjects.
    pub(super) shared: Vec<SharedFact>,
    /// Phase in its final form, of subjects without a phase in `facts`.
    pub(super) phase: Vec<PhaseFact>,
}

impl StripeBuilder {
    const fn with_facts(facts: Vec<Fact>) -> Self {
        Self {
            columns: Vec::new(),
            facts,
            shared: Vec::new(),
            phase: Vec::new(),
        }
    }
}

/// Transposes `input`; see the module documentation. `template` returns the empty capsule of a
fn collect_plain_lines(
    lines: &[ParsedLine<'_>],
    window: WindowId,
    plain: &Plain<'_>,
    in_pool: bool,
    build: &mut [StripeBuilder],
) -> Result<usize, CoreError> {
    let map_lines = |chunk: &[ParsedLine<'_>]| -> Result<(Vec<StripeBuilder>, usize), CoreError> {
        let empty = || StripeBuilder::with_facts(Vec::new());
        let mut part: Vec<_> = plain.slots.stripes.iter().map(|_| empty()).collect();
        let mut count = 0_usize;
        for line in chunk {
            count = count.saturating_add(add_line(line, window, plain, &mut part)?);
        }
        Ok((part, count))
    };
    let parts: Vec<_> = if in_pool || lines.len() <= LINES_AT_ONCE {
        lines
            .chunks(LINES_AT_ONCE)
            .map(map_lines)
            .collect::<Result<_, _>>()?
    } else {
        lines
            .par_chunks(LINES_AT_ONCE)
            .map(map_lines)
            .collect::<Result<_, _>>()?
    };
    let mut records = 0_usize;
    for (part, count) in parts {
        records = records.saturating_add(count);
        for (all, mut part) in build.iter_mut().zip(part) {
            all.columns.append(&mut part.columns);
            all.facts.append(&mut part.facts);
            all.shared.append(&mut part.shared);
        }
    }
    Ok(records)
}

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
        let facts = spilled.remove(stripe).unwrap_or_default();
        build.push(StripeBuilder::with_facts(facts));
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
    let in_pool = rayon::current_thread_index().is_some();
    if in_pool || no_calls.len() < 4096 {
        no_calls.sort_unstable();
    } else {
        no_calls.par_sort_unstable();
    }
    let deleted = mark_no_calls_in_deletions(&lines, &no_calls, slots, &mut build);

    let mut out = Totals::default();
    let alleles = lines.iter().flat_map(|l| &l.site.precomputed_alts);
    let alleles = alleles.filter(|a| !a.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR));
    out.column_of = alleles.map(|a| a.allele_uid).zip(0..).collect();
    let plain = Plain {
        slots,
        replayed: any_replayed.then(|| set_of(&replayed)),
    };
    out.records = collect_plain_lines(&lines, window, &plain, in_pool, &mut build)?;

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
    let samples: Vec<u32> = samples.filter(|s| is_replayed(*s)).collect();
    for samples in samples.chunks(SAMPLES_AT_ONCE) {
        let replay_one = |&sample: &u32| {
            let ((index, _), capsule) = slots.get(sample).zip(template(sample))?;
            let mut run = CallabilityRun::bridging(false);
            if let Some(end) = deleted.get(&(index, capsule.subject)) {
                run.note_deletion(window.contig, *end);
            }
            let replayed = replay(&lines, ctx, sample, capsule, run);
            Some(replayed.map(|replayed| (index, replayed)))
        };
        let replayed: Vec<_> = if in_pool || samples.len() <= 1 {
            samples
                .iter()
                .filter_map(replay_one)
                .collect::<Result<_, _>>()?
        } else {
            samples
                .par_iter()
                .filter_map(replay_one)
                .collect::<Result<_, _>>()?
        };
        for (index, replayed) in replayed {
            if let Some(builder) = build.get_mut(index) {
                add_replayed(replayed, window, builder, &mut out)?;
            }
        }
    }

    let stripes = finish_stripes(window, slots, build, &coverage, any_replayed, in_pool);
    Ok(TransposedWindow {
        window,
        stripes,
        record_count: out.records,
        ref_block_count: out.runs,
    })
}

fn finish_stripes(
    window: WindowId,
    slots: &SampleSlots,
    build: Vec<StripeBuilder>,
    coverage: &Coverage,
    any_replayed: bool,
    in_pool: bool,
) -> Vec<(SubjectStripeId, ColumnarWindow)> {
    let one = |(stripe, b): (&SubjectStripeId, StripeBuilder)| {
        Some((
            *stripe,
            finish(window, *stripe, b, coverage, slots, any_replayed)?,
        ))
    };
    if !in_pool && slots.stripes.len() > 1 {
        slots
            .stripes
            .par_iter()
            .zip(build)
            .filter_map(one)
            .collect()
    } else {
        slots.stripes.iter().zip(build).filter_map(one).collect()
    }
}

/// Counts and alleles collected by [`transpose`].
#[derive(Default)]
struct Totals {
    records: usize,
    runs: usize,
    /// Index of every allele's column, which `*` does not have.
    column_of: AlleleUidHashMap<usize>,
}

/// Finds the samples to replay and the no-calls, as sample and line, of all samples.
///
/// When `lines` and `samples` are large enough to benefit from bit-matrix transposition, packs
/// per-line missingness into 64-line slabs and applies [`transpose_rows_to_cols`] (`64x64` SWAR)
/// to emit each 64-line slab in ascending `(sample, line)` order (merged by `no_calls.sort_unstable()`
/// when a window exceeds 64 lines) (#23).
fn sort_samples(lines: &[ParsedLine<'_>], samples: usize) -> (Vec<bool>, Vec<(u32, usize)>) {
    if lines.len() >= 16 && samples >= 64 {
        return sort_samples_swar(lines, samples);
    }
    let mut replayed = vec![false; samples];
    let mut no_calls = Vec::new();
    let numbered: Vec<(usize, &ParsedLine<'_>)> = lines.iter().enumerate().collect();
    let scan = |lines: &[(usize, &ParsedLine<'_>)]| {
        let (mut others, mut no_calls) = (Vec::new(), Vec::new());
        for (idx, line) in lines {
            for cell in line.listed_cells().unwrap_or(&[]) {
                match cell.gt.kind() {
                    GtKind::Diploid { .. } => {}
                    GtKind::Missing => no_calls.push((cell.sample, *idx)),
                    GtKind::Other => others.push(cell.sample),
                }
            }
        }
        (others, no_calls)
    };
    let parts: Vec<_> =
        if rayon::current_thread_index().is_some() || numbered.len() <= LINES_AT_ONCE {
            numbered.chunks(LINES_AT_ONCE).map(scan).collect()
        } else {
            numbered.par_chunks(LINES_AT_ONCE).map(scan).collect()
        };
    for (others, mut part) in parts {
        no_calls.append(&mut part);
        for sample in others {
            let index = usize::try_from(sample).unwrap_or(usize::MAX);
            if let Some(slot) = replayed.get_mut(index) {
                *slot = true;
            }
        }
    }
    (replayed, no_calls)
}

/// Set of the positions that are `true`.
pub(super) fn set_of(members: &[bool]) -> Vec<u64> {
    let mut set = vec![0; members.len().div_ceil(64)];
    for (sample, _) in (0..).zip(members).filter(|(_, is_in)| **is_in) {
        set_bit(&mut set, sample);
    }
    set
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
        mut shared,
        phase,
    } = builder;
    columns.retain(|c| !c.carriers.is_empty());
    if any_replayed || !slots.ascending {
        for column in &mut columns {
            column.carriers.sort();
        }
    }
    let shared_facts = shared.iter().map(|s| &s.fact);
    if { facts.iter() }
        .chain(shared_facts)
        .any(|f| matches!(f, Fact::Run(_)))
    {
        facts.extend(coverage.facts(stripe, slots.modality));
    }
    take_stars_of_no_calls(stripe, &mut shared, &mut facts);
    cut_stars_at_no_calls(&mut facts);
    settle_phase(window, &mut facts);
    facts.extend(phase.into_iter().map(Fact::Phase));
    let is_empty = columns.is_empty() && facts.is_empty() && shared.is_empty();
    (!is_empty).then_some(ColumnarWindow {
        modality: slots.modality,
        columns,
        shared,
        facts,
    })
}

/// Turns the `shared` stars of everybody with a no-call among `facts` into `facts`, because they may
/// have to be cut.
fn take_stars_of_no_calls(
    stripe: SubjectStripeId,
    shared: &mut Vec<SharedFact>,
    facts: &mut Vec<Fact>,
) {
    let no_calls = facts.iter().filter_map(|f| match f {
        Fact::Band(b) if b.band == CallabilityBand::Band0Uncallable => Some(b.subject.local_id().0),
        _ => None,
    });
    let mut no_calls: Vec<u16> = no_calls.collect();
    no_calls.sort_unstable();
    no_calls.dedup();
    let no_calls = bitmap_from_u16s(&no_calls);
    if no_calls.is_empty() {
        return;
    }
    for star in shared
        .iter_mut()
        .filter(|s| matches!(s.fact, Fact::Star(_)))
    {
        let of_no_calls = SharedFact {
            fact: star.fact,
            subjects: star.subjects.and(&no_calls),
        };
        facts.extend(of_no_calls.facts(stripe));
        star.subjects.andnot_inplace(&no_calls);
    }
    shared.retain(|s| !s.subjects.is_empty());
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
    let last = no_calls.last().map_or(0, |(sample, _)| *sample);
    let mut asked = vec![0; usize::try_from(last / 64).unwrap_or(0).saturating_add(1)];
    for (sample, _) in no_calls {
        set_bit(&mut asked, *sample);
    }
    // (sample, line, end) of the deletions in this window, of samples with a no-call.
    let mut deletions: Vec<(u32, usize, u32)> = Vec::new();
    for (idx, line) in lines.iter().enumerate() {
        for alt in &line.site.precomputed_alts {
            if let Some(span) = compute_spanning_deletion(&line.site, alt, false, 2) {
                let cells = line.all_cells();
                let cells = cells.iter().filter(|cell| has_bit(&asked, cell.sample));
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
    is_replayed: &(dyn Fn(u32) -> bool + Sync),
    slots: &SampleSlots,
    build: &mut [StripeBuilder],
) -> usize {
    let everywhere = coverage.runs(&[]);
    // Runs of a sample whose lines `own` are no-calls.
    let runs_of = |own: &[(u32, usize)]| {
        let lines = own.iter().filter_map(|(_, idx)| lines.get(*idx));
        let positions = lines.flat_map(|l| l.site.call_positions.iter().copied());
        let mut missing: Vec<u32> = positions.collect();
        missing.sort_unstable();
        coverage.runs(&missing)
    };
    let with_gaps: Vec<(u32, Vec<(u32, u32)>)> =
        if rayon::current_thread_index().is_some() || no_calls.len() < 1024 {
            no_calls
                .chunk_by(|a, b| a.0 == b.0)
                .filter_map(|own| Some((own.first()?.0, runs_of(own))))
                .collect()
        } else {
            no_calls
                .par_chunk_by(|a, b| a.0 == b.0)
                .filter_map(|own| Some((own.first()?.0, runs_of(own))))
                .collect()
        };
    let mut with_gaps = with_gaps.iter().peekable();
    let mut count = 0_usize;
    let mut whole = Vec::new();
    for sample in (0_u32..).take(slots.count()) {
        let gaps = with_gaps.next_if(|own| own.0 == sample);
        if is_replayed(sample) {
            continue;
        }
        let Some((_, runs)) = gaps else {
            whole.push(sample);
            count = count.saturating_add(everywhere.len());
            continue;
        };
        let builder = slots.get(sample).and_then(|(i, _)| build.get_mut(i));
        let (Some(builder), Some(subject)) = (builder, slots.subject(sample)) else {
            continue;
        };
        count = count.saturating_add(runs.len());
        let runs = runs.iter().map(|run| run_fact(subject, slots, *run));
        builder.facts.extend(runs);
    }
    add_shared(&whole, slots, build, |subject| {
        { everywhere.iter() }
            .map(|run| run_fact(subject, slots, *run))
            .collect()
    });
    count
}

fn run_fact(
    subject: GlobalSubjectId,
    slots: &SampleSlots,
    (start_0based, end_0based_excl): (u32, u32),
) -> Fact {
    Fact::Run(BandFact {
        subject,
        modality: slots.modality,
        start_0based,
        end_0based_excl,
        band: CallabilityBand::Band3HighPass,
    })
}

/// Adds facts that all of `samples` have; `facts` returns those of a subject.
pub(super) fn add_shared(
    samples: &[u32],
    slots: &SampleSlots,
    build: &mut [StripeBuilder],
    facts: impl Fn(GlobalSubjectId) -> Vec<Fact>,
) {
    let mut ids = vec![Vec::new(); build.len()];
    for (index, local) in samples.iter().filter_map(|sample| slots.get(*sample)) {
        if let Some(ids) = ids.get_mut(index) {
            ids.push(local.0);
        }
    }
    for ((stripe, builder), ids) in slots.stripes.iter().zip(build).zip(ids) {
        if ids.is_empty() {
            continue;
        }
        let subjects = bitmap_from_u16s(&ids);
        let any = GlobalSubjectId::from_stripe_and_local(*stripe, LocalSubjectId(0));
        builder
            .shared
            .extend(facts(any).into_iter().map(|fact| SharedFact {
                fact,
                subjects: subjects.clone(),
            }));
    }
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
    let min_witness_ad = ctx.options.effective_min_witness_ad();
    let (_, records, blocks, facts) = drain_sample_chunk(
        &mut capsule,
        &mut unused,
        &mut HeldParts::default(),
        min_dp,
        min_witness_ad,
        None,
        false,
        true,
    )?;
    Ok(Replayed {
        records,
        blocks,
        facts,
    })
}
