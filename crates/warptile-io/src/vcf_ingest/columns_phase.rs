//! Phase of the calls of a [`transpose`](super::columns::transpose)d window that carry no allele.

use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;
use warptile_catalog::{Fact, PhaseFact, PhaseKind, settled_phase};
use warptile_core::{AlleleFlags, GlobalSubjectId, WindowId};

use super::bulk::ParsedLine;
use super::columns::StripeBuilder;
use super::gt_cells::{GtCell, GtKind};
use super::sample_slots::SampleSlots;

/// Samples whose phase one task joins.
const SAMPLES_AT_ONCE: usize = 64;

/// Adds the phase observations of all samples that are not replayed.
///
/// Usually all hom-ref calls of a window are phased, or none is. Then one interval, or nothing,
/// describes every sample without looking at its cells one by one.
pub(super) fn add_phase(
    lines: &[ParsedLine<'_>],
    window: WindowId,
    is_replayed: &dyn Fn(u32) -> bool,
    slots: &SampleSlots,
    build: &mut [StripeBuilder],
) {
    let all_phased = lines.iter().all(ParsedLine::unlisted_phased);
    let uniform = all_phased || !lines.iter().any(ParsedLine::unlisted_phased);
    let usual = kind_of(all_phased);
    // Samples with a hom-ref call that is not like the others.
    let mut unusual = vec![!uniform; slots.count()];
    let mut no_calls: Vec<(u32, u32)> = Vec::new();
    if uniform {
        for line in lines {
            for cell in line.listed_cells().unwrap_or(&[]) {
                let index = usize::try_from(cell.sample).unwrap_or(usize::MAX);
                observe(line, Some(*cell), |pos, kind| {
                    if kind == PhaseKind::PhasedNoCall {
                        no_calls.push((cell.sample, pos));
                    } else if kind != usual
                        && let Some(slot) = unusual.get_mut(index)
                    {
                        *slot = true;
                    }
                });
            }
        }
    }

    let edge = |pos: u64| u32::try_from(pos).unwrap_or(u32::MAX);
    let whole = (
        edge(window.start_pos_0based()),
        edge(window.end_pos_0based()),
    );
    let is_unusual = |sample: u32| {
        let index = usize::try_from(sample).unwrap_or(usize::MAX);
        unusual.get(index).copied().unwrap_or(false)
    };
    let samples = || (0_u32..).take(slots.count()).filter(|s| !is_replayed(*s));
    add_joined(
        lines,
        window,
        &samples().filter(|s| is_unusual(*s)).collect::<Vec<_>>(),
        slots,
        build,
    );
    let mut push = |sample: u32, (start, end): (u32, u32), kind: PhaseKind| {
        let builder = slots.get(sample).and_then(|(i, _)| build.get_mut(i));
        if let (Some(builder), Some(fact)) = (builder, fact(slots, sample, (start, end), kind)) {
            builder.facts.push(Fact::Phase(fact));
        }
    };
    if all_phased {
        for sample in samples().filter(|s| !is_unusual(*s)) {
            push(sample, whole, PhaseKind::Phased);
        }
    }
    for (sample, pos) in no_calls {
        if !is_replayed(sample) && !is_unusual(sample) {
            push(sample, at(pos), PhaseKind::PhasedNoCall);
        }
    }
}

const fn at(pos: u32) -> (u32, u32) {
    (pos, pos.saturating_add(1))
}

fn fact(
    slots: &SampleSlots,
    sample: u32,
    (start_0based, end_0based_excl): (u32, u32),
    kind: PhaseKind,
) -> Option<PhaseFact> {
    Some(PhaseFact {
        subject: slots.subject(sample)?,
        modality: slots.modality,
        start_0based,
        end_0based_excl,
        kind,
    })
}

/// Adds the phase of `samples`, whose calls have to be looked at one by one.
///
/// Every sample is brought to its final form on its own: the observations of all samples together
/// would take gigabytes.
fn add_joined(
    lines: &[ParsedLine<'_>],
    window: WindowId,
    samples: &[u32],
    slots: &SampleSlots,
    build: &mut [StripeBuilder],
) {
    if samples.is_empty() {
        return;
    }
    // Phase from earlier windows, which has to be joined along.
    let mut known: BTreeMap<GlobalSubjectId, Vec<PhaseFact>> = BTreeMap::new();
    let subjects: BTreeSet<_> = samples.iter().filter_map(|s| slots.subject(*s)).collect();
    for builder in build.iter_mut() {
        builder.facts.retain(|fact| match fact {
            Fact::Phase(p) if p.modality == slots.modality && subjects.contains(&p.subject) => {
                known.entry(p.subject).or_default().push(*p);
                false
            }
            _ => true,
        });
    }
    let mut chunks: Vec<(&[u32], Vec<PhaseFact>)> = samples
        .chunks(SAMPLES_AT_ONCE)
        .map(|s| (s, Vec::new()))
        .collect();
    chunks.par_iter_mut().for_each(|(samples, out)| {
        // Next listed cell of every line, which all lie at or behind the current sample.
        let first = samples.first().copied().unwrap_or(0);
        let mut rest: Vec<&[GtCell]> = lines
            .iter()
            .map(|line| {
                let cells = line.listed_cells().unwrap_or(&[]);
                let from = cells.partition_point(|c| c.sample < first);
                cells.get(from..).unwrap_or(&[])
            })
            .collect();
        for &sample in *samples {
            let earlier = slots.subject(sample).and_then(|s| known.get(&s));
            let mut seen = earlier.cloned().unwrap_or_default();
            for (line, rest) in lines.iter().zip(&mut rest) {
                while let Some((_, later)) = rest.split_first().filter(|(c, _)| c.sample < sample) {
                    *rest = later;
                }
                let cell = rest.first().filter(|c| c.sample == sample).copied();
                observe(line, cell, |pos, kind| {
                    seen.extend(fact(slots, sample, at(pos), kind));
                });
            }
            out.append(&mut settled_phase(window, seen));
        }
    });
    for fact in chunks.into_iter().flat_map(|(_, facts)| facts) {
        let index = fact.subject.stripe_id().ok();
        let index = index.and_then(|s| slots.stripes.binary_search(&s).ok());
        if let Some(builder) = index.and_then(|i| build.get_mut(i)) {
            builder.phase.push(fact);
        }
    }
}

const fn kind_of(phased: bool) -> PhaseKind {
    if phased {
        PhaseKind::Phased
    } else {
        PhaseKind::Unphased
    }
}

/// Reports the phase of one call at every position where it carries no allele. `cell` is `None` for
/// a sample that is not listed.
fn observe(line: &ParsedLine<'_>, cell: Option<GtCell>, mut report: impl FnMut(u32, PhaseKind)) {
    let positions = line.site.call_positions.iter().copied();
    let Some(cell) = cell else {
        positions.for_each(|pos| report(pos, kind_of(line.unlisted_phased())));
        return;
    };
    match cell.kind() {
        GtKind::Missing if cell.is_phased() => {
            positions.for_each(|pos| report(pos, PhaseKind::PhasedNoCall));
        }
        GtKind::Missing | GtKind::Other => {}
        GtKind::Diploid {
            first,
            second,
            phased,
        } => {
            let carried = |pos: u32| {
                line.site.precomputed_alts.iter().any(|alt| {
                    alt.pos_0based == pos
                        && [first, second].map(u16::from).contains(&alt.alt_idx_1based)
                        && !alt.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
                })
            };
            for pos in positions.filter(|pos| !carried(*pos)) {
                report(pos, kind_of(phased));
            }
        }
    }
}
