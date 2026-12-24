//! Phase of the calls of a [`transpose`](super::columns::transpose)d window that carry no allele.

use warptile_catalog::{Fact, PhaseFact, PhaseKind};
use warptile_core::{AlleleFlags, WindowId};

use super::bulk::ParsedLine;
use super::columns::StripeBuilder;
use super::gt_cells::{GtCell, GtKind};
use super::sample_slots::SampleSlots;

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

    let mut push = |sample: u32, start: u32, end: u32, kind: PhaseKind| {
        let builder = slots.get(sample).and_then(|(i, _)| build.get_mut(i));
        if let (Some(builder), Some(subject)) = (builder, slots.subject(sample)) {
            builder.facts.push(Fact::Phase(PhaseFact {
                subject,
                modality: slots.modality,
                start_0based: start,
                end_0based_excl: end,
                kind,
            }));
        }
    };
    let edge = |pos: u64| u32::try_from(pos).unwrap_or(u32::MAX);
    let (start, end) = (
        edge(window.start_pos_0based()),
        edge(window.end_pos_0based()),
    );
    let is_unusual = |sample: u32| {
        let index = usize::try_from(sample).unwrap_or(usize::MAX);
        unusual.get(index).copied().unwrap_or(false)
    };
    for sample in (0_u32..).take(slots.count()).filter(|s| !is_replayed(*s)) {
        if is_unusual(sample) {
            for line in lines {
                let cells = line.listed_cells().unwrap_or(&[]);
                let found = cells.binary_search_by_key(&sample, |c| c.sample).ok();
                let cell = found.and_then(|i| cells.get(i)).copied();
                observe(line, cell, |pos, kind| {
                    push(sample, pos, pos.saturating_add(1), kind);
                });
            }
        } else if all_phased {
            push(sample, start, end, PhaseKind::Phased);
        }
    }
    for (sample, pos) in no_calls {
        if !is_replayed(sample) && !is_unusual(sample) {
            push(sample, pos, pos.saturating_add(1), PhaseKind::PhasedNoCall);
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
