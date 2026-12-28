//! Plain diploid calls of a line on their way into the columns of its alleles.

use std::cell::LazyCell;

use warptile_catalog::{
    CallColumn, Carrier, CarrierPlanes, Carriers, Fact, SharedFact, StarFact, explicit_star_origin,
    split_by_window,
};
use warptile_core::bits::has_bit;
use warptile_core::{
    AlleleFlags, CoreError, GlobalSubjectId, LocalSubjectId, SubjectStripeId, WindowId,
};

use super::bulk::ParsedLine;
use super::columns::StripeBuilder;
use super::genotype::{GtCell, GtKind, ListedGts};
use super::sample_slots::SampleSlots;
use super::site::PrecomputedAlt;
use super::sv::{called_ploidy, compute_spanning_deletion};

/// Finds the calls that need no replay.
pub(super) struct Plain<'a> {
    pub(super) slots: &'a SampleSlots,
    /// Samples to leave out, if any.
    pub(super) replayed: Option<Vec<u64>>,
}

impl Plain<'_> {
    fn has(&self, sample: u32) -> bool {
        let replayed = self.replayed.as_ref();
        replayed.is_none_or(|replayed| !has_bit(replayed, sample))
    }

    /// The samples of `set` for each stripe.
    fn split(&self, set: &[u64]) -> Vec<Vec<u64>> {
        let Some(replayed) = &self.replayed else {
            return self.slots.split(set);
        };
        let words = set.iter().zip(replayed);
        self.slots
            .split(&words.map(|(set, out)| set & !out).collect::<Vec<_>>())
    }

    /// Carriers of allele `alt` of `line` for each stripe, if the line has them as planes.
    fn planes(&self, line: &ParsedLine<'_>, alt: u16) -> Option<Vec<Carriers>> {
        let list = line.samples.list()?;
        let planes = list.planes.as_ref();
        let planes = planes.filter(|_| alt == 1 && self.slots.can_split())?;
        let stripes = self.split(&planes.first).into_iter();
        let stripes = stripes.zip(self.split(&planes.second));
        let mut stripes: Vec<CarrierPlanes> = stripes
            .map(|(first, second)| CarrierPlanes::new(first, second, list.usual.is_phased()))
            .collect();
        let others = list.cells.iter().filter(|cell| self.has(cell.sample));
        for call in others.filter_map(|cell| diploid_carrier(*cell, alt)) {
            if let Some((index, local)) = self.slots.get(call.sample)
                && let Some(planes) = stripes.get_mut(index)
            {
                planes.add(
                    local,
                    call.first || call.two_copies,
                    !call.first,
                    call.phased,
                );
            }
        }
        Some(stripes.into_iter().map(Carriers::Planes).collect())
    }
}

/// Adds the plain diploid calls for all alleles of `line`; returns their number.
pub(super) fn add_line(
    line: &ParsedLine<'_>,
    window: WindowId,
    plain: &Plain<'_>,
    build: &mut [StripeBuilder],
) -> Result<usize, CoreError> {
    let slots = plain.slots;
    let mut added = 0_usize;
    let pass = line.site.filter.iter().all(|f| f == "PASS");
    let cells = LazyCell::new(|| line.all_cells());
    for alt in &line.site.precomputed_alts {
        let carrying = || {
            let cells = cells.iter().filter(|cell| plain.has(cell.sample));
            cells.filter_map(|c| diploid_carrier(*c, alt.alt_idx_1based))
        };
        if alt.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) {
            added = added.saturating_add(add_explicit_stars(carrying(), line, alt, slots, build));
            continue;
        }
        let carriers = plain.planes(line, alt.alt_idx_1based);
        let carriers = carriers.unwrap_or_else(|| list_carriers(carrying(), line, slots));
        let star = match compute_spanning_deletion(&line.site, alt, false, 2) {
            Some(d) => split_by_window(d.contig, d.start_0based, d.end_0based_excl)?
                .into_iter()
                .find(|(w, _, _)| *w == window),
            None => None,
        };
        let star = star.map(|(_, start_0based, end_0based_excl)| StarFact {
            subject: GlobalSubjectId(0),
            modality: slots.modality,
            start_0based,
            end_0based_excl,
            is_hom: false,
            origin_allele: alt.allele_uid,
            written_first: false,
            called_ploidy: called_ploidy(&line.site, 2),
        });
        for ((b, carriers), stripe) in build.iter_mut().zip(carriers).zip(&slots.stripes) {
            if let Some(star) = star {
                add_inferred_stars(star, *stripe, &carriers, b);
            }
            added = added.saturating_add(carriers.len());
            b.columns.push(CallColumn {
                allele_uid: alt.allele_uid,
                pass,
                carriers,
            });
        }
    }
    Ok(added)
}

/// The carriers `calls` for each stripe.
fn list_carriers(
    calls: impl Iterator<Item = DiploidCarrier>,
    line: &ParsedLine<'_>,
    slots: &SampleSlots,
) -> Vec<Carriers> {
    let stripes = slots.stripes.len();
    // Usually exact, and at most what the line itself takes.
    let shares = stripes.saturating_mul(line.site.precomputed_alts.len());
    let expected = line.samples.list().map_or(0, ListedGts::len) / shares.max(1);
    let mut out = vec![Vec::new(); stripes];
    for call in calls {
        let slot = slots.get(call.sample);
        let slot = slot.and_then(|(index, local)| Some((out.get_mut(index)?, local)));
        if let Some((list, local)) = slot {
            if list.is_empty() {
                list.reserve_exact(expected);
            }
            let two = call.two_copies;
            let carrier = Carrier::new(local, two, two, call.phased);
            list.push(carrier.with_written_first(call.first));
        }
    }
    out.into_iter().map(Carriers::List).collect()
}

/// A plain diploid call that carries the allele in question.
#[derive(Clone, Copy)]
pub(super) struct DiploidCarrier {
    pub(super) sample: u32,
    two_copies: bool,
    phased: bool,
    /// The single copy is the first allele.
    first: bool,
}

/// The call of `cell` if it is a plain diploid one that carries allele `alt`.
#[inline]
pub(super) fn diploid_carrier(cell: GtCell, alt: u16) -> Option<DiploidCarrier> {
    let GtKind::Diploid {
        first,
        second,
        phased,
    } = cell.gt.kind()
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

/// Adds the inferred `star` of a deletion for its `carriers` in `stripe`.
fn add_inferred_stars(
    star: StarFact,
    stripe: SubjectStripeId,
    carriers: &Carriers,
    build: &mut StripeBuilder,
) {
    let subject = GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(0));
    for (is_hom, subjects) in [false, true].into_iter().zip(carriers.by_copies()) {
        let fact = Fact::Star(StarFact {
            subject,
            is_hom,
            ..star
        });
        let shared = SharedFact { fact, subjects };
        if star.called_ploidy.is_some() {
            build.facts.extend(shared.facts(stripe));
        } else if !shared.subjects.is_empty() {
            build.shared.push(shared);
        }
    }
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
