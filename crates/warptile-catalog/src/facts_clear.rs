//! Calls of several callsets of one person in one slot.
//!
//! Facts do not name their callset, so what a callset says is compared when it joins the others: for
//! each allele the call of the higher [`Rank`] wins, so that no allele gets lost. Calls of equal rank
//! that differ both stay. Inside a callset the record of an allele decides, see [`OwnFact`].
//!
//! A position has one number of copies and one mark for half calls, so it cannot tell a haploid call of
//! one allele from a half call of another. Where several callsets call a position and one of them has
//! a haploid call there, the position is haploid for all alleles: `./1` becomes `1`. With that the
//! order of the callsets does not matter.

use std::collections::{BTreeMap, BTreeSet};

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{AlleleUid, CallabilityBand, WindowId};

use crate::facts::{
    Fact, OwnFact, PhaseFact, PhaseKind, PloidyFact, WindowFact, allele_scan_locus,
    is_explicit_star,
};
use crate::facts_joined::{Changes, Slot, evidence, replace_counts, replace_list, without};

/// What a call says about an allele, from the weakest to the strongest.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Rank {
    /// `./.`
    Missing,
    /// `0/.`
    HalfWithout,
    /// `0/0`, `0`
    Without,
    /// `./1`
    HalfCarrier,
    /// `0/1`, `1/1`, `1`
    Carrier,
}

/// What one side says about one slot.
#[derive(Default)]
struct Side {
    called: Bitmap,
    /// Called positions with a half call as the most complete one.
    half: Bitmap,
    /// Positions at which single copies are half calls.
    marks: Bitmap,
    /// Positions with one copy.
    single: Bitmap,
    /// Positions with a haploid call of some allele.
    haploid: Bitmap,
    own: BTreeMap<AlleleUid, u8>,
    calls: BTreeSet<AlleleUid>,
}

impl Side {
    fn rank(&self, allele: &AlleleUid, pos: u32) -> Rank {
        let (is_called, is_half) = match self.own.get(allele) {
            Some(copies) => (*copies > 0, self.marks.contains(pos)),
            None => (self.called.contains(pos), self.half.contains(pos)),
        };
        match (is_called, is_half, self.calls.contains(allele)) {
            (false, ..) => Rank::Missing,
            (true, true, false) => Rank::HalfWithout,
            (true, false, false) => Rank::Without,
            (true, true, true) => Rank::HalfCarrier,
            (true, false, true) => Rank::Carrier,
        }
    }
}

fn slot_of(fact: &Fact) -> Slot {
    (fact.subject(), fact.modality())
}

fn sides<'a>(
    facts: impl Iterator<Item = &'a Fact> + Clone,
    slots: &BTreeSet<Slot>,
) -> BTreeMap<Slot, Side> {
    let calls = facts.clone().filter(|f| match f {
        Fact::Band(b) => b.band != CallabilityBand::Band0Uncallable,
        Fact::Star(s) => is_explicit_star(s),
        _ => true,
    });
    let mut out: BTreeMap<Slot, Side> = BTreeMap::new();
    for (slot, called) in evidence(calls, slots) {
        out.entry(slot).or_default().called = called;
    }
    for fact in facts {
        let slot = slot_of(fact);
        if !slots.contains(&slot) {
            continue;
        }
        let side = out.entry(slot).or_default();
        match fact {
            Fact::Ploidy(p) if p.copies == 1 => {
                side.single.add_range(p.start_0based..p.end_0based_excl);
            }
            Fact::Phase(p) if p.kind == PhaseKind::Half => {
                side.marks.add_range(p.start_0based..p.end_0based_excl);
            }
            Fact::Own(own) => {
                side.own.insert(own.allele_uid, own.copies);
            }
            Fact::Call(c) if c.dosage > 0 && !c.somatic => {
                side.calls.insert(c.allele_uid);
            }
            _ => {}
        }
    }
    for side in out.values_mut() {
        side.haploid = side.single.and(&side.called);
        side.half = side.haploid.and(&side.marks);
        for (allele, copies) in &side.own {
            if let Some((_, pos)) = allele_scan_locus(allele).filter(|_| *copies > 0) {
                side.haploid.add_range(pos..pos.saturating_add(1));
            }
        }
        side.haploid.andnot_inplace(&side.marks);
    }
    out
}

/// What one side of a slot loses.
#[derive(Default)]
struct Lost {
    /// Alleles whose call and own record go.
    alleles: BTreeSet<AlleleUid>,
    /// Positions whose half call goes.
    half: Bitmap,
    /// Positions whose marks for half calls go.
    marks: Bitmap,
}

impl Lost {
    fn change(&self, fact: &Fact) -> Option<(Fact, Vec<Fact>)> {
        let goes = |goes: bool| goes.then(|| (*fact, Vec::new()));
        match fact {
            Fact::Call(c) => goes(!c.somatic && self.alleles.contains(&c.allele_uid)),
            Fact::Own(o) => goes(self.alleles.contains(&o.allele_uid)),
            Fact::Star(s) => goes(is_explicit_star(s) && self.half.contains(s.start_0based)),
            Fact::Ploidy(p) if p.copies == 1 => without(fact, &self.half),
            Fact::Phase(p) if matches!(p.kind, PhaseKind::Half | PhaseKind::CalledFirst) => {
                without(fact, &self.marks)
            }
            _ => None,
        }
    }
}

/// Compares two sides of a slot. Also returns the facts that the result needs in addition.
fn compare([a, b]: [&Side; 2], slot: Slot) -> ([Lost; 2], BTreeSet<Fact>) {
    let (subject, modality) = slot;
    // Positions that both call, at least one of them completely.
    let complete = a.called.and(&b.called).andnot(&a.half.and(&b.half));
    let haploid = a.haploid.or(&b.haploid).and(&a.called).and(&b.called);
    let mut lost = [a, b].map(|side| Lost {
        alleles: BTreeSet::new(),
        half: side.half.and(&complete).andnot(&haploid),
        marks: complete.clone(),
    });
    let still_double = haploid.andnot(&a.single).andnot(&b.single);
    let mut new: BTreeSet<Fact> = still_double
        .iter()
        .map(|pos| {
            Fact::Ploidy(PloidyFact {
                subject,
                modality,
                start_0based: pos,
                end_0based_excl: pos.saturating_add(1),
                copies: 1,
            })
        })
        .collect();
    let own = a.own.keys().chain(b.own.keys());
    let alleles: BTreeSet<&AlleleUid> = own.chain(&a.calls).chain(&b.calls).collect();
    for allele in alleles {
        let Some((_, pos)) = allele_scan_locus(allele) else {
            continue;
        };
        let ranks = [a, b].map(|side| side.rank(allele, pos));
        let best = ranks.into_iter().max().unwrap_or(Rank::Missing);
        for (lost, rank) in lost.iter_mut().zip(ranks) {
            if rank != best {
                lost.alleles.insert(*allele);
            }
        }
        let is_half = matches!(best, Rank::HalfWithout | Rank::HalfCarrier);
        if is_half && complete.contains(pos) && !haploid.contains(pos) {
            new.insert(Fact::Own(OwnFact {
                subject,
                modality,
                allele_uid: *allele,
                copies: 1,
            }));
            for kind in [PhaseKind::Half, PhaseKind::CalledFirst] {
                new.insert(Fact::Phase(PhaseFact {
                    subject,
                    modality,
                    start_0based: pos,
                    end_0based_excl: pos.saturating_add(1),
                    kind,
                }));
            }
        }
    }
    (lost, new)
}

/// Changes of `old` and `added`, facts of different callsets, and facts that come in addition.
fn settle<'a>(
    old: impl Iterator<Item = &'a Fact> + Clone,
    added: impl Iterator<Item = &'a Fact> + Clone,
) -> (Changes, Changes, BTreeSet<Fact>) {
    let is_weak = |f: &&Fact| match f {
        Fact::Own(_) => true,
        Fact::Phase(p) => p.kind == PhaseKind::Half,
        _ => false,
    };
    let weak = old.clone().chain(added.clone()).filter(is_weak);
    let mut slots: BTreeSet<Slot> = weak.map(slot_of).collect();
    if !slots.is_empty() {
        let is_person = |f: &&Fact| !matches!(f, Fact::Cover(_));
        let of_old: BTreeSet<Slot> = old.clone().filter(is_person).map(slot_of).collect();
        let of_added: BTreeSet<Slot> = added.clone().filter(is_person).map(slot_of).collect();
        slots.retain(|slot| of_old.contains(slot) && of_added.contains(slot));
    }
    if slots.is_empty() {
        return <_>::default();
    }
    let (before, after) = (sides(old.clone(), &slots), sides(added.clone(), &slots));
    let (mut lost_old, mut lost_added) = (BTreeMap::new(), BTreeMap::new());
    let (none, mut new) = (Side::default(), BTreeSet::new());
    for slot in slots {
        let of = [&before, &after].map(|sides| sides.get(&slot).unwrap_or(&none));
        let ([a, b], own) = compare(of, slot);
        lost_old.insert(slot, a);
        lost_added.insert(slot, b);
        new.extend(own);
    }
    let change = |fact: &Fact, lost: &BTreeMap<Slot, Lost>| lost.get(&slot_of(fact))?.change(fact);
    (
        old.filter_map(|f| change(f, &lost_old)).collect(),
        added.filter_map(|f| change(f, &lost_added)).collect(),
        new,
    )
}

/// Takes from the stored facts of a window and from those of further callsets what the other side
/// says with a higher [`Rank`].
pub(crate) fn settle_added(old: &mut BTreeMap<Fact, i64>, added: &mut Vec<Fact>) {
    let (of_old, of_added, new) = settle(old.keys(), added.iter());
    replace_counts(old, of_old);
    replace_list(added, of_added);
    let present: BTreeSet<Fact> = added.iter().copied().collect();
    added.extend(
        new.into_iter()
            .filter(|f| !old.contains_key(f) && !present.contains(f)),
    );
}

/// The facts of two callsets, or groups of callsets, of one slot together.
pub(crate) fn united_callsets(
    old: &BTreeSet<WindowFact>,
    added: BTreeSet<WindowFact>,
) -> BTreeSet<WindowFact> {
    let mut by_window: BTreeMap<WindowId, [Vec<Fact>; 2]> = BTreeMap::new();
    for &(window, fact) in old {
        let [old, _] = by_window.entry(window).or_default();
        old.push(fact);
    }
    for (window, fact) in added {
        let [_, added] = by_window.entry(window).or_default();
        added.push(fact);
    }
    let mut out = BTreeSet::new();
    for (window, [mut old, mut added]) in by_window {
        let (of_old, of_added, new) = settle(old.iter(), added.iter());
        replace_list(&mut old, of_old);
        replace_list(&mut added, of_added);
        let all = old.into_iter().chain(added).chain(new);
        out.extend(all.map(|fact| (window, fact)));
    }
    out
}
