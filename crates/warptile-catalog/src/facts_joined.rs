//! Ploidy of bulk loads, which join neighbouring lines like runs do.
//!
//! A bulk load stores equal single copies (`0/.` or `0`) of several lines as one fact from the first to
//! the last line. Like a [`Fact::Run`] it says nothing about the positions between them, but a tile has no
//! list of them for the ploidy. This does not matter while nobody is called there. Before another
//! callset of the same subject is added, the fact is cut where that callset has evidence.

use std::collections::{BTreeMap, BTreeSet};

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{CallabilityBand, GlobalSubjectId, ModalitySlot};

use crate::facts::{BandFact, Fact, PhaseKind, allele_scan_locus};
use crate::facts_runs::{CoverIndex, cut, pieces};

/// Facts and what replaces each.
pub(crate) type Changes = Vec<(Fact, Vec<Fact>)>;
pub(crate) type Slot = (GlobalSubjectId, ModalitySlot);

/// The positions of a fact that joins the single copies of several lines, like a run.
fn joined_lines(fact: &Fact) -> Option<BandFact> {
    span_of(fact).filter(|b| b.end_0based_excl.saturating_sub(b.start_0based) > 1)
}

/// The positions of a fact about single copies, as a band.
fn span_of(fact: &Fact) -> Option<BandFact> {
    let (start_0based, end_0based_excl) = match fact {
        Fact::Ploidy(p) => (p.start_0based, p.end_0based_excl),
        Fact::Phase(p) if matches!(p.kind, PhaseKind::Half | PhaseKind::CalledFirst) => {
            (p.start_0based, p.end_0based_excl)
        }
        _ => return None,
    };
    Some(BandFact {
        subject: fact.subject(),
        modality: fact.modality(),
        start_0based,
        end_0based_excl,
        band: CallabilityBand::Band0Uncallable,
    })
}

fn with_span(mut fact: Fact, span: &BandFact) -> Fact {
    let (start, end) = match &mut fact {
        Fact::Ploidy(p) => (&mut p.start_0based, &mut p.end_0based_excl),
        Fact::Phase(p) => (&mut p.start_0based, &mut p.end_0based_excl),
        _ => return fact,
    };
    (*start, *end) = (span.start_0based, span.end_0based_excl);
    fact
}

/// Slots with runs in which [`joined_lines`] may reach over positions without a line.
fn slots_with_joined_lines<'a>(facts: impl Iterator<Item = &'a Fact> + Clone) -> BTreeSet<Slot> {
    let joined = facts.clone().filter_map(joined_lines);
    let mut slots: BTreeSet<Slot> = joined.map(|b| (b.subject, b.modality)).collect();
    if !slots.is_empty() {
        let runs = facts.filter(|f| matches!(f, Fact::Run(_)));
        let runs: BTreeSet<Slot> = runs.map(|f| (f.subject(), f.modality())).collect();
        slots.retain(|slot| runs.contains(slot));
    }
    slots
}

/// Positions at which `facts` say something about the genotype of each of `slots`.
pub(crate) fn evidence<'a>(
    facts: impl Iterator<Item = &'a Fact> + Clone,
    slots: &BTreeSet<Slot>,
) -> BTreeMap<Slot, Bitmap> {
    let index = CoverIndex::new(facts.clone());
    let mut out: BTreeMap<Slot, Bitmap> = BTreeMap::new();
    for fact in facts {
        let slot = (fact.subject(), fact.modality());
        if !slots.contains(&slot) {
            continue;
        }
        let positions = out.entry(slot).or_default();
        match fact {
            Fact::Band(b) => positions.add_range(b.start_0based..b.end_0based_excl),
            Fact::Star(s) => positions.add_range(s.start_0based..s.end_0based_excl),
            Fact::Run(run) => {
                if let Some(covered) = index.covered(run.modality) {
                    let mut lines = Bitmap::new();
                    lines.add_range(run.start_0based..run.end_0based_excl);
                    lines.and_inplace(covered);
                    positions.or_inplace(&lines);
                }
            }
            Fact::Call(c) if c.dosage > 0 && !c.somatic => {
                if let Some((_, pos)) = allele_scan_locus(&c.allele_uid) {
                    positions.add_range(pos..pos.saturating_add(1));
                }
            }
            _ => {}
        }
    }
    out
}

/// What replaces the facts of `slots` that join several lines, so that they name lines only.
pub(crate) fn exact_lines<'a>(
    facts: impl Iterator<Item = &'a Fact> + Clone,
    slots: &BTreeSet<Slot>,
) -> Changes {
    let mut joined = slots_with_joined_lines(facts.clone());
    joined.retain(|slot| slots.contains(slot));
    if joined.is_empty() {
        return Vec::new();
    }
    let own = evidence(facts.clone(), &joined);
    let exact = facts.filter_map(|fact| {
        let span = joined_lines(fact)?;
        let lines = own.get(&(span.subject, span.modality))?;
        let parts = pieces(&span, lines);
        Some((*fact, parts.iter().map(|b| with_span(*fact, b)).collect()))
    });
    exact.collect()
}

/// What replaces the facts among `facts` that join several lines of a subject, so that they do not
/// apply to what `others`, facts of other callsets, say about the subject between these lines.
pub(crate) fn lines_apart<'a>(
    facts: impl Iterator<Item = &'a Fact> + Clone,
    others: impl Iterator<Item = &'a Fact> + Clone,
) -> Changes {
    let mut joined = slots_with_joined_lines(facts.clone());
    if joined.is_empty() {
        return Vec::new();
    }
    let mut holes = evidence(others, &joined);
    joined.retain(|slot| holes.contains_key(slot));
    let own = evidence(facts.clone(), &joined);
    for (slot, positions) in &mut holes {
        if let Some(lines) = own.get(slot) {
            positions.andnot_inplace(lines);
        }
    }
    let apart = facts.filter_map(|fact| {
        let span = joined_lines(fact)?;
        let holes = holes.get(&(span.subject, span.modality))?;
        let parts = cut(&span, holes);
        Some((*fact, parts.iter().map(|b| with_span(*fact, b)).collect()))
    });
    apart.collect()
}

/// `fact` without `positions`, if it has any of them.
pub(crate) fn without(fact: &Fact, positions: &Bitmap) -> Option<(Fact, Vec<Fact>)> {
    let span = span_of(fact)?;
    let parts = cut(&span, positions);
    let is_whole = parts.as_slice() == [span];
    (!is_whole).then(|| (*fact, parts.iter().map(|b| with_span(*fact, b)).collect()))
}

pub(crate) fn replace_counts(counts: &mut BTreeMap<Fact, i64>, changes: Changes) {
    for (old, new) in changes {
        counts.remove(&old);
        counts.extend(new.into_iter().map(|fact| (fact, 1)));
    }
}

/// Same as [`replace_counts`] for a list of distinct facts, which it leaves unsorted.
pub(crate) fn replace_list(facts: &mut Vec<Fact>, changes: Changes) {
    if changes.is_empty() {
        return;
    }
    let (old, new): (BTreeSet<Fact>, Vec<Vec<Fact>>) = changes.into_iter().unzip();
    facts.retain(|fact| !old.contains(fact));
    facts.extend(new.into_iter().flatten());
}
