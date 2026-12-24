//! Called copies of a subject where several lines of its file call one position.
//!
//! The most complete call decides: `1/1` on one line and `./0` on another are two copies. The copy
//! number of a call is only recorded where it differs from the usual one of the contig, so `None`
//! stands for the usual number: two, or one on `chrM`. A single copy is therefore below `None`, and
//! two recorded copies are above it.

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{CallabilityBand, ContigId, PloidyException};

use crate::facts::{Fact, PloidyFact, allele_scan_locus, is_explicit_star};
use crate::model::PloidyInterval;

/// Copies called on `[start, end)`.
pub(crate) type CalledCopies = (ContigId, u32, u32, Option<PloidyException>);

const fn rank(copies: Option<PloidyException>) -> usize {
    match copies {
        Some(PloidyException::ZeroCopy) => 0,
        Some(PloidyException::Haploid) => 1,
        None => 2,
        Some(PloidyException::Diploid) => 3,
    }
}

/// Exceptions of the most complete call at every position, in ascending order.
pub(crate) fn most_copies(calls: &[CalledCopies]) -> Vec<PloidyInterval> {
    if calls.iter().all(|c| c.3.is_none()) {
        return Vec::new();
    }
    let mut events: Vec<(ContigId, u32, bool, Option<PloidyException>)> = calls
        .iter()
        .filter(|c| c.1 < c.2)
        .flat_map(|&(contig, start, end, copies)| {
            [(contig, start, true, copies), (contig, end, false, copies)]
        })
        .collect();
    events.sort_unstable_by_key(|e| (e.0, e.1));
    let mut open = [0_u64; 4];
    let mut out: Vec<PloidyInterval> = Vec::new();
    let mut at = 0_u32;
    for (contig, pos, opens, copies) in events {
        let top = [
            Some(PloidyException::Diploid),
            None,
            Some(PloidyException::Haploid),
            Some(PloidyException::ZeroCopy),
        ]
        .into_iter()
        .find(|&c| open.get(rank(c)).is_some_and(|n| *n > 0));
        // Nothing is open when the contig changes.
        if at < pos
            && let Some(Some(exception)) = top
        {
            out.push(PloidyInterval {
                contig,
                start_0based: at,
                end_0based_excl: pos,
                exception,
            });
        }
        at = pos;
        if let Some(count) = open.get_mut(rank(copies)) {
            *count = if opens {
                count.saturating_add(1)
            } else {
                count.saturating_sub(1)
            };
        }
    }
    out
}

/// Reconciles the facts of one window that were derived apart: `earlier` from lines of an earlier
/// window with alleles that reach into this one, `later` from the lines of the window itself.
///
/// Where both call a position, the copies recorded in `earlier` only stay if they beat the call in
/// `later`, and the other way round.
pub fn settle_ploidy(earlier: &mut Vec<Fact>, later: &mut Vec<Fact>) {
    drop_beaten(earlier, later);
    drop_beaten(later, earlier);
}

/// Removes single copies from `facts` where `other` has a more complete call.
fn drop_beaten(facts: &mut Vec<Fact>, other: &[Fact]) {
    let slot = |f: &Fact| (f.subject(), f.modality());
    let is_single = |f: &&Fact| matches!(f, Fact::Ploidy(p) if p.copies == 1);
    let slots: BTreeSet<_> = facts.iter().filter(is_single).map(slot).collect();
    let mut calls: BTreeMap<_, Vec<&Fact>> = BTreeMap::new();
    for fact in other.iter().filter(|f| slots.contains(&slot(f))) {
        calls.entry(slot(fact)).or_default().push(fact);
    }
    if calls.is_empty() {
        return;
    }
    let mut kept = Vec::new();
    facts.retain(|fact| match (fact, calls.get(&slot(fact))) {
        (Fact::Ploidy(p), Some(calls)) if p.copies == 1 => {
            kept.extend(single_copies(*p, calls).into_iter().map(Fact::Ploidy));
            false
        }
        _ => true,
    });
    facts.append(&mut kept);
}

/// The parts of `single` at which `calls`, of the same subject, hold no call of more copies.
fn single_copies(single: PloidyFact, calls: &[&Fact]) -> Vec<PloidyFact> {
    let mut called: Vec<(u32, u32)> = Vec::new();
    let mut also_single: Vec<(u32, u32)> = Vec::new();
    for fact in calls {
        match fact {
            Fact::Ploidy(p) if p.copies == 1 => {
                also_single.push((p.start_0based, p.end_0based_excl));
            }
            Fact::Band(b) | Fact::Run(b) if b.band.meets(CallabilityBand::Band1Low) => {
                called.push((b.start_0based, b.end_0based_excl));
            }
            Fact::Star(s) if is_explicit_star(s) => {
                called.push((s.start_0based, s.end_0based_excl));
            }
            Fact::Call(c) if c.dosage > 0 && !c.somatic => {
                if let Some((_, pos)) = allele_scan_locus(&c.allele_uid) {
                    called.push((pos, pos.saturating_add(1)));
                }
            }
            _ => {}
        }
    }
    let inside = |spans: &[(u32, u32)], pos: u32| spans.iter().any(|&(s, e)| s <= pos && pos < e);
    let mut edges: Vec<u32> = called
        .iter()
        .chain(&also_single)
        .flat_map(|&(s, e)| [s, e])
        .collect();
    edges.extend([single.start_0based, single.end_0based_excl]);
    edges.retain(|e| (single.start_0based..=single.end_0based_excl).contains(e));
    edges.sort_unstable();
    edges.dedup();
    let mut out: Vec<PloidyFact> = Vec::new();
    for (&start, &end) in edges.iter().zip(edges.iter().skip(1)) {
        if inside(&called, start) && !inside(&also_single, start) {
            continue;
        }
        match out.last_mut() {
            Some(last) if last.end_0based_excl == start => last.end_0based_excl = end,
            _ => out.push(PloidyFact {
                start_0based: start,
                end_0based_excl: end,
                ..single
            }),
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use warptile_core::{GlobalSubjectId, ModalitySlot};

    use super::*;
    use crate::facts::BandFact;

    const HAPLOID: Option<PloidyException> = Some(PloidyException::Haploid);
    const DIPLOID: Option<PloidyException> = Some(PloidyException::Diploid);

    fn settled(calls: &[(u32, u32, Option<PloidyException>)]) -> Vec<(u32, u32, u8)> {
        let calls: Vec<CalledCopies> = calls.iter().map(|c| (ContigId(1), c.0, c.1, c.2)).collect();
        let out = most_copies(&calls).into_iter();
        out.map(|p| (p.start_0based, p.end_0based_excl, p.exception.copy_count()))
            .collect()
    }

    #[test]
    fn the_most_complete_call_wins() {
        assert_eq!(settled(&[(5, 6, None), (9, 10, None)]), []);
        assert_eq!(settled(&[(5, 6, HAPLOID), (5, 6, None)]), []);
        assert_eq!(settled(&[(5, 6, None), (5, 6, DIPLOID)]), [(5, 6, 2)]);
        assert_eq!(settled(&[(5, 6, HAPLOID), (5, 6, DIPLOID)]), [(5, 6, 2)]);
        assert_eq!(
            settled(&[(5, 20, HAPLOID), (8, 9, None), (12, 13, DIPLOID)]),
            [(5, 8, 1), (9, 12, 1), (12, 13, 2), (13, 20, 1)]
        );
    }

    #[test]
    fn facts_derived_apart_are_reconciled() {
        let subject = GlobalSubjectId(4);
        let modality = ModalitySlot::SrsWgs;
        let single = |start_0based, end_0based_excl| {
            Fact::Ploidy(PloidyFact {
                subject,
                modality,
                start_0based,
                end_0based_excl,
                copies: 1,
            })
        };
        let band = |start_0based, end_0based_excl| {
            Fact::Band(BandFact {
                subject,
                modality,
                start_0based,
                end_0based_excl,
                band: CallabilityBand::Band3HighPass,
            })
        };
        // 7 is called on two copies by the later line, 9 on one by both.
        let mut earlier = vec![band(7, 10), single(7, 10)];
        let mut later = vec![band(7, 8), band(9, 10), single(9, 10)];
        settle_ploidy(&mut earlier, &mut later);
        assert_eq!(earlier, [band(7, 10), single(8, 10)]);
        assert_eq!(later, [band(7, 8), band(9, 10), single(9, 10)]);

        // The other way round.
        let mut earlier = vec![band(7, 8)];
        let mut later = vec![band(7, 8), single(7, 8)];
        settle_ploidy(&mut earlier, &mut later);
        assert_eq!(later, [band(7, 8)]);
    }
}
