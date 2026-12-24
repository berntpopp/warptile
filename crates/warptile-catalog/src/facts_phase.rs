//! Phase of calls that carry no allele.
//!
//! Whether `0|1` is phased and which haplotype carries the allele is part of the
//! [`CallFact`](crate::facts::CallFact). A hom-ref call has no fact of its own, so its phase is kept
//! as [`Fact::Phase`] intervals. Ingest first collects one observation per call or reference block,
//! phased or not. [`settle_phase`] then joins them, once all observations of a window are there: a
//! phased run reaches from one unphased hom-ref call to the next, and through the whole window if
//! there is none. In a phased file every subject therefore has the same single interval per window.
//! A run says nothing about callability, and calls that carry an allele do not consult it.

use serde::{Deserialize, Serialize};
use warptile_codec::PhaseRunKind;
use warptile_core::{GlobalSubjectId, ModalitySlot, WindowId};

use crate::facts::Fact;

/// Statement of a [`PhaseFact`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum PhaseKind {
    /// An unphased hom-ref call, `0/0`. Only exists until [`settle_phase`].
    Unphased,
    /// Hom-ref and `*` calls are phased: `0|0`.
    Phased,
    /// Calls without any called allele are phased: `.|.`.
    PhasedNoCall,
    /// The called copy of a half-call is written first: `0/.`.
    CalledFirst,
}

/// Phase of a subject's calls that carry no allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct PhaseFact {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Inclusive start.
    pub start_0based: u32,
    /// Exclusive end.
    pub end_0based_excl: u32,
    /// What holds for the calls in the interval.
    pub kind: PhaseKind,
}

impl PhaseKind {
    /// Kind in a tile; `None` for [`Self::Unphased`], which tiles do not store.
    pub(crate) const fn stored(self) -> Option<PhaseRunKind> {
        match self {
            Self::Unphased => None,
            Self::Phased => Some(PhaseRunKind::Phased),
            Self::PhasedNoCall => Some(PhaseRunKind::PhasedNoCall),
            Self::CalledFirst => Some(PhaseRunKind::CalledFirst),
        }
    }
}

impl From<PhaseRunKind> for PhaseKind {
    fn from(kind: PhaseRunKind) -> Self {
        match kind {
            PhaseRunKind::Phased => Self::Phased,
            PhaseRunKind::PhasedNoCall => Self::PhasedNoCall,
            PhaseRunKind::CalledFirst => Self::CalledFirst,
        }
    }
}

/// Joins the phase observations among the `facts` of `window`; see the module documentation.
///
/// Must run once, on all facts of the window.
pub fn settle_phase(window: WindowId, facts: &mut Vec<Fact>) {
    let mut seen = Vec::new();
    facts.retain(|fact| match fact {
        Fact::Phase(p) => {
            seen.push(*p);
            false
        }
        _ => true,
    });
    facts.extend(settled(window, seen).into_iter().map(Fact::Phase));
}

/// Joined form of all phase observations of `window`.
pub(crate) fn settled(window: WindowId, mut seen: Vec<PhaseFact>) -> Vec<PhaseFact> {
    if seen.iter().all(|p| p.kind == PhaseKind::Unphased) {
        return Vec::new();
    }
    let edge = |pos: u64| u32::try_from(pos).unwrap_or(u32::MAX);
    let (first, last) = (
        edge(window.start_pos_0based()),
        edge(window.end_pos_0based()),
    );
    let slot = |p: &PhaseFact| (p.subject, p.modality);
    seen.sort_unstable_by_key(|p| (slot(p), p.start_0based, p.kind, p.end_0based_excl));
    let mut out = Vec::new();
    for group in seen.chunk_by(|a, b| slot(a) == slot(b)) {
        join_runs(group, first, last, &mut out);
        for kind in [PhaseKind::PhasedNoCall, PhaseKind::CalledFirst] {
            join_touching(group.iter().filter(|p| p.kind == kind), &mut out);
        }
    }
    out
}

/// Phased runs of one subject. `group` is sorted by position.
fn join_runs(group: &[PhaseFact], first: u32, last: u32, out: &mut Vec<PhaseFact>) {
    // End of the unphased calls so far, and the run that is still growing.
    let mut unphased_until = first;
    let mut open: Option<PhaseFact> = None;
    for &p in group {
        match p.kind {
            // Inside a phased block.
            PhaseKind::Unphased if open.is_some_and(|r| p.end_0based_excl < r.end_0based_excl) => {}
            PhaseKind::Unphased => {
                if let Some(run) = open.take() {
                    out.push(PhaseFact {
                        end_0based_excl: run.end_0based_excl.max(p.start_0based),
                        ..run
                    });
                }
                unphased_until = unphased_until.max(p.end_0based_excl);
            }
            PhaseKind::Phased => {
                let start = open.map_or(unphased_until.min(p.start_0based), |r| r.start_0based);
                let end = open.map_or(p.end_0based_excl, |r| {
                    r.end_0based_excl.max(p.end_0based_excl)
                });
                let run = PhaseFact {
                    start_0based: start,
                    end_0based_excl: end,
                    ..p
                };
                // An unphased block goes on behind this call.
                if unphased_until > end {
                    out.push(run);
                    open = None;
                } else {
                    open = Some(run);
                }
            }
            PhaseKind::PhasedNoCall | PhaseKind::CalledFirst => {}
        }
    }
    out.extend(open.map(|run| PhaseFact {
        end_0based_excl: run.end_0based_excl.max(last),
        ..run
    }));
}

fn join_touching<'a>(group: impl Iterator<Item = &'a PhaseFact>, out: &mut Vec<PhaseFact>) {
    let mut open: Option<PhaseFact> = None;
    for &p in group {
        match &mut open {
            Some(run) if p.start_0based <= run.end_0based_excl => {
                run.end_0based_excl = run.end_0based_excl.max(p.end_0based_excl);
            }
            _ => out.extend(open.replace(p)),
        }
    }
    out.extend(open);
}

#[cfg(test)]
mod tests {
    use warptile_core::ContigId;

    use super::PhaseKind::{CalledFirst, Phased, PhasedNoCall, Unphased};
    use super::*;

    /// Settles `(start, end, kind)` observations of one subject in the window `65536..131072`.
    fn settle(seen: &[(u32, u32, PhaseKind)]) -> Vec<(u32, u32, PhaseKind)> {
        let seen = seen
            .iter()
            .rev()
            .map(|&(start_0based, end_0based_excl, kind)| PhaseFact {
                subject: GlobalSubjectId(5),
                modality: ModalitySlot::SrsWgs,
                start_0based,
                end_0based_excl,
                kind,
            });
        let window = WindowId {
            contig: ContigId(2),
            window_idx: 1,
        };
        let out = settled(window, seen.collect());
        out.iter()
            .map(|p| (p.start_0based, p.end_0based_excl, p.kind))
            .collect()
    }

    #[test]
    fn runs_reach_to_the_next_unphased_call() {
        assert_eq!(settle(&[(70_000, 70_001, Unphased)]), []);
        assert_eq!(
            settle(&[(70_000, 70_001, Phased), (80_000, 80_001, Phased)]),
            [(65_536, 131_072, Phased)]
        );
        assert_eq!(
            settle(&[
                (70_000, 70_001, Phased),
                (80_000, 80_001, Unphased),
                (90_000, 90_001, Unphased),
                (90_005, 90_006, Phased),
                (100_000, 100_100, Unphased),
            ]),
            [(65_536, 80_000, Phased), (90_001, 100_000, Phased)]
        );
    }

    #[test]
    fn a_phased_call_wins_over_an_unphased_one_at_its_position() {
        assert_eq!(
            settle(&[(70_000, 70_100, Unphased), (70_050, 70_051, Phased)]),
            [(70_050, 70_051, Phased)]
        );
        assert_eq!(
            settle(&[(70_000, 70_001, Unphased), (70_000, 70_001, Phased)]),
            [(70_000, 131_072, Phased)]
        );
        assert_eq!(
            settle(&[(70_000, 70_100, Phased), (70_050, 70_051, Unphased)]),
            [(65_536, 131_072, Phased)]
        );
        // The runs of a subject never overlap.
        assert_eq!(
            settle(&[
                (70_000, 70_100, Phased),
                (70_050, 70_100, Unphased),
                (70_200, 70_201, Phased),
            ]),
            [(65_536, 70_100, Phased), (70_100, 131_072, Phased)]
        );
    }

    #[test]
    fn no_calls_and_half_calls_stay_exact() {
        assert_eq!(
            settle(&[
                (70_000, 70_001, PhasedNoCall),
                (70_001, 70_002, PhasedNoCall),
                (70_005, 70_006, PhasedNoCall),
                (70_005, 70_006, CalledFirst),
            ]),
            [
                (70_000, 70_002, PhasedNoCall),
                (70_005, 70_006, PhasedNoCall),
                (70_005, 70_006, CalledFirst),
            ]
        );
    }
}
