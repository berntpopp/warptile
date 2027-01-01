//! Phase of calls that carry no allele.
//!
//! Whether `0|1` is phased and which haplotype carries the allele is part of the
//! [`CallFact`](crate::facts::CallFact). A hom-ref call has no fact of its own, so its phase is kept
//! as [`Fact::Phase`] intervals. Ingest first collects one observation per call or reference block,
//! phased or not. [`settle_phase`] then joins them, once all observations of a window are there: a
//! phased run reaches from one unphased hom-ref call to the next, and through the whole window if
//! there is none. In a phased file every subject therefore has the same single interval per window.
//! A run says nothing about callability, and calls that carry an allele do not consult it.
//!
//! The same facts keep apart `1` and `./1`, which both have one called copy: half-calls are listed
//! position by position, and all other one-copy calls of a window with a haploid call are haploid.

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
    /// Genotypes with one called copy are haploid, `1`, except at [`Self::Half`] positions.
    Haploid,
    /// Genotypes with one called copy are half-calls: `./1`.
    Half,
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
            Self::Haploid => Some(PhaseRunKind::Haploid),
            Self::Half => Some(PhaseRunKind::Half),
        }
    }
}

impl From<PhaseRunKind> for PhaseKind {
    fn from(kind: PhaseRunKind) -> Self {
        match kind {
            PhaseRunKind::Phased => Self::Phased,
            PhaseRunKind::PhasedNoCall => Self::PhasedNoCall,
            PhaseRunKind::CalledFirst => Self::CalledFirst,
            PhaseRunKind::Haploid => Self::Haploid,
            PhaseRunKind::Half => Self::Half,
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

/// Joins equal facts of a subject that overlap, as those of two callsets can. Readers expect that no
/// two do. Phased runs reach over positions that neither callset calls, so joining them would reach
/// over the unphased calls behind the shorter one.
pub(crate) fn without_overlaps(mut facts: Vec<PhaseFact>) -> Vec<PhaseFact> {
    let key = |p: &PhaseFact| (p.modality, p.subject, p.kind);
    facts.sort_unstable_by_key(|p| (key(p), p.start_0based));
    facts.dedup_by(|next, open| {
        let overlap = next.kind != PhaseKind::Phased
            && key(next) == key(open)
            && next.start_0based < open.end_0based_excl;
        if overlap {
            open.end_0based_excl = open.end_0based_excl.max(next.end_0based_excl);
        }
        overlap
    });
    facts
}

/// Joined form of the phase observations `seen` in `window`, as [`settle_phase`] would store them.
///
/// `seen` must hold all observations of every subject in it.
#[must_use]
pub fn settled(window: WindowId, mut seen: Vec<PhaseFact>) -> Vec<PhaseFact> {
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
        if let Some(haploid) = group.iter().find(|p| p.kind == PhaseKind::Haploid) {
            out.push(PhaseFact {
                start_0based: first,
                end_0based_excl: last,
                ..*haploid
            });
        }
        for kind in [
            PhaseKind::PhasedNoCall,
            PhaseKind::CalledFirst,
            PhaseKind::Half,
        ] {
            join_touching(group.iter().filter(|p| p.kind == kind), &mut out);
        }
    }
    out
}

/// Phased runs of one subject, which never overlap. `group` is sorted by position.
fn join_runs(group: &[PhaseFact], first: u32, last: u32, out: &mut Vec<PhaseFact>) {
    // End of the unphased calls and of the finished runs so far, and the run that still grows.
    let (mut unphased_until, mut finished_until) = (first, first);
    let mut open: Option<PhaseFact> = None;
    // A run that would lie within the one before it is empty.
    let mut finish = |run: PhaseFact, end: u32| {
        if run.start_0based < end {
            out.push(PhaseFact {
                end_0based_excl: end,
                ..run
            });
        }
        end
    };
    for &p in group {
        match p.kind {
            // Inside a phased block.
            PhaseKind::Unphased if open.is_some_and(|r| p.end_0based_excl < r.end_0based_excl) => {}
            PhaseKind::Unphased => {
                if let Some(run) = open.take() {
                    let end = finish(run, run.end_0based_excl.max(p.start_0based));
                    finished_until = finished_until.max(end);
                }
                unphased_until = unphased_until.max(p.end_0based_excl);
            }
            PhaseKind::Phased => {
                let mut run = open.take().unwrap_or(PhaseFact {
                    start_0based: unphased_until.min(p.start_0based).max(finished_until),
                    ..p
                });
                run.end_0based_excl = run.end_0based_excl.max(p.end_0based_excl);
                if unphased_until <= run.end_0based_excl {
                    open = Some(run);
                } else {
                    // An unphased block goes on behind this call.
                    finished_until = finished_until.max(finish(run, run.end_0based_excl));
                }
            }
            PhaseKind::PhasedNoCall
            | PhaseKind::CalledFirst
            | PhaseKind::Haploid
            | PhaseKind::Half => {}
        }
    }
    if let Some(run) = open {
        finish(run, run.end_0based_excl.max(last));
    }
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
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use warptile_core::ContigId;

    use super::PhaseKind::{CalledFirst, Half, Haploid, Phased, PhasedNoCall, Unphased};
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
    fn runs_of_a_subject_never_overlap() {
        // Four lines at 70,000 that disagree.
        assert_eq!(
            settle(&[
                (69_000, 70_001, Phased),
                (70_000, 70_001, Unphased),
                (70_000, 70_020, Phased),
                (80_000, 80_001, Unphased),
            ]),
            [(65_536, 70_001, Phased), (70_001, 80_000, Phased)]
        );
        let mut rng = fastrand::Rng::with_seed(3);
        for _ in 0..2_000 {
            let seen: Vec<_> = (0..rng.usize(1..9))
                .map(|_| {
                    let start = 70_000 + rng.u32(0..12);
                    let kind = if rng.bool() { Phased } else { Unphased };
                    (start, start + rng.u32(1..6), kind)
                })
                .collect();
            let runs = settle(&seen);
            assert!(runs.iter().all(|&(s, e, _)| s < e), "{seen:?} -> {runs:?}");
            for pair in runs.windows(2) {
                assert!(pair[0].1 <= pair[1].0, "{seen:?} -> {runs:?}");
            }
            for pos in 70_000..70_018 {
                let covers = |s: u32, e: u32| s <= pos && pos < e;
                let any = |k| seen.iter().any(|&(s, e, kind)| kind == k && covers(s, e));
                let phased = runs.iter().any(|&(s, e, _)| covers(s, e));
                if any(Phased) || any(Unphased) {
                    assert_eq!(phased, any(Phased), "{pos}: {seen:?} -> {runs:?}");
                }
            }
        }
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

    #[test]
    fn half_calls_are_exceptions_in_a_haploid_window() {
        assert_eq!(
            settle(&[
                (70_000, 70_001, Haploid),
                (70_004, 70_005, Half),
                (70_009, 70_010, Haploid),
            ]),
            [(65_536, 131_072, Haploid), (70_004, 70_005, Half)]
        );
    }

    /// A log written before haplotype order was kept does not say which allele comes first, so its
    /// calls become unphased, like those of tiles from that time.
    #[test]
    fn calls_of_old_logs_are_unphased() {
        use crate::facts::{SlotKind, from_event};
        use warptile_core::{
            AllelePayload, AlleleUid, CapsuleDeltaEvent, CoordSystemDigest, LocusAnchor,
        };

        let stored = |written_first: &str| {
            let uid = serde_json::to_string(&AlleleUid::compute(
                CoordSystemDigest::from_descriptor("GRCh38"),
                &LocusAnchor::Linear {
                    contig: ContigId(2),
                    pos_0based: 70_000,
                    ref_len: 1,
                },
                &AllelePayload::LinearAlt {
                    ref_bases: b"A".to_vec(),
                    alt_bases: b"C".to_vec(),
                },
            ));
            format!(
                r#"{{"AlleleCountDelta":{{"window":{{"contig":2,"window_idx":1}},"allele_uid":{},
                "subject":5,"modality":"SrsWgs","delta_ac":1,"delta_hom":0,"phased":true,
                {written_first}"pass":true,"gq":50,"partition":"GermlineDiploid",
                "somatic_vaf":null,"heteroplasmy":null}}}}"#,
                uid.unwrap()
            )
        };
        for (field, expected) in [
            ("", (false, false)),
            (r#""written_first":true,"#, (true, true)),
            (r#""written_first":false,"#, (true, false)),
        ] {
            let event: CapsuleDeltaEvent = serde_json::from_str(&stored(field)).unwrap();
            let (_, fact, sign) = from_event(SlotKind::Germline, 1, &event);
            let Fact::Call(call) = fact else {
                panic!("{fact:?}")
            };
            assert_eq!((call.phased, call.written_first), expected);
            assert_eq!((call.dosage, sign), (1, 1));
        }
    }
}
