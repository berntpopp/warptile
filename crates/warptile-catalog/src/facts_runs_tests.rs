#![allow(clippy::unwrap_used)]

use warptile_core::CallabilityBand;

use super::*;
use crate::facts::covers;

const MODALITY: ModalitySlot = ModalitySlot::HiFiWgs;

fn run(subject: u64, start: u32, end: u32) -> BandFact {
    BandFact {
        subject: GlobalSubjectId(subject),
        modality: MODALITY,
        start_0based: start,
        end_0based_excl: end,
        band: CallabilityBand::Band3HighPass,
    }
}

fn cover(start: u32, end: u32) -> Fact {
    Fact::Cover(CoverFact::new(SubjectStripeId(0), MODALITY, start, end))
}

fn callable(facts: &[Fact], pos: u32) -> Vec<u64> {
    let index = CoverIndex::new(facts);
    facts
        .iter()
        .filter_map(|f| match f {
            Fact::Run(r)
                if index.contains(r.modality, pos)
                    && covers(r.start_0based, r.end_0based_excl, pos) =>
            {
                Some(r.subject.0)
            }
            Fact::Band(b) if covers(b.start_0based, b.end_0based_excl, pos) => Some(b.subject.0),
            _ => None,
        })
        .collect()
}

#[test]
fn an_edited_subject_gets_exact_bands_at_covered_positions() {
    let mut counts = BTreeMap::from([
        (Fact::Run(run(1, 10, 100)), 1),
        (Fact::Run(run(2, 10, 100)), 1),
        (cover(10, 12), 1),
        (cover(50, 51), 1),
        (cover(100, 101), 1),
    ]);
    expand_runs(
        &mut counts,
        &BTreeSet::from([(GlobalSubjectId(1), MODALITY)]),
    );
    let expected = [run(1, 10, 12), run(1, 50, 51)].map(Fact::Band);
    let bands: Vec<Fact> = counts
        .keys()
        .copied()
        .filter(|f| matches!(f, Fact::Band(_)))
        .collect();
    assert_eq!(bands, expected);
    assert!(counts.contains_key(&Fact::Run(run(2, 10, 100))));
}

#[test]
fn merging_two_cohorts_keeps_each_to_its_own_sites() {
    let mut base = BTreeMap::from([
        (Fact::Run(run(1, 10, 31)), 1),
        (cover(10, 11), 1),
        (cover(30, 31), 1),
    ]);
    let mut added = vec![
        Fact::Run(run(2, 10, 41)),
        cover(10, 11),
        cover(20, 21),
        cover(40, 41),
    ];
    separate_covers(&mut base, &mut added);
    let mut all: Vec<Fact> = base.into_keys().chain(added).collect();
    all.sort_unstable();
    all.dedup();
    let expected: [(u32, &[u64]); 6] = [
        (10, &[1, 2]),
        (15, &[]),
        (20, &[2]),
        (30, &[1]),
        (40, &[2]),
        (41, &[]),
    ];
    for (pos, subjects) in expected {
        assert_eq!(callable(&all, pos), subjects, "position {pos}");
    }
}

#[test]
fn exact_bands_of_others_do_not_extend_runs() {
    let combined = combine_bands(
        vec![run(2, 15, 20)],
        (&[run(1, 10, 31)], &[]),
        &Bitmap::of(&[10, 30]),
    );
    let coverage = combined.coverage.unwrap();
    assert_eq!(coverage.to_vec(), [10, 15, 16, 17, 18, 19, 30]);
    let at = |pos| -> Vec<u64> {
        combined
            .bands
            .iter()
            .filter(|b| coverage.contains(pos) && covers(b.start_0based, b.end_0based_excl, pos))
            .map(|b| b.subject.0)
            .collect()
    };
    assert_eq!(at(10), [1]);
    assert_eq!(at(17), [2]);
    assert_eq!(at(25), [0; 0]);
    assert_eq!(at(30), [1]);
}
