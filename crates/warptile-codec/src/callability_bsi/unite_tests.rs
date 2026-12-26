#![allow(clippy::unwrap_used)]

use warptile_core::{AssayScope, CallabilityBand, ContigId, LocalSubjectId, WindowId};

use super::super::ComplementBsiBuilder;
use super::*;

/// Small deterministic generator.
struct Random(u64);

impl Random {
    fn below(&mut self, bound: u32) -> u32 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        u32::try_from(self.0 >> 40).unwrap() % bound
    }
}

type Intervals = Vec<(u16, u32, u32, CallabilityBand)>;

/// Exact intervals (`covered` is `None`) or runs that count at the covered offsets only.
#[derive(Clone)]
struct Side {
    active: Bitmap,
    covered: Option<Bitmap>,
    intervals: Intervals,
}

fn window() -> WindowId {
    WindowId {
        contig: ContigId(1),
        window_idx: 3,
    }
}

fn build(active: &Bitmap, covered: Option<&Bitmap>, intervals: &Intervals) -> ComplementBsiWindow {
    let mut builder =
        ComplementBsiBuilder::new(window(), &AssayScope::FullGenome, active.clone()).unwrap();
    if let Some(covered) = covered {
        builder = builder.with_coverage(covered.clone());
    }
    for (id, start, end, band) in intervals {
        builder
            .add_offsets(LocalSubjectId(*id), *start, *end, *band)
            .unwrap();
    }
    builder.build().unwrap()
}

fn side(random: &mut Random, ids: std::ops::Range<u16>, partly: bool, sites: &[u32]) -> Side {
    let active = ids.clone().map(u32::from).collect();
    let mut intervals = Intervals::new();
    for id in ids {
        let mut at = random.below(9_000);
        while at < WINDOW_SIZE_BP {
            let end = (at + 1 + random.below(20_000)).min(WINDOW_SIZE_BP);
            let band = CallabilityBand::from_bits(u8::try_from(random.below(4)).unwrap());
            intervals.push((id, at, end, band));
            at = end + random.below(3) * random.below(3_000);
        }
    }
    let covered = partly.then(|| {
        sites
            .iter()
            .copied()
            .filter(|_| random.below(4) > 0)
            .collect()
    });
    Side {
        active,
        covered,
        intervals,
    }
}

/// The intervals of `side` where it has evidence, one offset at a time.
fn exact(side: &Side) -> Intervals {
    let Some(covered) = &side.covered else {
        return side.intervals.clone();
    };
    let points = side.intervals.iter().flat_map(|(id, start, end, band)| {
        let inside = covered.iter().filter(|o| (*start..*end).contains(o));
        inside.map(|o| (*id, o, o + 1, *band)).collect::<Vec<_>>()
    });
    points.collect()
}

fn covered_by(side: &Side) -> Bitmap {
    side.covered.clone().unwrap_or_else(|| {
        let mut offsets = Bitmap::new();
        for (_, start, end, band) in &side.intervals {
            if *band != CallabilityBand::Band0Uncallable {
                offsets.add_range(*start..*end);
            }
        }
        offsets
    })
}

#[test]
fn united_planes_equal_the_plane_built_at_once() {
    let mut random = Random(7);
    for round in 0..60 {
        let sites: Vec<u32> = (0..200).map(|_| random.below(WINDOW_SIZE_BP)).collect();
        let a = side(&mut random, 0..23, round % 4 != 0, &sites);
        let mut b = side(&mut random, 23..40, round % 3 != 0, &sites);
        if round % 5 == 0 {
            b.covered.clone_from(&a.covered);
        }
        if round % 7 == 0 {
            b.intervals.clear();
        }
        let active = a.active.or(&b.active);
        let mut all = exact(&a);
        all.extend(exact(&b));
        let partly = [&a, &b]
            .iter()
            .any(|s| s.covered.is_some() && !exact(s).is_empty());
        let covered = partly.then(|| covered_by(&a).or(&covered_by(&b)));
        let expected = build(&active, covered.as_ref(), &all);

        let plane = |s: &Side| build(&s.active, s.covered.as_ref(), &s.intervals);
        let united = plane(&a).unite(plane(&b)).unwrap();
        assert_eq!(united, expected, "round {round}");
        assert_eq!(
            united.encode_wire().unwrap(),
            expected.encode_wire().unwrap()
        );
        // The order does not matter.
        assert_eq!(plane(&b).unite(plane(&a)).unwrap(), expected);
    }
}

#[test]
fn planes_that_cannot_be_united_are_refused() {
    let plane = |ids: std::ops::Range<u16>| {
        let active: Bitmap = ids.map(u32::from).collect();
        build(&active, None, &Vec::new())
    };
    assert!(plane(0..5).unite(plane(4..9)).is_none());
    assert!(
        plane(0..5)
            .unite(ComplementBsiWindow::out_of_scope())
            .is_none()
    );
    assert!(plane(0..5).unite(plane(5..9)).is_some());
}
