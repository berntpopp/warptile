//! Exhaustive wire-byte parity tests (`proptest` + boundary unit tests) verifying that true
//! in-place [`RoaringBitmap`] set operations produce bit-identical `serialize::<Portable>()`
//! bytes to the allocating operations across `Array`, `Bitmap`, `Run`, empty, and `4096`/`4097`
//! boundary containers, both before and after `run_optimize()`, plus `add_offset` key-shift tests.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use proptest::prelude::*;

use super::container::{Container, MAX_ARRAY_CARD, words_popcnt};
use super::{Portable, RoaringBitmap};

#[derive(Debug, Clone)]
enum ContainerSpec {
    Absent,
    SparseArray(Vec<u16>),
    NearBoundaryArray { start: u16, len: usize, step: u16 },
    NearBoundaryBitmap { start: u16, len: usize, step: u16 },
    DenseStrided { offset: u16, stride: u16 },
    Runs(Vec<(u16, u16)>),
    WireTieRuns { start: u16 },
}

fn container_spec_strategy() -> impl Strategy<Value = ContainerSpec> {
    prop_oneof![
        3 => Just(ContainerSpec::Absent),
        4 => prop::collection::vec(0_u16..=u16::MAX, 1..=64).prop_map(ContainerSpec::SparseArray),
        3 => (0_u16..200, 4088_usize..=4096, 2_u16..=5)
            .prop_map(|(start, len, step)| ContainerSpec::NearBoundaryArray { start, len, step }),
        3 => (0_u16..200, 4097_usize..=4112, 2_u16..=5)
            .prop_map(|(start, len, step)| ContainerSpec::NearBoundaryBitmap { start, len, step }),
        2 => (0_u16..8, 2_u16..=7)
            .prop_map(|(offset, stride)| ContainerSpec::DenseStrided { offset, stride }),
        3 => prop::collection::vec((0_u16..60_000, 1_u16..=5_500), 1..=6)
            .prop_map(ContainerSpec::Runs),
        1 => (0_u16..64).prop_map(|start| ContainerSpec::WireTieRuns { start }),
    ]
}

fn build_from_specs(specs: &[(u16, ContainerSpec)], run_opt: bool) -> RoaringBitmap {
    let mut bm = RoaringBitmap::new();
    for (key, spec) in specs {
        let base = u32::from(*key) << 16;
        match spec {
            ContainerSpec::Absent => {}
            ContainerSpec::SparseArray(vals) => {
                for &v in vals {
                    bm.add(base | u32::from(v));
                }
            }
            ContainerSpec::NearBoundaryArray { start, len, step }
            | ContainerSpec::NearBoundaryBitmap { start, len, step } => {
                let mut cur = u32::from(*start);
                for _ in 0..*len {
                    if cur > u32::from(u16::MAX) {
                        break;
                    }
                    bm.add(base | cur);
                    cur += u32::from(*step);
                }
            }
            ContainerSpec::DenseStrided { offset, stride } => {
                let mut cur = u32::from(*offset);
                while u16::try_from(cur).is_ok() {
                    bm.add(base | cur);
                    cur += u32::from(*stride);
                }
            }
            ContainerSpec::Runs(ranges) => {
                for &(start, len) in ranges {
                    let end = u32::from(start).saturating_add(u32::from(len)).min(65_536);
                    if u32::from(start) < end {
                        bm.add_range((base | u32::from(start))..(base + end));
                    }
                }
            }
            ContainerSpec::WireTieRuns { start } => {
                // 2,047 runs of length 3 -> run_bytes = 2 + 2047*4 = 8190 (~8192 Bitmap tie zone)
                let mut cur = u32::from(*start);
                for _ in 0..2_047_u32 {
                    if cur + 3 > 65_536 {
                        break;
                    }
                    bm.add_range((base + cur)..(base + cur + 3));
                    cur += 4;
                }
            }
        }
    }
    if run_opt {
        let _ = bm.run_optimize();
    }
    bm
}

fn assert_container_invariants(bm: &RoaringBitmap) {
    let mut prev_key: Option<u16> = None;
    for (key, c) in &bm.containers {
        assert!(prev_key.is_none_or(|p| *key > p), "unsorted keys");
        prev_key = Some(*key);
        match c {
            Container::Array(v) => {
                assert!(!v.is_empty(), "empty Array container");
                assert!(v.len() <= MAX_ARRAY_CARD, "Array exceeded MAX_ARRAY_CARD");
                assert!(v.windows(2).all(|w| w[0] < w[1]), "unsorted Array");
            }
            Container::Bitmap { words, cardinality } => {
                assert_eq!(*cardinality, words_popcnt(words), "stale Bitmap card");
                assert!(
                    usize::try_from(*cardinality).unwrap() > MAX_ARRAY_CARD,
                    "Bitmap should have been demoted to Array"
                );
            }
            Container::Run(runs) => {
                assert!(!runs.is_empty(), "empty Run container");
            }
        }
    }
}

fn assert_op_wire_identical(
    a: &RoaringBitmap,
    b: &RoaringBitmap,
    alloc_fn: fn(&RoaringBitmap, &RoaringBitmap) -> RoaringBitmap,
    inplace_fn: fn(&mut RoaringBitmap, &RoaringBitmap),
) {
    let mut alloc = alloc_fn(a, b);
    let mut inplace = a.clone();
    inplace_fn(&mut inplace, b);

    assert_container_invariants(&inplace);
    assert_eq!(inplace.cardinality(), alloc.cardinality());
    assert_eq!(
        inplace.serialize::<Portable>(),
        alloc.serialize::<Portable>(),
        "pre-run_optimize wire bytes diverged"
    );

    let opt_alloc = alloc.run_optimize();
    let opt_inplace = inplace.run_optimize();
    assert_eq!(opt_inplace, opt_alloc, "run_optimize() return diverged");
    assert_container_invariants(&inplace);
    assert_eq!(
        inplace.serialize::<Portable>(),
        alloc.serialize::<Portable>(),
        "post-run_optimize wire bytes diverged"
    );
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(128))]

    #[test]
    fn prop_inplace_ops_wire_identical_single_container(
        spec_a in container_spec_strategy(),
        spec_b in container_spec_strategy(),
        opt_a in any::<bool>(),
        opt_b in any::<bool>(),
    ) {
        let a = build_from_specs(&[(0, spec_a)], opt_a);
        let b = build_from_specs(&[(0, spec_b)], opt_b);
        assert_op_wire_identical(&a, &b, RoaringBitmap::and, RoaringBitmap::and_inplace);
        assert_op_wire_identical(&a, &b, RoaringBitmap::or, RoaringBitmap::or_inplace);
        assert_op_wire_identical(&a, &b, RoaringBitmap::andnot, RoaringBitmap::andnot_inplace);
        assert_op_wire_identical(&a, &b, RoaringBitmap::xor, RoaringBitmap::xor_inplace);
    }

    #[test]
    fn prop_inplace_ops_wire_identical_multi_container(
        specs_a in prop::collection::vec(container_spec_strategy(), 6),
        specs_b in prop::collection::vec(container_spec_strategy(), 6),
        opt_a in any::<bool>(),
        opt_b in any::<bool>(),
    ) {
        let keyed_a: Vec<(u16, ContainerSpec)> = specs_a
            .into_iter()
            .enumerate()
            .map(|(k, s)| (u16::try_from(k).unwrap(), s))
            .collect();
        let keyed_b: Vec<(u16, ContainerSpec)> = specs_b
            .into_iter()
            .enumerate()
            .map(|(k, s)| (u16::try_from(k).unwrap(), s))
            .collect();
        let a = build_from_specs(&keyed_a, opt_a);
        let b = build_from_specs(&keyed_b, opt_b);
        assert_op_wire_identical(&a, &b, RoaringBitmap::and, RoaringBitmap::and_inplace);
        assert_op_wire_identical(&a, &b, RoaringBitmap::or, RoaringBitmap::or_inplace);
        assert_op_wire_identical(&a, &b, RoaringBitmap::andnot, RoaringBitmap::andnot_inplace);
        assert_op_wire_identical(&a, &b, RoaringBitmap::xor, RoaringBitmap::xor_inplace);
    }
}

#[test]
fn boundary_4096_promotion_demotion_and_empty_drop() {
    // 4097 non-contiguous elements -> Bitmap container (stays Bitmap even after run_optimize).
    let bm4097: RoaringBitmap = (0_u32..4097).map(|i| i * 2).collect();
    assert!(matches!(bm4097.containers[0].1, Container::Bitmap { .. }));

    // 4096 non-contiguous elements -> Array container.
    let arr4096: RoaringBitmap = (0_u32..4096).map(|i| i * 2).collect();
    assert!(matches!(arr4096.containers[0].1, Container::Array(_)));

    let single_overlap = RoaringBitmap::of(&[0]);
    let single_disjoint = RoaringBitmap::of(&[1]);
    let extra_disjoint = RoaringBitmap::of(&[8192]);

    // (Bitmap(4097), Array(1 overlap)) andnot_inplace -> demotes to Array(4096).
    let mut d = bm4097.clone();
    d.andnot_inplace(&single_overlap);
    assert!(matches!(d.containers[0].1, Container::Array(ref v) if v.len() == 4096));
    assert_op_wire_identical(
        &bm4097,
        &single_overlap,
        RoaringBitmap::andnot,
        RoaringBitmap::andnot_inplace,
    );

    // (Bitmap(4097), Array(1 overlap)) xor_inplace -> demotes to Array(4096).
    let mut x = bm4097.clone();
    x.xor_inplace(&single_overlap);
    assert!(matches!(x.containers[0].1, Container::Array(ref v) if v.len() == 4096));
    assert_op_wire_identical(
        &bm4097,
        &single_overlap,
        RoaringBitmap::xor,
        RoaringBitmap::xor_inplace,
    );

    // (Bitmap(4097), Array(1 disjoint)) xor_inplace -> stays Bitmap(4098).
    let mut x2 = bm4097.clone();
    x2.xor_inplace(&single_disjoint);
    assert!(matches!(
        x2.containers[0].1,
        Container::Bitmap {
            cardinality: 4098,
            ..
        }
    ));
    assert_op_wire_identical(
        &bm4097,
        &single_disjoint,
        RoaringBitmap::xor,
        RoaringBitmap::xor_inplace,
    );

    // (Array(4096), Array(1 disjoint)) or_inplace & xor_inplace -> promotes to Bitmap(4097).
    let mut o = arr4096.clone();
    o.or_inplace(&extra_disjoint);
    assert!(matches!(
        o.containers[0].1,
        Container::Bitmap {
            cardinality: 4097,
            ..
        }
    ));
    assert_op_wire_identical(
        &arr4096,
        &extra_disjoint,
        RoaringBitmap::or,
        RoaringBitmap::or_inplace,
    );
    assert_op_wire_identical(
        &arr4096,
        &extra_disjoint,
        RoaringBitmap::xor,
        RoaringBitmap::xor_inplace,
    );

    // (Bitmap(4097), Bitmap(4097)) identical andnot/xor -> empty bitmap (0 containers).
    let mut cleared = bm4097.clone();
    cleared.andnot_inplace(&bm4097);
    assert!(cleared.is_empty());
    let mut xcleared = bm4097.clone();
    xcleared.xor_inplace(&bm4097);
    assert!(xcleared.is_empty());
    assert_op_wire_identical(
        &bm4097,
        &bm4097,
        RoaringBitmap::andnot,
        RoaringBitmap::andnot_inplace,
    );
    assert_op_wire_identical(
        &bm4097,
        &bm4097,
        RoaringBitmap::xor,
        RoaringBitmap::xor_inplace,
    );
}

#[test]
fn add_offset_multiple_of_65536_key_shift_fast_path() {
    let mut bm = RoaringBitmap::new();
    // Key 0: Array
    for i in [0_u32, 7, 4095, 65_535] {
        bm.add(i);
    }
    // Key 1: Run (after run_optimize)
    bm.add_range(65_536 + 100..65_536 + 6_000);
    // Key 2: Bitmap (checkerboard)
    for i in (0_u32..65_536).step_by(2) {
        bm.add((2 << 16) + i);
    }
    // Key 65535: top container to test u32 overflow clipping
    bm.add((65_535_u32 << 16) + 42);
    bm.run_optimize();

    let raw = bm.to_vec();
    for offset in [
        0_i64,
        65_536,
        131_072,
        -65_536,
        -131_072,
        i64::from(u32::MAX) + 1,
        -(i64::from(u32::MAX) + 1),
        i64::MIN,
        i64::MAX - (i64::MAX % 65_536),
    ] {
        let shifted = bm.add_offset(offset);
        assert_container_invariants(&shifted);
        let expected: Vec<u32> = raw
            .iter()
            .filter_map(|&v| u32::try_from(i64::from(v).saturating_add(offset)).ok())
            .collect();
        assert_eq!(shifted.to_vec(), expected, "offset={offset}");
    }
}
