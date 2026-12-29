//! Complement-Polarity BSI and spanning-deletion plane tests against brute-force per-base arrays.

use proptest::prelude::*;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{
    ComplementBsiBuilder, ComplementBsiWindow, SUBBLOCK_SIZE_BP, SUBBLOCKS_PER_WINDOW,
    SpanningDeletionBuilder, SpanningDeletionPlane, clip_interval_to_window, locus_an_summary,
    scope_window_ranges,
};
use warptile_core::{
    AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest, LocalSubjectId,
    ReferenceBlockInterval, SpanningDeletionInterval, WINDOW_SIZE_BP, WindowId,
};

use super::Lcg;

const WIN: WindowId = WindowId {
    contig: ContigId(2),
    window_idx: 3,
};
const WIN_START: u32 = 3 * WINDOW_SIZE_BP;
const BANDS: [CallabilityBand; 4] = [
    CallabilityBand::Band0Uncallable,
    CallabilityBand::Band1Low,
    CallabilityBand::Band2Medium,
    CallabilityBand::Band3HighPass,
];

#[test]
fn clip_interval_to_window_cases() {
    let w = WIN;
    assert_eq!(
        clip_interval_to_window(w, WIN_START + 5, WIN_START + 10).unwrap(),
        Some((5, 10))
    );
    assert_eq!(
        clip_interval_to_window(w, 0, WIN_START + 1).unwrap(),
        Some((0, 1))
    );
    assert_eq!(
        clip_interval_to_window(w, WIN_START + 65_000, u32::MAX).unwrap(),
        Some((65_000, WINDOW_SIZE_BP))
    );
    assert_eq!(clip_interval_to_window(w, 0, WIN_START).unwrap(), None);
    assert_eq!(
        clip_interval_to_window(w, WIN_START + WINDOW_SIZE_BP, u32::MAX).unwrap(),
        None
    );
    assert_eq!(
        clip_interval_to_window(w, WIN_START + 7, WIN_START + 7).unwrap(),
        None
    );
    assert!(clip_interval_to_window(w, 10, 9).is_err());
    let scope = AssayScope::Intervals(vec![
        (ContigId(2), WIN_START + 100, WIN_START + 200),
        (ContigId(2), WIN_START + 150, WIN_START + 300),
        (ContigId(2), WIN_START - 50, WIN_START + 10),
        (ContigId(9), WIN_START, WIN_START + 1_000),
    ]);
    assert_eq!(
        scope_window_ranges(&scope, w).unwrap(),
        vec![(0, 10), (100, 300)]
    );
    assert_eq!(
        scope_window_ranges(&AssayScope::FullGenome, w).unwrap(),
        vec![(0, WINDOW_SIZE_BP)]
    );
    assert_eq!(scope_window_ranges(&AssayScope::Empty, w).unwrap(), vec![]);
}

struct BsiCase {
    subjects: Vec<u16>,
    bands: Vec<Vec<u8>>,
    bsi: ComplementBsiWindow,
}

fn scope_for(kind: u64, rng: &mut Lcg) -> AssayScope {
    match kind {
        0 => AssayScope::FullGenome,
        1 => AssayScope::Empty,
        _ => {
            let mut iv = vec![(ContigId(7), WIN_START, WIN_START + 30_000)];
            iv.push((
                ContigId(2),
                WIN_START - 900,
                WIN_START + 1 + rng.below(3000) as u32,
            ));
            for _ in 0..4 {
                let s = WIN_START + rng.below(u64::from(WINDOW_SIZE_BP)) as u32;
                iv.push((ContigId(2), s, s + 1 + rng.below(9000) as u32));
            }
            AssayScope::Intervals(iv)
        }
    }
}

fn build_case(seed: u64, n_subjects: usize, scope_kind: u64, mean_len: u64) -> BsiCase {
    let mut rng = Lcg::new(seed);
    let scope = scope_for(scope_kind, &mut rng);
    let mut subjects: Vec<u16> = vec![65_535];
    while subjects.len() < n_subjects {
        let s = rng.below(300) as u16;
        if !subjects.contains(&s) {
            subjects.push(s);
        }
    }
    let active: Bitmap = subjects.iter().map(|&s| u32::from(s)).collect();
    let mut builder = ComplementBsiBuilder::new(WIN, &scope, active).unwrap();
    let mut bands = vec![vec![0_u8; WINDOW_SIZE_BP as usize]; subjects.len()];
    for (i, &subject) in subjects.iter().enumerate() {
        let mut pos = WIN_START - rng.below(4000) as u32;
        let mut intervals = Vec::new();
        while pos < WIN_START + WINDOW_SIZE_BP + 2000 {
            let len = 1 + rng.below(2 * mean_len) as u32;
            let band = BANDS[rng.below(4) as usize];
            if !rng.chance(1, 10) {
                intervals.push((pos, pos + len, band));
            }
            pos += len;
        }
        for _ in 0..rng.below(4) {
            let s = WIN_START + rng.below(u64::from(WINDOW_SIZE_BP)) as u32;
            intervals.push((
                s,
                s + 1 + rng.below(5000) as u32,
                BANDS[rng.below(4) as usize],
            ));
        }
        for (s, e, band) in intervals {
            let rb = |contig| ReferenceBlockInterval {
                contig: ContigId(contig),
                start_0based: s,
                end_0based_excl: e,
                band,
                min_dp: 10,
                min_gq: 20,
                attrs: warptile_core::RefBlockAttrs::default(),
            };
            builder
                .add_interval(LocalSubjectId(subject), &rb(2))
                .unwrap();
            assert!(
                !builder
                    .add_interval(LocalSubjectId(subject), &rb(3))
                    .unwrap()
            );
            for g in s.max(WIN_START)..e.min(WIN_START + WINDOW_SIZE_BP) {
                if scope.contains_locus(ContigId(2), g) {
                    let slot = &mut bands[i][(g - WIN_START) as usize];
                    *slot = (*slot).max(band as u8);
                }
            }
        }
    }
    BsiCase {
        subjects,
        bands,
        bsi: builder.build().unwrap(),
    }
}

fn assert_offset_matches(case: &BsiCase, off: u16, mask: &Bitmap) {
    let [lo, hi] = case.bsi.band_planes_at(off);
    for (i, &s) in case.subjects.iter().enumerate() {
        let expected = case.bands[i][usize::from(off)];
        let got = u8::from(lo.contains(u32::from(s))) | (u8::from(hi.contains(u32::from(s))) << 1);
        assert_eq!(got, expected, "subject {s} offset {off}");
    }
    for min in BANDS {
        let expected: Bitmap = case
            .subjects
            .iter()
            .enumerate()
            .filter(|&(i, &s)| {
                mask.contains(u32::from(s))
                    && case.bsi.in_scope()
                    && CallabilityBand::from_bits(case.bands[i][usize::from(off)]).meets(min)
            })
            .map(|(_, &s)| u32::from(s))
            .collect();
        assert_eq!(
            case.bsi.callable_bitmap_at(off, min, mask),
            expected,
            "min {min:?} off {off}"
        );
    }
}

fn round_trip(bsi: &ComplementBsiWindow) {
    let bytes = bsi.encode_wire().unwrap();
    let decoded = ComplementBsiWindow::decode_wire(&bytes).unwrap();
    assert_eq!(&decoded, bsi);
    assert_eq!(decoded.encode_wire().unwrap(), bytes);
}

#[test]
fn bsi_exact_band_equality_at_every_offset() {
    for (seed, scope_kind) in [(1, 0), (2, 2)] {
        let case = build_case(seed, 20, scope_kind, 700);
        round_trip(&case.bsi);
        let decoded = ComplementBsiWindow::decode_wire(&case.bsi.encode_wire().unwrap()).unwrap();
        for off in 0..=u16::MAX {
            let [lo, hi] = decoded.band_planes_at(off);
            for (i, &s) in case.subjects.iter().enumerate() {
                let got = u8::from(lo.contains(u32::from(s)))
                    | (u8::from(hi.contains(u32::from(s))) << 1);
                assert_eq!(
                    got,
                    case.bands[i][usize::from(off)],
                    "seed {seed} subject {s} off {off}"
                );
            }
        }
        let mask: Bitmap = case
            .subjects
            .iter()
            .step_by(2)
            .map(|&s| u32::from(s))
            .collect();
        for off in (0..=u16::MAX).step_by(997) {
            assert_offset_matches(&case, off, &mask);
            assert_eq!(
                decoded.band_of(off, LocalSubjectId(case.subjects[0])),
                CallabilityBand::from_bits(case.bands[0][usize::from(off)])
            );
        }
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    #[test]
    fn bsi_matches_brute_force(seed in any::<u64>(), n in 1_usize..12, scope_kind in 0_u64..3, mean in 1_u64..3000) {
        let case = build_case(seed, n, scope_kind, mean);
        round_trip(&case.bsi);
        let mask: Bitmap = case.subjects.iter().filter(|&&s| s % 3 != 0).map(|&s| u32::from(s)).collect();
        let mut rng = Lcg::new(seed ^ 0xABCD);
        let mut offsets: Vec<u16> = Vec::new();
        for b in 0..SUBBLOCKS_PER_WINDOW as u32 {
            let start = b * SUBBLOCK_SIZE_BP;
            offsets.extend([start, start + 1, start + SUBBLOCK_SIZE_BP - 1].map(|o| o as u16));
        }
        offsets.extend((0..200).map(|_| rng.below(65_536) as u16));
        for off in offsets {
            assert_offset_matches(&case, off, &mask);
        }
    }

    #[test]
    fn bsi_decoder_never_panics(seed in any::<u64>(), pos in any::<usize>(), byte in any::<u8>()) {
        let case = build_case(seed, 4, 0, 4000);
        let mut bytes = case.bsi.encode_wire().unwrap();
        let idx = pos % bytes.len();
        bytes[idx] ^= byte | 1;
        if let Ok(w) = ComplementBsiWindow::decode_wire(&bytes) {
            let _ = w.callable_bitmap_at(idx as u16, CallabilityBand::Band2Medium, &Bitmap::from_range(0..65_536));
        }
        let _ = ComplementBsiWindow::decode_wire(&bytes[..idx]);
        let _ = SpanningDeletionPlane::decode_wire(&bytes);
    }
}

#[test]
fn bsi_polarity_flips_per_subblock_and_plane() {
    let active: Bitmap = (0..100).collect();
    let mut b = ComplementBsiBuilder::new(WIN, &AssayScope::FullGenome, active.clone()).unwrap();
    let sb = SUBBLOCK_SIZE_BP;
    for s in 0..100_u16 {
        if s < 80 {
            b.add_offsets(LocalSubjectId(s), 0, sb, CallabilityBand::Band3HighPass)
                .unwrap();
            b.add_offsets(
                LocalSubjectId(s),
                3 * sb,
                4 * sb,
                CallabilityBand::Band2Medium,
            )
            .unwrap();
        }
        if s < 30 {
            b.add_offsets(
                LocalSubjectId(s),
                2 * sb,
                3 * sb,
                CallabilityBand::Band3HighPass,
            )
            .unwrap();
        }
    }
    assert!(
        b.add_offsets(LocalSubjectId(100), 0, 1, CallabilityBand::Band1Low)
            .is_err()
    );
    assert!(
        b.add_offsets(LocalSubjectId(1), 5, 4, CallabilityBand::Band1Low)
            .is_err()
    );
    assert!(
        b.add_offsets(
            LocalSubjectId(1),
            0,
            WINDOW_SIZE_BP + 1,
            CallabilityBand::Band1Low
        )
        .is_err()
    );
    let bsi = b.build().unwrap();
    // Sub-block 0: 80% callable -> deficit (20) stored in natural polarity.
    assert_eq!(bsi.is_complement(0, 0), Some(false));
    assert_eq!(bsi.is_complement(0, 1), Some(false));
    // Sub-block 1: nothing callable -> deficit 100 > 50 -> complement (empty) planes.
    assert_eq!(bsi.is_complement(1, 0), Some(true));
    // Sub-block 2: 30% callable -> complement.
    assert_eq!(bsi.is_complement(2, 1), Some(true));
    // Sub-block 3: band 2 (`0b10`): plane0 empty -> complement, plane1 80% -> natural.
    assert_eq!(bsi.is_complement(3, 0), Some(true));
    assert_eq!(bsi.is_complement(3, 1), Some(false));
    assert_eq!(bsi.is_complement(16, 0), None);
    assert_eq!(bsi.transition_count(0), 0);
    round_trip(&bsi);
    let all = Bitmap::from_range(0..65_536);
    assert_eq!(
        bsi.callable_bitmap_at(10, CallabilityBand::Band3HighPass, &all)
            .cardinality(),
        80
    );
    assert_eq!(
        bsi.callable_bitmap_at(sb as u16 + 5, CallabilityBand::Band1Low, &all)
            .cardinality(),
        0
    );
    assert_eq!(
        bsi.callable_bitmap_at(sb as u16 + 5, CallabilityBand::Band0Uncallable, &all),
        active
    );
    let hi = bsi.callable_bitmap_at(3 * sb as u16, CallabilityBand::Band2Medium, &all);
    assert_eq!(hi.cardinality(), 80);
    assert!(
        bsi.callable_bitmap_at(3 * sb as u16, CallabilityBand::Band3HighPass, &all)
            .is_empty()
    );
    let ploidy = |s: LocalSubjectId| if s.0.is_multiple_of(2) { 2 } else { 1 };
    assert_eq!(
        bsi.allele_number_at(0, CallabilityBand::Band3HighPass, &all, ploidy),
        40 * 2 + 40
    );
}

#[test]
fn bsi_writes_zero_bytes_outside_assay_scope() {
    let active: Bitmap = (0..10).collect();
    for scope in [
        AssayScope::Empty,
        AssayScope::Intervals(vec![(ContigId(9), WIN_START, WIN_START + 100)]),
        AssayScope::Intervals(vec![(ContigId(2), 0, WIN_START)]),
    ] {
        let mut b = ComplementBsiBuilder::new(WIN, &scope, active.clone()).unwrap();
        b.add_offsets(LocalSubjectId(1), 0, 500, CallabilityBand::Band3HighPass)
            .unwrap();
        let bsi = b.build().unwrap();
        assert!(!bsi.in_scope());
        assert_eq!(bsi.encode_wire().unwrap(), Vec::<u8>::new());
        assert_eq!(ComplementBsiWindow::decode_wire(&[]).unwrap(), bsi);
        assert!(
            bsi.callable_bitmap_at(10, CallabilityBand::Band0Uncallable, &active)
                .is_empty()
        );
    }
    // Partial scope: only sub-blocks 1 and 2 are present; data outside scope is dropped.
    let scope = AssayScope::Intervals(vec![(ContigId(2), WIN_START + 5_000, WIN_START + 9_000)]);
    let mut b = ComplementBsiBuilder::new(WIN, &scope, active.clone()).unwrap();
    b.add_offsets(
        LocalSubjectId(3),
        0,
        WINDOW_SIZE_BP,
        CallabilityBand::Band3HighPass,
    )
    .unwrap();
    let bsi = b.build().unwrap();
    let present: Vec<usize> = (0..SUBBLOCKS_PER_WINDOW)
        .filter(|&i| bsi.is_present(i))
        .collect();
    assert_eq!(present, vec![1, 2]);
    assert_eq!(
        bsi.band_of(4_999, LocalSubjectId(3)),
        CallabilityBand::Band0Uncallable
    );
    assert_eq!(
        bsi.band_of(5_000, LocalSubjectId(3)),
        CallabilityBand::Band3HighPass
    );
    assert_eq!(
        bsi.band_of(8_999, LocalSubjectId(3)),
        CallabilityBand::Band3HighPass
    );
    assert_eq!(
        bsi.band_of(9_000, LocalSubjectId(3)),
        CallabilityBand::Band0Uncallable
    );
    assert_eq!(
        bsi.band_of(60_000, LocalSubjectId(3)),
        CallabilityBand::Band0Uncallable
    );
    round_trip(&bsi);
    let full = {
        let mut b = ComplementBsiBuilder::new(WIN, &AssayScope::FullGenome, active).unwrap();
        b.add_offsets(
            LocalSubjectId(3),
            0,
            WINDOW_SIZE_BP,
            CallabilityBand::Band3HighPass,
        )
        .unwrap();
        b.build().unwrap()
    };
    assert!(bsi.encode_wire().unwrap().len() < full.encode_wire().unwrap().len());
    let mut bad = bsi.encode_wire().unwrap();
    bad[0] = b'X';
    assert!(ComplementBsiWindow::decode_wire(&bad).is_err());
}

// ---------------------------------------------------------------------------------------------
// Spanning deletions
// ---------------------------------------------------------------------------------------------

fn star_case(seed: u64, n: u16) -> (Vec<Vec<u8>>, SpanningDeletionPlane) {
    let mut rng = Lcg::new(seed);
    let origin = AlleleUid::from_bytes([7; 64]).unwrap();
    let mut builder = SpanningDeletionBuilder::new(WIN);
    let mut het = vec![vec![0_u8; WINDOW_SIZE_BP as usize]; usize::from(n)];
    let mut hom = vec![vec![0_u8; WINDOW_SIZE_BP as usize]; usize::from(n)];
    for s in 0..n {
        for _ in 0..rng.below(8) {
            let start = WIN_START - 3000 + rng.below(u64::from(WINDOW_SIZE_BP) + 6000) as u32;
            let end = start + 1 + rng.below(6000) as u32;
            let is_hom = rng.chance(1, 4);
            let iv = SpanningDeletionInterval {
                contig: ContigId(2),
                start_0based: start,
                end_0based_excl: end,
                is_hom,
                origin_allele: origin,
                called_ploidy: None,
            };
            builder.add_interval(LocalSubjectId(s), &iv).unwrap();
            let other = SpanningDeletionInterval {
                contig: ContigId(1),
                ..iv
            };
            assert!(!builder.add_interval(LocalSubjectId(s), &other).unwrap());
            for g in start.max(WIN_START)..end.min(WIN_START + WINDOW_SIZE_BP) {
                let o = (g - WIN_START) as usize;
                if is_hom {
                    hom[usize::from(s)][o] += 1;
                } else {
                    het[usize::from(s)][o] += 1;
                }
            }
        }
    }
    let states = (0..usize::from(n))
        .map(|s| {
            (0..WINDOW_SIZE_BP as usize)
                .map(|o| match (het[s][o], hom[s][o]) {
                    (_, h) if h > 0 => 2,
                    (e, _) if e >= 2 => 2,
                    (1, _) => 1,
                    _ => 0,
                })
                .collect()
        })
        .collect();
    (states, builder.build().unwrap())
}

#[test]
fn spanning_deletion_plane_matches_brute_force_everywhere() {
    for seed in [3, 4] {
        let (states, plane) = star_case(seed, 12);
        let bytes = plane.encode_wire().unwrap();
        let decoded = SpanningDeletionPlane::decode_wire(&bytes).unwrap();
        assert_eq!(decoded, plane);
        let old = plane.encode_wire_v1().unwrap();
        assert_eq!(SpanningDeletionPlane::decode_wire(&old).unwrap(), plane);
        for off in 0..=u16::MAX {
            let (het, hom) = decoded.star_at(off);
            assert!(!het.intersect(&hom));
            for (s, st) in states.iter().enumerate() {
                let got = if hom.contains(s as u32) {
                    2
                } else {
                    u8::from(het.contains(s as u32))
                };
                assert_eq!(
                    got,
                    st[usize::from(off)],
                    "seed {seed} subject {s} off {off}"
                );
            }
        }
        assert_eq!(
            decoded.star_het_at(9).cardinality() + decoded.star_hom_at(9).cardinality(),
            states.iter().filter(|st| st[9] > 0).count() as u64
        );
    }
    let empty = SpanningDeletionBuilder::new(WIN).build().unwrap();
    assert!(empty.is_empty());
    assert_eq!(empty.encode_wire().unwrap(), Vec::<u8>::new());
    assert_eq!(SpanningDeletionPlane::decode_wire(&[]).unwrap(), empty);
    let mut b = SpanningDeletionBuilder::new(WIN);
    assert!(b.add_offsets(LocalSubjectId(0), 9, 8, false).is_err());
    b.add_offsets(LocalSubjectId(0), 4095, 4097, false).unwrap();
    let p = b.build().unwrap();
    assert_eq!(p.transition_count(0), 1);
    assert_eq!(p.star_het_at(4096).to_vec(), vec![0]);
    assert!(p.star_het_at(4097).is_empty());
}

/// Changes on sub-block borders, repeated carrier sets and a cohort where most subjects change.
#[test]
fn spanning_plane_round_trips_repeats_borders_and_dense_sets() {
    let mut b = SpanningDeletionBuilder::new(WIN);
    for s in 0..3_000_u16 {
        let id = LocalSubjectId(s);
        if s % 10 != 0 {
            b.add_offsets(id, 0, 4_096, false).unwrap();
            b.add_offsets(id, 8_192, 65_536, s % 3 == 0).unwrap();
        }
        if s % 7 == 0 {
            b.add_offsets(id, 1_000, 1_010, false).unwrap();
            b.add_offsets(id, 5_000, 5_001, false).unwrap();
            b.add_offsets(id, 65_535, 65_536, false).unwrap();
        }
    }
    let plane = b.build().unwrap();
    let new = plane.encode_wire().unwrap();
    let old = plane.encode_wire_v1().unwrap();
    assert_eq!(SpanningDeletionPlane::decode_wire(&new).unwrap(), plane);
    assert_eq!(SpanningDeletionPlane::decode_wire(&old).unwrap(), plane);
    assert!(new.len() * 5 < old.len(), "{} of {}", new.len(), old.len());
}

#[test]
fn locus_an_summary_combines_bsi_and_spanning_deletions() {
    let case = build_case(9, 16, 0, 2000);
    let n = 400_u16;
    let (states, plane) = star_case(10, n);
    let mask = Bitmap::from_range(0..65_536);
    let ploidy = |s: LocalSubjectId| if s.0.is_multiple_of(5) { 1 } else { 2 };
    for off in (0..=u16::MAX).step_by(1_331) {
        let summary = locus_an_summary(
            &case.bsi,
            Some(&plane),
            off,
            CallabilityBand::Band2Medium,
            &mask,
            ploidy,
        );
        let (mut total, mut star, mut subjects) = (0_u64, 0_u64, 0_u64);
        for (i, &s) in case.subjects.iter().enumerate() {
            if case.bands[i][usize::from(off)] < 2 {
                continue;
            }
            subjects += 1;
            let p = u64::from(ploidy(LocalSubjectId(s)));
            total += p;
            let st = if s < n {
                states[usize::from(s)][usize::from(off)]
            } else {
                0
            };
            star += match st {
                2 => p,
                1 => p.min(1),
                _ => 0,
            };
        }
        assert_eq!(summary.callable_subjects, subjects);
        assert_eq!(summary.an_total_with_star, total);
        assert_eq!(summary.star_ac, star);
        assert_eq!(summary.an_non_star, total - star);
        let plain = locus_an_summary(
            &case.bsi,
            None,
            off,
            CallabilityBand::Band2Medium,
            &mask,
            ploidy,
        );
        assert_eq!(plain.star_ac, 0);
        assert_eq!(
            plain.an_total_with_star,
            case.bsi
                .allele_number_at(off, CallabilityBand::Band2Medium, &mask, ploidy)
        );
    }
    let _ = CoordSystemDigest::from_descriptor("unused");
}

/// Two subjects start different deletions at offset 100. Renumbering the `*/*` subject in the
/// first transition to the `*/x` subject used to decode and then underflow `AN - *`.
#[test]
fn spanning_plane_rejects_het_hom_overlap_created_by_a_transition() {
    let window = WindowId::from_linear_pos(ContigId(1), 0).0;
    let mut builder = SpanningDeletionBuilder::new(window);
    builder
        .add_offsets(LocalSubjectId(0x0101), 100, 200, false)
        .unwrap();
    builder
        .add_offsets(LocalSubjectId(0x0202), 100, 200, true)
        .unwrap();
    let mut bytes = builder.build().unwrap().encode_wire_v1().unwrap();
    assert!(SpanningDeletionPlane::decode_wire(&bytes).is_ok());
    let hom_ids: Vec<usize> = (0..bytes.len() - 1)
        .filter(|&i| bytes[i..i + 2] == [0x02, 0x02])
        .collect();
    assert_eq!(hom_ids.len(), 2, "one start and one end delta");
    for i in hom_ids {
        bytes[i..i + 2].copy_from_slice(&[0x01, 0x01]);
    }
    assert!(SpanningDeletionPlane::decode_wire(&bytes).is_err());
}
