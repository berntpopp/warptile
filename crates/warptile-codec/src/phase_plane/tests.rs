#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;

struct Site {
    carriers: Bitmap,
    hom: Bitmap,
    phased: Bitmap,
    first: Bitmap,
}

/// Next value below `below` of a linear congruential generator.
fn next(state: &mut u64, below: u64) -> u64 {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    (*state >> 33) % below
}

/// `sites` sites of `subjects` subjects whose haplotypes are copies of a few founders.
fn cohort(subjects: u32, sites: usize, founders: u64, unphased_in: u64) -> Vec<Site> {
    let mut rng = 11_u64;
    let of: Vec<u64> = (0..2 * subjects)
        .map(|_| next(&mut rng, founders))
        .collect();
    (0..sites)
        .map(|_| {
            let founder_bits: Vec<bool> = (0..founders)
                .map(|f| f % (2 + next(&mut rng, 7)) == 0)
                .collect();
            let mut site = Site {
                carriers: Bitmap::new(),
                hom: Bitmap::new(),
                phased: Bitmap::new(),
                first: Bitmap::new(),
            };
            for s in 0..subjects {
                let has = |h: u32| founder_bits[usize::try_from(of[h as usize]).unwrap()];
                let (a, b) = (has(s), has(subjects + s));
                if a || b {
                    site.carriers.add(s);
                }
                if a && b {
                    site.hom.add(s);
                } else if a {
                    site.first.add(s);
                }
                if (a || b) && next(&mut rng, unphased_in) != 0 {
                    site.phased.add(s);
                }
            }
            site
        })
        .collect()
}

fn refs(sites: &[Site]) -> Vec<PhaseSiteRef<'_>> {
    (0_u32..)
        .step_by(3)
        .zip(sites)
        .map(|(site_key, s)| PhaseSiteRef {
            site_key,
            carriers: &s.carriers,
            hom_alt: &s.hom,
            phased: &s.phased,
            first: None,
        })
        .collect()
}

fn plane(sites: &[Site]) -> PhasePlane {
    let first = (0_u32..)
        .step_by(3)
        .zip(sites)
        .filter(|(_, s)| !s.first.is_empty())
        .map(|(key, s)| (key, s.first.clone()))
        .collect();
    PhasePlane {
        first,
        star_first: BTreeMap::from([(9, Bitmap::of(&[1, 7])), (65_535, Bitmap::of(&[0]))]),
        runs: vec![PhaseRun {
            kind: PhaseRunKind::Phased,
            start: 0,
            end: 65_536,
            subjects: Bitmap::from_range(0..65_536),
        }],
    }
}

#[test]
fn phased_unphased_and_mixed_sections_round_trip() {
    for (subjects, sites, unphased_in) in
        [(1, 5, 9), (40, 60, 2), (700, 80, 1_000_000), (300, 50, 3)]
    {
        let sites = cohort(subjects, sites, 12, unphased_in);
        let plane = plane(&sites);
        let bytes = plane.encode_wire(&refs(&sites)).unwrap();
        assert_eq!(
            PhasePlane::decode_wire(&bytes, &refs(&sites)).unwrap(),
            plane
        );
    }
}

/// Common sites are written in one pass over all haplotypes, and rare ones and everything that is
/// read by one subject after another. Both have to see the same neighbours.
#[test]
fn common_and_rare_sites_take_turns() {
    for (subjects, unphased_in) in [(63, 4), (64, 1_000_000), (65, 4), (3_000, 50)] {
        let mut sites = cohort(subjects, 90, 12, unphased_in);
        let mut rng = 5_u64;
        for site in &mut sites {
            if next(&mut rng, 2) == 0 {
                let kept = 20 + next(&mut rng, 100);
                let kept: Bitmap = site
                    .carriers
                    .iter()
                    .filter(|_| next(&mut rng, u64::from(subjects)) < kept)
                    .collect();
                for set in [
                    &mut site.carriers,
                    &mut site.hom,
                    &mut site.phased,
                    &mut site.first,
                ] {
                    *set &= &kept;
                }
            }
        }
        let plane = plane(&sites);
        let bytes = plane.encode_wire(&refs(&sites)).unwrap();
        let read = PhasePlane::decode_wire(&bytes, &refs(&sites)).unwrap();
        assert_eq!(read, plane, "{subjects} subjects");
    }
}

/// Sites whose haplotypes are stored with the genotypes still sort the haplotypes of the others.
#[test]
fn sites_with_known_haplotypes_are_left_out() {
    for (subjects, unphased_in) in [(63, 4), (700, 1_000_000), (3_000, 50)] {
        let sites = cohort(subjects, 90, 12, unphased_in);
        let plane = plane(&sites);
        let mut rng = 3_u64;
        for known_in in [1, 2, 9] {
            let mut refs = refs(&sites);
            for (site, s) in refs.iter_mut().zip(&sites) {
                site.first = (next(&mut rng, known_in) == 0).then_some(&s.first);
            }
            let bytes = plane.encode_wire(&refs).unwrap();
            assert_eq!(PhasePlane::decode_wire(&bytes, &refs).unwrap(), plane);
            let (alone, is_complete) = PhasePlane::decode_wire_alone(&bytes).unwrap();
            assert_eq!(alone.runs, plane.runs);
            assert!(is_complete || known_in > 1);
            for last in [0, 30, 200] {
                let part = PhasePlane::decode_until(&bytes, &refs, last).unwrap();
                let want = plane.first.range(..=last);
                assert!(part.first.iter().eq(want), "{subjects} {last}");
            }
        }
    }
    let sites = cohort(50, 5, 6, 4);
    let mut refs = refs(&sites);
    let other = Bitmap::of(&[49]);
    refs[0].first = Some(&other);
    plane(&sites).encode_wire(&refs).unwrap_err();
}

#[test]
fn shared_haplotypes_make_the_order_predictable() {
    let sites = cohort(700, 80, 12, u64::MAX);
    let hets: u64 = sites
        .iter()
        .map(|s| s.carriers.andnot_cardinality(&s.hom))
        .sum();
    let bytes = plane(&sites).encode_wire(&refs(&sites)).unwrap();
    // One bit per heterozygote would take hets / 8 bytes.
    assert!(
        bytes.len() as u64 * 8 < hets / 4,
        "{} bytes, {hets} hets",
        bytes.len()
    );
}

#[test]
fn a_plain_phased_section_takes_a_few_bytes() {
    let sites = cohort(700, 80, 1, u64::MAX);
    let mut plane = plane(&sites);
    plane.star_first.clear();
    assert!(plane.first.is_empty());
    assert!(plane.encode_wire(&refs(&sites)).unwrap().len() < 60);
}

#[test]
fn wrong_subjects_and_damaged_bytes_are_rejected() {
    let sites = cohort(50, 20, 6, 4);
    let good = plane(&sites);
    let refs = refs(&sites);
    let mut bad = good.clone();
    bad.first.insert(0, Bitmap::of(&[60_000]));
    bad.encode_wire(&refs).unwrap_err();
    let mut bad = good.clone();
    bad.first.insert(1, Bitmap::of(&[1]));
    bad.encode_wire(&refs).unwrap_err();
    let mut bad = good.clone();
    bad.runs[0].end = 0;
    bad.encode_wire(&refs).unwrap_err();

    let bytes = good.encode_wire(&refs).unwrap();
    let mut newer = bytes.clone();
    newer[4] = 2;
    let error = PhasePlane::decode_wire(&newer, &refs)
        .unwrap_err()
        .to_string();
    assert!(error.contains("version 2"), "{error}");
    for cut in 0..40.min(bytes.len()) {
        // Must not panic; most cuts are errors, the rest change order bits only.
        let _ = PhasePlane::decode_wire(&bytes[..cut], &refs);
    }
    let mut long = bytes;
    long.extend([1; 9]);
    PhasePlane::decode_wire(&long, &refs).unwrap_err();
}

#[test]
fn scrubbing_leaves_no_trace_of_a_subject() {
    let mut plane = plane(&cohort(20, 10, 5, 3));
    plane.scrub_subjects(&Bitmap::from_range(0..65_535));
    assert!(plane.first.is_empty() && plane.star_first.is_empty());
    assert_eq!(plane.runs[0].subjects.to_vec(), [65_535]);
    plane.scrub_subjects(&Bitmap::of(&[65_535]));
    assert!(plane.is_empty());
}

/// Scrubbing the encoded block gives the bytes that a plane without the subjects encodes to.
#[test]
fn an_encoded_block_is_scrubbed_exactly() {
    let mut recoded = 0;
    for (subjects, sites, founders, unphased_in) in [
        (60, 300, 9, 1_000),
        (40, 200, 40, 5),
        (700, 60, 12, 1_000_000),
        (18, 150, 30, 7),
    ] {
        let sites = cohort(subjects, sites, founders, unphased_in);
        let refs = refs(&sites);
        let bytes = plane(&sites).encode_wire(&refs).unwrap();
        for removed in [
            vec![0],
            vec![subjects / 2],
            vec![subjects - 2],
            vec![subjects - 1],
            vec![1, 2, 7, subjects / 3 + 4],
            (0..subjects - 1).step_by(3).collect(),
            vec![60_000],
        ] {
            let removed = Bitmap::of(&removed);
            let mut stored = StoredPhase::parse(&bytes).unwrap();
            assert_eq!(stored.encode_wire().unwrap(), bytes);
            stored.scrub_subjects(&removed, &refs).unwrap();
            recoded += u32::from(
                StoredPhase::parse(&bytes)
                    .unwrap()
                    .scrub_order(&removed, &refs)
                    .unwrap()
                    .is_some(),
            );

            let kept: Vec<Site> = sites
                .iter()
                .map(|s| Site {
                    carriers: s.carriers.andnot(&removed),
                    hom: s.hom.andnot(&removed),
                    phased: s.phased.andnot(&removed),
                    first: s.first.andnot(&removed),
                })
                .collect();
            let mut want = plane(&kept);
            want.scrub_subjects(&removed);
            let want = want.encode_wire(&self::refs(&kept)).unwrap();
            assert!(
                stored.encode_wire().unwrap() == want,
                "{subjects} {removed:?}"
            );
        }
    }
    assert!(recoded >= 8, "only {recoded} blocks were recoded directly");
}
