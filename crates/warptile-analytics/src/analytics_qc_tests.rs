#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::scan::{BufferedAllele, QcScanState, SampleAcc, not_hom_ref};
use super::types::{KinshipAcc, f64_u64};
use super::*;
use warptile_core::{ContigId, CoordSystemDigest};

/// Two full blocks of the pair counts and a part of a third.
const PEOPLE: usize = 300;

fn options() -> QcOptions {
    QcOptions {
        subjects: (0..300).map(GlobalSubjectId).collect(),
        modality: None,
        trios: Vec::new(),
        roh_min_bp: 300,
        roh_min_sites: 3,
        roh_max_gap_bp: 500,
        compute_kinship: false,
        kinship_threshold: 0.1,
        collect_sites: false,
        allowed_alleles: None,
        region_intervals: None,
        exclude_intervals: None,
        region_windows: None,
        primary_autosomes: None,
        depth_filter: None,
        subject_groups: None,
        group_names: Vec::new(),
    }
}

/// Genotypes of all at one allele. Some people have hardly any, some are haploid.
fn states(random: &mut fastrand::Rng) -> Vec<u8> {
    let (frequency, missing) = (random.f64() * random.f64(), random.f64() * 0.2);
    let state = |person: usize| match random.f64() {
        x if x < missing || person % 50 == 7 && x < 0.97 => GT_MISSING,
        x if x < missing + 0.01 => GT_STAR | u8::from(random.bool()),
        x if x < missing + 0.02 => GT_ABSENT | GT_MISSING,
        _ if person % 50 == 9 => GT_HAPLOID | u8::from(random.f64() < frequency),
        _ => u8::from(random.f64() < frequency) + u8::from(random.f64() < frequency),
    };
    (0..PEOPLE).map(state).collect()
}

const fn is_called(state: u8) -> bool {
    state & (GT_ABSENT | GT_MISSING | GT_HAPLOID | GT_STAR) == 0
}

/// What the scan has to find for one person, from the states at all sites: of each a contig, a
/// position and the states of its alleles.
#[derive(Debug, Default, PartialEq)]
struct Expected {
    called: u64,
    missing: u64,
    genotypes: [u64; 3],
    singletons: u64,
    roh: (u32, u64),
}

fn expected(sites: &[(ContigId, u32, Vec<Vec<u8>>)], person: usize, o: &QcOptions) -> Expected {
    let mut out = Expected::default();
    let mut run: Vec<(ContigId, u32)> = Vec::new();
    let mut end = |run: &mut Vec<(ContigId, u32)>| {
        if let (Some(first), Some(last)) = (run.first(), run.last())
            && run.len() >= usize::try_from(o.roh_min_sites).unwrap()
            && last.1 - first.1 >= o.roh_min_bp
        {
            out.roh.0 += 1;
            out.roh.1 += u64::from(last.1 - first.1);
        }
        run.clear();
    };
    for (contig, pos, alleles) in sites {
        let own: Vec<u8> = alleles.iter().map(|a| a[person]).collect();
        let own: Vec<u8> = own.into_iter().filter(|s| s & GT_ABSENT == 0).collect();
        let known: Vec<u8> = own
            .iter()
            .copied()
            .filter(|s| s & GT_MISSING == 0)
            .collect();
        if known.is_empty() {
            out.missing += u64::from(!own.is_empty());
            continue;
        }
        out.called += 1;
        for allele in alleles {
            let copies: u64 = allele.iter().map(|s| subject_ac_an(*s).0).sum();
            let carries = allele[person] & (GT_ABSENT | GT_MISSING) == 0
                && allele[person] & GT_DOSAGE_MASK > 0;
            out.singletons += u64::from(carries && copies == 1);
        }
        let copies: Vec<u8> = known.iter().map(|s| s & GT_DOSAGE_MASK).collect();
        let has = |flag: u8| known.iter().any(|s| s & flag != 0);
        let kind = match copies.iter().filter(|c| **c > 0).count() {
            0 => 0,
            _ if has(GT_HAPLOID) => 2,
            1 if copies.contains(&2) => 2,
            _ => 1,
        };
        if has(GT_STAR) {
            continue;
        }
        out.genotypes[kind] += 1;
        if has(GT_HAPLOID) {
            continue;
        }
        if kind == 1 {
            end(&mut run);
            continue;
        }
        if run
            .last()
            .is_some_and(|l| l.0 != *contig || pos - l.1 > o.roh_max_gap_bp)
        {
            end(&mut run);
        }
        run.push((*contig, *pos));
    }
    end(&mut run);
    out
}

/// The scan visits only people who are not homozygous for the reference and works out the others.
#[test]
fn skipping_homozygous_reference_gives_the_counts_of_visiting_everybody() {
    let random = &mut fastrand::Rng::with_seed(28);
    let options = options();
    let mut scan = QcScanState {
        options: &options,
        is_female_x: vec![false; PEOPLE],
        samples: (0..PEOPLE).map(|_| SampleAcc::default()).collect(),
        sites_out: Vec::new(),
        kinship: None,
        trio_tested: Vec::new(),
        trio_errors: Vec::new(),
        total_sites: 0,
        autosomal_sites: 0,
        poly_sites: 0,
        poly_exp_hom: 0.0,
        auto_positions: Vec::new(),
        autosomal_covered_bp: 0,
        auto_last_contig: None,
        auto_last_pos: 0,
        x_sites: 0,
        y_sites: 0,
    };
    let mut sites = Vec::new();
    for contig in [ContigId(1), ContigId(2)] {
        let mut pos = 100;
        for _ in 0..400 {
            // Also gaps of exactly the longest length and one more.
            pos += [1, 40, 90, 200, 500, 501][random.usize(..6)];
            let alleles = if random.u8(..6) == 0 { 2 } else { 1 };
            let alleles: Vec<Vec<u8>> = (0..alleles).map(|_| states(random)).collect();
            sites.push((contig, pos, alleles));
        }
    }
    let uid = AlleleUid {
        coord_system: CoordSystemDigest::from_descriptor("GRCh38"),
        anchor_sort_key: [0; 16],
        vrs_digest: [0; 24],
    };
    let mut f_het = vec![(0_u64, 0_u64, 0.0_f64); PEOPLE];
    for (contig, pos, alleles) in &sites {
        let buffered = alleles.iter().map(|gt| BufferedAllele {
            pos: *pos,
            uid,
            gt: gt.clone(),
            others: not_hom_ref(gt),
            ts_tv: Some(true),
            ac: gt.iter().map(|s| subject_ac_an(*s).0).sum(),
            an: 0,
            af: 0.0,
        });
        let group: Vec<BufferedAllele> = buffered.collect();
        scan.flush_position_group(*contig, ContigPloidyKind::Autosome, false, &group);
        let [gt] = alleles.as_slice() else { continue };
        let called: Vec<u64> = gt
            .iter()
            .filter(|s| is_called(**s))
            .map(|s| u64::from(*s))
            .collect();
        let copies = f64_u64(2 * u64_usize(called.len()));
        let p = f64_u64(called.iter().sum()) / copies;
        if p > 0.0 && p < 1.0 {
            for (sum, state) in f_het.iter_mut().zip(gt).filter(|(_, s)| is_called(**s)) {
                sum.0 += 1;
                sum.1 += u64::from(*state != 1);
                sum.2 += 1.0 - 2.0 * p * (1.0 - p) * copies / (copies - 1.0);
            }
        }
    }
    scan.finish();
    let gaps = sites.windows(2).filter(|w| w[0].0 == w[1].0);
    let gaps = gaps.map(|w| u64::from(w[1].1 - w[0].1));
    let covered: u64 = gaps.filter(|gap| *gap <= 500).sum();
    assert_eq!(scan.autosomal_covered_bp, covered);
    let mut runs = 0;
    for (person, acc) in scan.samples.iter().enumerate() {
        let found = Expected {
            called: acc.n_called,
            missing: acc.n_missing,
            genotypes: [acc.n_hom_ref, acc.n_het, acc.n_hom_alt],
            singletons: acc.n_singletons,
            roh: (acc.roh.segments, acc.roh.total_bp),
        };
        assert_eq!(found, expected(&sites, person, &options), "{person}");
        runs += found.roh.0;
        let (called, hom, by_chance) = f_het[person];
        assert_eq!(
            (acc.f_het_called, acc.f_het_obs_hom),
            (called, hom),
            "{person}"
        );
        assert!((acc.f_het_exp_hom - by_chance).abs() < 1e-9, "{person}");
    }
    assert!(runs > 1000, "{runs}");
}

/// Counted in two parts, with sites of all three forms, against a loop over all pairs.
#[test]
fn kinship_of_all_pairs_equals_counting_each() {
    let random = &mut fastrand::Rng::with_seed(4);
    let mut sites: Vec<Vec<u8>> = (0..700).map(|_| states(random)).collect();
    for (nth, site) in sites.iter_mut().enumerate() {
        // Duplicates, in different blocks.
        site[299] = site[3];
        for state in site.iter_mut().filter(|s| nth % 3 == 0 && !is_called(**s)) {
            *state = 0;
        }
    }
    let mut kinship = KinshipAcc::new(PEOPLE);
    for (nth, site) in sites.iter().enumerate() {
        kinship.add_site(site);
        if nth == 333 {
            kinship.count_waiting();
        }
    }
    let (found, relatives, pairs) = kinship.summarize(0.1);

    let mut expected = vec![(None::<f64>, 0_u32); PEOPLE];
    let mut expected_pairs = 0;
    for i in 0..PEOPLE {
        for j in i + 1..PEOPLE {
            let (mut het, mut both, mut opposite) = ([0_u32; 2], 0_u32, 0_u32);
            for site in sites.iter().filter(|s| is_called(s[i]) && is_called(s[j])) {
                het[0] += u32::from(site[i] == 1);
                het[1] += u32::from(site[j] == 1);
                both += u32::from(site[i] == 1 && site[j] == 1);
                opposite += u32::from(site[i].abs_diff(site[j]) == 2);
            }
            let fewer = f64::from(het[0].min(het[1]));
            if fewer == 0.0 {
                continue;
            }
            let apart = f64::from(het[0] + het[1]) - 2.0 * f64::from(both);
            let phi = 0.5 - (apart + 4.0 * f64::from(opposite)) / (4.0 * fewer);
            expected_pairs += u64::from(phi >= 0.1);
            for person in [i, j] {
                let (most, relatives) = &mut expected[person];
                *most = Some(most.map_or(phi, |m| m.max(phi)));
                *relatives += u32::from(phi >= 0.1);
            }
        }
    }
    let (most, counts): (Vec<_>, Vec<_>) = expected.into_iter().unzip();
    assert_eq!(most[299], Some(0.5));
    assert_eq!(found, most);
    assert_eq!(relatives, counts.into_iter().map(Some).collect::<Vec<_>>());
    assert_eq!(pairs, expected_pairs);
}
