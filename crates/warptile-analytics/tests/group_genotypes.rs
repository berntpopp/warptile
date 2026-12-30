//! Counts of sample groups must equal those made one subject at a time from `scan_genotypes`, the
//! karyotypes and the coverage, however the store came about.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

#[allow(dead_code)]
use crate::oracle_model;
#[path = "group_genotypes/stores.rs"]
mod stores;

use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use fastrand::Rng;
use proptest::prelude::*;
use warptile_analytics::{AlleleGroupCounts, DepthLevelChange, DepthLevels, GroupPlan, GroupTest};
use warptile_catalog::{
    AlleleGenotype, CohortColumns, GenotypeCell, GenotypeCondition, GroupVerdict, LocusQuery,
    WarptileEngine, allele_linear_locus,
};
use warptile_core::{
    AlleleUid, ContigId, ContigPloidyKind, GlobalSubjectId, ModalitySlot, VariantClass, WindowId,
    expected_ploidy,
};

use oracle_model::ops::{Op, arb_op_sequence};
use oracle_model::ops_exec::apply_op;
use oracle_model::oracle::ReferenceOracle;
use oracle_model::{CHR1, CHRY, Universe, make_snv_uid, subj};
use stores::{ALTS, SITES, Shape, Stores, copies};

/// A condition as a closure and as its parameters.
#[derive(Debug, Clone, Copy)]
struct Condition {
    /// Heterozygous, homozygous, without the allele, without a genotype, without a copy.
    classes: [bool; 5],
    min_gq: Option<u8>,
    missing_gq: bool,
    pass: Option<bool>,
    depth: Option<u8>,
    unknown_depth: bool,
}

impl Condition {
    fn random(rng: &mut Rng, with_depth: bool) -> Self {
        Self {
            classes: std::array::from_fn(|_| rng.bool()),
            min_gq: rng.bool().then(|| [1, 5, 20, 60][rng.usize(..4)]),
            missing_gq: rng.bool(),
            pass: rng.bool().then(|| rng.bool()),
            depth: (with_depth && rng.bool()).then(|| rng.u8(0..=4)),
            unknown_depth: rng.bool(),
        }
    }

    fn class(classes: [bool; 5]) -> Self {
        Self {
            classes,
            min_gq: None,
            missing_gq: false,
            pass: None,
            depth: None,
            unknown_depth: false,
        }
    }

    fn holds(&self, genotype: AlleleGenotype, depth: Option<u8>) -> bool {
        let is_good = |gq: Option<u8>, pass: bool| {
            let quality = |min| gq.map_or(self.missing_gq, |gq| gq >= min);
            self.min_gq.is_none_or(quality) && self.pass.is_none_or(|p| p == pass)
        };
        let genotype = match genotype {
            AlleleGenotype::Het { gq, pass } => self.classes[0] && is_good(gq, pass),
            AlleleGenotype::Hom { gq, pass } => self.classes[1] && is_good(gq, pass),
            AlleleGenotype::NonCarrier | AlleleGenotype::FewReads { .. } => self.classes[2],
            AlleleGenotype::NoCall => self.classes[3],
            AlleleGenotype::NoCopy => self.classes[4],
        };
        let level = |min| depth.map_or(self.unknown_depth, |reached| reached >= min);
        genotype && self.depth.is_none_or(level)
    }

    fn test(self, group: usize, technology: Option<ModalitySlot>) -> GroupTest {
        GroupTest {
            group,
            technology,
            condition: GenotypeCondition::new(move |genotype, depth| self.holds(genotype, depth)),
            alleles: false,
        }
    }

    /// The same test, which lists carriers instead of counting them.
    fn listing(self, test: &GroupTest) -> GroupTest {
        let condition = GenotypeCondition::with_open(move |genotype, depth| {
            match (self.holds(genotype, depth), genotype) {
                (true, AlleleGenotype::Het { .. }) => GroupVerdict::Open(1),
                (true, AlleleGenotype::Hom { .. }) => GroupVerdict::Open(2),
                (holds, _) => holds.into(),
            }
        });
        GroupTest {
            condition,
            ..test.clone()
        }
    }
}

fn class_of(cell: GenotypeCell, copies: u8) -> AlleleGenotype {
    let (gq, pass) = (cell.gq, cell.pass);
    match (cell.ploidy, cell.dosage) {
        (0, _) if copies == 0 => AlleleGenotype::NoCopy,
        (0, _) => AlleleGenotype::NoCall,
        (_, 0) => AlleleGenotype::NonCarrier,
        (2, 1) => AlleleGenotype::Het { gq, pass },
        _ => AlleleGenotype::Hom { gq, pass },
    }
}

/// Coverage of random tracks, some of which several subjects share.
#[derive(Clone)]
struct Coverage {
    track_of: BTreeMap<GlobalSubjectId, u32>,
    changes: BTreeMap<WindowId, Vec<DepthLevelChange>>,
}

impl Coverage {
    fn random(rng: &mut Rng, subjects: &BTreeSet<GlobalSubjectId>) -> Self {
        let mut track_of = BTreeMap::new();
        for (subject, track) in subjects.iter().zip(3..) {
            match rng.u8(..4) {
                0 => {}
                1 => drop(track_of.insert(*subject, rng.u32(..3))),
                _ => drop(track_of.insert(*subject, track)),
            }
        }
        let mut changes: BTreeMap<WindowId, Vec<DepthLevelChange>> = BTreeMap::new();
        for (contig, site) in SITES {
            for track in 0..subjects.len() as u32 + 3 {
                if rng.bool() {
                    let pos = site.saturating_sub(rng.u32(..3));
                    let window = WindowId::from_linear_pos(contig, pos).0;
                    let of_window = changes.entry(window).or_default();
                    if !of_window.iter().any(|c| (c.pos, c.track) == (pos, track)) {
                        of_window.push(DepthLevelChange {
                            pos,
                            track,
                            reached: rng.u8(0..=4),
                        });
                    }
                }
            }
        }
        for of_window in changes.values_mut() {
            of_window.sort_unstable();
        }
        Self { track_of, changes }
    }

    fn levels(&self) -> DepthLevels {
        let changes = self.changes.clone();
        DepthLevels::new(self.track_of.clone(), move |window| {
            Ok(changes.get(&window).cloned().unwrap_or_default())
        })
    }

    fn at(&self, subject: GlobalSubjectId, contig: ContigId, pos: u32) -> Option<u8> {
        let track = self.track_of.get(&subject)?;
        let changes = self.changes.get(&WindowId::from_linear_pos(contig, pos).0);
        let before = changes.into_iter().flatten().rev();
        let mut before = before.filter(|c| c.track == *track && c.pos <= pos);
        Some(before.next().map_or(0, |c| c.reached))
    }
}

fn rows_of(
    engine: &WarptileEngine,
    subjects: &[GlobalSubjectId],
    alleles: &BTreeSet<AlleleUid>,
    class: VariantClass,
) -> BTreeMap<AlleleUid, Vec<GenotypeCell>> {
    let loci: Vec<LocusQuery> = alleles
        .iter()
        .map(|uid| {
            let (contig, pos, _) = allele_linear_locus(uid).unwrap();
            LocusQuery::at(contig, pos, class).with_allele(*uid)
        })
        .collect();
    let columns = CohortColumns::new(subjects).unwrap();
    let rows = engine.scan_genotypes(&loci, &columns).unwrap();
    alleles.iter().copied().zip(rows).collect()
}

type Rows = BTreeMap<Option<ModalitySlot>, BTreeMap<AlleleUid, Vec<GenotypeCell>>>;

/// Carriers that are listed must be those that are counted otherwise, once and with the technology of
/// their genotype.
fn check_listed(
    counted: &[AlleleGroupCounts],
    listed: &[AlleleGroupCounts],
    rows: &Rows,
    subjects: &[GlobalSubjectId],
    tests: &[(Condition, GroupTest)],
) {
    assert_eq!(counted.len(), listed.len());
    for (counted, listed) in counted.iter().zip(listed) {
        assert_eq!(counted.open.len(), 0);
        let mut sums = listed.counts.clone();
        let mut seen = BTreeSet::new();
        for open in &listed.open {
            assert!(seen.insert((open.test, open.subject)));
            sums[open.test].count += 1;
            let place = subjects.binary_search(&open.subject).unwrap();
            let technology = tests[open.test].1.technology;
            assert!(technology.is_none_or(|t| t == open.modality));
            let cell = rows[&technology][&listed.allele_uid][place];
            assert_eq!(
                u16::from(cell.ploidy != 2 || cell.dosage == 2) + 1,
                open.case
            );
            if let Some(single) = rows.get(&Some(open.modality)) {
                assert_eq!(single[&listed.allele_uid][place], cell);
            }
        }
        assert_eq!(sums, counted.counts);
    }
}

/// Compares the counts for random groups and conditions with those from single genotypes. Returns
/// how many subjects were counted.
fn check(stores: &Stores, rng: &mut Rng, context: &str) -> u64 {
    let engine = &stores.all;
    let live: BTreeSet<GlobalSubjectId> = engine.live_subjects(None).unwrap().into_iter().collect();
    // Some subjects of the groups are not in the store, or no longer.
    let everyone = (0..100).map(|l| subj(0, l));
    let everyone: BTreeSet<GlobalSubjectId> = everyone.chain(live.iter().copied()).collect();
    let mut groups = vec![
        everyone.clone(),
        BTreeSet::new(),
        BTreeSet::from([subj(1, 1_012)]),
    ];
    groups.push(everyone.iter().copied().filter(|s| s.0 >= 60).collect());
    for _ in 0..3 {
        groups.push(everyone.iter().copied().filter(|_| rng.bool()).collect());
    }
    let coverage = Coverage::random(rng, &live);
    let mut plan = GroupPlan::new(engine, &groups).unwrap();
    let groups: Vec<BTreeSet<GlobalSubjectId>> = groups.iter().map(|g| g & &live).collect();
    let sizes: Vec<u32> = groups.iter().map(|g| g.len() as u32).collect();
    assert_eq!(plan.sizes(), sizes);
    plan.set_depth(coverage.levels()).unwrap();

    let alleles: BTreeSet<AlleleUid> = SITES
        .iter()
        .flat_map(|&(contig, pos)| ALTS.map(|alt| make_snv_uid(contig, pos, alt)))
        .chain(SITES.map(|(contig, pos)| make_snv_uid(contig, pos, b"*")))
        .collect();
    let subjects: Vec<GlobalSubjectId> = live.iter().copied().collect();
    let mut counted = 0;
    // With coverage or qualities, all tests of a call take another way through the code.
    for kind in 0..4 {
        let class = [VariantClass::Snv, VariantClass::StructuralVariant][rng.usize(..2)];
        let mut conditions = Vec::new();
        for class in 0..5 {
            conditions.push(Condition::class(std::array::from_fn(|c| c == class)));
        }
        for _ in 0..12 {
            let mut condition = Condition::random(rng, kind == 1 || kind == 3);
            condition.min_gq = condition.min_gq.filter(|_| kind >= 2);
            conditions.push(condition);
        }
        let tests: Vec<(Condition, GroupTest)> = conditions
            .into_iter()
            .map(|condition| {
                let nth = rng.usize(..stores.single.len() * 2);
                let technology = stores.single.get(nth).map(|(m, _)| *m);
                (
                    condition,
                    condition.test(rng.usize(..groups.len()), technology),
                )
            })
            .collect();
        let mut rows = BTreeMap::new();
        rows.insert(None, rows_of(engine, &subjects, &alleles, class));
        for (technology, engine) in &stores.single {
            let of_technology = rows_of(engine, &subjects, &alleles, class);
            rows.insert(Some(*technology), of_technology);
        }
        let only: Vec<GroupTest> = tests.iter().map(|(_, test)| test.clone()).collect();
        let listing = tests
            .iter()
            .map(|(condition, test)| condition.listing(test));
        let listing: Vec<GroupTest> = listing.collect();
        let windows = SITES.map(|(contig, pos)| WindowId::from_linear_pos(contig, pos).0);
        let mut seen = 0;
        for window in BTreeSet::from(windows) {
            let found = engine.group_genotypes(&plan, window, &alleles, &only, class);
            let found = found.unwrap();
            assert!(found.is_sorted_by_key(|a| (a.pos_0based, a.allele_uid)));
            let open = engine.group_genotypes(&plan, window, &alleles, &listing, class);
            check_listed(&found, &open.unwrap(), &rows, &subjects, &tests);
            seen += found.len();
            for allele in found {
                let (contig, pos, _) = allele_linear_locus(&allele.allele_uid).unwrap();
                assert_eq!((contig, pos), (window.contig, allele.pos_0based));
                for ((condition, test), count) in tests.iter().zip(&allele.counts) {
                    let row = &rows[&test.technology][&allele.allele_uid];
                    let mut expected = [0, 0];
                    for (subject, cell) in subjects.iter().zip(row) {
                        if !groups[test.group].contains(subject) {
                            continue;
                        }
                        let genotype = class_of(*cell, copies(*subject, contig, pos));
                        let depth = coverage.at(*subject, contig, pos);
                        expected[0] += u32::from(condition.holds(genotype, depth));
                        expected[1] += u32::from(genotype != AlleleGenotype::NoCopy);
                    }
                    assert_eq!(
                        [count.count, count.with_copy],
                        expected,
                        "{context}, {contig:?}:{pos}, group {}, {:?}, {condition:?}",
                        test.group,
                        test.technology
                    );
                    counted += u64::from(count.count);
                }
            }
        }
        assert_eq!(seen, alleles.len());
    }
    counted
}

#[tokio::test]
async fn group_counts_equal_single_genotypes_of_random_stores() {
    let mut counted = 0;
    for seed in 0..24 {
        let mut rng = Rng::with_seed(seed);
        let shape = Shape {
            subjects: 90,
            missing: [0.0, 0.02, 0.3][rng.usize(..3)],
            technologies: rng.usize(1..=3),
            oddities: rng.bool(),
            changes: rng.u8(..4) > 0,
        };
        let stores = Stores::new(&mut rng, shape).await;
        counted += check(&stores, &mut rng, &format!("seed {seed}, {shape:?}"));
    }
    assert!(counted > 100_000);
}

/// The case for which only the stored planes are read.
#[tokio::test]
async fn group_counts_equal_single_genotypes_where_everybody_is_called() {
    for seed in 100..106 {
        let mut rng = Rng::with_seed(seed);
        let shape = Shape {
            subjects: 90,
            missing: 0.0,
            technologies: 1,
            oddities: false,
            changes: false,
        };
        let stores = Stores::new(&mut rng, shape).await;
        check(&stores, &mut rng, &format!("seed {seed}"));
    }
}

#[tokio::test]
async fn bad_tests_are_refused_and_unknown_alleles_counted() {
    let mut rng = Rng::with_seed(7);
    let shape = Shape {
        subjects: 5,
        missing: 0.0,
        technologies: 1,
        oddities: false,
        changes: false,
    };
    let engine = Stores::new(&mut rng, shape).await.all;
    let everyone = engine.live_subjects(None).unwrap();
    let plan = GroupPlan::new(&engine, &[everyone]).unwrap();
    // A window without any data.
    let uid = make_snv_uid(CHRY, 900_000, b"C");
    let window = WindowId::from_linear_pos(CHRY, 900_000).0;
    let run = |test: GroupTest| {
        let alleles = BTreeSet::from([uid, make_snv_uid(CHR1, 100, b"C")]);
        engine.group_genotypes(&plan, window, &alleles, &[test], VariantClass::Snv)
    };
    let nocall = Condition::class([false, false, false, true, false]);
    // Subjects 0 and 3 are female.
    let counts = run(nocall.test(0, None)).unwrap();
    assert_eq!(counts.len(), 1);
    assert_eq!(
        (counts[0].counts[0].count, counts[0].counts[0].with_copy),
        (3, 3)
    );
    assert!(run(nocall.test(1, None)).is_err());
    let covered = Condition {
        depth: Some(1),
        ..nocall
    };
    assert!(run(covered.test(0, None)).is_err());
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 32,
        max_shrink_iters: 512,
        failure_persistence: None,
        ..ProptestConfig::default()
    })]

    /// The states of the differential oracle add ploidy exceptions, somatic calls, erased subjects,
    /// scopes, site quality and minimal bands.
    #[test]
    fn group_counts_equal_single_genotypes_of_the_state_machine(ops in arb_op_sequence(15, 38)) {
        let runtime = tokio::runtime::Builder::new_current_thread().build().unwrap();
        runtime.block_on(run_state_machine(&ops));
    }
}

async fn run_state_machine(ops: &[Op]) {
    let universe = Universe::standard();
    let config = universe.engine_config();
    let mut engine = WarptileEngine::init_in_memory(config.clone())
        .await
        .unwrap();
    let mut oracle = ReferenceOracle::new(&config);
    let mut next = 1;
    for (i, op) in ops.iter().enumerate() {
        apply_op(&mut engine, &mut oracle, op, &universe, &mut next).await;
        if i % 3 == 2 {
            check_each_subject(&engine, &universe);
        }
    }
}

/// Every live subject is a group, so that its genotype can be compared.
fn check_each_subject(engine: &WarptileEngine, universe: &Universe) {
    let subjects = engine.live_subjects(None).unwrap();
    let groups: Vec<_> = subjects.iter().map(|&s| BTreeSet::from([s])).collect();
    let plan = GroupPlan::new(engine, &groups).unwrap();
    let mut conditions: Vec<Condition> = (0..5)
        .map(|class| Condition::class(std::array::from_fn(|c| c == class)))
        .collect();
    for (min_gq, pass) in [(None, Some(true)), (Some(20), None), (Some(1), Some(false))] {
        conditions.push(Condition {
            min_gq,
            pass,
            ..Condition::class([true, true, false, false, false])
        });
    }
    let with_quality: Vec<GroupTest> = (0..groups.len())
        .flat_map(|group| conditions.iter().map(move |c| c.test(group, None)))
        .collect();
    let without: Vec<GroupTest> = (0..groups.len())
        .flat_map(|group| conditions[..6].iter().map(move |c| c.test(group, None)))
        .collect();
    for class in [VariantClass::Snv, VariantClass::StructuralVariant] {
        for &window in &universe.windows {
            let alleles: BTreeSet<AlleleUid> =
                universe.listed_alleles(window).into_iter().collect();
            let rows = rows_of(engine, &subjects, &alleles, class);
            for (tests, per_group) in [(&with_quality, conditions.len()), (&without, 6)] {
                let found = engine.group_genotypes(&plan, window, &alleles, tests, class);
                for allele in found.unwrap() {
                    let uid = allele.allele_uid;
                    let pos = allele.pos_0based;
                    let query = LocusQuery::at(window.contig, pos, class).with_allele(uid);
                    let without_copy = engine.query_locus_an(&query).unwrap().zero_ploidy_subjects;
                    let mut recorded = 0;
                    let kind = universe.contig_kinds[&window.contig];
                    let counts = allele.counts.chunks(per_group);
                    for ((subject, cell), counts) in subjects.iter().zip(&rows[&uid]).zip(counts) {
                        let karyotype = engine.subject_karyotype(*subject).unwrap();
                        let copies = expected_ploidy(karyotype, kind, pos, &universe.par);
                        let mut genotype = class_of(*cell, copies);
                        // A ploidy exception can take away the locus, which the cell does not show.
                        if genotype == AlleleGenotype::NoCall && counts[4].count == 1 {
                            genotype = AlleleGenotype::NoCopy;
                            recorded += 1;
                        }
                        for (condition, count) in conditions.iter().zip(counts) {
                            let expected = condition.holds(genotype, None);
                            assert_eq!(
                                (count.count, count.with_copy),
                                (
                                    u32::from(expected),
                                    u32::from(genotype != AlleleGenotype::NoCopy)
                                ),
                                "{subject:?} at {pos}: {cell:?}, {condition:?}"
                            );
                        }
                    }
                    assert!(recorded <= without_copy);
                    if copies_always(kind) {
                        assert_eq!(recorded, without_copy);
                    }
                }
            }
        }
    }
}

/// Whether every karyotype has a copy, so that only ploidy exceptions take it away.
const fn copies_always(kind: ContigPloidyKind) -> bool {
    !matches!(kind, ContigPloidyKind::ChrY)
}

/// Time per allele. Run with `--ignored --nocapture`.
#[tokio::test]
#[ignore = "prints times only"]
async fn time_of_group_counts() {
    for missing in [0.0, 0.01] {
        let mut rng = Rng::with_seed(1);
        let shape = Shape {
            subjects: 3_000,
            missing,
            technologies: 1,
            oddities: false,
            changes: false,
        };
        let engine = Stores::new(&mut rng, shape).await.all;
        let subjects = engine.live_subjects(None).unwrap();
        let half = |odd| {
            subjects
                .iter()
                .copied()
                .filter(|s| (s.0 % 2 == 1) == odd)
                .collect::<Vec<_>>()
        };
        let plan = GroupPlan::new(&engine, &[half(false), half(true)]).unwrap();
        let sites = SITES
            .iter()
            .filter(|(contig, pos)| *contig == CHR1 && *pos < 65_536);
        let alleles = sites.flat_map(|&(c, pos)| ALTS.map(|alt| make_snv_uid(c, pos, alt)));
        let alleles: BTreeSet<AlleleUid> = alleles.collect();
        let window = WindowId::from_linear_pos(CHR1, 0).0;
        let start = Instant::now();
        for _ in 0..20 {
            rows_of(&engine, &subjects, &alleles, VariantClass::Snv);
        }
        println!(
            "missing {missing}: scan_genotypes {:?}",
            start.elapsed() / 20
        );
        let carrier = Condition::class([true, true, false, false, false]);
        let passing = Condition {
            pass: Some(true),
            ..carrier
        };
        let good = Condition {
            min_gq: Some(20),
            ..carrier
        };
        for (name, condition) in [("carrier", carrier), ("pass", passing), ("gq", good)] {
            let tests = [condition.test(0, None), condition.test(1, None)];
            let start = Instant::now();
            for _ in 0..20 {
                engine
                    .group_genotypes(&plan, window, &alleles, &tests, VariantClass::Snv)
                    .unwrap();
            }
            println!("missing {missing}: {name} {:?}", start.elapsed() / 20);
        }
    }
}
