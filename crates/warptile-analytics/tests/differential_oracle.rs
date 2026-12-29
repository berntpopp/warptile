//! Production-grade differential `proptest` state-machine suite comparing [`WarptileEngine`]
//! against the brute-force scalar [`oracle_model::oracle::ReferenceOracle`].
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

mod oracle_model;

use std::collections::{BTreeMap, BTreeSet};

use proptest::prelude::*;
use proptest::test_runner::TestRunner;
use tempfile::TempDir;
use warptile_catalog::tile_parts::TilePartLimits;
use warptile_catalog::{CompactionOptions, WarptileEngine, allele_list_digest};
use warptile_core::{AlleleUid, CallabilityBand, StorageProfile, VariantClass, WindowId};

use crate::oracle_model::Universe;
use crate::oracle_model::adversarial_core;
use crate::oracle_model::adversarial_safety;
use crate::oracle_model::adversarial_safety_records;
use crate::oracle_model::assert_analytics::{
    assert_scores_and_associations, assert_window_summaries,
};
use crate::oracle_model::assertions::assert_full_equivalence;
use crate::oracle_model::batches::{Step, apply_step, arb_step, assert_other_alleles};
use crate::oracle_model::ops::{
    GermlinePayloadGen, GtPattern, Op, RecordGen, RefBlockGen, arb_op_sequence, arb_people_op,
};
use crate::oracle_model::ops_exec::apply_op;
use crate::oracle_model::ops_versions::{Payload, VersionOp, apply_version_op, arb_version_ops};
use crate::oracle_model::oracle::ReferenceOracle;

/// Adds a part for every import that may have one, until there are three.
const SMALL_PARTS: TilePartLimits = TilePartLimits {
    min_bytes: 0,
    max_parts: 3,
    growth: 0,
};

const PROFILES: [StorageProfile; 4] = [
    StorageProfile::ClinicalDual,
    StorageProfile::BiobankDual,
    StorageProfile::LocusBcf,
    StorageProfile::LocusGt,
];

fn block_on<F: std::future::Future<Output = ()>>(fut: F) {
    let rt = tokio::runtime::Builder::new_current_thread()
        .enable_all()
        .build()
        .expect("tokio current_thread runtime");
    rt.block_on(fut);
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 128,
        max_shrink_iters: 2_048,
        failure_persistence: None,
        ..ProptestConfig::default()
    })]

    /// Multi-step randomized state-machine test asserting 100% bit-exact equality between
    /// `WarptileEngine` and `ReferenceOracle` after EVERY operation.
    #[test]
    fn differential_state_machine_in_memory(ops in arb_op_sequence(15, 38)) {
        block_on(async move {
            let universe = Universe::standard();
            let cfg = universe.engine_config();
            let mut engine = WarptileEngine::init_in_memory(cfg.clone()).await.unwrap();
            let mut oracle = ReferenceOracle::new(&cfg);
            let mut next_callset_id = 1_u64;

            assert_full_equivalence(&engine, &oracle, &universe, "step=0 (init)").await;

            for (idx, op) in ops.iter().enumerate() {
                apply_op(&mut engine, &mut oracle, op, &universe, &mut next_callset_id).await;
                let step_ctx = format!("in_memory step={} op={op:?}", idx + 1);
                assert_full_equivalence(&engine, &oracle, &universe, &step_ctx).await;
                // The slowest checks run on every fourth state.
                if idx % 4 == 3 {
                    assert_scores_and_associations(&engine, &oracle, &universe, &step_ctx);
                }
            }
        });
    }
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 32,
        max_shrink_iters: 1_024,
        failure_persistence: None,
        ..ProptestConfig::default()
    })]

    /// Randomized persistent state-machine test over `LocalFileSystem` (`TempDir`) with mid-run
    /// and end-of-run `flush()` + drop + `open_local()` recovery checks against `ReferenceOracle`.
    #[test]
    fn differential_state_machine_persistent_reopen(ops in arb_op_sequence(12, 24)) {
        block_on(async move {
            let dir = TempDir::new().unwrap();
            let universe = Universe::standard();
            let cfg = universe.engine_config();
            let mut engine = WarptileEngine::open_local(dir.path(), cfg.clone()).await.unwrap();
            let mut oracle = ReferenceOracle::new(&cfg);
            let mut next_callset_id = 1_u64;

            for (idx, op) in ops.iter().enumerate() {
                apply_op(&mut engine, &mut oracle, op, &universe, &mut next_callset_id).await;
                let step_ctx = format!("local step={} op={op:?}", idx + 1);
                assert_full_equivalence(&engine, &oracle, &universe, &step_ctx).await;

                assert_scores_and_associations(&engine, &oracle, &universe, &step_ctx);
                // Periodically flush, drop, and reopen from disk to verify WAL + compacted recovery.
                if (idx + 1) % 7 == 0 || matches!(op, Op::Flush) {
                    engine.flush().await.unwrap();
                    drop(engine);
                    engine = WarptileEngine::open_local(dir.path(), cfg.clone()).await.unwrap();
                    let reopen_ctx = format!("local_reopen step={}", idx + 1);
                    assert_full_equivalence(&engine, &oracle, &universe, &reopen_ctx).await;
                }
            }

            engine.flush().await.unwrap();
            drop(engine);
            let reopened = WarptileEngine::open_local(dir.path(), cfg).await.unwrap();
            assert_full_equivalence(&reopened, &oracle, &universe, "local_final_reopen").await;
        });
    }
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 160,
        max_shrink_iters: 1_024,
        failure_persistence: None,
        ..ProptestConfig::default()
    })]

    /// Several stored callsets per slot: after every step, a crash included, the store answers like
    /// one into which only the current callsets were ever ingested.
    #[test]
    fn differential_stored_versions(
        ops in arb_version_ops(12, 30),
        tiles_only: bool,
        batches: bool,
    ) {
        block_on(async move {
            let dir = TempDir::new().unwrap();
            let universe = Universe::standard();
            let mut cfg = universe.engine_config();
            if tiles_only {
                cfg.storage_profile = StorageProfile::LocusBcf;
            }
            cfg.many_changes = if batches { 1 } else { usize::MAX };
            let mut engine = WarptileEngine::open_local(dir.path(), cfg.clone()).await.unwrap();
            let mut oracle = ReferenceOracle::new(&cfg);
            let mut next = 1_u64;
            for (idx, op) in ops.iter().enumerate() {
                apply_version_op(&mut engine, &mut oracle, op, &universe, &mut next).await;
                if matches!(op, VersionOp::Crash) {
                    drop(engine);
                    engine = WarptileEngine::open_local(dir.path(), cfg.clone()).await.unwrap();
                }
                let step_ctx = format!("versions step={} op={op:?}", idx + 1);
                assert_full_equivalence(&engine, &oracle, &universe, &step_ctx).await;
            }
            drop(engine);
            let reopened = WarptileEngine::open_local(dir.path(), cfg).await.unwrap();
            assert_full_equivalence(&reopened, &oracle, &universe, "versions_reopen").await;
        });
    }
}

/// The second subject's file has the line of an allele without a genotype, inside a reference block.
/// It still says so after the only carrier was erased from compacted tiles.
#[tokio::test]
async fn erasing_the_only_carrier_keeps_the_missing_genotypes_of_others() {
    let payload = |gt, block: Option<RefBlockGen>| {
        Payload::Germline(GermlinePayloadGen {
            records: vec![RecordGen {
                locus_idx: 0,
                alt_idx: 1,
                gt,
                pass: false,
                gq: 0,
                ploidy_override: None,
            }],
            ref_blocks: block.into_iter().collect(),
            stars: Vec::new(),
            witnesses: Vec::new(),
            ploidy_exceptions: Vec::new(),
        })
    };
    let covering = RefBlockGen {
        contig_idx: 0,
        span_kind: 0,
        band: CallabilityBand::Band2Medium,
    };
    let steps = [
        VersionOp::Keep(0, 0, payload(GtPattern::HetUnphased, None)),
        VersionOp::Current(0, 0, payload(GtPattern::HetUnphased, None)),
        VersionOp::Current(1, 0, payload(GtPattern::Missing, Some(covering))),
        // Folds the log into the tiles.
        VersionOp::Purge(0),
        VersionOp::Erase(0),
    ];
    let dir = TempDir::new().unwrap();
    let universe = Universe::standard();
    let cfg = universe.engine_config();
    let mut engine = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();
    let mut oracle = ReferenceOracle::new(&cfg);
    let mut next = 1_u64;
    for step in &steps {
        apply_version_op(&mut engine, &mut oracle, step, &universe, &mut next).await;
        assert_full_equivalence(&engine, &oracle, &universe, &format!("{step:?}")).await;
    }
}

/// People added, replaced and removed after the summaries were written: these with the data of the
/// later people give what the genotypes do.
#[test]
fn differential_summaries_with_people_added_later() {
    const FIRST: [usize; 4] = [0, 3, 5, 8];
    const LATER: [usize; 6] = [1, 2, 4, 6, 7, 9];
    let extended = std::cell::Cell::new((0, 0));
    let config = ProptestConfig {
        cases: 128,
        max_shrink_iters: 2_048,
        failure_persistence: None,
        ..ProptestConfig::default()
    };
    let ops = (
        prop::collection::vec(arb_people_op(FIRST.to_vec()), 3..=8),
        prop::collection::vec(
            prop_oneof![
                9 => arb_people_op(LATER.to_vec()),
                1 => arb_people_op(FIRST.to_vec()),
            ],
            4..=14,
        ),
        any::<bool>(),
    );
    let run = |(first, later, list_all): (Vec<Op>, Vec<Op>, bool)| {
        block_on(async {
            let universe = Universe::standard();
            let cfg = universe.engine_config();
            let mut engine = WarptileEngine::init_in_memory(cfg.clone()).await.unwrap();
            let mut oracle = ReferenceOracle::new(&cfg);
            let mut next = 1_u64;
            for op in &first {
                apply_op(&mut engine, &mut oracle, op, &universe, &mut next).await;
            }
            for stripe_idx in 0..universe.stripes.len() {
                let force = true;
                let op = Op::CompactStripe { stripe_idx, force };
                apply_op(&mut engine, &mut oracle, &op, &universe, &mut next).await;
            }
            let listed = |window| {
                if list_all {
                    universe.listed_alleles(window)
                } else {
                    Vec::new()
                }
            };
            engine.refresh_window_summaries(&listed).await.unwrap();
            let count = |&window: &WindowId| {
                let class = VariantClass::Snv;
                let summary = engine.window_summary(window, class).unwrap();
                summary.map(|s| (window, s.rows().len()))
            };
            let known: BTreeMap<_, _> = universe.windows.iter().filter_map(count).collect();
            for (idx, op) in later.iter().enumerate() {
                apply_op(&mut engine, &mut oracle, op, &universe, &mut next).await;
                let step = format!("later step={idx} op={op:?}");
                let more = assert_window_summaries(&engine, &universe, &known, &step);
                let (all, new) = extended.get();
                extended.set((all + more.0, new + more.1));
            }
            // What the summaries were compared with is right.
            assert_full_equivalence(&engine, &oracle, &universe, "after the last").await;
        });
        Ok(())
    };
    TestRunner::new(config).run(&ops, run).unwrap();
    let (all, with_new_alleles) = extended.get();
    assert!(all > 1_000, "{all}");
    assert!(with_new_alleles > 100, "{with_new_alleles}");
}

/// Bulk imports between changes of any other kind: the summaries to which the new people were added
/// are those of the genotypes, also for alleles that no summary lists.
#[test]
fn differential_summaries_after_batches() {
    let used = std::cell::Cell::new((0, 0, 0));
    let config = ProptestConfig {
        cases: 40,
        max_shrink_iters: 2_048,
        failure_persistence: None,
        ..ProptestConfig::default()
    };
    let everybody: Vec<usize> = (0..10).collect();
    let steps = (
        prop::collection::vec(arb_people_op(vec![0, 3, 5, 8]), 2..=6),
        prop::collection::vec(arb_step(4, everybody.clone(), everybody), 3..=8),
        prop::sample::select(PROFILES.to_vec()),
        any::<bool>(),
    );
    let run = |(first, steps, profile, parts): (Vec<Op>, Vec<Step>, StorageProfile, bool)| {
        block_on(async {
            let universe = Universe::standard();
            let mut cfg = universe.engine_config();
            cfg.storage_profile = profile;
            if parts {
                cfg.tile_part_limits = SMALL_PARTS;
            }
            let mut engine = WarptileEngine::init_in_memory(cfg.clone()).await.unwrap();
            let mut oracle = ReferenceOracle::new(&cfg);
            let mut next = 1_u64;
            for op in &first {
                apply_op(&mut engine, &mut oracle, op, &universe, &mut next).await;
            }
            let write = Op::WriteSummaries;
            apply_op(&mut engine, &mut oracle, &write, &universe, &mut next).await;
            for (idx, step) in steps.iter().enumerate() {
                let ctx = format!("step={idx} {step:?}");
                apply_step(&mut engine, &mut oracle, &universe, step, &mut next).await;
                assert_window_summaries(&engine, &universe, &BTreeMap::new(), &ctx);
                let usable = assert_other_alleles(&engine, &universe, &ctx);
                let (added, compared, batches) = used.get();
                let is_batch = matches!(step, Step::Batch(..));
                let now = u64::from(is_batch) * engine.window_summaries_added_to();
                used.set((
                    added + now,
                    compared + usable,
                    batches + usize::from(is_batch),
                ));
            }
            assert_full_equivalence(&engine, &oracle, &universe, "after the last").await;
        });
        Ok(())
    };
    TestRunner::new(config).run(&steps, run).unwrap();
    let (added, compared, _) = used.get();
    assert!(added > 100, "{added}");
    assert!(compared > 500, "{compared}");
}

/// Callsets deleted one after the other: the summaries from which they were subtracted are those of the
/// genotypes, whatever else the persons have.
#[test]
fn differential_summaries_after_deletions() {
    let changed = std::cell::Cell::new((0, 0));
    let config = ProptestConfig {
        cases: 64,
        max_shrink_iters: 2_048,
        failure_persistence: None,
        ..ProptestConfig::default()
    };
    let people = vec![0, 3, 5, 8];
    let delete = (0..people.len(), 0_usize..8, any::<bool>());
    let first = prop::collection::vec(arb_people_op(people.clone()), 6..=20);
    // People whom the stored summaries do not have, with data that is not compacted.
    let newcomer = prop::option::of(arb_people_op(vec![1, 2, 6, 7]));
    let later = prop::collection::vec((newcomer, delete, any::<bool>()), 4..=12);
    let run = |(first, later, profile): (Vec<Op>, Vec<_>, StorageProfile)| {
        block_on(async {
            let universe = Universe::standard();
            let mut cfg = universe.engine_config();
            cfg.storage_profile = profile;
            let mut engine = WarptileEngine::init_in_memory(cfg.clone()).await.unwrap();
            let mut oracle = ReferenceOracle::new(&cfg);
            let mut next = 1_u64;
            for op in first.iter().chain([&Op::WriteSummaries]) {
                apply_op(&mut engine, &mut oracle, op, &universe, &mut next).await;
            }
            let listed = |window| universe.listed_alleles(window);
            let mut has_newcomers = false;
            for (newcomer, (person, modality_idx, somatic), refresh) in later {
                if let Some(op) = newcomer {
                    has_newcomers |= matches!(op, Op::IngestOrReplaceGermline { .. });
                    apply_op(&mut engine, &mut oracle, &op, &universe, &mut next).await;
                }
                let before = engine.window_summaries_changed();
                let op = Op::DeleteCallset {
                    subject_idx: people[person],
                    modality_idx,
                    somatic,
                };
                apply_op(&mut engine, &mut oracle, &op, &universe, &mut next).await;
                if refresh {
                    engine.refresh_window_summaries(&listed).await.unwrap();
                }
                let now = engine.window_summaries_changed() - before;
                let (all, beside_newcomers) = changed.get();
                changed.set((
                    all + now,
                    beside_newcomers + if has_newcomers { now } else { 0 },
                ));
                for subject in universe.subjects.iter().copied() {
                    let mut only = engine.alleles_carried_by(subject).unwrap();
                    let uids: Vec<AlleleUid> = only.iter().copied().collect();
                    let shared = engine
                        .alleles_with_live_calls(&uids, Some(subject))
                        .unwrap();
                    only.retain(|uid| !shared.contains(uid));
                    assert_eq!(engine.alleles_carried_only_by(subject).unwrap(), only);
                }
                let ctx = format!("after {op:?}");
                assert_window_summaries(&engine, &universe, &BTreeMap::new(), &ctx);
            }
            assert_full_equivalence(&engine, &oracle, &universe, "after the last").await;
        });
        Ok(())
    };
    let steps = (first, later, prop::sample::select(PROFILES.to_vec()));
    let is_enough = || changed.get().0 > 100 && changed.get().1 > 30;
    // How often summaries can be changed differs widely between draws, so a poor one gets more cases.
    for _ in 0..4 {
        TestRunner::new(config.clone()).run(&steps, run).unwrap();
        if is_enough() {
            break;
        }
    }
    assert!(is_enough(), "{:?}", changed.get());
}

/// First changes, newcomers, erased people, profile, and whether the alleles of the erased are unlisted.
type Erasures = (Vec<Op>, Vec<Option<Op>>, Vec<usize>, StorageProfile, bool);

/// People erased one after the other: the summaries that lose them, before and with the rewrite of
/// their tiles, are those of the genotypes, and do not keep the alleles that only they had.
#[test]
fn differential_summaries_after_erasures() {
    let carried = std::cell::Cell::new((0, 0, 0));
    let config = ProptestConfig {
        cases: 48,
        max_shrink_iters: 2_048,
        failure_persistence: None,
        ..ProptestConfig::default()
    };
    let people: Vec<usize> = (0..10).collect();
    // Two of them come later, so that the stored summaries do not have them.
    let first = vec![0, 2, 3, 4, 5, 7, 8, 9];
    let newcomer = prop::option::of(arb_people_op(vec![1, 6]));
    let steps = (
        prop::collection::vec(arb_people_op(first), 10..=30),
        prop::collection::vec(newcomer, 8),
        prop::sample::subsequence(people, 2..=8).prop_shuffle(),
        prop::sample::select(PROFILES.to_vec()),
        any::<bool>(),
    );
    let run = |(first, newcomers, erased, profile, unlists): Erasures| {
        block_on(async {
            let universe = Universe::standard();
            let mut cfg = universe.engine_config();
            cfg.storage_profile = profile;
            let mut engine = WarptileEngine::init_in_memory(cfg.clone()).await.unwrap();
            let mut oracle = ReferenceOracle::new(&cfg);
            let mut next = 1_u64;
            for op in &first {
                apply_op(&mut engine, &mut oracle, op, &universe, &mut next).await;
            }
            for stripe_idx in 0..universe.stripes.len() {
                let force = true;
                let op = Op::CompactStripe { stripe_idx, force };
                apply_op(&mut engine, &mut oracle, &op, &universe, &mut next).await;
            }
            let mut gone = BTreeSet::new();
            for (person, newcomer) in erased.into_iter().zip(newcomers) {
                let listed = |window| {
                    let mut all = universe.listed_alleles(window);
                    all.retain(|uid| !gone.contains(uid));
                    all
                };
                engine.refresh_window_summaries(&listed).await.unwrap();
                let has_newcomer = newcomer.is_some();
                if let Some(op) = newcomer {
                    apply_op(&mut engine, &mut oracle, &op, &universe, &mut next).await;
                }
                let subject = universe.subjects[person % universe.subjects.len()];
                let only = engine.alleles_carried_only_by(subject).unwrap();
                let stripe = subject.stripe_id().unwrap();
                let before = engine.stripe_generation(stripe);
                engine
                    .shred_and_scrub_with_summaries(subject, &listed)
                    .await
                    .unwrap();
                oracle.shred_subject(subject);
                if engine.stripe_generation(stripe) != before {
                    oracle.compact_stripe(stripe, CompactionOptions { force: true });
                }
                let ctx = format!("erased {subject:?}");
                let (mut now, mut beside_newcomers) = (0, 0);
                for window in &universe.windows {
                    let mut rest = universe.listed_alleles(*window);
                    rest.retain(|uid| !gone.contains(uid) && !only.contains(uid));
                    let class = VariantClass::Snv;
                    let Some(summary) = engine.window_summary(*window, class).unwrap() else {
                        let digest = allele_list_digest(&rest);
                        let usable =
                            engine.window_summary_of(*window, class, &digest, || Ok(rest.clone()));
                        let usable = usable.unwrap().is_some();
                        beside_newcomers += u64::from(has_newcomer && usable);
                        continue;
                    };
                    // It has others that somebody has a few reads of.
                    now += u64::from(summary.covers(&allele_list_digest(&rest)));
                }
                let (all, pruned, beside) = carried.get();
                let pruned = pruned + usize::from(!only.is_empty() && now > 0);
                carried.set((all + now, pruned, beside + beside_newcomers));
                assert_window_summaries(&engine, &universe, &BTreeMap::new(), &ctx);
                if unlists {
                    gone.extend(only);
                }
            }
            assert_full_equivalence(&engine, &oracle, &universe, "after the last").await;
        });
        Ok(())
    };
    TestRunner::new(config).run(&steps, run).unwrap();
    let (all, pruned, beside_newcomers) = carried.get();
    let enough = all > 200 && pruned > 20 && beside_newcomers > 20;
    assert!(enough, "{:?}", carried.get());
}

/// Tiles divided into parts by imports and by folding the log, between changes of any other kind,
/// answer every question like the reference after every step, also when the store is opened again.
#[test]
fn differential_tiles_with_parts() {
    let seen = std::cell::Cell::new((0, 0, 0));
    let config = ProptestConfig {
        cases: 32,
        max_shrink_iters: 2_048,
        failure_persistence: None,
        ..ProptestConfig::default()
    };
    let everybody: Vec<usize> = (0..10).collect();
    let steps = (
        prop::collection::vec(arb_step(3, everybody.clone(), everybody), 5..=10),
        prop::sample::select(PROFILES.to_vec()),
        any::<bool>(),
    );
    let run = |(steps, profile, folds): (Vec<Step>, StorageProfile, bool)| {
        block_on(async {
            let dir = TempDir::new().unwrap();
            let universe = Universe::standard();
            let mut cfg = universe.engine_config();
            cfg.storage_profile = profile;
            cfg.tile_part_limits = SMALL_PARTS;
            if folds {
                // Every change goes from the log into the tiles at once.
                cfg.max_wal_bytes = 1;
            }
            let mut engine = WarptileEngine::open_local(dir.path(), cfg.clone())
                .await
                .unwrap();
            let mut oracle = ReferenceOracle::new(&cfg);
            let mut next = 1_u64;
            for (idx, step) in steps.iter().enumerate() {
                let ctx = format!("parts step={idx} {step:?}");
                let before = engine.current_snapshot().counts.divided_tiles;
                apply_step(&mut engine, &mut oracle, &universe, step, &mut next).await;
                for &stripe in universe.stripes.iter().filter(|_| folds) {
                    // The reference does not fold by itself.
                    while oracle.stripe_generation(stripe) < engine.stripe_generation(stripe) {
                        let forced = warptile_catalog::CompactionOptions { force: true };
                        oracle.compact_stripe(stripe, forced).unwrap();
                    }
                }
                assert_full_equivalence(&engine, &oracle, &universe, &ctx).await;
                assert_scores_and_associations(&engine, &oracle, &universe, &ctx);
                let after = engine.current_snapshot().counts.divided_tiles;
                let (states, changed, most) = seen.get();
                seen.set((
                    states + usize::from(after > 0),
                    changed + usize::from(before > 0 && matches!(step, Step::Other(_))),
                    most.max(after),
                ));
                if idx % 3 == 2 {
                    engine.flush().await.unwrap();
                    drop(engine);
                    engine = WarptileEngine::open_local(dir.path(), cfg.clone())
                        .await
                        .unwrap();
                    assert_full_equivalence(&engine, &oracle, &universe, &ctx).await;
                }
            }
        });
        Ok(())
    };
    TestRunner::new(config).run(&steps, run).unwrap();
    println!("{:?}", seen.get());
    let (states, changed, _) = seen.get();
    assert!(states > 60, "{states} states with parts");
    assert!(changed > 10, "{changed} other changes of stores with parts");
}

#[tokio::test]
async fn adversarial_boundary_crossing_spanning_deletion_window_0_to_1() {
    adversarial_core::run_boundary_crossing_spanning_deletion().await;
}

#[tokio::test]
async fn adversarial_common_rare_promotion_demotion_5pct_compaction_sibling_isolation() {
    Box::pin(adversarial_core::run_common_rare_promotion_demotion_5pct_compaction()).await;
}

#[tokio::test]
async fn adversarial_multi_tech_dropout_fallback_and_targeted_gating() {
    adversarial_core::run_multi_tech_dropout_fallback().await;
}

#[tokio::test]
async fn adversarial_somatic_partition_zero_germline_leakage() {
    adversarial_safety::run_somatic_partition_isolation().await;
}

#[tokio::test]
async fn adversarial_chrx_chry_par_nonpar_karyotypes_and_ploidy_exceptions() {
    adversarial_safety::run_chrx_chry_karyotypes_and_ploidy_exceptions().await;
}

#[tokio::test]
async fn adversarial_gdpr_shred_and_v1_v2_replacement_zero_residual() {
    adversarial_safety::run_gdpr_shred_and_v1_v2_zero_residual().await;
}

#[tokio::test]
async fn adversarial_record_edge_cases_and_invalid_allele_rejection() {
    adversarial_safety_records::run_record_edge_cases_and_invalid_allele().await;
}
