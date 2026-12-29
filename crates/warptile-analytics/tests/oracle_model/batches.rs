//! Bulk imports of people into a store with window summaries.

use std::collections::{BTreeMap, BTreeSet};

use proptest::prelude::*;
use warptile_catalog::facts::{Fact, derive_callset_facts};
use warptile_catalog::{CompactionOptions, SiteCounts, WarptileEngine, allele_list_digest};
use warptile_core::{
    AlleleUid, PartitionKind, SexKaryotype, SubjectStripeId, VariantClass, WindowId,
};

use super::ops::{GermlinePayloadGen, Op, arb_germline_payload, arb_karyotype, arb_people_op};
use super::ops_exec::{alloc_callset_id, apply_op, build_germline_submission};
use super::oracle::ReferenceOracle;
use super::{Universe, make_snv_uid, modality_from_idx};

#[derive(Debug, Clone)]
pub enum Step {
    /// One callset each for people without a current one of the modality.
    Batch(Vec<(usize, usize, GermlinePayloadGen)>, SexKaryotype),
    Other(Op),
}

/// `batches` of five steps are imports on average.
pub fn arb_step(
    batches: u32,
    people: Vec<usize>,
    others: Vec<usize>,
) -> impl Strategy<Value = Step> {
    // Most people come with their first data, as in an import.
    let callset = (
        prop::sample::select(people),
        0..8_usize,
        arb_germline_payload(),
    );
    let batch = (prop::collection::vec(callset, 1..=3), arb_karyotype());
    prop_oneof![
        batches => batch.prop_map(|(callsets, karyotype)| Step::Batch(callsets, karyotype)),
        5 - batches => arb_people_op(others).prop_map(Step::Other),
    ]
}

/// Imports `callsets` in one bulk session, one window at a time.
pub async fn import_batch(
    engine: &mut WarptileEngine,
    oracle: &mut ReferenceOracle,
    universe: &Universe,
    callsets: &[(usize, usize, GermlinePayloadGen)],
    karyotype: SexKaryotype,
    next: &mut u64,
) {
    let mut submissions = Vec::new();
    let mut slots = BTreeSet::new();
    for (subject_idx, modality_idx, payload) in callsets {
        let subject = universe.subjects[*subject_idx];
        let modality = modality_from_idx(*modality_idx);
        let partition = PartitionKind::GermlineDiploid;
        if oracle.shredded.contains(&subject)
            || oracle
                .active_callset_id(subject, modality, partition)
                .is_some()
            || !slots.insert((subject, modality))
        {
            continue;
        }
        let id = alloc_callset_id(next);
        submissions.push(build_germline_submission(
            id, subject, modality, payload, universe,
        ));
    }
    let min_dp = engine.current_snapshot().policy.min_dp;
    let mut chunks: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>> = BTreeMap::new();
    for sub in &submissions {
        let stripe = sub.subject.stripe_id().unwrap();
        for (window, fact) in derive_callset_facts(sub, min_dp).unwrap() {
            chunks.entry((stripe, window)).or_default().push(fact);
        }
    }
    let meta = submissions
        .iter()
        .map(|s| (s.callset_id, s.subject, s.modality, s.partition, None));
    let mut session = engine.begin_bulk_window_ingest(meta, karyotype).unwrap();
    for (key, facts) in chunks {
        let chunk = BTreeMap::from([(key, facts)]);
        session
            .compact_and_upload_window_chunk(engine, chunk)
            .await
            .unwrap();
    }
    let capsules = submissions
        .iter()
        .map(|s| (s.callset_id, s.subject, s.capsule_bytes.clone()));
    session
        .finish_with_capsules(engine, capsules)
        .await
        .unwrap();
    for sub in &submissions {
        if karyotype != SexKaryotype::Unknown {
            oracle.register_subject_karyotype(sub.subject, karyotype);
        }
        oracle.ingest_callset(sub);
    }
    // The import compacts the stripes that it adds to.
    let stripes: BTreeSet<SubjectStripeId> = submissions
        .iter()
        .map(|s| s.subject.stripe_id().unwrap())
        .collect();
    for stripe in stripes {
        oracle.compact_stripe(stripe, CompactionOptions { force: true });
    }
}

/// Runs `step`, and writes the summaries after a batch.
pub async fn apply_step(
    engine: &mut WarptileEngine,
    oracle: &mut ReferenceOracle,
    universe: &Universe,
    step: &Step,
    next: &mut u64,
) {
    match step {
        Step::Batch(callsets, karyotype) => {
            import_batch(engine, oracle, universe, callsets, *karyotype, next).await;
            let listed = |window| universe.listed_alleles(window);
            engine.refresh_window_summaries(&listed).await.unwrap();
        }
        Step::Other(op) => apply_op(engine, oracle, op, universe, next).await,
    }
}

/// Compares what the summary of each window tells about an allele that nobody carries, at every
/// position near data, with the genotypes. Returns the number of windows with a usable summary.
pub fn assert_other_alleles(engine: &WarptileEngine, universe: &Universe, ctx: &str) -> usize {
    let class = VariantClass::Snv;
    let mut compared = 0;
    for &window in &universe.windows {
        let spans = [
            4_990..5_013,
            65_520..65_550,
            69_998..70_024,
            131_064..131_090,
        ];
        let positions = spans.into_iter().flatten();
        let here = positions.filter(|&p| WindowId::from_linear_pos(window.contig, p).0 == window);
        let others = here.map(|p| make_snv_uid(window.contig, p, b"TT"));
        let listed: Vec<AlleleUid> = others.chain(universe.listed_alleles(window)).collect();
        let rows = engine
            .query_window_summary(window, &(0..u32::MAX), class, &listed)
            .unwrap();
        let alleles: Vec<AlleleUid> = rows.iter().map(|r| r.allele_uid).collect();
        let digest = allele_list_digest(&alleles);
        let summary = engine.window_summary_of(window, class, &digest, || Ok(alleles));
        let Some(summary) = summary.unwrap() else {
            continue;
        };
        compared += 1;
        for (row, &index) in rows.iter().zip(summary.rows()) {
            let found: SiteCounts = summary.distinct()[index as usize];
            assert_eq!(found, row.site_counts(), "[{ctx}] {window:?} {row:?}");
        }
    }
    compared
}
