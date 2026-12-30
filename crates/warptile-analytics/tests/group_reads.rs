//! Tests of sample groups that ask for the reads of calls without the allele.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

#[allow(dead_code)]
use crate::oracle_model;

use std::collections::BTreeSet;
use std::sync::Arc;
use warptile_analytics::AnalyticsEngine;

use warptile_analytics::{AlleleGroupCounts, GroupPlan, GroupTest, KnownReads, KnownReadsByAllele};
use warptile_catalog::{
    AlleleGenotype, CallsetSubmission, CompactionOptions, EngineConfig, GenotypeCondition,
    GroupVerdict, WarptileEngine,
};
use warptile_core::{
    AlleleUid, CallabilityBand, CallsetId, GenotypeCall, ModalitySlot, PartitionKind,
    RefBlockAttrs, ReferenceBlockInterval, SubjectStripeId, SubthresholdWitness, VariantClass,
    WindowId,
};

use oracle_model::{CHR1, SnvRecordSpec, build_snv_record, make_snv_uid, subj};

const POS: u32 = 1_000;

fn witness(allele_uid: AlleleUid, ad_alt: u16) -> SubthresholdWitness {
    SubthresholdWitness {
        allele_uid,
        contig: CHR1,
        pos_0based: POS,
        ad_alt,
        dp: 40,
        vaf_bps: ad_alt * 250,
    }
}

/// Subject 0 has `G`, 1 and 2 have reads of it, 3 to 5 have none, 6 has no genotype.
fn callset(local: u16) -> CallsetSubmission {
    let kind = PartitionKind::GermlineDiploid;
    let id = CallsetId(u64::from(local) + 1);
    let mut sub = CallsetSubmission::new(id, subj(0, local), ModalitySlot::SrsWgs, kind);
    if local == 6 {
        return sub;
    }
    sub.ref_blocks.push(ReferenceBlockInterval {
        contig: CHR1,
        start_0based: POS,
        end_0based_excl: POS + 1,
        band: CallabilityBand::Band3HighPass,
        min_dp: 30,
        min_gq: 50,
        attrs: RefBlockAttrs::default(),
    });
    let uid = make_snv_uid(CHR1, POS, b"G");
    match local {
        0 => sub.records.push(build_snv_record(&SnvRecordSpec {
            contig: CHR1,
            pos_0based: POS,
            alt: b"G",
            gt: GenotypeCall::diploid(Some(0), Some(1), false),
            partition: kind,
            pass: true,
            gq: 50,
            dp: 40,
            alt_depth: None,
            somatic_vaf: None,
            ploidy_override: None,
        })),
        1 => sub.witnesses.push(witness(uid, 3)),
        // Of repeated lines, the one with most reads counts.
        2 => sub.witnesses.extend([witness(uid, 2), witness(uid, 6)]),
        _ => {}
    }
    sub
}

fn ask(engine: &WarptileEngine, few: GroupVerdict) -> AlleleGroupCounts {
    let group: BTreeSet<_> = (0..7).map(|local| subj(0, local)).collect();
    let plan = GroupPlan::new(engine, &[group]).unwrap();
    let test = GroupTest {
        group: 0,
        technology: None,
        condition: GenotypeCondition::with_open(move |genotype, _| match genotype {
            AlleleGenotype::NonCarrier | AlleleGenotype::FewReads { share: false } => {
                GroupVerdict::Open(4)
            }
            AlleleGenotype::FewReads { share: true } => few,
            _ => GroupVerdict::Fails,
        }),
        alleles: false,
    };
    let uid = make_snv_uid(CHR1, POS, b"G");
    let known = KnownReads {
        stripe: SubjectStripeId(0),
        modality: ModalitySlot::SrsWgs,
        // Nothing is known of subject 5, and only the reads of the allele of subject 4.
        depths: Arc::from([0b01_1111]),
        shares: Arc::from([0b10_1111]),
    };
    let known = KnownReadsByAllele::from_iter([(uid, vec![known])]);
    let window = WindowId::from_linear_pos(CHR1, POS).0;
    let alleles = BTreeSet::from([uid]);
    let class = VariantClass::Snv;
    let rows = engine.group_genotypes_with_reads(&plan, window, &alleles, &[test], class, &known);
    rows.unwrap().remove(0)
}

#[tokio::test(flavor = "multi_thread")]
async fn witnesses_are_listed_and_the_rest_is_a_mask() {
    let mut engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    for local in 0..7 {
        engine.ingest_callset(callset(local)).await.unwrap();
    }
    let check = |engine: &WarptileEngine| {
        for (few, count) in [(GroupVerdict::Fails, 0), (GroupVerdict::Holds, 1)] {
            let found = ask(engine, few);
            // Subject 3 is known to have a small share.
            assert_eq!(found.counts.first().unwrap().count, count);
            let open = found.open.iter().map(|open| {
                let reads = open.witness.unwrap();
                (open.subject, open.case, reads.ad_alt, reads.dp)
            });
            assert_eq!(
                open.collect::<BTreeSet<_>>(),
                [(subj(0, 1), 4, 3, 40), (subj(0, 2), 4, 6, 40)].into()
            );
            let masks = found.open_others.iter().map(|open| {
                assert_eq!((open.case, open.stripe), (4, SubjectStripeId(0)));
                open.subjects.first().copied().unwrap()
            });
            assert_eq!(
                masks.collect::<BTreeSet<_>>(),
                [0b01_0000, 0b10_0000].into()
            );
        }
    };
    check(&engine);
    let force = CompactionOptions { force: true };
    let stripes = engine.known_stripes();
    engine.compact_stripes_batch(&stripes, force).await.unwrap();
    check(&engine);
}
