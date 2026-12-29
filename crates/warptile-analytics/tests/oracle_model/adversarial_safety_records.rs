//! Adversarial regression scenario 7: record edge cases and invalid allele rejection.

use warptile_catalog::{CallsetSubmission, EngineConfig, LocusQuery, WarptileEngine};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallsetId, CoreError, GenotypeCall, LocusAnchor,
    LogMicroVaf, ModalitySlot, OrientedNodeStep, PartitionKind, PhaseInfo, VariantClass,
};

use super::adversarial_core::ingest_both;
use super::adversarial_safety::snv;
use super::assertions::assert_locus_query_eq;
use super::oracle::ReferenceOracle;
use super::{CHR1, subj, test_coord_system};

/// 7. Record edge cases: `GraphSnarl` skip, explicit `*` record, `RegionRepeat` anchor,
///    multi-allelic `source_alt_index = 2`, embedded somatic record inside germline callset, and
///    `CoreError::InvalidAllele` rejection on mis-anchored locus queries.
pub async fn run_record_edge_cases_and_invalid_allele() {
    let cfg = EngineConfig::default();
    let mut eng = WarptileEngine::init_in_memory(cfg.clone()).await.unwrap();
    let mut orc = ReferenceOracle::new(&cfg);

    let (p_snv, p_vntr) = (2_000_u32, 3_000_u32);
    let s = subj(0, 7);
    let mut sub = CallsetSubmission::new(
        CallsetId(1),
        s,
        ModalitySlot::GraphGiraffe,
        PartitionKind::GermlineDiploid,
    );

    // 1) Multi-allelic source_alt_index = 2 with GT = 0/2 -> dosage 1.
    let mut multi = snv(
        CHR1,
        p_snv,
        b"G",
        GenotypeCall::diploid(Some(0), Some(2), false),
        PartitionKind::GermlineDiploid,
    );
    multi.source_alt_index = 2;
    let a_multi = multi.allele_uid;
    sub.records.push(multi);

    // 2) Embedded somatic record inside germline callset -> isolated to `somatic`, never germline.
    let mut som_in_germ = snv(
        CHR1,
        p_snv,
        b"T",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::SomaticDisjoint,
    );
    som_in_germ.somatic_vaf = Some(LogMicroVaf::from_fraction(0.04));
    let a_som_in_germ = som_in_germ.allele_uid;
    sub.records.push(som_in_germ);

    // 3) IS_SPANNING_DEL_STAR record -> counted as an explicit `*`, never as an ALT carrier.
    let mut star_rec = snv(
        CHR1,
        p_snv,
        b"*",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    );
    star_rec.flags = AlleleFlags::IS_SPANNING_DEL_STAR;
    let a_star_rec = star_rec.allele_uid;
    sub.records.push(star_rec);

    // 4) GraphSnarl record -> capsule-only, skipped from linear queries.
    let snarl_anchor = LocusAnchor::GraphSnarl {
        start_node_id: 100,
        start_orient_rev: false,
        end_node_id: 200,
        end_orient_rev: false,
    };
    let snarl_payload = AllelePayload::GraphWalk {
        steps: vec![OrientedNodeStep {
            node_id: 150,
            reverse: false,
        }],
    };
    sub.records.push(warptile_core::CapsuleVariantRecord {
        allele_uid: AlleleUid::compute(test_coord_system(), &snarl_anchor, &snarl_payload),
        anchor: snarl_anchor,
        payload: snarl_payload,
        flags: AlleleFlags::IS_GRAPH_WALK,
        partition: PartitionKind::GermlineDiploid,
        gt: GenotypeCall::diploid(Some(0), Some(1), false),
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq: 40,
        dp: 30,
        alt_depth: None,
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: None,
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: warptile_core::MissingQuality::empty(),
        ext_tags: Vec::new(),
    });

    // 5) RegionRepeat (VNTR) record -> linearly anchored at (CHR1, p_vntr).
    let vntr_anchor = LocusAnchor::RegionRepeat {
        contig: CHR1,
        start_0based: p_vntr,
        end_0based: p_vntr + 60,
        motif_digest: [0xAB; 8],
    };
    let vntr_payload = AllelePayload::RepeatDiplotype {
        repeat_unit_counts: vec![12, 18],
        star_allele_tag: Some("*1/*4".to_owned()),
    };
    let a_vntr = AlleleUid::compute(test_coord_system(), &vntr_anchor, &vntr_payload);
    sub.records.push(warptile_core::CapsuleVariantRecord {
        allele_uid: a_vntr,
        anchor: vntr_anchor,
        payload: vntr_payload,
        flags: AlleleFlags::empty(),
        partition: PartitionKind::GermlineDiploid,
        gt: GenotypeCall::diploid(Some(0), Some(1), false),
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq: 45,
        dp: 35,
        alt_depth: None,
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: None,
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: warptile_core::MissingQuality::empty(),
        ext_tags: Vec::new(),
    });

    ingest_both(&mut eng, &mut orc, sub).await;

    let q_multi = LocusQuery::at(CHR1, p_snv, VariantClass::Snv).with_allele(a_multi);
    let q_som = LocusQuery::at(CHR1, p_snv, VariantClass::Snv).with_allele(a_som_in_germ);
    let q_star = LocusQuery::at(CHR1, p_snv, VariantClass::Snv).with_allele(a_star_rec);
    let q_vntr = LocusQuery::at(CHR1, p_vntr, VariantClass::TandemRepeatVntr).with_allele(a_vntr);

    assert_eq!(eng.query_locus_an(&q_multi).unwrap().ac, 1);
    assert_eq!(
        (
            eng.query_locus_an(&q_som).unwrap().ac,
            eng.query_locus_an(&q_som).unwrap().somatic.len()
        ),
        (0, 1)
    );
    let star = eng.query_locus_an(&q_star).unwrap();
    assert_eq!((star.ac, star.an.star_ac), (0, 1));
    assert_eq!(eng.query_locus_an(&q_vntr).unwrap().ac, 1);

    for q in [&q_multi, &q_som, &q_star, &q_vntr] {
        assert_locus_query_eq(&eng, &orc, q, "record_edge_cases");
    }

    // Mis-anchored allele query must fail with CoreError::InvalidAllele in both engine and oracle.
    let bad_q = LocusQuery::at(CHR1, p_vntr, VariantClass::Snv).with_allele(a_multi);
    assert!(matches!(
        eng.query_locus_an(&bad_q),
        Err(CoreError::InvalidAllele(_))
    ));
    assert!(matches!(
        orc.evaluate_locus(&bad_q),
        Err(CoreError::InvalidAllele(_))
    ));
}
