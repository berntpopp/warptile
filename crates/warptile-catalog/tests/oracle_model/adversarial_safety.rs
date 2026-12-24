//! Adversarial regression scenarios 4–6: somatic partition zero-leakage isolation, `chrX`/`chrY`
//! `PAR`/`non-PAR` karyotypes + `PloidyException`, and GDPR `shred_subject` / `v1 -> v2` zero
//! residual invariants.

use tempfile::TempDir;
use warptile_catalog::{
    CallsetStatus, CallsetSubmission, CompactionOptions, EngineConfig, LocusQuery, PloidyInterval,
    WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, ContigId, ContigPloidyKind,
    CoreError, GenotypeCall, LocusAnchor, LogMicroVaf, ModalitySlot, OrientedNodeStep,
    PartitionKind, PhaseInfo, PloidyException, ReferenceBlockInterval, SexKaryotype,
    SpanningDeletionInterval, SubjectStripeId, SubthresholdWitness, VariantClass,
};

use super::assertions::assert_locus_query_eq;
use super::oracle::ReferenceOracle;
use super::{
    CHR1, CHRM, CHRX, CHRY, SnvRecordSpec, build_snv_record, make_del_uid, make_snv_uid, subj,
    test_coord_system,
};

fn snv(
    contig: ContigId,
    pos: u32,
    alt: &'static [u8],
    gt: GenotypeCall,
    partition: PartitionKind,
) -> warptile_core::CapsuleVariantRecord {
    build_snv_record(&SnvRecordSpec {
        contig,
        pos_0based: pos,
        alt,
        gt,
        partition,
        pass: true,
        gq: 40,
        dp: 30,
        alt_depth: None,
        somatic_vaf: None,
        ploidy_override: None,
    })
}

fn rblock(contig: ContigId, start: u32, end: u32, band: CallabilityBand) -> ReferenceBlockInterval {
    ReferenceBlockInterval {
        contig,
        start_0based: start,
        end_0based_excl: end,
        band,
        min_dp: 20,
        min_gq: 30,
        attrs: warptile_core::RefBlockAttrs::default(),
    }
}

async fn ingest_both(eng: &mut WarptileEngine, orc: &mut ReferenceOracle, sub: CallsetSubmission) {
    eng.ingest_callset(sub.clone()).await.unwrap();
    orc.ingest_callset(&sub);
}

/// 4. Somatic partition isolation: zero leakage into germline `AC`, `AN`, `*`, or witnesses.
pub async fn run_somatic_partition_isolation() {
    let cfg = EngineConfig::default();
    let mut eng = WarptileEngine::init_in_memory(cfg.clone()).await.unwrap();
    let mut orc = ReferenceOracle::new(&cfg);

    let pos = 8_000_u32;
    let a_som = make_snv_uid(CHR1, pos, b"C");
    let s_only = subj(0, 10);
    let s_both = subj(0, 11);

    // Somatic-only subject with decoy ref_blocks, spanning_deletions, witnesses, ploidy_exceptions.
    let mut cs1 = CallsetSubmission::new(
        CallsetId(1),
        s_only,
        ModalitySlot::HiFiWgs,
        PartitionKind::SomaticDisjoint,
    );
    let mut rec = snv(
        CHR1,
        pos,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::SomaticDisjoint,
    );
    rec.somatic_vaf = Some(LogMicroVaf::from_fraction(0.02));
    cs1.records.push(rec);
    cs1.ref_blocks
        .push(rblock(CHR1, pos, pos + 10, CallabilityBand::Band3HighPass));
    cs1.spanning_deletions.push(SpanningDeletionInterval {
        contig: CHR1,
        start_0based: pos,
        end_0based_excl: pos + 10,
        is_hom: true,
        origin_allele: make_del_uid(CHR1, pos - 1, 11),
    });
    cs1.witnesses.push(SubthresholdWitness {
        allele_uid: a_som,
        contig: CHR1,
        pos_0based: pos,
        ad_alt: 5,
        dp: 100,
        vaf_bps: 500,
    });
    cs1.ploidy_exceptions.push(PloidyInterval {
        contig: CHR1,
        start_0based: pos,
        end_0based_excl: pos + 10,
        exception: PloidyException::ZeroCopy,
    });
    ingest_both(&mut eng, &mut orc, cs1).await;

    let q = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(a_som);
    let r = eng.query_locus_an(&q).unwrap();
    assert_eq!(
        (
            r.ac,
            r.an.an_non_star,
            r.an.star_ac,
            r.an.an_total_with_star,
            r.an.callable_subjects,
            r.somatic.len()
        ),
        (0, 0, 0, 0, 0, 1)
    );
    assert_eq!(eng.query_carriers(&q).unwrap().len(), 0);
    assert_eq!(eng.query_subthreshold_witnesses(CHR1, pos, None).len(), 0);
    assert_locus_query_eq(&eng, &orc, &q, "somatic_only_zero_leakage");

    // Subject holding BOTH germline hom-ref AND somatic call on same (subject, modality).
    let mut cg = CallsetSubmission::new(
        CallsetId(2),
        s_both,
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    cg.ref_blocks
        .push(rblock(CHR1, pos, pos + 10, CallabilityBand::Band3HighPass));
    ingest_both(&mut eng, &mut orc, cg).await;

    let mut cs2 = CallsetSubmission::new(
        CallsetId(3),
        s_both,
        ModalitySlot::HiFiWgs,
        PartitionKind::SomaticDisjoint,
    );
    let mut rec2 = snv(
        CHR1,
        pos,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::SomaticDisjoint,
    );
    rec2.somatic_vaf = Some(LogMicroVaf::from_fraction(0.10));
    cs2.records.push(rec2);
    ingest_both(&mut eng, &mut orc, cs2).await;
    assert_locus_query_eq(&eng, &orc, &q, "germline_plus_somatic");

    // Delete germline callset -> somatic must remain live.
    eng.delete_callset(CallsetId(2)).unwrap();
    orc.delete_callset(CallsetId(2));
    assert_eq!(eng.query_locus_an(&q).unwrap().somatic.len(), 2);
    assert_locus_query_eq(&eng, &orc, &q, "delete_germline_keeps_somatic");

    // Shred s_both -> removes somatic immediately.
    assert!(eng.shred_subject(s_both).unwrap());
    assert!(orc.shred_subject(s_both));
    assert_eq!(eng.query_locus_an(&q).unwrap().somatic.len(), 1);
    assert_locus_query_eq(&eng, &orc, &q, "shred_removes_somatic");
}

async fn seed_karyotype_matrix(
    eng: &mut WarptileEngine,
    orc: &mut ReferenceOracle,
    loci: &[(ContigId, u32)],
) {
    let karyotypes = [
        SexKaryotype::XX,
        SexKaryotype::XY,
        SexKaryotype::XO,
        SexKaryotype::XXY,
        SexKaryotype::XYY,
        SexKaryotype::Unknown,
    ];
    for (idx, &k) in karyotypes.iter().enumerate() {
        let s = subj(0, idx as u16);
        eng.register_subject_karyotype(s, k);
        orc.register_subject_karyotype(s, k);

        let mut sub = CallsetSubmission::new(
            CallsetId((idx + 1) as u64),
            s,
            ModalitySlot::HiFiWgs,
            PartitionKind::GermlineDiploid,
        );
        for &(c, p) in loci {
            sub.records.push(snv(
                c,
                p,
                b"C",
                GenotypeCall::diploid(Some(1), Some(1), false),
                PartitionKind::GermlineDiploid,
            ));
        }
        if k == SexKaryotype::XXY {
            sub.ploidy_exceptions.push(PloidyInterval {
                contig: CHR1,
                start_0based: 9_990,
                end_0based_excl: 10_010,
                exception: PloidyException::Diploid,
            });
            sub.ploidy_exceptions.push(PloidyInterval {
                contig: CHR1,
                start_0based: 9_995,
                end_0based_excl: 10_005,
                exception: PloidyException::Haploid,
            });
        }
        if k == SexKaryotype::XO {
            sub.ploidy_exceptions.push(PloidyInterval {
                contig: CHRX,
                start_0based: 99_990,
                end_0based_excl: 100_010,
                exception: PloidyException::ZeroCopy,
            });
        }
        ingest_both(eng, orc, sub).await;
    }
}

/// 5. `chrX` `PAR`/`non-PAR` & `chrY` across all karyotypes (`XX`, `XY`, `XO`, `XXY`, `XYY`,
///    `Unknown`) + overlapping `PloidyException` overrides (`ZeroCopy`, `Haploid`, `Diploid`).
pub async fn run_chrx_chry_karyotypes_and_ploidy_exceptions() {
    let mut cfg = EngineConfig::default();
    cfg.contig_kinds.insert(CHR1, ContigPloidyKind::Autosome);
    cfg.contig_kinds.insert(CHRX, ContigPloidyKind::ChrX);
    cfg.contig_kinds.insert(CHRY, ContigPloidyKind::ChrY);
    cfg.contig_kinds
        .insert(CHRM, ContigPloidyKind::Mitochondrial);
    let mut eng = WarptileEngine::init_in_memory(cfg.clone()).await.unwrap();
    let mut orc = ReferenceOracle::new(&cfg);

    let loci = [
        (CHRX, 100_000_u32),    // GRCh38 chrX PAR1
        (CHRX, 5_000_000_u32),  // GRCh38 chrX non-PAR
        (CHRY, 100_000_u32),    // GRCh38 chrY PAR1
        (CHRY, 10_000_000_u32), // GRCh38 chrY non-PAR
        (CHR1, 10_000_u32),     // Autosome
        (CHRM, 500_u32),        // Mitochondrial
    ];
    seed_karyotype_matrix(&mut eng, &mut orc, &loci).await;

    for &(c, p) in &loci {
        let q = LocusQuery::at(c, p, VariantClass::Snv).with_allele(make_snv_uid(c, p, b"C"));
        assert_locus_query_eq(&eng, &orc, &q, "karyotype_ploidy_matrix");
    }

    // chrX non-PAR: XX(2), XY(1), XO(1), XXY(2), XYY(1), Unknown(2) => AN=9, AC=9, hom=3.
    let x_nonpar_q = LocusQuery::at(CHRX, 5_000_000, VariantClass::Snv)
        .with_allele(make_snv_uid(CHRX, 5_000_000, b"C"));
    let x_nonpar_res = eng.query_locus_an(&x_nonpar_q).unwrap();
    assert_eq!(
        (
            x_nonpar_res.an.an_non_star,
            x_nonpar_res.ac,
            x_nonpar_res.hom_alt_subjects
        ),
        (9, 9, 3)
    );

    // chrY non-PAR: XX(0), XY(1), XO(0), XXY(1), XYY(2), Unknown(1: the chrY
    // genotype itself is the evidence) => zero_ploidy=2, callable=4, AN=5, hom=1.
    let y_male_q = LocusQuery::at(CHRY, 10_000_000, VariantClass::Snv)
        .with_allele(make_snv_uid(CHRY, 10_000_000, b"C"));
    let y_male_res = eng.query_locus_an(&y_male_q).unwrap();
    assert_eq!(
        (
            y_male_res.zero_ploidy_subjects,
            y_male_res.an.callable_subjects,
            y_male_res.an.an_non_star,
            y_male_res.hom_alt_subjects
        ),
        (2, 4, 5, 1)
    );

    // chrX PAR1: XO overridden to ZeroCopy => zero_ploidy=1, callable=5, AN=10.
    let par_region_q = LocusQuery::at(CHRX, 100_000, VariantClass::Snv)
        .with_allele(make_snv_uid(CHRX, 100_000, b"C"));
    let par_region_res = eng.query_locus_an(&par_region_q).unwrap();
    assert_eq!(
        (
            par_region_res.zero_ploidy_subjects,
            par_region_res.an.callable_subjects,
            par_region_res.an.an_non_star
        ),
        (1, 5, 10)
    );
}

async fn run_v1_v2_v3_replacement_phase(
    eng: &mut WarptileEngine,
    orc: &mut ReferenceOracle,
    p0: u32,
    p1: u32,
) {
    let a0 = make_snv_uid(CHR1, p0, b"C");
    let a1 = make_snv_uid(CHR1, p1, b"G");
    let s_edge0 = subj(0, 0);

    let mut v1 = CallsetSubmission::new(
        CallsetId(1),
        s_edge0,
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    v1.capsule_bytes = b"edge0-v1".to_vec();
    v1.records.push(snv(
        CHR1,
        p0,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    v1.spanning_deletions.push(SpanningDeletionInterval {
        contig: CHR1,
        start_0based: 65_531,
        end_0based_excl: 65_545,
        is_hom: false,
        origin_allele: make_del_uid(CHR1, 65_530, 15),
    });
    v1.witnesses.push(SubthresholdWitness {
        allele_uid: a1,
        contig: CHR1,
        pos_0based: p1,
        ad_alt: 3,
        dp: 50,
        vaf_bps: 600,
    });
    v1.ploidy_exceptions.push(PloidyInterval {
        contig: CHR1,
        start_0based: p0,
        end_0based_excl: p0 + 2,
        exception: PloidyException::Haploid,
    });
    ingest_both(eng, orc, v1).await;

    let force = CompactionOptions { force: true };
    eng.compact_stripe(SubjectStripeId(0), force).await.unwrap();
    orc.compact_stripe(SubjectStripeId(0), force);

    let mut v2 = CallsetSubmission::new(
        CallsetId(2),
        s_edge0,
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    v2.capsule_bytes = b"edge0-v2".to_vec();
    v2.records.push(snv(
        CHR1,
        p1,
        b"G",
        GenotypeCall::diploid(Some(1), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    eng.replace_callset(CallsetId(1), v2.clone()).await.unwrap();
    orc.replace_callset(CallsetId(1), &v2);

    let q0 = LocusQuery::at(CHR1, p0, VariantClass::Snv).with_allele(a0);
    let q1 = LocusQuery::at(CHR1, p1, VariantClass::Snv).with_allele(a1);
    assert_eq!(eng.query_locus_an(&q0).unwrap().an.callable_subjects, 0);
    assert_eq!(eng.query_locus_an(&q1).unwrap().an.star_ac, 0);
    assert_eq!(eng.query_locus_an(&q1).unwrap().ac, 2);
    assert_eq!(eng.query_subthreshold_witnesses(CHR1, p1, None).len(), 0);
    assert_eq!(
        eng.callset(CallsetId(1)).unwrap().status,
        CallsetStatus::Replaced { by: CallsetId(2) }
    );
    assert_locus_query_eq(eng, orc, &q0, "v1_v2_zero_residual_p0");
    assert_locus_query_eq(eng, orc, &q1, "v1_v2_zero_residual_p1");

    eng.delete_callset(CallsetId(2)).unwrap();
    orc.delete_callset(CallsetId(2));
    assert_eq!(eng.query_locus_an(&q1).unwrap().ac, 0);

    let mut v3 = CallsetSubmission::new(
        CallsetId(3),
        s_edge0,
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    v3.capsule_bytes = b"edge0-v3".to_vec();
    v3.ref_blocks
        .push(rblock(CHR1, p0, p1 + 5, CallabilityBand::Band3HighPass));
    ingest_both(eng, orc, v3).await;
    assert_locus_query_eq(eng, orc, &q1, "delete_then_reingest_zero_residual");
}

/// 6. GDPR `shred_subject` & `v1 -> v2 -> v3` replacement zero-residual invariants across
///    compaction, `LocalSubjectId(0)` / `LocalSubjectId(65_535)`, delete+reingest, and reopen.
pub async fn run_gdpr_shred_and_v1_v2_zero_residual() {
    let dir = TempDir::new().unwrap();
    let cfg = EngineConfig::default();
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();
    let mut orc = ReferenceOracle::new(&cfg);

    let (p0, p1) = (65_530_u32, 65_540_u32);
    run_v1_v2_v3_replacement_phase(&mut eng, &mut orc, p0, p1).await;

    let s_edge_max = subj(1, u16::MAX);
    let mut cm = CallsetSubmission::new(
        CallsetId(4),
        s_edge_max,
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    cm.capsule_bytes = b"edge-max-germ".to_vec();
    cm.records.push(snv(
        CHR1,
        p1,
        b"G",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    ingest_both(&mut eng, &mut orc, cm).await;

    let mut cms = CallsetSubmission::new(
        CallsetId(5),
        s_edge_max,
        ModalitySlot::HiFiWgs,
        PartitionKind::SomaticDisjoint,
    );
    cms.capsule_bytes = b"edge-max-som".to_vec();
    cms.records.push(snv(
        CHR1,
        p1,
        b"G",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::SomaticDisjoint,
    ));
    ingest_both(&mut eng, &mut orc, cms).await;

    assert!(eng.shred_subject(s_edge_max).unwrap());
    assert!(orc.shred_subject(s_edge_max));
    assert!(!eng.shred_subject(s_edge_max).unwrap());
    assert!(!orc.shred_subject(s_edge_max));

    let retry = CallsetSubmission::new(
        CallsetId(6),
        s_edge_max,
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    assert!(
        matches!(eng.ingest_callset(retry).await, Err(CoreError::CryptoShredded(s)) if s == s_edge_max)
    );
    assert!(
        matches!(eng.read_callset_capsule(CallsetId(4)).await, Err(CoreError::CryptoShredded(s)) if s == s_edge_max)
    );
    assert!(
        matches!(eng.read_callset_capsule(CallsetId(5)).await, Err(CoreError::CryptoShredded(s)) if s == s_edge_max)
    );

    let force = CompactionOptions { force: true };
    eng.compact_stripe(SubjectStripeId(0), force).await.unwrap();
    orc.compact_stripe(SubjectStripeId(0), force);
    eng.compact_stripe(SubjectStripeId(1), force).await.unwrap();
    orc.compact_stripe(SubjectStripeId(1), force);
    drop(eng);

    let q0 = LocusQuery::at(CHR1, p0, VariantClass::Snv).with_allele(make_snv_uid(CHR1, p0, b"C"));
    let q1 = LocusQuery::at(CHR1, p1, VariantClass::Snv).with_allele(make_snv_uid(CHR1, p1, b"G"));
    let re = WarptileEngine::open_local(dir.path(), cfg).await.unwrap();
    assert_locus_query_eq(&re, &orc, &q0, "shred_post_reopen_p0");
    assert_locus_query_eq(&re, &orc, &q1, "shred_post_reopen_p1");
    assert_eq!(re.query_locus_an(&q1).unwrap().somatic.len(), 0);
    assert!(
        matches!(re.read_callset_capsule(CallsetId(4)).await, Err(CoreError::CryptoShredded(s)) if s == s_edge_max)
    );
}

/// 7. Record edge cases: `GraphSnarl` skip, `IS_SPANNING_DEL_STAR` skip, `RegionRepeat` anchor,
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

    // 3) IS_SPANNING_DEL_STAR record -> must be skipped.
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
    assert_eq!(eng.query_locus_an(&q_star).unwrap().ac, 0);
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
