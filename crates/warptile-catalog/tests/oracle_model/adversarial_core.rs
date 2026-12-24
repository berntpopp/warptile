//! Adversarial regression scenarios 1–3: boundary-crossing spanning deletions, Common/Rare
//! promotion/demotion with 5%-threshold single-stripe compaction, and multi-tech dropout fallback.

use tempfile::TempDir;
use warptile_catalog::{
    AllelePlane, CallsetSubmission, CompactionOptions, EngineConfig, LocusQuery, ModalityQcState,
    PloidyInterval, QueryPolicy, VectorRef, WarptileEngine,
};
use warptile_core::{
    AssayScope, CallabilityBand, CallsetId, ContigId, GenotypeCall, ModalitySlot, PartitionKind,
    PloidyException, ReferenceBlockInterval, SpanningDeletionInterval, SubjectStripeId,
    SuperTileId, VariantClass, WindowId,
};

use super::assertions::assert_locus_query_eq;
use super::oracle::ReferenceOracle;
use super::{CHR1, SnvRecordSpec, build_snv_record, make_del_uid, make_snv_uid, subj};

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

pub fn rblock(
    contig: ContigId,
    start: u32,
    end: u32,
    band: CallabilityBand,
) -> ReferenceBlockInterval {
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

pub async fn ingest_both(
    eng: &mut WarptileEngine,
    orc: &mut ReferenceOracle,
    sub: CallsetSubmission,
) {
    eng.ingest_callset(sub.clone()).await.unwrap();
    orc.ingest_callset(&sub);
}

async fn seed_boundary_star_cohort(
    eng: &mut WarptileEngine,
    orc: &mut ReferenceOracle,
    p_w1: u32,
    p_w2: u32,
) {
    // Subject A: het deletion crossing window 0 -> 1 ([65_531, 65_545)) + hom-alt call at p_w1
    // (the explicit 1/1 call wins over the inferred `*`: dosage 2, no star).
    let mut c1 = CallsetSubmission::new(
        CallsetId(1),
        subj(0, 0),
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    c1.spanning_deletions.push(SpanningDeletionInterval {
        contig: CHR1,
        start_0based: 65_531,
        end_0based_excl: 65_545,
        is_hom: false,
        origin_allele: make_del_uid(CHR1, 65_530, 15),
        called_ploidy: None,
    });
    c1.records.push(snv(
        CHR1,
        p_w1,
        b"G",
        GenotypeCall::diploid(Some(1), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    ingest_both(eng, orc, c1).await;

    // Subject B: hom deletion spanning windows 0 -> 1 -> 2 ([65_531, 131_080)) + het SNV at p_w2
    // (inferred `*/*` at p_w1, explicit 0/1 at p_w2).
    let mut c2 = CallsetSubmission::new(
        CallsetId(2),
        subj(0, u16::MAX),
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    c2.spanning_deletions.push(SpanningDeletionInterval {
        contig: CHR1,
        start_0based: 65_531,
        end_0based_excl: 131_080,
        is_hom: true,
        origin_allele: make_del_uid(CHR1, 65_530, 65_550),
        called_ploidy: None,
    });
    c2.records.push(snv(
        CHR1,
        p_w2,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    ingest_both(eng, orc, c2).await;

    // Subject C (stripe 1): clean diploid het SNV at p_w1 and p_w2 (no deletion).
    let mut c3 = CallsetSubmission::new(
        CallsetId(3),
        subj(1, 0),
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    let het = GenotypeCall::diploid(Some(0), Some(1), false);
    c3.records.push(snv(
        CHR1,
        p_w1,
        b"G",
        het.clone(),
        PartitionKind::GermlineDiploid,
    ));
    c3.records
        .push(snv(CHR1, p_w2, b"C", het, PartitionKind::GermlineDiploid));
    ingest_both(eng, orc, c3).await;
}

/// 1. Boundary-crossing spanning deletions across `64 kb` window `0 -> 1` and `0 -> 1 -> 2`
///    verifying zero leftward lookback error on downstream window 1 / window 2 SNVs.
pub async fn run_boundary_crossing_spanning_deletion() {
    let dir = TempDir::new().unwrap();
    let cfg = EngineConfig::default();
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();
    let mut orc = ReferenceOracle::new(&cfg);

    let (p_w0, p_w1, p_w2) = (65_534_u32, 65_540_u32, 131_075_u32);
    let (w0, _) = WindowId::from_linear_pos(CHR1, p_w0);
    let (w1, _) = WindowId::from_linear_pos(CHR1, p_w1);
    let (w2, _) = WindowId::from_linear_pos(CHR1, p_w2);
    assert_eq!((w0.window_idx, w1.window_idx, w2.window_idx), (0, 1, 2));

    seed_boundary_star_cohort(&mut eng, &mut orc, p_w1, p_w2).await;

    let q0 =
        LocusQuery::at(CHR1, p_w0, VariantClass::Snv).with_allele(make_snv_uid(CHR1, p_w0, b"C"));
    let q1 =
        LocusQuery::at(CHR1, p_w1, VariantClass::Snv).with_allele(make_snv_uid(CHR1, p_w1, b"G"));
    let q2 =
        LocusQuery::at(CHR1, p_w2, VariantClass::Snv).with_allele(make_snv_uid(CHR1, p_w2, b"C"));

    let r1 = eng.query_locus_an(&q1).unwrap();
    assert_eq!(
        (
            r1.an.an_non_star,
            r1.an.star_ac,
            r1.an.an_total_with_star,
            r1.an.callable_subjects,
            r1.ac,
            r1.hom_alt_subjects
        ),
        (4, 2, 6, 3, 3, 1)
    );
    let r2 = eng.query_locus_an(&q2).unwrap();
    assert_eq!(
        (
            r2.an.an_non_star,
            r2.an.star_ac,
            r2.an.an_total_with_star,
            r2.ac
        ),
        (4, 0, 4, 2)
    );
    for q in [&q0, &q1, &q2] {
        assert_locus_query_eq(&eng, &orc, q, "boundary_star_pre_compact");
    }

    let opts = CompactionOptions { force: true };
    eng.compact_stripe(SubjectStripeId(0), opts).await.unwrap();
    orc.compact_stripe(SubjectStripeId(0), opts);
    eng.flush().await.unwrap();
    drop(eng);

    let re = WarptileEngine::open_local(dir.path(), cfg).await.unwrap();
    for q in [&q0, &q1, &q2] {
        assert_locus_query_eq(&re, &orc, q, "boundary_star_post_reopen");
    }
}

async fn ingest_sparse_carriers(
    eng: &mut WarptileEngine,
    orc: &mut ReferenceOracle,
    stripe: u32,
    locals: impl IntoIterator<Item = u16>,
    modality: ModalitySlot,
    pos: u32,
    next_id: &mut u64,
) {
    let het = GenotypeCall::diploid(Some(0), Some(1), false);
    for local in locals {
        let mut sub = CallsetSubmission::new(
            CallsetId(*next_id),
            subj(stripe, local),
            modality,
            PartitionKind::GermlineDiploid,
        );
        sub.capsule_bytes = format!("cap-s{stripe}-{local}").into_bytes();
        *next_id += 1;
        sub.records.push(snv(
            CHR1,
            pos,
            b"C",
            het.clone(),
            PartitionKind::GermlineDiploid,
        ));
        ingest_both(eng, orc, sub).await;
    }
}

/// 2. Rare -> Common promotion and Common -> Rare demotion across `k_stripe = 512` during
///    5%-threshold single-stripe compaction, with Puffin deletion vectors and sibling isolation.
pub async fn run_common_rare_promotion_demotion_5pct_compaction() {
    let dir = TempDir::new().unwrap();
    let cfg = EngineConfig::default();
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();
    let mut orc = ReferenceOracle::new(&cfg);

    let pos = 12_345_u32;
    let (win, _) = WindowId::from_linear_pos(CHR1, pos);
    let allele = make_snv_uid(CHR1, pos, b"C");
    let (s0, s1) = (SubjectStripeId(0), SubjectStripeId(1));
    let mut next_id = 1_u64;

    ingest_sparse_carriers(
        &mut eng,
        &mut orc,
        0,
        (0_u16..510).map(|i| i * 3),
        ModalitySlot::HiFiWgs,
        pos,
        &mut next_id,
    )
    .await;
    ingest_sparse_carriers(
        &mut eng,
        &mut orc,
        1,
        (0_u16..14).chain(std::iter::once(u16::MAX)),
        ModalitySlot::SrsWgs,
        pos,
        &mut next_id,
    )
    .await;

    let force = CompactionOptions { force: true };
    eng.compact_stripe(s0, force).await.unwrap().unwrap();
    orc.compact_stripe(s0, force);
    eng.compact_stripe(s1, force).await.unwrap().unwrap();
    orc.compact_stripe(s1, force);

    assert!(matches!(
        eng.stripe_vector_ref(s0),
        Some(VectorRef::Puffin { .. })
    ));
    assert_eq!(
        eng.allele_plane(win, s0, &allele).unwrap().plane,
        AllelePlane::Rare
    );
    let tile1 = SuperTileId::from_window_and_stripe(win, s1);
    let sib_key_gen1 = eng.super_tile(tile1).unwrap().stripes[&s1.offset_in_group()]
        .object_key
        .clone();
    assert!(
        std::path::Path::new(&sib_key_gen1)
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("wtl"))
    );

    // Add 5 carriers in Stripe 0 -> 515 >= 512 => Rare -> Common promotion.
    ingest_sparse_carriers(
        &mut eng,
        &mut orc,
        0,
        (510_u16..515).map(|i| i * 3),
        ModalitySlot::HiFiWgs,
        pos,
        &mut next_id,
    )
    .await;
    let promo = eng.compact_stripe(s0, force).await.unwrap().unwrap();
    orc.compact_stripe(s0, force);
    assert_eq!(
        (
            promo.generation,
            promo.promoted.len(),
            promo.promoted[0].before.plane,
            promo.promoted[0].after.plane,
            promo.promoted[0].after.k_stripe
        ),
        (2, 1, AllelePlane::Rare, AllelePlane::Common, 515)
    );
    assert_eq!(eng.stripe_generation(s1), 1);

    // Shred 25 / 515 = 4.85% < 5% -> threshold-gated compaction skips Stripe 0.
    for i in 0_u16..25 {
        assert!(eng.shred_subject(subj(0, i * 3)).unwrap());
        assert!(orc.shred_subject(subj(0, i * 3)));
    }
    let auto = CompactionOptions { force: false };
    assert!(eng.compact_stripe(s0, auto).await.unwrap().is_none());
    assert!(orc.compact_stripe(s0, auto).is_none());

    verify_demotion_and_reopen(eng, orc, dir.path(), cfg, win, pos, allele, sib_key_gen1).await;
}

#[expect(clippy::too_many_arguments, reason = "test phase helper")]
async fn verify_demotion_and_reopen(
    mut eng: WarptileEngine,
    mut orc: ReferenceOracle,
    dir_path: &std::path::Path,
    cfg: EngineConfig,
    win: WindowId,
    pos: u32,
    allele: warptile_core::AlleleUid,
    sib_key_gen1: String,
) {
    let (s0, s1) = (SubjectStripeId(0), SubjectStripeId(1));
    let tile1 = SuperTileId::from_window_and_stripe(win, s1);
    let auto = CompactionOptions { force: false };

    // Shred 5 more -> 30 / 515 = 5.83% >= 5% -> compacts ONLY Stripe 0 & demotes Common -> Rare.
    for i in 25_u16..30 {
        assert!(eng.shred_subject(subj(0, i * 3)).unwrap());
        assert!(orc.shred_subject(subj(0, i * 3)));
    }
    let q = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(allele);
    assert_locus_query_eq(&eng, &orc, &q, "common_rare_pre_demote");

    let done = eng.compact_eligible_stripes().await.unwrap();
    orc.compact_stripe(s0, auto);
    assert_eq!(done.len(), 1);
    let d = &done[0];
    assert_eq!(
        (
            d.stripe,
            d.generation,
            d.purged_subjects.len(),
            d.demoted.len(),
            d.demoted[0].before.plane,
            d.demoted[0].after.plane,
            d.demoted[0].after.k_stripe
        ),
        (s0, 3, 30, 1, AllelePlane::Common, AllelePlane::Rare, 485)
    );
    assert_eq!(eng.stripe_generation(s1), 1);
    assert_eq!(
        eng.super_tile(tile1).unwrap().stripes[&s1.offset_in_group()].object_key,
        sib_key_gen1
    );
    assert_locus_query_eq(&eng, &orc, &q, "common_rare_post_demote");

    drop(eng);
    let re = WarptileEngine::open_local(dir_path, cfg).await.unwrap();
    assert_locus_query_eq(&re, &orc, &q, "common_rare_post_reopen");
    assert_eq!(
        re.allele_plane(win, s0, &allele).unwrap().plane,
        AllelePlane::Rare
    );
    assert_eq!(
        re.read_callset_capsule(CallsetId(525))
            .await
            .unwrap()
            .as_ref(),
        b"cap-s1-65535"
    );
}

async fn seed_multi_tech_subject_one(
    eng: &mut WarptileEngine,
    orc: &mut ReferenceOracle,
    p_in: u32,
    p_out: u32,
) {
    let s1 = subj(0, 1);
    let mut c1 = CallsetSubmission::new(
        CallsetId(1),
        s1,
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    c1.records.push(snv(
        CHR1,
        p_in,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    c1.ref_blocks
        .push(rblock(CHR1, p_out, p_out + 10, CallabilityBand::Band1Low));
    ingest_both(eng, orc, c1).await;

    let mut c2 = CallsetSubmission::new(
        CallsetId(2),
        s1,
        ModalitySlot::DeNovoAssembly,
        PartitionKind::GermlineDiploid,
    );
    c2.records.push(snv(
        CHR1,
        p_in,
        b"C",
        GenotypeCall::haploid(Some(1)),
        PartitionKind::GermlineDiploid,
    ));
    c2.ploidy_exceptions.push(PloidyInterval {
        contig: CHR1,
        start_0based: p_in,
        end_0based_excl: p_in + 10,
        exception: PloidyException::Haploid,
    });
    ingest_both(eng, orc, c2).await;

    let mut c3 = CallsetSubmission::new(
        CallsetId(3),
        s1,
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    c3.ref_blocks.push(rblock(
        CHR1,
        p_in,
        p_in + 10,
        CallabilityBand::Band3HighPass,
    ));
    c3.records.push(snv(
        CHR1,
        p_out,
        b"G",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    ingest_both(eng, orc, c3).await;

    let mut c4 = CallsetSubmission::new(
        CallsetId(4),
        s1,
        ModalitySlot::GraphGiraffe,
        PartitionKind::GermlineDiploid,
    );
    c4.records.push(snv(
        CHR1,
        p_in,
        b"C",
        GenotypeCall::diploid(Some(1), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    ingest_both(eng, orc, c4).await;
}

async fn seed_multi_tech_cohort(
    eng: &mut WarptileEngine,
    orc: &mut ReferenceOracle,
    p_in: u32,
    p_out: u32,
) {
    let wes_scope = AssayScope::Intervals(vec![(CHR1, 4_900, 5_100)]);
    eng.set_assay_scope(ModalitySlot::SrsWes, wes_scope.clone());
    orc.set_assay_scope(ModalitySlot::SrsWes, wes_scope);
    seed_multi_tech_subject_one(eng, orc, p_in, p_out).await;

    let s2 = subj(0, 2);
    let mut c5 = CallsetSubmission::new(
        CallsetId(5),
        s2,
        ModalitySlot::SrsWes,
        PartitionKind::GermlineDiploid,
    );
    c5.records.push(snv(
        CHR1,
        p_in,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    c5.records.push(snv(
        CHR1,
        p_out,
        b"G",
        GenotypeCall::diploid(Some(1), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    ingest_both(eng, orc, c5).await;

    let mut c6 = CallsetSubmission::new(
        CallsetId(6),
        s2,
        ModalitySlot::TargetedAmplicon,
        PartitionKind::GermlineDiploid,
    );
    c6.records.push(snv(
        CHR1,
        p_out,
        b"G",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::GermlineDiploid,
    ));
    ingest_both(eng, orc, c6).await;
}

/// 3. Multi-tech dropout fallback (site-QC fail, mappability fail, coverage hole, restricted
///    `AssayScope`, targeted `resolution_pass`, haploid `DeNovoAssembly`, custom precedence).
pub async fn run_multi_tech_dropout_fallback() {
    let cfg = EngineConfig {
        policy: QueryPolicy {
            min_ref_band: CallabilityBand::Band2Medium,
            min_dp: 10,
        },
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::init_in_memory(cfg.clone()).await.unwrap();
    let mut orc = ReferenceOracle::new(&cfg);

    let (p_in, p_out) = (5_000_u32, 9_000_u32);
    let (win, _) = WindowId::from_linear_pos(CHR1, p_in);
    seed_multi_tech_cohort(&mut eng, &mut orc, p_in, p_out).await;

    let q_in =
        LocusQuery::at(CHR1, p_in, VariantClass::Snv).with_allele(make_snv_uid(CHR1, p_in, b"C"));
    let q_out =
        LocusQuery::at(CHR1, p_out, VariantClass::Snv).with_allele(make_snv_uid(CHR1, p_out, b"G"));
    let q_in_graph = LocusQuery::at(CHR1, p_in, VariantClass::GraphSnarlAllele)
        .with_allele(make_snv_uid(CHR1, p_in, b"C"));

    // HiFi Band1Low coverage hole at p_out -> s1 falls back to SrsWgs; s2 blocked until resolution_pass.
    let r_out = eng.query_locus_an(&q_out).unwrap();
    assert_eq!((r_out.ac, r_out.an.callable_subjects), (1, 1));
    assert_eq!(
        r_out.resolved_by_modality[usize::from(ModalitySlot::SrsWgs.as_u8())],
        1
    );
    assert_locus_query_eq(&eng, &orc, &q_out, "dropout_coverage_hole");

    let mut amp_qc = ModalityQcState::default();
    amp_qc.resolution_pass.insert(p_out);
    eng.set_modality_site_qc(win, ModalitySlot::TargetedAmplicon, amp_qc.clone());
    orc.set_modality_site_qc(win, ModalitySlot::TargetedAmplicon, amp_qc);
    assert_eq!(eng.query_locus_an(&q_out).unwrap().ac, 2);
    assert_locus_query_eq(&eng, &orc, &q_out, "targeted_resolution_pass");

    assert_locus_query_eq(&eng, &orc, &q_in, "pre_hifi_site_fail");
    assert_locus_query_eq(&eng, &orc, &q_in_graph, "graph_precedence");

    // HiFi site_fail -> falls back to DeNovoAssembly (haploid ploidy = 1).
    let mut hifi_qc = ModalityQcState::default();
    hifi_qc.site_fail.insert(p_in);
    eng.set_modality_site_qc(win, ModalitySlot::HiFiWgs, hifi_qc.clone());
    orc.set_modality_site_qc(win, ModalitySlot::HiFiWgs, hifi_qc);
    let r_fb1 = eng.query_locus_an(&q_in).unwrap();
    assert_eq!(
        r_fb1.resolved_by_modality[usize::from(ModalitySlot::DeNovoAssembly.as_u8())],
        1
    );
    assert_eq!(r_fb1.an.an_non_star, 3);
    assert_locus_query_eq(&eng, &orc, &q_in, "hifi_site_fail_to_assembly");

    // DeNovoAssembly mappability_fail -> falls back to SrsWgs (hom-ref, ploidy = 2).
    let mut asm_qc = ModalityQcState::default();
    asm_qc.mappability_fail.push((p_in, p_in + 1));
    eng.set_modality_site_qc(win, ModalitySlot::DeNovoAssembly, asm_qc.clone());
    orc.set_modality_site_qc(win, ModalitySlot::DeNovoAssembly, asm_qc);
    let r_fb2 = eng.query_locus_an(&q_in).unwrap();
    assert_eq!(
        r_fb2.resolved_by_modality[usize::from(ModalitySlot::SrsWgs.as_u8())],
        1
    );
    assert_eq!((r_fb2.ac, r_fb2.an.an_non_star), (1, 4));
    assert_locus_query_eq(&eng, &orc, &q_in, "asm_map_fail_to_srswgs");
}
