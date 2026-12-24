//! Wave 5 integration tests for `warptile-catalog`:
//! - `StorageProfile::LocusBcf` & `StorageProfile::LocusGt` streaming bulk ingest (`finish_locus_only`),
//!   manifest reopen, `query_locus_an`, `query_region_summary`, `score_prs_batch`, `gwas_xty`,
//!   bounded 2-tile streaming GDPR `shred_and_scrub_subject_detailed` (`gc_deleted_objects`),
//!   zero `.blob` packs (`LocusBcf` + `LocusGt`), zero `.wtl.col` files (`LocusGt`), and clear
//!   `read_callset_capsule` errors.
//! - `WAUX\x04` lossless round-trip (including binary `star_facts`) and compression ratio vs `WAUX\x03`.
//! - Locus-only single-callset `ingest_callset` / `replace_callset` with empty `capsule_bytes`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::collections::BTreeMap;
use std::path::Path;

use warptile_catalog::{
    BandFact, BatchPrsTraitSpec, BulkCallsetMeta, CallFact, CallsetSubmission, EngineConfig, Fact,
    LocusQuery, MAGIC_TILE_AUX_V4, SlotKind, StarFact, TileAuxData, WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    CatalogEpochId, ContigId, CoordSystemDigest, CoreError, GenotypeCall, GlobalSubjectId,
    LocalSubjectId, LocusAnchor, ModalitySlot, PartitionKind, PhaseInfo, ReferenceBlockInterval,
    SexKaryotype, StorageProfile, SubjectStripeId, VariantClass, WindowId,
};
use warptile_stripe::{ColumnValue, DetachedColumn};

fn make_allele(contig: ContigId, pos: u32, alt: &[u8]) -> AlleleUid {
    let coord = CoordSystemDigest::from_descriptor("GRCh38-w5-test");
    AlleleUid::compute(
        coord,
        &LocusAnchor::Linear {
            contig,
            pos_0based: pos,
            ref_len: 1,
        },
        &AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: alt.to_vec(),
        },
    )
}

fn make_snv_record(
    contig: ContigId,
    pos: u32,
    alt: &[u8],
    gt: GenotypeCall,
    gq: u8,
) -> CapsuleVariantRecord {
    CapsuleVariantRecord {
        allele_uid: make_allele(contig, pos, alt),
        anchor: LocusAnchor::Linear {
            contig,
            pos_0based: pos,
            ref_len: 1,
        },
        payload: AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: alt.to_vec(),
        },
        flags: AlleleFlags::IS_SNV,
        partition: PartitionKind::GermlineDiploid,
        gt,
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq,
        dp: 30,
        alt_depth: Some(15),
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: Some(90.0),
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: warptile_core::MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

fn count_files_with_suffix(root: &Path, suffix: &str) -> usize {
    let mut stack = vec![root.to_path_buf()];
    let mut count = 0_usize;
    while let Some(dir) = stack.pop() {
        let Ok(entries) = std::fs::read_dir(&dir) else {
            continue;
        };
        for entry in entries.flatten() {
            let path = entry.path();
            if path.is_dir() {
                stack.push(path);
            } else if path
                .file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.ends_with(suffix))
            {
                count += 1;
            }
        }
    }
    count
}

fn build_multi_window_facts(
    n_subjects: u16,
    shared_alleles: &[(WindowId, u32, AlleleUid)],
    singleton_win: WindowId,
    singleton_allele: AlleleUid,
    del_origin: AlleleUid,
) -> BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>> {
    let stripe = SubjectStripeId(0);
    let mut chunks: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>> = BTreeMap::new();

    for &(win, pos, uid) in shared_alleles {
        let win_start = u32::try_from(win.start_pos_0based()).unwrap();
        let win_end = u32::try_from(win.end_pos_0based()).unwrap();
        let bucket = chunks.entry((stripe, win)).or_default();
        for s in 0..n_subjects {
            let subject = GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(s));
            bucket.push(Fact::Band(BandFact {
                subject,
                modality: ModalitySlot::SrsWgs,
                start_0based: win_start,
                end_0based_excl: win_end,
                band: CallabilityBand::Band3HighPass,
            }));
            if s % 2 == 0 {
                let hom = s % 4 == 0;
                bucket.push(Fact::Call(CallFact {
                    written_first: false,
                    allele_uid: uid,
                    subject,
                    modality: ModalitySlot::SrsWgs,
                    slot: SlotKind::Germline,
                    dosage: if hom { 2 } else { 1 },
                    hom,
                    phased: false,
                    pass: true,
                    // Non-quantized GQ (43) triggers .wtl.col creation in LocusBcf, skipped in LocusGt.
                    gq: 43,
                    zero_gq: false,
                    somatic: false,
                    somatic_vaf: None,
                    heteroplasmy: None,
                }));
            }
            if win == shared_alleles[0].0 && s % 3 == 0 {
                bucket.push(Fact::Star(StarFact {
                    written_first: false,
                    subject,
                    modality: ModalitySlot::SrsWgs,
                    start_0based: pos.saturating_add(50),
                    end_0based_excl: pos.saturating_add(120),
                    is_hom: false,
                    origin_allele: del_origin,
                    called_ploidy: None,
                }));
            }
        }
    }

    // Singleton allele exclusively carried by subject 0 (will be pruned when subject 0 is shredded).
    let subj0 = GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(0));
    chunks
        .entry((stripe, singleton_win))
        .or_default()
        .push(Fact::Call(CallFact {
            written_first: false,
            allele_uid: singleton_allele,
            subject: subj0,
            modality: ModalitySlot::SrsWgs,
            slot: SlotKind::Germline,
            dosage: 1,
            hom: false,
            phased: false,
            pass: true,
            gq: 61,
            zero_gq: false,
            somatic: false,
            somatic_vaf: None,
            heteroplasmy: None,
        }));
    chunks
}

async fn run_locus_only_profile_e2e(profile: StorageProfile) {
    let dir = tempfile::tempdir().unwrap();
    let contig = ContigId(22);
    let n_subjects: u16 = 12;

    // 5 windows => bounded 2-window GDPR scrub runs 3 waves (2 + 2 + 1).
    let shared_alleles: Vec<(WindowId, u32, AlleleUid)> = (0_u32..5)
        .map(|w_idx| {
            let pos = w_idx * 65_536 + 1_000;
            let win = WindowId {
                contig,
                window_idx: w_idx,
            };
            (win, pos, make_allele(contig, pos, b"C"))
        })
        .collect();
    let singleton_win = shared_alleles[2].0;
    let singleton_pos = shared_alleles[2].1 + 10;
    let singleton_allele = make_allele(contig, singleton_pos, b"G");
    let del_origin = make_allele(contig, shared_alleles[0].1 + 40, b"T");

    let cfg = EngineConfig {
        epoch: CatalogEpochId(5),
        storage_profile: profile,
        ..EngineConfig::default()
    };
    let mut engine = WarptileEngine::open_local(dir.path(), cfg).await.unwrap();
    assert_eq!(engine.storage_profile(), profile);

    let metas: Vec<BulkCallsetMeta> = (0..n_subjects)
        .map(|s| BulkCallsetMeta {
            callset_id: CallsetId(u64::from(s) + 1),
            subject: GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(s)),
            modality: ModalitySlot::SrsWgs,
            partition: PartitionKind::GermlineDiploid,
            header_template_sha256: None,
        })
        .collect();

    let chunks = build_multi_window_facts(
        n_subjects,
        &shared_alleles,
        singleton_win,
        singleton_allele,
        del_origin,
    );

    let mut session = engine
        .begin_bulk_window_ingest(metas, SexKaryotype::XX)
        .unwrap();
    for ((stripe, win), facts) in chunks {
        let mut one = BTreeMap::new();
        one.insert((stripe, win), facts);
        let uploaded = session
            .compact_and_upload_window_chunk(&mut engine, one)
            .await
            .unwrap();
        assert_eq!(uploaded, 1);
    }
    let report = session.finish_locus_only(&mut engine).await.unwrap();
    assert_eq!(report.callset_count, usize::from(n_subjects));
    assert_eq!(report.compacted_stripes, 1);
    assert!(report.committed_seq >= 1);

    // Zero .blob packs allocated in both LocusBcf and LocusGt!
    assert_eq!(count_files_with_suffix(dir.path(), ".blob"), 0);
    assert_eq!(engine.inspect_summary().sealed_packs, 0);
    assert_eq!(engine.inspect_summary().open_pack_capsules, 0);

    // LocusGt skips .wtl.col completely; LocusBcf keeps .wtl.col for non-quantized GQ / star_facts.
    let col_count = count_files_with_suffix(dir.path(), ".wtl.col");
    if profile == StorageProfile::LocusGt {
        assert_eq!(col_count, 0, "LocusGt must produce 0 .wtl.col files");
    } else {
        assert!(col_count > 0, "LocusBcf should emit .wtl.col sidecars");
    }

    // Reopen catalog from disk and verify StorageProfile + CallsetDescriptor persistence.
    drop(engine);
    let mut reopened = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    assert_eq!(reopened.storage_profile(), profile);
    assert_eq!(
        reopened.callset(CallsetId(1)).unwrap().location,
        None,
        "locus-only callset must persist location: None"
    );

    // read_callset_capsule returns a clear CoreError::Codec explaining locus-only mode.
    let cap_err = reopened
        .read_callset_capsule(CallsetId(1))
        .await
        .unwrap_err();
    match cap_err {
        CoreError::Codec(msg) => {
            assert!(
                msg.contains("locus-only"),
                "unexpected read_callset_capsule error message: {msg}"
            );
        }
        other => panic!("expected CoreError::Codec for locus-only capsule read, got {other:?}"),
    }

    // Verify query_locus_an across shared allele:
    // Subjects 0,4,8 are hom (dosage 2 -> 6), subjects 2,6,10 are het (dosage 1 -> 3).
    // Total AC = 9, AN = 24, carriers = 6, hom_alt = 3.
    let (w0_pos, w0_uid) = (shared_alleles[0].1, shared_alleles[0].2);
    let an_res = reopened
        .query_locus_an(&LocusQuery::at(contig, w0_pos, VariantClass::Snv).with_allele(w0_uid))
        .unwrap();
    assert_eq!(an_res.an.an_total_with_star, 24);
    assert_eq!(an_res.ac, 9);
    assert_eq!(an_res.carrier_subjects, 6);
    assert_eq!(an_res.hom_alt_subjects, 3);

    // Verify query_region_summary across all 5 windows.
    let region_end = shared_alleles[4].1 + 100;
    let summaries = reopened
        .query_region_summary(contig, 0, region_end, VariantClass::Snv)
        .unwrap();
    assert_eq!(summaries.len(), 6);
    let w0_sum = summaries
        .iter()
        .find(|s| s.allele_uid == w0_uid)
        .expect("w0 allele in region summary");
    assert_eq!(w0_sum.ac, 9);
    assert_eq!(w0_sum.an_total_with_star, 24);

    // Verify parallel score_prs_batch against exact analytical values.
    let trait_specs = vec![
        BatchPrsTraitSpec {
            name: "t_all".to_owned(),
            weights: shared_alleles
                .iter()
                .map(|&(_, _, uid)| (uid, 1.5))
                .collect(),
        },
        BatchPrsTraitSpec {
            name: "t_singleton".to_owned(),
            weights: vec![(singleton_allele, -2.25), (w0_uid, 0.5)],
        },
    ];
    let prs = reopened
        .score_prs_batch(&trait_specs, Some(ModalitySlot::SrsWgs))
        .unwrap();
    assert_eq!(prs.subjects.len(), usize::from(n_subjects));
    assert_eq!(prs.matched_alleles_per_trait, vec![5, 2]);
    let expected_s0_t0 = 5.0 * 2.0 * 1.5;
    let expected_s0_t1 = 1.0 * (-2.25) + 2.0 * 0.5;
    assert!((prs.scores[0][0] - expected_s0_t0).abs() < 1e-12);
    assert!((prs.scores[0][1] - expected_s0_t1).abs() < 1e-12);
    assert!((prs.scores[2][0] - 5.0 * 1.0 * 1.5).abs() < 1e-12);
    assert!((prs.scores[2][1] - 1.0 * 0.5).abs() < 1e-12);
    assert!((prs.scores[1][0]).abs() < 1e-12);
    assert!((prs.scores[1][1]).abs() < 1e-12);

    // Verify parallel gwas_xty against exact analytical dot products.
    let pheno0: Vec<f64> = (0..n_subjects).map(|s| f64::from(s) + 1.0).collect();
    let pheno1: Vec<f64> = (0..n_subjects).map(|s| -0.25 * f64::from(s)).collect();
    let gwas = reopened
        .gwas_xty(
            &[pheno0.clone(), pheno1.clone()],
            Some(contig),
            None,
            None,
            Some(ModalitySlot::SrsWgs),
        )
        .unwrap();
    assert_eq!(gwas.len(), 6);
    let expected_shared_t0: f64 = (0..n_subjects)
        .map(|s| {
            let x = if s % 4 == 0 {
                2.0
            } else if s % 2 == 0 {
                1.0
            } else {
                0.0
            };
            x * pheno0[usize::from(s)]
        })
        .sum();
    let expected_shared_t1: f64 = (0..n_subjects)
        .map(|s| {
            let x = if s % 4 == 0 {
                2.0
            } else if s % 2 == 0 {
                1.0
            } else {
                0.0
            };
            x * pheno1[usize::from(s)]
        })
        .sum();
    let g0 = gwas.iter().find(|g| g.allele_uid == w0_uid).unwrap();
    assert!((g0.xty[0] - expected_shared_t0).abs() < 1e-12);
    assert!((g0.xty[1] - expected_shared_t1).abs() < 1e-12);
    let g_sing = gwas
        .iter()
        .find(|g| g.allele_uid == singleton_allele)
        .unwrap();
    assert!((g_sing.xty[0] - pheno0[0]).abs() < 1e-12);
    assert!((g_sing.xty[1] - pheno1[0]).abs() < 1e-12);

    // Verify bounded 2-tile streaming GDPR shred_and_scrub_subject_detailed (subject 0).
    let subj0 = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(0));
    let scrub_report = reopened
        .shred_and_scrub_subject_detailed(subj0)
        .await
        .unwrap();
    assert!(scrub_report.newly_shredded);
    assert!(
        scrub_report.pruned_alleles.contains(&singleton_allele),
        "singleton allele carried only by subject 0 must be pruned"
    );
    assert!(
        scrub_report.gc_deleted_objects >= 5,
        "expected >= 5 GC'd objects, got {}",
        scrub_report.gc_deleted_objects
    );
    // Integrated GC already deleted every superseded object — no duplicate GC work left.
    assert_eq!(reopened.gc_unreferenced_objects().await.unwrap(), 0);

    // Verify LocusGt STILL has 0 .blob and 0 .wtl.col files after scrub!
    assert_eq!(count_files_with_suffix(dir.path(), ".blob"), 0);
    if profile == StorageProfile::LocusGt {
        assert_eq!(count_files_with_suffix(dir.path(), ".wtl.col"), 0);
    }

    // Post-scrub queries reflect subject 0 removal: AC drops from 9 -> 7, AN from 24 -> 22.
    let an_after = reopened
        .query_locus_an(&LocusQuery::at(contig, w0_pos, VariantClass::Snv).with_allele(w0_uid))
        .unwrap();
    assert_eq!(an_after.an.an_total_with_star, 22);
    assert_eq!(an_after.ac, 7);
    assert_eq!(an_after.carrier_subjects, 5);
    assert_eq!(an_after.hom_alt_subjects, 2);

    let gwas_after = reopened
        .gwas_xty(
            &[vec![1.0; usize::from(n_subjects) - 1]],
            Some(contig),
            None,
            None,
            Some(ModalitySlot::SrsWgs),
        )
        .unwrap();
    assert!(
        !gwas_after.iter().any(|g| g.allele_uid == singleton_allele),
        "pruned singleton allele must not appear in post-scrub GWAS"
    );
    let g0_after = gwas_after.iter().find(|g| g.allele_uid == w0_uid).unwrap();
    assert!((g0_after.xty[0] - 7.0).abs() < 1e-12);
}

#[tokio::test]
async fn locus_bcf_bulk_ingest_queries_and_bounded_scrub_e2e() {
    run_locus_only_profile_e2e(StorageProfile::LocusBcf).await;
}

#[tokio::test]
async fn locus_gt_bulk_ingest_zero_aux_zero_blob_and_scrub_e2e() {
    run_locus_only_profile_e2e(StorageProfile::LocusGt).await;
}

#[test]
fn waux_v4_lossless_roundtrip_and_compression_vs_v3() {
    let contig = ContigId(1);
    let win = WindowId {
        contig,
        window_idx: 10,
    };
    let stripe = SubjectStripeId(0);
    let uid_const_false = make_allele(contig, 655_500, b"C");
    let uid_const_true = make_allele(contig, 655_600, b"G");
    let uid_mixed = make_allele(contig, 655_700, b"T");
    let uid_del = make_allele(contig, 655_800, b"A");

    let mut aux = TileAuxData::default();
    for local in 0_u16..800 {
        aux.insert_exact_call_attr(ModalitySlot::SrsWgs, uid_const_false, local * 3, 99, false);
        aux.insert_exact_call_attr(
            ModalitySlot::SrsWgs,
            uid_const_true,
            local * 3 + 1,
            50,
            true,
        );
        aux.insert_exact_call_attr(
            ModalitySlot::HiFiWgs,
            uid_mixed,
            local,
            u8::try_from(15 + (local % 84)).unwrap(),
            local % 4 == 0,
        );
    }
    for local in 0_u16..250 {
        aux.star_facts.push(StarFact {
            written_first: false,
            subject: GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(local)),
            modality: ModalitySlot::SrsWgs,
            start_0based: 655_800,
            end_0based_excl: 655_950,
            is_hom: local % 9 == 0,
            origin_allele: uid_del,
            called_ploidy: None,
        });
    }
    aux.band0_intervals
        .push((ModalitySlot::SrsWgs, 11, 655_400, 655_450));

    let v4_bytes = aux.encode_as_detached_column(win, stripe, 1).unwrap();
    let v3_bytes = aux.encode_as_detached_column_v3(win, stripe, 1).unwrap();

    let col = DetachedColumn::decode(&v4_bytes).unwrap();
    let Some(ColumnValue::Bytes(cell)) = col.get(0) else {
        panic!("missing WAUX v4 cell bytes");
    };
    assert!(
        cell.starts_with(&MAGIC_TILE_AUX_V4),
        "encoded .wtl.col cell must start with MAGIC_TILE_AUX_V4"
    );

    assert_eq!(
        TileAuxData::decode_from_detached_column(&v4_bytes).unwrap(),
        aux
    );
    assert_eq!(
        TileAuxData::decode_from_detached_column(&v3_bytes).unwrap(),
        aux
    );

    assert!(
        v4_bytes.len() * 2 < v3_bytes.len(),
        "expected WAUX v4 ({} B) to be < 50% of WAUX v3 ({} B)",
        v4_bytes.len(),
        v3_bytes.len()
    );
    let ratio = f64::from(u32::try_from(v3_bytes.len()).unwrap())
        / f64::from(u32::try_from(v4_bytes.len()).unwrap());
    println!(
        "WAUX v4 vs v3: v4={} B, v3={} B ({ratio:.2}x smaller)",
        v4_bytes.len(),
        v3_bytes.len(),
    );
}

#[tokio::test]
async fn locus_only_single_callset_ingest_and_replace_skip_blob_packs() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = WarptileEngine::open_local(
        dir.path(),
        EngineConfig {
            storage_profile: StorageProfile::LocusGt,
            ..EngineConfig::default()
        },
    )
    .await
    .unwrap();

    let contig = ContigId(1);
    let subject = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(5));
    let a1 = make_allele(contig, 1_000, b"C");
    let a2 = make_allele(contig, 1_050, b"G");

    let mut sub1 = CallsetSubmission::new(
        CallsetId(100),
        subject,
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    sub1.records.push(make_snv_record(
        contig,
        1_000,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        47,
    ));
    sub1.ref_blocks.push(ReferenceBlockInterval {
        contig,
        start_0based: 0,
        end_0based_excl: 65_536,
        min_dp: 30,
        min_gq: 40,
        band: CallabilityBand::Band3HighPass,
        attrs: warptile_core::RefBlockAttrs::default(),
    });

    let r1 = engine.ingest_callset(sub1).await.unwrap();
    assert_eq!(r1.location, None);
    assert_eq!(r1.sealed_pack, None);

    let mut sub2 = CallsetSubmission::new(
        CallsetId(101),
        subject,
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    sub2.records.push(make_snv_record(
        contig,
        1_050,
        b"G",
        GenotypeCall::diploid(Some(1), Some(1), false),
        53,
    ));
    sub2.ref_blocks.push(ReferenceBlockInterval {
        contig,
        start_0based: 0,
        end_0based_excl: 65_536,
        min_dp: 30,
        min_gq: 40,
        band: CallabilityBand::Band3HighPass,
        attrs: warptile_core::RefBlockAttrs::default(),
    });

    let r2 = engine.replace_callset(CallsetId(100), sub2).await.unwrap();
    assert_eq!(r2.location, None);
    assert_eq!(r2.sealed_pack, None);

    let _ = engine
        .compact_stripe(
            SubjectStripeId(0),
            warptile_catalog::CompactionOptions { force: true },
        )
        .await
        .unwrap();

    assert_eq!(count_files_with_suffix(dir.path(), ".blob"), 0);
    assert_eq!(count_files_with_suffix(dir.path(), ".wtl.col"), 0);
    let q1 = engine
        .query_locus_an(&LocusQuery::at(contig, 1_000, VariantClass::Snv).with_allele(a1))
        .unwrap();
    assert_eq!(q1.ac, 0);
    let q2 = engine
        .query_locus_an(&LocusQuery::at(contig, 1_050, VariantClass::Snv).with_allele(a2))
        .unwrap();
    assert_eq!(q2.ac, 2);
}
