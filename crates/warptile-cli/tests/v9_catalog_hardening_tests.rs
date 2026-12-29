//! Adversarial Round-2 regression tests for #29 (V9 directory, pack GC safety, lazy-directory
//! read-only enforcement & zero-L1-GET proof, legacy shred preservation, multi-stripe WALP
//! retention, plaintext-to-encrypted WCSP migration, and LSM base-digest validation).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::sync::Arc;
use warptile_analytics::AnalyticsEngine;

use warptile_capsule::ChaCha20EnvelopeCryptor;
use warptile_catalog::{
    AlleleCountDelta, CallsetSubmission, CatalogAlleleRecord, CatalogSampleRecord, CleanupScope,
    CompactionOptions, EngineConfig, MAGIC_MANIFEST_V9, MAGIC_SAMPLE_PAGE_V1, ManifestSnapshot,
    StripeWatermark, WarptileEngine, WindowSummaryDelta,
};
use warptile_core::{
    AllelePayload, AlleleUid, CallsetId, ContigId, ContigPloidyKind, CoordSystemDigest, CoreError,
    EnvelopeCryptor, GlobalSubjectId, LocalSubjectId, LocusAnchor, ModalitySlot, PartitionKind,
    SexKaryotype, SnapshotSeq, SubjectStripeId, VariantClass, WindowId,
};

fn make_uid(contig: ContigId, pos: u32, ref_b: &[u8], alt_b: &[u8]) -> AlleleUid {
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38"),
        &LocusAnchor::Linear {
            contig,
            pos_0based: pos,
            ref_len: u32::try_from(ref_b.len()).unwrap(),
        },
        &AllelePayload::LinearAlt {
            ref_bases: ref_b.to_vec(),
            alt_bases: alt_b.to_vec(),
        },
    )
}

#[tokio::test]
async fn v9_directory_preserves_live_packs_on_gc_and_lazy_open_does_zero_l1_gets() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();

    // Ingest 2 callsets in separate stripes, enable V9 directory, then commit a 3rd callset.
    for i in 0_u32..2 {
        let subj = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(i), LocalSubjectId(0));
        let mut sub = CallsetSubmission::new(
            CallsetId(u64::from(i) + 1),
            subj,
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        sub.capsule_bytes = format!("capsule-payload-{i}").into_bytes();
        engine.ingest_callset(sub).await.unwrap();
    }
    engine.enable_two_level_directory().await.unwrap();
    engine.flush().await.unwrap();

    let s2 = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(2), LocalSubjectId(0));
    let mut sub2 = CallsetSubmission::new(
        CallsetId(3),
        s2,
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    sub2.capsule_bytes = b"capsule-payload-2".to_vec();
    engine.ingest_callset(sub2).await.unwrap();
    engine.flush().await.unwrap();

    // Exclusive cleanup AND GC with zero grace MUST keep ALL live `.blob` packs (A-B1)!
    engine
        .clean_up(CleanupScope {
            exclusive: true,
            dry_run: false,
        })
        .await
        .unwrap();
    let gc_cfg = EngineConfig {
        gc_grace: std::time::Duration::ZERO,
        ..EngineConfig::default()
    };
    let gc_engine = WarptileEngine::open_local(dir.path(), gc_cfg)
        .await
        .unwrap();
    gc_engine.gc_unreferenced_objects().await.unwrap();

    // Verify all 3 capsules are still readable after exclusive cleanup + zero-grace GC!
    let mut reopened = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    for cid in 1_u64..=3 {
        let bytes = reopened.read_callset_capsule(CallsetId(cid)).await.unwrap();
        assert_eq!(
            bytes.as_ref(),
            format!("capsule-payload-{}", cid - 1).as_bytes()
        );
    }

    // Compact all stripes so the store is quiescent (wal_segments empty), then open with
    // `lazy_directory: true` and verify fail-closed read-only enforcement (A-B2).
    for i in 0_u32..3 {
        reopened
            .compact_stripe(SubjectStripeId(i), CompactionOptions { force: true })
            .await
            .unwrap();
    }
    let mut lazy = WarptileEngine::open_local(
        dir.path(),
        EngineConfig {
            lazy_directory: true,
            ..EngineConfig::default()
        },
    )
    .await
    .unwrap();
    assert!(lazy.is_lazy_readonly());
    // ALL mutations/flushes/compactions on a lazy_directory engine MUST fail closed (A-B2, A-M4)!
    assert!(lazy.flush().await.is_err());
    assert!(lazy.enable_two_level_directory().await.is_err());
    assert!(lazy.shred_subject(s2).is_err());
    assert!(
        lazy.register_subject_karyotype(s2, SexKaryotype::XX)
            .is_err()
    );
    assert!(lazy.delete_callset(CallsetId(1)).is_err());
    assert!(lazy.compact_eligible_stripes().await.is_err());
    assert!(
        lazy.compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
            .await
            .is_err()
    );
    assert!(
        lazy.register_catalog_contig(ContigId(1), "chr1", None, ContigPloidyKind::Autosome)
            .is_err()
    );
    assert!(
        lazy.register_catalog_sample(CatalogSampleRecord {
            subject: s2,
            sample_name: "LAZY_BLOCKED".to_owned(),
            karyotype: SexKaryotype::XX,
        })
        .is_err()
    );
    assert!(lazy.remove_catalog_sample(s2).is_err());
    assert!(
        lazy.ingest_callset(CallsetSubmission::new(
            CallsetId(99),
            s2,
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        ))
        .await
        .is_err()
    );
    // Genotype / locus queries on a lazy_directory engine MUST fail closed instead of returning
    // AC=0, AN=0 (A-M5)!
    let q = warptile_catalog::LocusQuery::at(ContigId(1), 500, VariantClass::Snv);
    assert!(lazy.query_locus_an(&q).is_err());
    assert!(lazy.query_carriers(&q).is_err());
    assert!(
        lazy.query_subthreshold_witnesses(ContigId(1), 500, None)
            .is_err()
    );
    assert!(lazy.alleles_at_pos(ContigId(1), 500).is_err());
    assert!(
        lazy.query_region_summary(ContigId(1), 0, 1000, VariantClass::Snv)
            .is_err()
    );
    assert!(lazy.alleles_with_live_calls(&[], None).is_err());
    assert!(lazy.alleles_carried_by(s2).is_err());
    assert!(lazy.alleles_carried_only_by(s2).is_err());
    assert!(
        lazy.query_catalog_annotations_in_window(WindowId {
            contig: ContigId(1),
            window_idx: 0,
        })
        .is_err()
    );
    assert!(lazy.score_prs_cohort(&[], Some(&[s2])).is_err());
    let cols = warptile_catalog::CohortColumns::new(&[s2]).unwrap();
    assert!(lazy.genotype_scanner(&cols).cells(&[]).is_err());
    assert!(
        lazy.proband_carried_windows(s2, warptile_analytics::GwasRegion::default())
            .is_err()
    );
    assert!(lazy.mitochondrial_fractions(&[], None, 0.01).is_err());
    let plan = warptile_analytics::SitePlan::new(vec![s2], None).unwrap();
    assert!(
        lazy.prune(
            &plan,
            &warptile_analytics::Pruning {
                limits: warptile_analytics::SiteLimits {
                    min_maf: 0.01,
                    min_call_rate: 0.9,
                },
                window: warptile_analytics::PruneWindow::Bases(50_000),
                max_r2: 0.2,
            },
        )
        .is_err()
    );
    assert!(
        lazy.clump(
            plan,
            &std::collections::BTreeMap::new(),
            &warptile_analytics::ClumpRule {
                index_p: 1e-5,
                bases: 250_000,
                min_r2: 0.1,
            },
        )
        .is_err()
    );
}

#[tokio::test]
async fn legacy_shred_stays_legacy_and_plaintext_wcsp_migrates_to_encrypted() {
    // 1. Legacy v0.2/v0.3 store (meta_catalog == None): shredding must NOT create meta_catalog (A-H1).
    let legacy_dir = tempfile::tempdir().unwrap();
    let mut legacy = WarptileEngine::open_local(legacy_dir.path(), EngineConfig::default())
        .await
        .unwrap();
    let s0 = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(0));
    let mut sub = CallsetSubmission::new(
        CallsetId(1),
        s0,
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    sub.capsule_bytes = b"legacy-cap".to_vec();
    legacy.ingest_callset(sub).await.unwrap();
    legacy.flush().await.unwrap();
    assert!(legacy.catalog_meta_ref().is_none());
    legacy.shred_subject(s0).unwrap();
    legacy.flush().await.unwrap();
    assert!(
        legacy.catalog_meta_ref().is_none(),
        "shredding on a legacy store must not create V9 meta_catalog"
    );

    // 2. Plaintext WCSP store upgraded to encrypted migrates existing untouched stripes (A-H4).
    let mig_dir = tempfile::tempdir().unwrap();
    let mut plain_eng = WarptileEngine::open_local(mig_dir.path(), EngineConfig::default())
        .await
        .unwrap();
    let s_st0 = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(0));
    let s_st1 = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(1), LocalSubjectId(0));
    plain_eng
        .register_catalog_sample(CatalogSampleRecord {
            subject: s_st0,
            sample_name: "EXISTING_PLAIN_STRIPE0".to_owned(),
            karyotype: SexKaryotype::XY,
        })
        .unwrap();
    plain_eng.flush().await.unwrap();
    assert!(!plain_eng.catalog_meta_ref().unwrap().samples_encrypted);

    // Attach cryptor and add stripe 1 -> stripe 0 must be migrated and both readable!
    let cryptor: Arc<dyn EnvelopeCryptor> = Arc::new(ChaCha20EnvelopeCryptor::new());
    plain_eng.set_cryptor(Some(Arc::clone(&cryptor)));
    plain_eng
        .register_catalog_sample(CatalogSampleRecord {
            subject: s_st1,
            sample_name: "NEW_ENC_STRIPE1".to_owned(),
            karyotype: SexKaryotype::XX,
        })
        .unwrap();
    plain_eng.flush().await.unwrap();
    assert!(plain_eng.catalog_meta_ref().unwrap().samples_encrypted);

    let mut reopened = WarptileEngine::open_local(mig_dir.path(), EngineConfig::default())
        .await
        .unwrap();
    reopened.set_cryptor(Some(Arc::clone(&cryptor)));
    assert_eq!(
        reopened
            .query_catalog_sample(s_st0)
            .await
            .unwrap()
            .unwrap()
            .sample_name,
        "EXISTING_PLAIN_STRIPE0"
    );
    assert_eq!(
        reopened
            .query_catalog_sample(s_st1)
            .await
            .unwrap()
            .unwrap()
            .sample_name,
        "NEW_ENC_STRIPE1"
    );
    // Cleanup removes superseded plaintext WCSP; no plaintext WCSP magic remains!
    reopened
        .clean_up(CleanupScope {
            exclusive: true,
            dry_run: false,
        })
        .await
        .unwrap();
    let mut stack = vec![mig_dir.path().to_path_buf()];
    while let Some(cur) = stack.pop() {
        for ent in std::fs::read_dir(&cur).unwrap().flatten() {
            let p = ent.path();
            if p.is_dir() {
                stack.push(p);
            } else {
                let raw = std::fs::read(&p).unwrap();
                assert!(
                    !raw.windows(MAGIC_SAMPLE_PAGE_V1.len())
                        .any(|w| w == MAGIC_SAMPLE_PAGE_V1),
                    "plaintext WCSP remained after migration + cleanup in {}",
                    p.display()
                );
            }
        }
    }
}

#[tokio::test]
async fn multi_stripe_shred_retains_shared_walp_allele_and_lsm_checks_base_digest() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    let win = WindowId {
        contig: ContigId(1),
        window_idx: 0,
    };
    let shared_uid = make_uid(ContigId(1), 500, b"A", b"G");

    // Ingest 2 subjects in DIFFERENT stripes both carrying chr1:501 A>G.
    for (stripe_idx, sample) in [(0_u32, "S_ST0"), (1_u32, "S_ST1")] {
        let vcf = format!(
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=chr1,length=248956422>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
             ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
             ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n\
             chr1\t501\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n"
        );
        let mut headers = warptile_capsule::HeaderTemplateStore::new();
        let mut contigs = warptile_io::ContigRegistry::grch38_default();
        let opts = warptile_io::VcfIngestOptions {
            base_callset_id: CallsetId(u64::from(stripe_idx) + 1),
            base_subject_id: GlobalSubjectId::from_stripe_and_local(
                SubjectStripeId(stripe_idx),
                LocalSubjectId(0),
            ),
            ..warptile_io::VcfIngestOptions::default()
        };
        let ingested =
            warptile_io::ingest_vcf_str(&vcf, &opts, &mut headers, &mut contigs, None).unwrap();
        let sub = warptile_io::into_callset_submission(ingested.into_iter().next().unwrap());
        engine.ingest_callset(sub).await.unwrap();
    }
    engine
        .register_catalog_contig(
            ContigId(1),
            "chr1",
            Some(248_956_422),
            ContigPloidyKind::Autosome,
        )
        .unwrap();
    engine
        .register_catalog_alleles([CatalogAlleleRecord {
            contig: ContigId(1),
            pos_0based: 500,
            ref_bases: b"A".to_vec(),
            alt_bases: b"G".to_vec(),
            allele_uid: shared_uid,
            variant_class: VariantClass::Snv,
            record_id: None,
        }])
        .unwrap();
    engine.flush().await.unwrap();
    for s in [SubjectStripeId(0), SubjectStripeId(1)] {
        engine
            .compact_stripe(s, CompactionOptions { force: true })
            .await
            .unwrap();
    }

    // Shred stripe 0 subject: stripe-local pruned_alleles contains shared_uid, but stripe 1 still
    // carries it, so WALP MUST retain shared_uid (A-H2)!
    let s0 = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(0));
    engine.shred_and_scrub_subject(s0).await.unwrap();
    let remaining = engine.query_catalog_alleles_in_window(win).await.unwrap();
    assert_eq!(remaining.len(), 1);
    assert_eq!(remaining[0].allele_uid, shared_uid);

    // Build base `.wsum` for window 0, then verify A-H5 / A-H6 / A-M6 protections!
    engine
        .refresh_window_summaries(&|w| {
            if w == win {
                vec![shared_uid]
            } else {
                Vec::new()
            }
        })
        .await
        .unwrap();
    // Base `.wsum` exists -> calling load_lsm_window_summary without alleles MUST fail (A-H5)!
    assert!(engine.load_lsm_window_summary(win).await.is_err());
    // Wrong allele list digest MUST fail (A-H6)!
    let wrong_uid = make_uid(ContigId(1), 999, b"C", b"T");
    assert!(
        engine
            .load_lsm_window_summary_with_alleles(win, &[wrong_uid])
            .await
            .is_err()
    );
    // Exact allele list loads base `.wsum` cleanly, and duplicate snapshot_seq on append errors (A-M6)!
    let base = engine
        .load_lsm_window_summary_with_alleles(win, &[shared_uid])
        .await
        .unwrap()
        .unwrap();
    assert_eq!(base.counts[&shared_uid].ac, 1);

    let mut d = WindowSummaryDelta::new(win, SnapshotSeq(10));
    d.watermarks.push(StripeWatermark {
        stripe: SubjectStripeId(1),
        generation: 1,
        folded_lsn: 99,
    });
    d.allele_deltas.push(AlleleCountDelta {
        allele_uid: shared_uid,
        delta: [1, 1, 2, 0, 2, 0, 0, 0, 1, 0],
    });
    engine.append_window_summary_delta(&d).await.unwrap();
    assert!(
        matches!(
            engine.append_window_summary_delta(&d).await,
            Err(CoreError::Codec(_))
        ),
        "duplicate snapshot_seq delta must be rejected on append"
    );
    // Out-of-order (lower than existing max) snapshot_seq must ALSO be rejected (A-M6)!
    let mut d_lower = WindowSummaryDelta::new(win, SnapshotSeq(5));
    d_lower.watermarks.push(StripeWatermark {
        stripe: SubjectStripeId(1),
        generation: 1,
        folded_lsn: 50,
    });
    assert!(
        matches!(
            engine.append_window_summary_delta(&d_lower).await,
            Err(CoreError::Codec(_))
        ),
        "out-of-order snapshot_seq delta (5 after 10) must be rejected on append"
    );
    // Compacting deltas whose snapshot_seq exceeds `committed.seq + 1` must preserve the higher
    // sequence watermark on the checkpoint so retried deltas cannot double-count (M4)!
    let mut d2 = WindowSummaryDelta::new(win, SnapshotSeq(12));
    d2.watermarks.push(StripeWatermark {
        stripe: SubjectStripeId(1),
        generation: 1,
        folded_lsn: 100,
    });
    d2.allele_deltas.push(AlleleCountDelta {
        allele_uid: shared_uid,
        delta: [1, 1, 2, 0, 2, 0, 0, 0, 1, 0],
    });
    engine.append_window_summary_delta(&d2).await.unwrap();
    assert!(
        engine
            .compact_window_summary_deltas_with_alleles(win, &[shared_uid], 2)
            .await
            .unwrap()
    );
    assert!(
        matches!(
            engine.append_window_summary_delta(&d2).await,
            Err(CoreError::Codec(_))
        ),
        "retrying folded delta snapshot_seq 12 after compaction must be rejected"
    );

    // WAL-only sole-carrier allele in an uncompacted window MUST be pruned from WALP atomically
    // by `shred_and_scrub_subject`, while an unrelated `0/0` allele in the SAME window belonging
    // to another subject MUST be preserved in WALP (A-H1, M1, A-M2)!
    let wal_only_uid = make_uid(ContigId(1), 200_000, b"C", b"T");
    let other_hom_ref_uid = make_uid(ContigId(1), 200_100, b"G", b"A");
    let wal_win = WindowId::from_linear_pos(ContigId(1), 200_000).0;
    let s_wal = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(2), LocalSubjectId(0));
    let s_other = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(2), LocalSubjectId(1));
    let vcf_wal = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=248956422>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_WAL\n",
        "chr1\t200001\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n",
    );
    let vcf_other = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=248956422>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_OTHER\n",
        "chr1\t200101\t.\tG\tA\t.\tPASS\t.\tGT\t0/0\n",
    );
    let mut headers = warptile_capsule::HeaderTemplateStore::new();
    let mut contigs = warptile_io::ContigRegistry::grch38_default();
    for (cid, subj, txt) in [
        (CallsetId(3), s_wal, vcf_wal),
        (CallsetId(4), s_other, vcf_other),
    ] {
        let opts = warptile_io::VcfIngestOptions {
            base_callset_id: cid,
            base_subject_id: subj,
            ..warptile_io::VcfIngestOptions::default()
        };
        let ingested =
            warptile_io::ingest_vcf_str(txt, &opts, &mut headers, &mut contigs, None).unwrap();
        let sub = warptile_io::into_callset_submission(ingested.into_iter().next().unwrap());
        engine.ingest_callset(sub).await.unwrap();
    }
    engine
        .register_catalog_alleles([
            CatalogAlleleRecord {
                contig: ContigId(1),
                pos_0based: 200_000,
                ref_bases: b"C".to_vec(),
                alt_bases: b"T".to_vec(),
                allele_uid: wal_only_uid,
                variant_class: VariantClass::Snv,
                record_id: None,
            },
            CatalogAlleleRecord {
                contig: ContigId(1),
                pos_0based: 200_100,
                ref_bases: b"G".to_vec(),
                alt_bases: b"A".to_vec(),
                allele_uid: other_hom_ref_uid,
                variant_class: VariantClass::Snv,
                record_id: None,
            },
        ])
        .unwrap();
    engine.flush().await.unwrap();
    assert_eq!(
        engine
            .query_catalog_alleles_in_window(wal_win)
            .await
            .unwrap()
            .len(),
        2
    );
    // Do NOT compact stripe 2; shred_and_scrub_subject must prune `wal_only_uid` atomically
    // while preserving `other_hom_ref_uid` (unrelated 0/0 allele of s_other in the same window)!
    engine.shred_and_scrub_subject(s_wal).await.unwrap();
    let after_shred = engine
        .query_catalog_alleles_in_window(wal_win)
        .await
        .unwrap();
    assert_eq!(after_shred.len(), 1);
    assert_eq!(
        after_shred[0].allele_uid, other_hom_ref_uid,
        "unrelated 0/0 allele of another subject in the same window must stay in WALP"
    );
}

#[tokio::test]
async fn v9_two_level_directory_stays_in_sync_omits_flat_maps_and_opens_lazily() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    let s0 = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(0));
    let mut sub0 = CallsetSubmission::new(
        CallsetId(1),
        s0,
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    sub0.capsule_bytes = b"cap-0".to_vec();
    engine.ingest_callset(sub0).await.unwrap();
    engine.flush().await.unwrap();

    engine.enable_two_level_directory().await.unwrap();
    engine.flush().await.unwrap();
    let v9_bytes = engine.current_snapshot().encode().unwrap();
    assert!(v9_bytes.starts_with(&MAGIC_MANIFEST_V9));
    let decoded_v9 = ManifestSnapshot::decode(&v9_bytes).unwrap();
    assert!(decoded_v9.partitions.callsets.is_empty() && decoded_v9.partitions.tiles.is_empty());

    // Subsequent commit on a new stripe must update the 2-level directory atomically (A-B3).
    let s1 = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(1), LocalSubjectId(0));
    let mut sub1 = CallsetSubmission::new(
        CallsetId(2),
        s1,
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    sub1.capsule_bytes = b"cap-1".to_vec();
    engine.ingest_callset(sub1).await.unwrap();
    engine.flush().await.unwrap();

    engine
        .clean_up(CleanupScope {
            exclusive: true,
            dry_run: false,
        })
        .await
        .unwrap();

    // Cold lazy open reads root manifest only (0 L1 shard reads) (A-H5).
    let lazy_opened = WarptileEngine::open_local(
        dir.path(),
        EngineConfig {
            lazy_directory: true,
            ..EngineConfig::default()
        },
    )
    .await
    .unwrap();
    assert!(lazy_opened.current_snapshot().directory.is_some());
    assert_eq!(lazy_opened.open_paged_directory().stats().shards_read, 0);

    // Full reopen hydrates both callsets from the authoritative V9 directory!
    let full_opened = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    assert!(full_opened.callset(CallsetId(1)).is_some());
    assert!(full_opened.callset(CallsetId(2)).is_some());
}
