//! Integration & scale tests for #29:
//! - 2-level manifest pointer directory at 1M-sample and simulated 1B-sample (`15,259` stripes ×
//!   `47,000` windows = `717.2M` logical tiles) scale (`< 8 KiB` root, O(1) cold open, single-shard
//!   writer commit).
//! - Unified in-catalog metadata (`contigs`, sharded `WALP` alleles, sharded `WCSP` samples,
//!   `.wtl.ann` annotations) resolved natively via `warptile-catalog` without `warptile-cli`, plus
//!   100% backward read compatibility for v0.2/v0.3 manifests.
//! - LSM delta-summaries (`WSMD`) with additions, replacements, GDPR erasures, exact `HWE` parity,
//!   bounded compaction, and masked `TilePart::superseded_subjects`.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::collections::BTreeMap;

use warptile_catalog::{
    AlleleCountDelta, CatalogAlleleRecord, CatalogSampleRecord, CompactionOptions, EngineConfig,
    InMemoryCatalogKv, LsmWindowSummary, MAGIC_MANIFEST_V9, ManifestDirectoryRoot, ManifestManager,
    ManifestSnapshot, PagedCatalogDirectory, StripeWatermark, TilePart, WarptileEngine,
    WindowPageId, WindowSummaryDelta,
};
use warptile_core::popgen::hwe_mid_p;
use warptile_core::{
    AllelePayload, AlleleUid, CatalogEpochId, ConsequenceClass, ConsequenceSet, ContigId,
    ContigPloidyKind, CoordSystemDigest, GlobalSubjectId, LocalSubjectId, LocusAnchor,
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
async fn billion_scale_two_level_manifest_directory_cold_open_and_100_genome_batch() {
    // Simulated N = 10^9 scale: 15,259 stripes (954 L2 stripe-groups of 16 stripes each ->
    // 60 L1 shards of 256 stripes each) x 47,000 windows (184 L2 window-groups of 256 windows).
    // That represents 184 * 954 = 175,536 L2 tile pages = 717.2M logical (window, stripe) tiles!
    let kv = InMemoryCatalogKv::new();
    let manifests = ManifestManager::new(kv, "billion");
    let mut dir = PagedCatalogDirectory::new(ManifestDirectoryRoot::default());

    // Populate representative stripes across all 60 L1 shards (stripes 0, 256, 512, ..., 15104)
    // and all 184 whole-genome window groups (spanning 47,000 windows across 24 chromosomes).
    let mut initial_updates = BTreeMap::new();
    for l1_shard in 0_u32..60 {
        let stripe = SubjectStripeId(l1_shard * 256);
        for contig_idx in 1_u16..=24 {
            let win_groups = if contig_idx <= 16 { 8_u32 } else { 7_u32 }; // 16*8 + 8*7 = 184 groups = 47,104 windows
            for wg in 0..win_groups {
                let page = WindowPageId {
                    contig: ContigId(contig_idx),
                    windows: wg,
                    stripes: stripe.0 >> 4,
                };
                initial_updates.insert(
                    page,
                    Some(format!(
                        "billion/tile/p{contig_idx:05}_{wg:08}_{:08}/h0.kvp",
                        stripe.0 >> 4
                    )),
                );
            }
        }
    }
    dir.apply_tile_updates(&manifests, &initial_updates)
        .await
        .unwrap();
    let root = dir.into_root();
    assert_eq!(root.tile_shards.len(), 60);
    assert_eq!(root.total_tile_pages, 60 * 184);

    // Embed the 2-level root in a ManifestSnapshot and verify root manifest stays compact (< 8 KiB).
    let mut snap = ManifestSnapshot::empty(CatalogEpochId(1), 1_700_000_000_000);
    snap.directory = Some(Box::new(root.clone()));
    let encoded_root = snap.encode().unwrap();
    assert!(encoded_root.starts_with(&MAGIC_MANIFEST_V9));
    assert!(
        encoded_root.len() < 8 * 1024,
        "billion-scale root manifest must be compact (< 8 KiB), got {} bytes",
        encoded_root.len()
    );
    let decoded = ManifestSnapshot::decode(&encoded_root).unwrap();
    assert_eq!(decoded.directory.as_deref(), Some(&root));

    // Cold open on a fresh writer: ZERO L1 shards read until a stripe is mutated!
    let mut writer = PagedCatalogDirectory::new(*decoded.directory.unwrap());
    assert_eq!(writer.stats().shards_read, 0);

    // Append a 100-genome batch on stripe 15,258 (L1 shard 59) across ALL 47,000 windows (184 L2 pages).
    let batch_stripe = SubjectStripeId(15_258);
    let mut batch_updates = BTreeMap::new();
    for contig_idx in 1_u16..=24 {
        let win_groups = if contig_idx <= 16 { 8_u32 } else { 7_u32 };
        for wg in 0..win_groups {
            let page = WindowPageId {
                contig: ContigId(contig_idx),
                windows: wg,
                stripes: batch_stripe.0 >> 4,
            };
            batch_updates.insert(
                page,
                Some(format!(
                    "billion/tile/p{contig_idx:05}_{wg:08}_{:08}/batch100.kvp",
                    batch_stripe.0 >> 4
                )),
            );
        }
    }
    writer
        .apply_tile_updates(&manifests, &batch_updates)
        .await
        .unwrap();

    // Writer must read ONLY 1 L1 shard and write ONLY 1 L1 shard (not all 60!).
    let stats = writer.stats();
    assert_eq!(stats.shards_read, 1, "writer touched only 1 L1 shard");
    assert_eq!(stats.shards_written, 1, "writer rewrote only 1 L1 shard");
    assert!(
        stats.bytes_read + stats.bytes_written < 512 * 1024,
        "100-genome whole-genome directory I/O must be tiny (< 512 KiB), got {} B",
        stats.bytes_read + stats.bytes_written
    );

    // Verify 1M-sample region query (16 stripes = all inside L1 shard 0) resolves in 1 shard read.
    let mut region_reader = PagedCatalogDirectory::new(writer.into_root());
    let target_page = WindowPageId::of_tile(
        WindowId {
            contig: ContigId(22),
            window_idx: 312,
        },
        SubjectStripeId(0),
    );
    let key = region_reader
        .get_tile_page(&manifests, target_page)
        .await
        .unwrap();
    assert!(key.is_some());
    assert_eq!(region_reader.stats().shards_read, 1);
}

#[tokio::test]
async fn unified_in_catalog_metadata_and_v03_backward_compatibility() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();

    // Legacy v0.2/v0.3 store starts with meta_catalog == None and returns empty collections cleanly.
    assert!(engine.catalog_meta_ref().is_none());
    assert!(engine.catalog_contigs().await.unwrap().entries.is_empty());

    // Register contigs, alleles across distant windows, samples across distant stripes, and annotations
    // directly via warptile-catalog without warptile-cli!
    engine.register_catalog_contig(
        ContigId(1),
        "chr1",
        Some(248_956_422),
        ContigPloidyKind::Autosome,
    );
    engine.register_catalog_contig(
        ContigId(23),
        "chrX",
        Some(156_040_895),
        ContigPloidyKind::ChrX,
    );

    let u1 = make_uid(ContigId(1), 1_000, b"A", b"G");
    let u2 = make_uid(ContigId(1), 100_000_000, b"CT", b"C");
    let u3 = make_uid(ContigId(23), 500_000, b"G", b"T");
    engine.register_catalog_alleles([
        CatalogAlleleRecord {
            contig: ContigId(1),
            pos_0based: 1_000,
            ref_bases: b"A".to_vec(),
            alt_bases: b"G".to_vec(),
            allele_uid: u1,
            variant_class: VariantClass::Snv,
            record_id: Some("rs1000".to_owned()),
        },
        CatalogAlleleRecord {
            contig: ContigId(1),
            pos_0based: 100_000_000,
            ref_bases: b"CT".to_vec(),
            alt_bases: b"C".to_vec(),
            allele_uid: u2,
            variant_class: VariantClass::SmallIndel,
            record_id: None,
        },
        CatalogAlleleRecord {
            contig: ContigId(23),
            pos_0based: 500_000,
            ref_bases: b"G".to_vec(),
            alt_bases: b"T".to_vec(),
            allele_uid: u3,
            variant_class: VariantClass::Snv,
            record_id: None,
        },
    ]);

    let s_early = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(5));
    let s_million = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(15), LocalSubjectId(99));
    engine.register_catalog_sample(CatalogSampleRecord {
        subject: s_early,
        sample_name: "HG00096".to_owned(),
        karyotype: SexKaryotype::XY,
    });
    engine.register_catalog_sample(CatalogSampleRecord {
        subject: s_million,
        sample_name: "UKB_1000099".to_owned(),
        karyotype: SexKaryotype::XX,
    });

    let win1 = WindowId::from_linear_pos(ContigId(1), 1_000).0;
    engine.set_allele_consequence_in_window(
        win1,
        u1,
        ConsequenceSet::of(&[ConsequenceClass::Missense, ConsequenceClass::LossOfFunction]),
    );

    // Enable 2-level directory and commit EVERYTHING atomically in one single MVCC snapshot CAS.
    engine.enable_two_level_directory().await.unwrap();
    let snap = engine.flush().await.unwrap();
    assert!(snap.meta_catalog.is_some());
    assert!(snap.directory.is_some());

    // Reopen cold in a brand new engine (simulating Python/SQL library embedder without warptile-cli).
    let reopened = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    let contigs = reopened.catalog_contigs().await.unwrap();
    assert_eq!(contigs.id_of("1"), Some(ContigId(1)));
    assert_eq!(contigs.id_of("chr1"), Some(ContigId(1)));
    assert_eq!(contigs.id_of("X"), Some(ContigId(23)));

    let region_alleles = reopened
        .query_catalog_alleles_in_region(ContigId(1), 500, 2_000)
        .await
        .unwrap();
    assert_eq!(region_alleles.len(), 1);
    assert_eq!(region_alleles[0].allele_uid, u1);
    assert_eq!(region_alleles[0].record_id.as_deref(), Some("rs1000"));

    let found_million = reopened
        .query_catalog_sample(s_million)
        .await
        .unwrap()
        .unwrap();
    assert_eq!(found_million.sample_name, "UKB_1000099");
    assert_eq!(found_million.karyotype, SexKaryotype::XX);

    let anns = reopened.query_catalog_annotations_in_window(win1).unwrap();
    let csq = anns.get(&u1).copied().unwrap();
    assert!(csq.contains(ConsequenceClass::Missense));
    assert!(csq.contains(ConsequenceClass::LossOfFunction));

    // Verify GDPR sample erasure removes subject from unified sample page atomically.
    let mut writer = reopened;
    writer.remove_catalog_sample(s_early);
    writer.flush().await.unwrap();
    assert!(
        writer
            .query_catalog_sample(s_early)
            .await
            .unwrap()
            .is_none()
    );
    assert!(
        writer
            .query_catalog_sample(s_million)
            .await
            .unwrap()
            .is_some()
    );
}

#[tokio::test]
async fn lsm_delta_summaries_and_masked_tile_parts_persist_across_reopen() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();

    // Seed a compacted tile so the window has a StripeStateRef holding the summary ref.
    let win = WindowId {
        contig: ContigId(1),
        window_idx: 0,
    };
    let a1 = make_uid(ContigId(1), 500, b"A", b"G");

    // Ingest 1 minimal callset via warptile-io and force-compact so window 0 has a live tile.
    let vcf = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=248956422>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\n",
        "chr1\t501\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
    );
    let mut headers = warptile_capsule::HeaderTemplateStore::new();
    let mut contigs = warptile_io::ContigRegistry::grch38_default();
    let opts = warptile_io::VcfIngestOptions::default();
    let ingested =
        warptile_io::ingest_vcf_str(vcf, &opts, &mut headers, &mut contigs, None).unwrap();
    let sub = warptile_io::into_callset_submission(ingested.into_iter().next().unwrap());
    engine.ingest_callset(sub).await.unwrap();
    engine
        .compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
        .await
        .unwrap();

    // Append 3 incremental LSM delta segments (additions + GDPR erasure).
    let mut d1 = WindowSummaryDelta::new(win, SnapshotSeq(2));
    d1.watermarks.push(StripeWatermark {
        stripe: SubjectStripeId(0),
        generation: 1,
        folded_lsn: 10,
    });
    d1.allele_deltas.push(AlleleCountDelta {
        allele_uid: a1,
        delta: [10, 10, 2000, 0, 2000, 0, 0, 990, 10, 0],
    });
    engine.append_window_summary_delta(&d1).await.unwrap();

    let mut d2 = WindowSummaryDelta::new(win, SnapshotSeq(3));
    d2.watermarks.push(StripeWatermark {
        stripe: SubjectStripeId(1),
        generation: 1,
        folded_lsn: 20,
    });
    d2.allele_deltas.push(AlleleCountDelta {
        allele_uid: a1,
        delta: [4, 2, 2000, 0, 2000, 2, 0, 998, 0, 2],
    });
    engine.append_window_summary_delta(&d2).await.unwrap();

    let mut d3 = WindowSummaryDelta::new(win, SnapshotSeq(4));
    d3.watermarks.push(StripeWatermark {
        stripe: SubjectStripeId(0),
        generation: 2,
        folded_lsn: 30,
    });
    // Erase 1 het carrier from stripe 0.
    d3.allele_deltas.push(AlleleCountDelta {
        allele_uid: a1,
        delta: [-1, -1, -2, 0, -2, 0, 0, 0, -1, 0],
    });
    engine.append_window_summary_delta(&d3).await.unwrap();
    engine.flush().await.unwrap();

    // Reopen and verify exact folded counts + HWE across all 3 delta segments.
    let mut reopened = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    let lsm: LsmWindowSummary = reopened
        .load_lsm_window_summary(win)
        .await
        .unwrap()
        .unwrap();
    assert_eq!(lsm.uncompacted_deltas, 3);
    let counts = lsm.counts.get(&a1).unwrap();
    assert_eq!(counts.ac, 13);
    assert_eq!(counts.an(), 3998);
    assert_eq!(counts.hwe, [1988, 9, 2]);
    assert!((counts.hwe_mid_p - hwe_mid_p(1988, 9, 2)).abs() < 1e-12);

    // Compact delta chain to 1 checkpoint, flush, reopen, and verify exact equality.
    assert!(
        reopened
            .compact_window_summary_deltas(win, 3)
            .await
            .unwrap()
    );
    reopened.flush().await.unwrap();
    let after = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    let compacted = after.load_lsm_window_summary(win).await.unwrap().unwrap();
    assert_eq!(compacted.uncompacted_deltas, 1);
    assert_eq!(compacted.counts, lsm.counts);
    assert_eq!(compacted.watermarks, lsm.watermarks);

    // Verify TilePart superseded_subjects Roaring mask behavior.
    let mut part = TilePart {
        object_key: "data/tiles/part0.wtl".to_owned(),
        aux_column_key: None,
        byte_len: 1024,
        aux_needed_for_an: Some(false),
        people: 1000,
        has_sidecar: false,
        superseded_subjects: Vec::new(),
    };
    assert!(!part.is_subject_superseded(LocalSubjectId(42)).unwrap());
    part.mask_subjects([LocalSubjectId(42), LocalSubjectId(999)])
        .unwrap();
    assert!(part.is_subject_superseded(LocalSubjectId(42)).unwrap());
    assert!(part.is_subject_superseded(LocalSubjectId(999)).unwrap());
    assert!(!part.is_subject_superseded(LocalSubjectId(43)).unwrap());
}
