//! Integration tests for unified `.wtl` Super-Tile cold storage, lazy `SuperTileView` LRU caching,
//! single-framed `.wtl.col` `DetachedColumn`s, graph-snarl `.wtl.ann` `AlleleAnnotationTable`s,
//! hierarchical KV partitions (`cs/`, `subj/`, `pack/`, `tile/`, `vec/`, `ann/`), and single-CAS
//! batched multi-stripe compaction.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::too_many_lines
)]

use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use tempfile::TempDir;
use warptile_capsule::GRAPH_CONTIG;
use warptile_catalog::{
    CallsetSubmission, CatalogKvStore, CompactionOptions, ConsequenceClass, ConsequenceSet,
    EngineConfig, LocusQuery, ModalityQcState, WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, AssayScope, CallsetId, CapsuleVariantRecord, ContigId,
    CoordSystemDigest, FieldId, GenotypeCall, GlobalSubjectId, LocalSubjectId, LocusAnchor,
    LogMicroVaf, ModalitySlot, OrientedNodeStep, PartitionKind, PhaseInfo, SexKaryotype,
    SnapshotSeq, SpanningDeletionInterval, SubjectStripeId, SubthresholdWitness, SuperTileId,
    VariantClass, WindowId,
};
use warptile_stripe::{
    AlleleAnnotationTable, ColumnValue, DetachedColumn, DetachedColumnKind, SuperTile,
    SuperTileView, cell_offset,
};

const CHR1: ContigId = ContigId(1);

fn subj(stripe: u32, local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local))
}

fn snv_uid(c: ContigId, pos: u32, alt: &[u8]) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig: c,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-mvcc"),
        &anchor,
        &payload,
    )
}

fn snv_rec(
    c: ContigId,
    pos: u32,
    alt: &[u8],
    gt: GenotypeCall,
    part: PartitionKind,
) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig: c,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: alt.to_vec(),
    };
    CapsuleVariantRecord {
        allele_uid: snv_uid(c, pos, alt),
        anchor,
        payload,
        flags: AlleleFlags::IS_SNV,
        partition: part,
        gt,
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq: 42,
        dp: 30,
        alt_depth: None,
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

#[tokio::test]
async fn wtl_supertile_lazy_lru_single_framed_col_graph_snarl_ann_and_witness_gating() {
    let dir = TempDir::new().unwrap();
    let cfg = EngineConfig {
        tile_cache_capacity: 2,
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::open_local(dir.path(), cfg.clone())
        .await
        .unwrap();

    // Three windows (0, 1, 2) so querying all 3 exercises bounded LRU eviction at capacity = 2.
    let (p0, p1, p2) = (65_530_u32, 65_540_u32, 131_080_u32);
    let (w0, _) = WindowId::from_linear_pos(CHR1, p0);
    let (w1, _) = WindowId::from_linear_pos(CHR1, p1);
    let (w2, _) = WindowId::from_linear_pos(CHR1, p2);
    assert_ne!(w1, w2);

    let mut sub = CallsetSubmission::new(
        CallsetId(1),
        subj(0, 7),
        ModalitySlot::HiFiWgs,
        PartitionKind::GermlineDiploid,
    );
    sub.capsule_bytes = b"wtl-cap-1".to_vec();
    for pos in [p0, p1, p2] {
        sub.records.push(snv_rec(
            CHR1,
            pos,
            b"C",
            GenotypeCall::diploid(Some(0), Some(1), true),
            PartitionKind::GermlineDiploid,
        ));
    }
    let del_anchor = LocusAnchor::Linear {
        contig: CHR1,
        pos_0based: 65_529,
        ref_len: 16,
    };
    let del_payload = AllelePayload::LinearAlt {
        ref_bases: b"ACGTACGTACGTACGT".to_vec(),
        alt_bases: b"A".to_vec(),
    };
    let del_uid = AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-mvcc"),
        &del_anchor,
        &del_payload,
    );
    sub.spanning_deletions.push(SpanningDeletionInterval {
        contig: CHR1,
        start_0based: 65_530,
        end_0based_excl: 65_545,
        is_hom: false,
        origin_allele: del_uid,
        called_ploidy: None,
    });
    let wit_uid = snv_uid(CHR1, p0, b"G");
    sub.witnesses.push(SubthresholdWitness {
        allele_uid: wit_uid,
        contig: CHR1,
        pos_0based: p0,
        ad_alt: 3,
        dp: 60,
        vaf_bps: 500,
    });
    eng.ingest_callset(sub).await.unwrap();

    // Somatic companion callset so `.wtl` also carries a real `WSOM` SomaticPlane.
    let mut som = CallsetSubmission::new(
        CallsetId(2),
        subj(0, 9),
        ModalitySlot::HiFiWgs,
        PartitionKind::SomaticDisjoint,
    );
    let mut srec = snv_rec(
        CHR1,
        p0,
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), false),
        PartitionKind::SomaticDisjoint,
    );
    srec.somatic_vaf = Some(LogMicroVaf::from_fraction(0.03));
    som.records.push(srec);
    eng.ingest_callset(som).await.unwrap();

    eng.compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
        .await
        .unwrap()
        .unwrap();

    // Single-framed `.wtl.col` DetachedColumn: swap an already-encoded DetachedColumn and verify
    // `warptile_stripe::DetachedColumn::decode` succeeds directly on the raw object-store bytes!
    let tile0 = SuperTileId::from_window_and_stripe(w0, SubjectStripeId(0));
    let gq_cell = cell_offset(0, LocalSubjectId(7)).unwrap();
    let typed_col = DetachedColumn::from_cells(
        FieldId::GQ,
        DetachedColumnKind::Gq,
        1,
        w0,
        SubjectStripeId(0),
        &[(gq_cell, ColumnValue::U8(42))],
    )
    .unwrap();
    let encoded_col = typed_col.encode().unwrap();
    let col_ref = eng
        .swap_detached_column(tile0, FieldId::GQ, "GQ", &encoded_col)
        .await
        .unwrap();

    // Annotate BOTH a linear allele AND a pangenome GraphSnarl allele into `.wtl.ann`!
    let lin_uid = snv_uid(CHR1, p0, b"C");
    let snarl_anchor = LocusAnchor::GraphSnarl {
        start_node_id: 1_024,
        start_orient_rev: false,
        end_node_id: 1_028,
        end_orient_rev: false,
    };
    let snarl_payload = AllelePayload::GraphWalk {
        steps: vec![OrientedNodeStep {
            node_id: 1_025,
            reverse: false,
        }],
    };
    let snarl_uid = AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-mvcc"),
        &snarl_anchor,
        &snarl_payload,
    );
    let lof = ConsequenceSet::of(&[ConsequenceClass::LossOfFunction]);
    eng.set_allele_consequence(lin_uid, lof).unwrap();
    eng.set_allele_consequence(snarl_uid, lof).unwrap();
    eng.set_allele_consequence_in_window(w0, snarl_uid, lof);
    eng.flush().await.unwrap();
    drop(eng);

    // Reopen with LRU capacity = 2: ZERO `.wtl` objects may be eagerly downloaded during open!
    let mut re = WarptileEngine::open_local(dir.path(), cfg).await.unwrap();
    assert_eq!(re.cached_tile_count(), 0);
    assert_eq!(re.cold_tile_fetches(), 0);

    // Verify raw on-disk `.wtl`, `.wtl.col`, and `.wtl.ann` objects with `warptile_stripe` decoders.
    let w1_ref = re
        .super_tile(SuperTileId::from_window_and_stripe(w1, SubjectStripeId(0)))
        .unwrap()
        .stripes[&0]
        .clone();
    let raw_wtl = re
        .object_store()
        .get(&Path::from(w1_ref.object_key.as_str()))
        .await
        .unwrap()
        .bytes()
        .await
        .unwrap();
    let decoded_tile = SuperTile::decode_wire(&raw_wtl).unwrap();
    assert_eq!(decoded_tile.boundary().len(), 1);
    let zero_copy_view = SuperTileView::open(raw_wtl).unwrap();
    assert_eq!(zero_copy_view.section_count(), 1);

    let raw_col = re
        .object_store()
        .get(&Path::from(col_ref.object_key.as_str()))
        .await
        .unwrap()
        .bytes()
        .await
        .unwrap();
    let decoded_col = DetachedColumn::decode(&raw_col).unwrap();
    assert_eq!(decoded_col.get(gq_cell), Some(ColumnValue::U8(42)));
    assert_eq!(
        re.decode_detached_column(tile0, FieldId::GQ)
            .await
            .unwrap()
            .get(gq_cell),
        Some(ColumnValue::U8(42))
    );

    let ann_ref = re.partitions().annotations.get(&w0).unwrap();
    let raw_ann = re
        .object_store()
        .get(&Path::from(ann_ref.object_key.as_str()))
        .await
        .unwrap()
        .bytes()
        .await
        .unwrap();
    let decoded_ann = AlleleAnnotationTable::decode(&raw_ann).unwrap();
    assert_eq!(decoded_ann.len(), 2);

    // GraphSnarl alleles are preserved in `query_alleles_by_consequence` on both GRAPH_CONTIG and w0!
    let graph_hits = re
        .query_alleles_by_consequence(GRAPH_CONTIG, 0, 10_000, ConsequenceClass::LossOfFunction)
        .unwrap();
    assert_eq!(graph_hits, vec![snarl_uid]);
    let chr1_hits = re
        .query_alleles_by_consequence(CHR1, 65_000, 66_000, ConsequenceClass::LossOfFunction)
        .unwrap();
    assert!(chr1_hits.contains(&lin_uid) && chr1_hits.contains(&snarl_uid));

    // Querying 3 distinct windows lazily populates and evicts from the capacity-2 LRU cache!
    for pos in [p0, p1, p2] {
        let q = LocusQuery::at(CHR1, pos, VariantClass::Snv).with_allele(snv_uid(CHR1, pos, b"C"));
        let carriers = re.query_carriers(&q).unwrap();
        assert_eq!((carriers.len(), carriers[0].gq), (1, 42));
    }
    assert_eq!(re.cached_tile_count(), 2);
    assert_eq!(re.cold_tile_fetches(), 3);

    // Witness gating: `query_subthreshold_witnesses` respects `AssayScope` and `site_passes`.
    assert_eq!(
        re.query_subthreshold_witnesses(CHR1, p0, Some(wit_uid))
            .unwrap()
            .len(),
        1
    );
    re.set_assay_scope(ModalitySlot::HiFiWgs, AssayScope::Empty);
    assert_eq!(
        re.query_subthreshold_witnesses(CHR1, p0, Some(wit_uid))
            .unwrap()
            .len(),
        0
    );
    re.set_assay_scope(ModalitySlot::HiFiWgs, AssayScope::FullGenome);
    let mut bad_qc = ModalityQcState::default();
    bad_qc.site_fail.insert(p0);
    re.set_modality_site_qc(w0, ModalitySlot::HiFiWgs, bad_qc);
    assert_eq!(
        re.query_subthreshold_witnesses(CHR1, p0, Some(wit_uid))
            .unwrap()
            .len(),
        0
    );
}

#[tokio::test]
async fn partitioned_kv_manifest_compact_root_and_single_cas_batched_compaction() {
    let dir = TempDir::new().unwrap();
    let mut eng = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    let pos = 4_096_u32;
    let allele = snv_uid(CHR1, pos, b"G");

    // Populate 3 stripes (20 subjects each in s0 and s1 so 1 shred = 5% >= 5%, 5 subjects in s2).
    let mut cid = 1_u64;
    for (stripe, count) in [(0_u32, 20_u16), (1, 20), (2, 5)] {
        for local in 0..count {
            let s = subj(stripe, local);
            eng.register_subject_karyotype(s, SexKaryotype::XX).unwrap();
            let mut sub = CallsetSubmission::new(
                CallsetId(cid),
                s,
                ModalitySlot::HiFiWgs,
                PartitionKind::GermlineDiploid,
            );
            sub.header_template_sha256 = Some([0xCD; 32]);
            sub.capsule_bytes = format!("cap-{cid}").into_bytes();
            sub.records.push(snv_rec(
                CHR1,
                pos,
                b"G",
                GenotypeCall::diploid(Some(0), Some(1), false),
                PartitionKind::GermlineDiploid,
            ));
            eng.ingest_callset(sub).await.unwrap();
            cid += 1;
        }
    }
    eng.set_allele_consequence(allele, ConsequenceSet::of(&[ConsequenceClass::Missense]))
        .unwrap();
    for s in [SubjectStripeId(0), SubjectStripeId(1), SubjectStripeId(2)] {
        eng.compact_stripe(s, CompactionOptions { force: true })
            .await
            .unwrap();
    }

    // Verify all 6 hierarchical KV partitions exist and prefix listing is cleanly isolated!
    let kv = eng.manifest_manager().kv();
    for prefix in ["cs/", "subj/", "pack/", "tile/", "vec/", "ann/"] {
        let listed = kv.list_prefix(prefix).await.unwrap();
        assert!(!listed.is_empty(), "expected KV keys under {prefix}");
        assert!(listed.iter().all(|k| k.starts_with(prefix)));
    }
    let root_bytes = eng.current_snapshot().encode().unwrap();
    assert!(
        root_bytes.len() < 4_096,
        "root CAS manifest must stay compact, got {} bytes",
        root_bytes.len()
    );
    assert_eq!(
        eng.callsets_for_subject(subj(0, 0)).as_slice(),
        [CallsetId(1)]
    );

    // Tombstone 1/20 = 5% in BOTH s0 and s1; compact_eligible_stripes must commit BOTH in ONE CAS!
    assert!(eng.shred_subject(subj(0, 0)).unwrap());
    assert!(eng.shred_subject(subj(1, 0)).unwrap());
    let seq_before = eng.current_snapshot().seq;
    let compacted = eng.compact_eligible_stripes().await.unwrap();
    assert_eq!(compacted.len(), 2);
    assert_eq!(
        eng.current_snapshot().seq,
        SnapshotSeq(seq_before.0 + 1),
        "multi-stripe compaction must batch into a single CAS manifest commit"
    );
    assert_eq!(eng.stripe_generation(SubjectStripeId(0)), 2);
    assert_eq!(eng.stripe_generation(SubjectStripeId(1)), 2);
    assert_eq!(eng.stripe_generation(SubjectStripeId(2)), 1);
}

#[tokio::test]
async fn memwal_durable_segment_recovery_and_snapshot_isolation() {
    use std::sync::Arc;
    use warptile_catalog::{ShardedMemWal, WalRecord, WalShardKey};

    let dir = TempDir::new().unwrap();
    let fs = object_store::local::LocalFileSystem::new_with_prefix(dir.path()).unwrap();
    let store: Arc<dyn object_store::ObjectStore> = Arc::new(fs);
    let win = WindowId {
        contig: CHR1,
        window_idx: 0,
    };
    let (s0, s1) = (SubjectStripeId(0), SubjectStripeId(1));

    let mut wal = ShardedMemWal::new(1);
    let l1 = wal.append(
        WalShardKey {
            window: win,
            stripe: s0,
        },
        WalRecord::TombstoneSubject {
            subject: subj(0, 5),
            shredded: false,
        },
    );
    let l2 = wal.append(
        WalShardKey {
            window: win,
            stripe: s1,
        },
        WalRecord::TombstoneSubject {
            subject: subj(1, 9),
            shredded: true,
        },
    );
    assert_eq!((l1, l2), (1, 2));
    assert_eq!(wal.view_at(l1).entries(win, s0).count(), 1);
    assert_eq!(wal.view_at(l1).entries(win, s1).count(), 0);

    let seg = wal
        .persist_pending(&store, "data", 0)
        .await
        .unwrap()
        .unwrap();
    assert_eq!(wal.pending().len(), 0);

    let rec_wal = ShardedMemWal::recover(&store, &[seg], |e| e.shard.stripe == s0)
        .await
        .unwrap();
    assert_eq!(rec_wal.view().entries(win, s0).count(), 0);
    assert_eq!(rec_wal.view().entries(win, s1).count(), 1);
    assert_eq!(rec_wal.last_lsn(), 2);
}
