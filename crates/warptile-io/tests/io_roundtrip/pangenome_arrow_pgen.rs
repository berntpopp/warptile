//! Integration tests for `rGFA`/`GAF` VRS digests (zero node-splitting), Apache Arrow v60
//! `RecordBatch` consequence pushdown, and PLINK 2 `.pgen` sparse `difflist` verification.

use std::collections::BTreeMap;

use arrow_array::{Array as _, StringArray, UInt8Array, UInt64Array};
use warptile_capsule::{CapsuleMode, WarpCapsuleData};
use warptile_catalog::{EngineConfig, LocusQuery, WarptileEngine};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallsetId, CapsuleVariantRecord, CoordSystemDigest,
    FieldId, GenotypeCall, GlobalSubjectId, LocusAnchor, ModalitySlot, PartitionKind, PhaseInfo,
    SexKaryotype, VariantClass, WindowId, sha512t24u,
};
use warptile_io::{
    ArrowProjectionConfig, CohortVariantSite, ContigRegistry, FIELD_AC, FIELD_AN_NON_STAR,
    FIELD_CONSEQUENCE, FIELD_STAR_AC, PGEN_MAGIC, PGEN_MODE_VARIABLE, PgenGenotype, PgenSample,
    PgenSiteMeta, PgenVariantRecord, RgfaGraph, decode_pgen_variant_dosages,
    decode_pgen_variant_sparse, ingest_gaf_walks, parse_pgen_header,
    project_capsule_to_record_batch, project_locus_results_to_record_batch, record_batch_to_json,
    write_pgen, write_plink2_fileset,
};
use warptile_stripe::{AlleleAnnotationTable, ConsequenceClass};

#[test]
fn rgfa_snarl_walk_and_novel_gaf_vrs_digest_zero_node_splitting() {
    let rgfa_text = "\
S\ts1\tACGTA\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\ts2\tGGGGG\tSN:Z:chr1\tSO:i:5\tSR:i:0
S\ts3\tTTTTT\tSN:Z:alt1\tSO:i:0\tSR:i:1
S\ts4\tCCCCC\tSN:Z:chr1\tSO:i:10\tSR:i:0
L\ts1\t+\ts2\t+\t0M
L\ts2\t+\ts4\t+\t0M
L\ts1\t+\ts3\t+\t0M
L\ts3\t+\ts4\t+\t0M
W\tHG002\t1\tchr1\t0\t15\t>s1>s3>s4
P\tref_path\ts1+,s2+,s4+\t0M,0M
";
    let graph = RgfaGraph::parse_str(rgfa_text, "hprc-v1.1").unwrap();
    let initial_nodes = graph.node_count();
    assert_eq!(initial_nodes, 4);

    // Verify snarl bubble s1 -> s4 detected with internal node s3.
    let snarls = graph.detect_snarls();
    assert_eq!(snarls.len(), 1);
    assert_eq!(
        snarls[0].anchor,
        LocusAnchor::GraphSnarl {
            start_node_id: 1,
            start_orient_rev: false,
            end_node_id: 4,
            end_orient_rev: false,
        }
    );
    assert_eq!(snarls[0].internal_nodes, vec![3]);

    // Verify W walk produces an AllelePayload::GraphWalk record.
    let walk_records = graph.walks_to_records();
    assert_eq!(walk_records.len(), 1);
    assert!(walk_records[0].flags.contains(AlleleFlags::IS_GRAPH_WALK));
    assert!(matches!(
        walk_records[0].payload,
        AllelePayload::GraphWalk { ref steps } if steps.len() == 3 && steps[1].node_id == 3
    ));

    // Ingest GAF alignment with a 60-bp novel de novo insertion + explicit NV:Z: tag against &graph.
    let novel_60bp = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    assert_eq!(novel_60bp.len(), 60);
    let mut query_seq = Vec::new();
    query_seq.extend_from_slice(b"ACGTA");
    query_seq.extend_from_slice(novel_60bp);
    query_seq.extend_from_slice(b"TTTTT");
    let mut query_seqs = BTreeMap::new();
    query_seqs.insert("asm_ctg1".to_owned(), query_seq);

    let gaf_line = "asm_ctg1\t70\t0\t70\t+\t>s1>s3>s4\t15\t0\t15\t10\t70\t60\tcg:Z:5=60I5=\n";
    let gaf_records = ingest_gaf_walks(&graph, gaf_line, &query_seqs).unwrap();

    // ZERO node-splitting: immutable &RgfaGraph still has exactly 4 nodes!
    assert_eq!(graph.node_count(), initial_nodes);
    assert_eq!(gaf_records.len(), 2);

    let novel_rec = gaf_records
        .iter()
        .find(|r| r.flags.contains(AlleleFlags::IS_NOVEL_SEQ))
        .unwrap();
    assert!(novel_rec.flags.contains(AlleleFlags::IS_SV));
    let expected_vrs = sha512t24u(novel_60bp);
    match &novel_rec.payload {
        AllelePayload::NovelAssemblySeq {
            seq_vrs_digest,
            length_bp,
            inline_preview,
        } => {
            assert_eq!(*seq_vrs_digest, expected_vrs);
            assert_eq!(*length_bp, 60);
            assert_eq!(inline_preview.len(), 32);
        }
        other => panic!("expected NovelAssemblySeq, got {other:?}"),
    }
    // Re-computing AlleleUid deterministically matches stored digest.
    assert_eq!(
        novel_rec.allele_uid,
        AlleleUid::compute(graph.coord_system, &novel_rec.anchor, &novel_rec.payload)
    );
}

#[tokio::test]
async fn arrow_record_batch_projection_and_consequence_pushdown() {
    let coord = CoordSystemDigest::from_descriptor("GRCh38");
    let contigs = ContigRegistry::grch38_default();
    let chr1 = contigs.id_of("chr1").unwrap();
    let (win, _) = WindowId::from_linear_pos(chr1, 100);

    let make_rec = |pos: u32, alt: &[u8], gq: u8, dp: u32| -> CapsuleVariantRecord {
        let anchor = LocusAnchor::Linear {
            contig: chr1,
            pos_0based: pos,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: alt.to_vec(),
        };
        let uid = AlleleUid::compute(coord, &anchor, &payload);
        CapsuleVariantRecord {
            allele_uid: uid,
            anchor,
            payload,
            flags: AlleleFlags::IS_SNV,
            partition: PartitionKind::GermlineDiploid,
            gt: GenotypeCall::diploid(Some(0), Some(1), false),
            phase: PhaseInfo::default(),
            filter: vec!["PASS".to_owned()],
            gq,
            dp,
            alt_depth: Some(dp / 2),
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
    };

    let r_missense = make_rec(100, b"G", 80, 40);
    let r_lof = make_rec(200, b"T", 90, 50);
    let r_syn = make_rec(300, b"C", 70, 30);

    let mut ann = AlleleAnnotationTable::new(win);
    ann.insert_allele(r_missense.allele_uid, &[ConsequenceClass::Missense])
        .unwrap();
    ann.insert_allele(r_lof.allele_uid, &[ConsequenceClass::LossOfFunction])
        .unwrap();
    ann.insert_allele(r_syn.allele_uid, &[ConsequenceClass::Synonymous])
        .unwrap();

    let mut capsule = WarpCapsuleData::new(
        CallsetId(1),
        GlobalSubjectId(7),
        ModalitySlot::HiFiWgs,
        CapsuleMode::LosslessClinical,
    );
    capsule.records = vec![r_missense.clone(), r_lof.clone(), r_syn.clone()];

    // Project by FieldIds with Roaring bitmap consequence pushdown (Missense OR LossOfFunction).
    let config = ArrowProjectionConfig::from_field_ids(&[
        FieldId::GT,
        FieldId::GQ,
        FieldId::DP,
        FIELD_CONSEQUENCE,
    ])
    .with_consequences(vec![
        ConsequenceClass::Missense,
        ConsequenceClass::LossOfFunction,
    ]);

    let batch = project_capsule_to_record_batch(&capsule, &contigs, Some(&ann), &config).unwrap();
    // Synonymous row pushed down and excluded!
    assert_eq!(batch.num_rows(), 2);
    let schema = batch.schema();
    let names: Vec<&str> = schema.fields().iter().map(|f| f.name().as_str()).collect();
    assert_eq!(
        names,
        vec![
            "contig",
            "pos_0based",
            "allele_uid",
            "dosage",
            "gt",
            "gq",
            "dp",
            "consequence"
        ]
    );
    let gqs = batch
        .column_by_name("gq")
        .unwrap()
        .as_any()
        .downcast_ref::<UInt8Array>()
        .unwrap();
    assert_eq!(gqs.value(0), 80);
    assert_eq!(gqs.value(1), 90);
    let cons_col = batch
        .column_by_name("consequence")
        .unwrap()
        .as_any()
        .downcast_ref::<StringArray>()
        .unwrap();
    assert_eq!(cons_col.value(0), "missense");
    assert_eq!(cons_col.value(1), "loss_of_function");

    // Also test cohort locus results projection & JSON conversion.
    let engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    let site_m = CohortVariantSite {
        contig: chr1,
        pos_0based: 100,
        ref_bases: b"A".to_vec(),
        alt_bases: b"G".to_vec(),
        allele_uid: r_missense.allele_uid,
        variant_class: VariantClass::Snv,
        record_id: None,
        svlen: None,
    };
    let site_s = CohortVariantSite {
        contig: chr1,
        pos_0based: 300,
        ref_bases: b"A".to_vec(),
        alt_bases: b"C".to_vec(),
        allele_uid: r_syn.allele_uid,
        variant_class: VariantClass::Snv,
        record_id: None,
        svlen: None,
    };
    let q_m = engine
        .query_locus_an(
            &LocusQuery::at(chr1, 100, VariantClass::Snv).with_allele(site_m.allele_uid),
        )
        .unwrap();
    let q_s = engine
        .query_locus_an(
            &LocusQuery::at(chr1, 300, VariantClass::Snv).with_allele(site_s.allele_uid),
        )
        .unwrap();
    let cohort_cfg = ArrowProjectionConfig::from_field_ids(&[
        FIELD_AC,
        FIELD_AN_NON_STAR,
        FIELD_STAR_AC,
        FIELD_CONSEQUENCE,
    ])
    .with_consequences(vec![ConsequenceClass::Missense]);
    let cohort_batch = project_locus_results_to_record_batch(
        &[(site_m, q_m), (site_s, q_s)],
        &contigs,
        Some(&ann),
        &cohort_cfg,
    )
    .unwrap();
    assert_eq!(cohort_batch.num_rows(), 1);
    let ac_col = cohort_batch
        .column_by_name("ac")
        .unwrap()
        .as_any()
        .downcast_ref::<UInt64Array>()
        .unwrap();
    assert_eq!(ac_col.value(0), 0);

    let json_val = record_batch_to_json(&batch).unwrap();
    assert_eq!(json_val.as_array().unwrap().len(), 2);
}

#[test]
fn plink2_pgen_sparse_difflist_header_offsets_and_exact_dosages() {
    // 1. Multi-group difflist (> 64 exceptions across 200 samples) + hom-alt-majority + monomorphic.
    let sample_ct: u32 = 200;
    let het_many: Vec<u32> = (0..50).map(|i| i * 3 + 1).collect(); // 50 hets
    let hom_many: Vec<u32> = (0..25).map(|i| i * 7 + 2).collect(); // 25 hom-alts
    let miss_many: Vec<u32> = vec![0, 199]; // 2 missing (total 77 exceptions -> 2 difflist groups!)

    let v0 = PgenVariantRecord::new(
        PgenSiteMeta::new("chr1", 101, "rs1", "A", "G"),
        het_many.clone(),
        hom_many.clone(),
        miss_many.clone(),
    );
    let v1 = PgenVariantRecord::hom_alt_majority(
        PgenSiteMeta::new("chr1", 202, "rs2", "C", "T"),
        vec![5, 50],
        vec![10],
        vec![150],
    );
    let v2 = PgenVariantRecord::new(
        PgenSiteMeta::new("chr1", 303, "rs3", "G", "A"),
        Vec::new(),
        Vec::new(),
        Vec::new(),
    );

    let mut pgen_bytes = Vec::new();
    write_pgen(
        &mut pgen_bytes,
        sample_ct,
        &[v0.clone(), v1.clone(), v2.clone()],
    )
    .unwrap();

    // Verify exact magic, mode 0x10, header fields, variant record types, and offsets.
    assert_eq!(&pgen_bytes[0..2], &PGEN_MAGIC);
    assert_eq!(pgen_bytes[2], PGEN_MODE_VARIABLE);
    let hdr = parse_pgen_header(&pgen_bytes).unwrap();
    assert_eq!(hdr.variant_ct, 3);
    assert_eq!(hdr.sample_ct, sample_ct);
    assert_eq!(hdr.variant_types, vec![0, 6, 4]);
    assert_eq!(hdr.block_offsets.len(), 1);
    assert_eq!(hdr.variant_offsets[0], hdr.block_offsets[0]);
    assert_eq!(
        hdr.variant_offsets[1],
        hdr.variant_offsets[0] + u64::from(hdr.variant_lengths[0])
    );
    assert_eq!(
        hdr.variant_offsets[2],
        hdr.variant_offsets[1] + u64::from(hdr.variant_lengths[1])
    );
    // Monomorphic hom-ref record is literally 1 byte (0x00).
    assert_eq!(hdr.variant_lengths[2], 1);

    // Verify EVERY sample's exact decoded dosage on v0, v1, v2.
    let d0 = decode_pgen_variant_dosages(&pgen_bytes, &hdr, 0).unwrap();
    assert_eq!(d0.len(), 200);
    for idx in 0..200_u32 {
        let expected = if miss_many.contains(&idx) {
            None
        } else if hom_many.contains(&idx) {
            Some(2)
        } else if het_many.contains(&idx) {
            Some(1)
        } else {
            Some(0)
        };
        assert_eq!(d0[idx as usize], expected, "v0 mismatch at sample {idx}");
    }

    let d1 = decode_pgen_variant_dosages(&pgen_bytes, &hdr, 1).unwrap();
    for idx in 0..200_u32 {
        let expected = match idx {
            5 | 50 => Some(0),
            10 => Some(1),
            150 => None,
            _ => Some(2),
        };
        assert_eq!(d1[idx as usize], expected, "v1 mismatch at sample {idx}");
    }

    let d2 = decode_pgen_variant_dosages(&pgen_bytes, &hdr, 2).unwrap();
    assert!(d2.iter().all(|&d| d == Some(0)));

    // 2. Sparse N = 100_000 test: zero dense N x M materialization!
    let huge_n: u32 = 100_000;
    let sparse_var = PgenVariantRecord::new(
        PgenSiteMeta::new("chr1", 500, "rs_rare", "A", "T"),
        vec![7, 65_537],
        vec![99_999],
        vec![12_345],
    );
    let mut sparse_bytes = Vec::new();
    write_pgen(&mut sparse_bytes, huge_n, &[sparse_var]).unwrap();
    // Dense 2-bit for 100,000 samples would be 25,000 bytes; sparse difflist is < 64 bytes!
    assert!(
        sparse_bytes.len() < 64,
        "expected tiny sparse PGEN (< 64 B), got {} B",
        sparse_bytes.len()
    );
    let sparse_hdr = parse_pgen_header(&sparse_bytes).unwrap();
    let (maj, excs) = decode_pgen_variant_sparse(&sparse_bytes, &sparse_hdr, 0).unwrap();
    assert_eq!(maj, PgenGenotype::HomRef);
    assert_eq!(
        excs,
        vec![
            (7, PgenGenotype::Het),
            (12_345, PgenGenotype::Missing),
            (65_537, PgenGenotype::Het),
            (99_999, PgenGenotype::HomAlt),
        ]
    );

    // 3. Companion fileset (.pgen, .pvar, .psam) write check.
    let dir = tempfile::tempdir().unwrap();
    let prefix = dir.path().join("cohort");
    let samples = vec![
        PgenSample::new("S1", SexKaryotype::XY),
        PgenSample::new("S2", SexKaryotype::XX),
        PgenSample::new("S3", SexKaryotype::Unknown),
    ];
    let v_small = PgenVariantRecord::new(
        PgenSiteMeta::new("chr1", 101, "rs1", "A", "G"),
        vec![0],
        vec![1],
        vec![2],
    );
    write_plink2_fileset(&prefix, &samples, &[v_small]).unwrap();
    let pvar_text = std::fs::read_to_string(dir.path().join("cohort.pvar")).unwrap();
    let psam_text = std::fs::read_to_string(dir.path().join("cohort.psam")).unwrap();
    assert!(pvar_text.contains("#CHROM\tPOS\tID\tREF\tALT\nchr1\t101\trs1\tA\tG\n"));
    assert!(psam_text.contains("#IID\tSEX\nS1\t1\nS2\t2\nS3\tNA\n"));
}

#[test]
fn rgfa_deletion_bubble_and_reverse_gaf_walk() {
    let rgfa_text = "\
S\ts1\tAAAAA\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\ts2\tCCCCC\tSN:Z:chr1\tSO:i:5\tSR:i:0
S\ts3\tGGGGG\tSN:Z:chr1\tSO:i:10\tSR:i:0
L\ts1\t+\ts2\t+\t0M
L\ts2\t+\ts3\t+\t0M
L\ts1\t+\ts3\t+\t0M
";
    let graph = RgfaGraph::parse_str(rgfa_text, "del-bubble").unwrap();
    let snarls = graph.detect_snarls();
    assert_eq!(snarls.len(), 1);
    assert_eq!(
        snarls[0].anchor,
        LocusAnchor::GraphSnarl {
            start_node_id: 1,
            start_orient_rev: false,
            end_node_id: 3,
            end_orient_rev: false,
        }
    );

    let gaf = "rev_read\t10\t0\t10\t-\t<s3<s1\t10\t0\t10\t10\t10\t60\tNV:Z:TTTTGGGG\n";
    let recs = ingest_gaf_walks(&graph, gaf, &BTreeMap::new()).unwrap();
    assert_eq!(graph.node_count(), 3);
    assert_eq!(recs.len(), 2);
    assert!(matches!(
        recs[0].anchor,
        LocusAnchor::GraphSnarl {
            start_node_id: 3,
            start_orient_rev: true,
            end_node_id: 1,
            end_orient_rev: true,
        }
    ));
}

#[tokio::test]
async fn arrow_carriers_projection_and_and_consequence_pushdown() {
    use warptile_catalog::CarrierCall;
    use warptile_io::project_carriers_to_record_batch;

    let contigs = ContigRegistry::grch38_default();
    let chr1 = contigs.id_of("chr1").unwrap();
    let (win, _) = WindowId::from_linear_pos(chr1, 50);
    let anchor = LocusAnchor::Linear {
        contig: chr1,
        pos_0based: 50,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"C".to_vec(),
        alt_bases: b"T".to_vec(),
    };
    let uid = AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38"),
        &anchor,
        &payload,
    );
    let mut ann = AlleleAnnotationTable::new(win);
    ann.insert_allele(uid, &[ConsequenceClass::Missense, ConsequenceClass::Splice])
        .unwrap();

    let engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    let res = engine
        .query_locus_an(&LocusQuery::at(chr1, 50, VariantClass::Snv).with_allele(uid))
        .unwrap();
    let site = CohortVariantSite {
        contig: chr1,
        pos_0based: 50,
        ref_bases: b"C".to_vec(),
        alt_bases: b"T".to_vec(),
        allele_uid: uid,
        variant_class: VariantClass::Snv,
        record_id: None,
        svlen: None,
    };
    let carriers = vec![CarrierCall {
        subject: GlobalSubjectId(9),
        modality: ModalitySlot::HiFiWgs,
        dosage: 1,
        hom: false,
        phased: true,
        pass: true,
        gq: 99,
        ploidy: 2,
        star_dosage: 0,
    }];

    // AND filter satisfied (Missense AND Splice) -> 1 carrier row.
    let cfg_match = ArrowProjectionConfig::default_callset()
        .with_all_consequences(vec![ConsequenceClass::Missense, ConsequenceClass::Splice]);
    let batch_match =
        project_carriers_to_record_batch(&site, &res, &carriers, &contigs, Some(&ann), &cfg_match)
            .unwrap();
    assert_eq!(batch_match.num_rows(), 1);

    // AND filter NOT satisfied (Missense AND LossOfFunction) -> 0 rows.
    let cfg_miss = ArrowProjectionConfig::default_callset().with_all_consequences(vec![
        ConsequenceClass::Missense,
        ConsequenceClass::LossOfFunction,
    ]);
    let batch_miss =
        project_carriers_to_record_batch(&site, &res, &carriers, &contigs, Some(&ann), &cfg_miss)
            .unwrap();
    assert_eq!(batch_miss.num_rows(), 0);
}

proptest::proptest! {
    #[test]
    fn pgen_sparse_difflist_roundtrip_property(
        sample_ct in 1_u32..=320,
        variants in proptest::collection::vec(
            proptest::collection::vec((0_u32..320, 1_u8..=3), 0..100),
            1..=5,
        )
    ) {
        let mut records = Vec::with_capacity(variants.len());
        let mut expected_all = Vec::with_capacity(variants.len());
        for (v_idx, entries) in variants.iter().enumerate() {
            let mut expected = vec![Some(0_u8); sample_ct as usize];
            let mut het = Vec::new();
            let mut hom = Vec::new();
            let mut miss = Vec::new();
            let mut map = BTreeMap::new();
            for &(raw_id, code) in entries {
                let sid = raw_id % sample_ct;
                map.insert(sid, code);
            }
            for (sid, code) in map {
                match code {
                    1 => {
                        het.push(sid);
                        expected[sid as usize] = Some(1);
                    }
                    2 => {
                        hom.push(sid);
                        expected[sid as usize] = Some(2);
                    }
                    _ => {
                        miss.push(sid);
                        expected[sid as usize] = None;
                    }
                }
            }
            records.push(PgenVariantRecord::new(
                PgenSiteMeta::new("chr1", (v_idx as u32) + 1, ".", "A", "G"),
                het,
                hom,
                miss,
            ));
            expected_all.push(expected);
        }
        let mut bytes = Vec::new();
        write_pgen(&mut bytes, sample_ct, &records).unwrap();
        let hdr = parse_pgen_header(&bytes).unwrap();
        proptest::prop_assert_eq!(hdr.variant_ct, records.len() as u32);
        proptest::prop_assert_eq!(hdr.sample_ct, sample_ct);
        for (v_idx, exp) in expected_all.iter().enumerate() {
            let actual = decode_pgen_variant_dosages(&bytes, &hdr, v_idx).unwrap();
            proptest::prop_assert_eq!(actual, exp.clone());
        }
    }
}
