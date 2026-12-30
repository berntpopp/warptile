//! `-`-strand `GAF` reverse-complement VRS digest tests, `S`/`H` clips & multi-segment paths,
//! collision-free `s1`/`S1`/`1` `RgfaGraph` IDs, bidirected per-contig & cyclic MHC snarl
//! decomposition, and streaming `8,192`-row Arrow export + haploid/`*` `GT` formatting tests.

use std::collections::BTreeMap;
use std::io::BufReader;

use arrow_array::{Array as _, RecordBatchReader as _, StringArray};
use warptile_capsule::{CapsuleMode, WarpCapsuleData, reverse_complement};
use warptile_catalog::{CarrierCall, EngineConfig, LocusQuery, WarptileEngine};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallsetId, CapsuleVariantRecord, CoordSystemDigest,
    FieldId, GenotypeCall, GlobalSubjectId, LocusAnchor, ModalitySlot, OrientedNodeStep,
    PartitionKind, PhaseInfo, PloidyException, VariantClass, sha512t24u,
};
use warptile_io::{
    ArrowProjectionConfig, CohortVariantSite, ContigRegistry, DEFAULT_ARROW_BATCH_ROWS, RgfaGraph,
    export_arrow_batch, export_arrow_batches, export_carrier_arrow_batches, format_carrier_gt,
    ingest_gaf_reader, project_capsule_to_record_batch, project_carriers_to_record_batch,
};

#[test]
fn gaf_reverse_strand_reverse_complement_vrs_digest_and_sh_clips() {
    let rgfa_text = "\
S\ts1\tACGTA\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\ts2\tTTTTT\tSN:Z:chr1\tSO:i:5\tSR:i:0
S\ts3\tCCCCC\tSN:Z:chr1\tSO:i:10\tSR:i:0
L\ts1\t+\ts2\t+\t0M
L\ts2\t+\ts3\t+\t0M
";
    let graph = RgfaGraph::from_reader(BufReader::new(rgfa_text.as_bytes()), "hprc-rc").unwrap();

    // Biological insertion haplotype on the forward path `>s1>s2>s3`:
    // s1 (`ACGTA`) + novel 12-bp asymmetric insertion (`GATTACAGCTAA`) + s2 (`TTTTT`) + s3 (`CCCCC`).
    let novel_ins = b"GATTACAGCTAA";
    let expected_vrs = sha512t24u(novel_ins);

    // 1. Forward-strand (`+`) assembly contig with 4-bp soft-clip (`4S`) and 3-bp hard-clip (`3H`):
    let mut fwd_contig = Vec::new();
    fwd_contig.extend_from_slice(b"NNNN"); // 4S soft-clip
    fwd_contig.extend_from_slice(b"ACGTA");
    fwd_contig.extend_from_slice(novel_ins);
    fwd_contig.extend_from_slice(b"TTTTTCCCCC");
    assert_eq!(fwd_contig.len(), 31);

    // 2. Reverse-strand (`-`) assembly contig of the EXACT SAME biological molecule!
    //    `reverse_complement(fwd_aligned_slice)` so on the `-` strand its raw assembly sequence is RC.
    let aligned_fwd = &fwd_contig[4..31]; // 27 bp aligned + inserted
    let rev_contig = reverse_complement(aligned_fwd);
    assert_ne!(rev_contig, aligned_fwd);

    let mut seqs = BTreeMap::new();
    seqs.insert("ctg_plus".to_owned(), fwd_contig);
    seqs.insert("ctg_minus".to_owned(), rev_contig);

    let gaf_stream = "\
ctg_plus\t31\t0\t31\t+\t>s1>s2>s3\t15\t0\t15\t15\t27\t60\tcg:Z:3H4S5=12I10=2H
ctg_minus\t27\t0\t27\t-\t>s1>s2>s3\t15\t0\t15\t15\t27\t60\tcg:Z:5=12I10=
";
    let recs = ingest_gaf_reader(&graph, BufReader::new(gaf_stream.as_bytes()), &seqs).unwrap();
    let novel_recs: Vec<_> = recs
        .iter()
        .filter(|r| r.flags.contains(AlleleFlags::IS_NOVEL_SEQ))
        .collect();
    assert_eq!(novel_recs.len(), 2);

    // Both `+` and `-` strand alignments of the same haplotype MUST produce the EXACT SAME VRS digest
    // and the exact flanking-node `GraphSnarl { s1+ -> s2+ }` `AlleleUid`!
    for rec in &novel_recs {
        match &rec.payload {
            AllelePayload::NovelAssemblySeq {
                seq_vrs_digest,
                length_bp,
                inline_preview,
            } => {
                assert_eq!(*seq_vrs_digest, expected_vrs);
                assert_eq!(*length_bp, 12);
                assert_eq!(inline_preview, novel_ins);
            }
            other => panic!("expected NovelAssemblySeq, got {other:?}"),
        }
    }
    assert_eq!(novel_recs[0].allele_uid, novel_recs[1].allele_uid);
    assert_eq!(
        novel_recs[0].anchor,
        LocusAnchor::GraphSnarl {
            start_node_id: 1,
            start_orient_rev: false,
            end_node_id: 2,
            end_orient_rev: false,
        }
    );
}

#[test]
fn rgfa_collision_free_ids_bidirected_inversions_per_contig_and_cyclic_walks() {
    // 1. Collision-free `name_to_id`: `"s1"`, `"S1"`, and `"1"` in the same rGFA MUST NOT collide!
    let collision_rgfa = "\
S\ts1\tAAAA\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\tS1\tCCCC\tSN:Z:chr1\tSO:i:4\tSR:i:1
S\t1\tGGGG\tSN:Z:chr1\tSO:i:8\tSR:i:0
L\ts1\t+\t1\t+\t0M
L\ts1\t+\tS1\t+\t0M
L\tS1\t+\t1\t+\t0M
";
    let c_graph = RgfaGraph::parse_str(collision_rgfa, "id-collision-check").unwrap();
    assert_eq!(c_graph.node_count(), 3);
    let id_s1 = c_graph.resolve_node_id("s1").unwrap();
    let id_cap_s1 = c_graph.resolve_node_id("S1").unwrap();
    let id_num_1 = c_graph.resolve_node_id("1").unwrap();
    assert_ne!(id_s1, id_cap_s1);
    assert_ne!(id_s1, id_num_1);
    assert_ne!(id_cap_s1, id_num_1);
    assert_eq!(c_graph.detect_snarls().len(), 1);

    // 2. Bidirected inversion bubble (`s1+ -> s2- -> s3+` where the second link is given in
    //    reverse-complement GFA twin form `L s3 - s2 + 0M`), per-contig spine isolation (`chr1` vs
    //    `chr2`), and cyclic MHC tandem-repeat walk (`>c1>c2>c3>c2>c3>c4` with back-edge `L c3 + c2 + 0M`)!
    let complex_rgfa = "\
S\ts1\tAAAAA\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\ts2\tACGTA\tSN:Z:chr1\tSO:i:5\tSR:i:0
S\ts3\tTTTTT\tSN:Z:chr1\tSO:i:10\tSR:i:0
L\ts1\t+\ts2\t+\t0M
L\ts2\t+\ts3\t+\t0M
L\ts1\t+\ts2\t-\t0M
L\ts3\t-\ts2\t+\t0M
W\tINV_SAMPLE\t1\tchr1\t0\t15\t>s1<s2>s3
S\tc1\tGGGGG\tSN:Z:chr6\tSO:i:0\tSR:i:0
S\tc2\tCATGC\tSN:Z:chr6\tSO:i:5\tSR:i:0
S\tc3\tTAGCT\tSN:Z:chr6\tSO:i:10\tSR:i:0
S\tc4\tCCCCC\tSN:Z:chr6\tSO:i:15\tSR:i:0
L\tc1\t+\tc2\t+\t0M
L\tc2\t+\tc3\t+\t0M
L\tc3\t+\tc4\t+\t0M
L\tc3\t+\tc2\t+\t0M
L\ts3\t+\tc1\t+\t0M
W\tMHC_DUP\t1\tchr6\t0\t25\t>c1>c2>c3>c2>c3>c4
";
    let graph = RgfaGraph::parse_str(complex_rgfa, "bidirected-mhc").unwrap();
    let snarls = graph.detect_snarls();

    // No bogus cross-chromosome snarl from `L s3 + c1 +` because `chr1` and `chr6` spines decompose separately!
    let s1 = graph.resolve_node_id("s1").unwrap();
    let s2 = graph.resolve_node_id("s2").unwrap();
    let s3 = graph.resolve_node_id("s3").unwrap();
    let c1 = graph.resolve_node_id("c1").unwrap();
    let c2 = graph.resolve_node_id("c2").unwrap();
    let c3 = graph.resolve_node_id("c3").unwrap();
    let c4 = graph.resolve_node_id("c4").unwrap();

    assert!(
        !snarls.iter().any(|sn| matches!(
            sn.anchor,
            LocusAnchor::GraphSnarl { start_node_id, end_node_id, .. }
                if start_node_id == s3 && end_node_id == c1
        )),
        "inter-contig link chr1->chr6 must never form a cross-contig snarl"
    );
    assert_eq!(snarls.len(), 2);

    let walk_recs = graph.walks_to_records();
    assert_eq!(walk_recs.len(), 2);

    // Verify inversion walk `>s1<s2>s3` matched the `chr1` inversion snarl `(s1+ .. s3+)`!
    let inv_rec = walk_recs
        .iter()
        .find(|r| r.record_id.as_deref() == Some("INV_SAMPLE"))
        .unwrap();
    assert_eq!(
        inv_rec.payload,
        AllelePayload::GraphWalk {
            steps: vec![
                OrientedNodeStep {
                    node_id: s1,
                    reverse: false
                },
                OrientedNodeStep {
                    node_id: s2,
                    reverse: true
                },
                OrientedNodeStep {
                    node_id: s3,
                    reverse: false
                },
            ],
        }
    );

    // Verify cyclic MHC walk `>c1>c2>c3>c2>c3>c4` preserved ALL 6 steps without truncating at first `c3`!
    let mhc_rec = walk_recs
        .iter()
        .find(|r| r.record_id.as_deref() == Some("MHC_DUP"))
        .unwrap();
    assert_eq!(
        mhc_rec.payload,
        AllelePayload::GraphWalk {
            steps: vec![
                OrientedNodeStep {
                    node_id: c1,
                    reverse: false
                },
                OrientedNodeStep {
                    node_id: c2,
                    reverse: false
                },
                OrientedNodeStep {
                    node_id: c3,
                    reverse: false
                },
                OrientedNodeStep {
                    node_id: c2,
                    reverse: false
                },
                OrientedNodeStep {
                    node_id: c3,
                    reverse: false
                },
                OrientedNodeStep {
                    node_id: c4,
                    reverse: false
                },
            ],
        }
    );
}

#[tokio::test]
async fn arrow_streaming_8192_batches_and_haploid_star_gt_formatting() {
    assert_eq!(DEFAULT_ARROW_BATCH_ROWS, 8_192);
    let coord = CoordSystemDigest::from_descriptor("GRCh38");
    let contigs = ContigRegistry::grch38_default();
    let chr1 = contigs.id_of("chr1").unwrap();
    let x_contig = contigs.id_of("chrX").unwrap();

    let mk_rec = |contig, pos, alt: &[u8], flags, gt, src_alt, ploidy_override| {
        let anchor = LocusAnchor::Linear {
            contig,
            pos_0based: pos,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: alt.to_vec(),
        };
        CapsuleVariantRecord {
            allele_uid: AlleleUid::compute(coord, &anchor, &payload),
            anchor,
            payload,
            flags,
            partition: PartitionKind::GermlineDiploid,
            gt,
            phase: PhaseInfo::default(),
            filter: vec!["PASS".to_owned()],
            gq: 90,
            dp: 40,
            alt_depth: Some(20),
            somatic_vaf: None,
            heteroplasmy: None,
            local_alleles: None,
            source_alt_index: src_alt,
            record_id: None,
            qual: None,
            m5mc: None,
            m5hmc: None,
            ploidy_override,
            missing: warptile_core::MissingQuality::empty(),
            ext_tags: Vec::new(),
        }
    };

    // 1. Verify haploid `"0"`, `"1"`, `"."`, 0-ploidy `"."`, and co-listed spanning-deletion `"1/*"` / `"0/*"`!
    let mut gt_capsule = WarpCapsuleData::new(
        CallsetId(1),
        GlobalSubjectId(1),
        ModalitySlot::HiFiWgs,
        CapsuleMode::LosslessClinical,
    );
    gt_capsule.records = vec![
        mk_rec(
            x_contig,
            100,
            b"G",
            AlleleFlags::IS_SNV,
            GenotypeCall::haploid(Some(0)),
            1,
            None,
        ),
        mk_rec(
            x_contig,
            200,
            b"T",
            AlleleFlags::IS_SNV,
            GenotypeCall::haploid(Some(1)),
            1,
            None,
        ),
        mk_rec(
            x_contig,
            300,
            b"C",
            AlleleFlags::IS_SNV,
            GenotypeCall::haploid(None),
            1,
            None,
        ),
        mk_rec(
            x_contig,
            400,
            b"G",
            AlleleFlags::IS_SNV,
            GenotypeCall::hom_ref(false),
            1,
            Some(PloidyException::ZeroCopy),
        ),
        // Co-listed `ALT = G,*` at chr1:500 with `GT = 1/2` -> formats as `"1/*"`!
        mk_rec(
            chr1,
            500,
            b"G",
            AlleleFlags::IS_SNV,
            GenotypeCall::diploid(Some(1), Some(2), false),
            1,
            None,
        ),
        mk_rec(
            chr1,
            500,
            b"*",
            AlleleFlags::IS_SPANNING_DEL_STAR,
            GenotypeCall::diploid(Some(1), Some(2), false),
            2,
            None,
        ),
    ];

    let cfg = ArrowProjectionConfig::from_field_ids(&[FieldId::GT]);
    let gt_batch = export_arrow_batch(&gt_capsule, &contigs, None, &cfg).unwrap();
    let gt_col = gt_batch
        .column_by_name("gt")
        .unwrap()
        .as_any()
        .downcast_ref::<StringArray>()
        .unwrap();
    let formatted: Vec<&str> = (0..gt_col.len()).map(|i| gt_col.value(i)).collect();
    assert_eq!(formatted, vec!["0", "1", ".", ".", "1/*", "1/*"]);

    // 2. Verify `CarrierCall` haploid & `*` `GT` formatting (`format_carrier_gt` + carrier batches):
    let make_call = |sid, ploidy, dosage, hom, star_dosage, phased| CarrierCall {
        subject: GlobalSubjectId(sid),
        modality: ModalitySlot::HiFiWgs,
        dosage,
        hom,
        phased,
        pass: true,
        gq: 99,
        ploidy,
        star_dosage,
    };
    let calls = vec![
        make_call(1, 1, 0, false, 0, false), // haploid ref -> "0"
        make_call(2, 1, 1, false, 0, false), // haploid alt -> "1"
        make_call(3, 1, 0, false, 1, false), // haploid star -> "*"
        make_call(4, 0, 0, false, 0, false), // 0-ploidy -> "."
        make_call(5, 2, 1, false, 1, false), // diploid alt over star -> "1/*"
        make_call(6, 2, 0, false, 1, true),  // phased ref over star -> "0|*"
        make_call(7, 2, 0, false, 2, false), // hom star -> "*/*"
    ];
    let call_gts: Vec<&str> = calls.iter().map(format_carrier_gt).collect();
    assert_eq!(
        call_gts,
        vec!["0", "1", "*", ".", "1/*", "0/*", "*/*"][..5]
            .iter()
            .copied()
            .chain(["0|*", "*/*"])
            .collect::<Vec<_>>()
    );

    let engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    let anchor0 = gt_capsule.records[0].anchor.clone();
    let uid0 = gt_capsule.records[0].allele_uid;
    let LocusAnchor::Linear { pos_0based: p0, .. } = anchor0 else {
        panic!("expected linear");
    };
    let site = CohortVariantSite {
        contig: x_contig,
        pos_0based: p0,
        ref_bases: b"A".to_vec(),
        alt_bases: b"G".to_vec(),
        allele_uid: uid0,
        variant_class: VariantClass::Snv,
        record_id: None,
        svlen: None,
    };
    let q_res = engine
        .query_locus_an(&LocusQuery::at(x_contig, p0, VariantClass::Snv).with_allele(uid0))
        .unwrap();
    let carrier_batch =
        project_carriers_to_record_batch(&site, &q_res, &calls, &contigs, None, &cfg).unwrap();
    let c_gt_col = carrier_batch
        .column_by_name("gt")
        .unwrap()
        .as_any()
        .downcast_ref::<StringArray>()
        .unwrap();
    assert_eq!(c_gt_col.value(0), "0");
    assert_eq!(c_gt_col.value(1), "1");
    assert_eq!(c_gt_col.value(2), "*");
    assert_eq!(c_gt_col.value(3), ".");
    assert_eq!(c_gt_col.value(4), "1/*");
    assert_eq!(c_gt_col.value(5), "0|*");
    assert_eq!(c_gt_col.value(6), "*/*");

    let carrier_chunks: Vec<_> =
        export_carrier_arrow_batches(&site, &q_res, &calls, &contigs, None, &cfg, 3)
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
    assert_eq!(
        carrier_chunks
            .iter()
            .map(arrow_array::RecordBatch::num_rows)
            .collect::<Vec<_>>(),
        vec![3, 3, 1]
    );

    // 3. Stream `20,000` capsule rows via `export_arrow_batches(..., DEFAULT_ARROW_BATCH_ROWS)`
    //    and `into_record_batch_reader()` -> yields `[8192, 8192, 3616]`!
    let mut big_capsule = WarpCapsuleData::new(
        CallsetId(2),
        GlobalSubjectId(99),
        ModalitySlot::HiFiWgs,
        CapsuleMode::LosslessClinical,
    );
    let template_rec = mk_rec(
        chr1,
        1_000,
        b"G",
        AlleleFlags::IS_SNV,
        GenotypeCall::diploid(Some(0), Some(1), false),
        1,
        None,
    );
    big_capsule.records = (0..20_000_u32)
        .map(|i| {
            let mut r = template_rec.clone();
            r.anchor = LocusAnchor::Linear {
                contig: chr1,
                pos_0based: 1_000 + i,
                ref_len: 1,
            };
            r
        })
        .collect();

    let single = project_capsule_to_record_batch(&big_capsule, &contigs, None, &cfg).unwrap();
    assert_eq!(single.num_rows(), 20_000);

    let mut reader =
        export_arrow_batches(&big_capsule, &contigs, None, &cfg, DEFAULT_ARROW_BATCH_ROWS)
            .into_record_batch_reader();
    assert_eq!(reader.schema().fields().len(), 5);
    let mut chunk_sizes = Vec::new();
    for batch_res in &mut reader {
        chunk_sizes.push(batch_res.unwrap().num_rows());
    }
    assert_eq!(chunk_sizes, vec![8_192, 8_192, 3_616]);
}
