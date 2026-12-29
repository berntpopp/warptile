//! Regression tests for audit #72 findings H-A (interleaved empty/rare/QC-filtered site key
//! sorting + WHPG wire round-trip numerical parity), M-B (rare `1|0` phase preservation from
//! `WPHS`), and M-A (2-stripe fallback parity when stripe 1 has WES-only / second-ALT alleles).
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::collections::BTreeSet;

use warptile_analytics::analytics_svqtl::{
    MAGIC_WHPG_V1, PhasedHaplotypeGraph, WHPG_VERSION, build_window_haplotype_graph,
};
use warptile_analytics::{
    AnalyticsEngine, GwasRegion, GwasSite, PruneWindow, Pruning, SiteLimits, SitePlan,
};
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, EngineConfig, ModalityQcState, WarptileEngine,
};
use warptile_core::wire::WireWriter;
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocalSubjectId, LocusAnchor,
    ModalitySlot, PartitionKind, PhaseInfo, ReferenceBlockInterval, SubjectStripeId, WindowId,
};

const CHR1: ContigId = ContigId(1);
const WIN0: WindowId = WindowId {
    contig: CHR1,
    window_idx: 0,
};

fn alt_uid(pos: u32, alt: &[u8]) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig: CHR1,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"C".to_vec(),
        alt_bases: alt.to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-wsyl-ha-ma-mb"),
        &anchor,
        &payload,
    )
}

fn make_rec(pos: u32, alt: &[u8], a: u16, b: u16) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig: CHR1,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"C".to_vec(),
        alt_bases: alt.to_vec(),
    };
    CapsuleVariantRecord {
        allele_uid: alt_uid(pos, alt),
        anchor,
        payload,
        flags: AlleleFlags::IS_SNV,
        partition: PartitionKind::GermlineDiploid,
        gt: GenotypeCall::diploid(Some(a), Some(b), true),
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
        qual: Some(99.0),
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: warptile_core::MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

fn assert_gwas_parity(wsyl: &[GwasSite], dense: &[GwasSite]) {
    assert_eq!(wsyl.len(), dense.len());
    for (w, d) in wsyl.iter().zip(dense) {
        assert_eq!(
            (w.contig, w.pos_0based, w.allele_uid),
            (d.contig, d.pos_0based, d.allele_uid)
        );
        for (tw, td) in w.traits.iter().zip(&d.traits) {
            assert_eq!((tw.n, tw.ac, tw.an), (td.n, td.ac, td.an));
            assert!((tw.xty - td.xty).abs() < 1e-10);
            for (oa, ob) in [(tw.beta, td.beta), (tw.se, td.se), (tw.p_value, td.p_value)] {
                assert_eq!(oa.is_some(), ob.is_some());
                if let (Some(a), Some(b)) = (oa, ob) {
                    assert!((a - b).abs() < 1e-10, "diff {a} vs {b}");
                }
            }
        }
    }
}

#[tokio::test]
async fn whpg_ha_interleaved_rare_1_0_mb_and_two_stripe_ma_parity() {
    let n = 600_u16;
    let empty_pos = 500_u32;
    let rare_low_pos = 1_500_u32;
    let wsyl_sites: Vec<u32> = (0..12_u32).map(|i| 2_000 + i * 300).collect();
    let rare_high_pos = 9_000_u32;

    let mut eng_w = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    let mut eng_d = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();

    for s in 0..n {
        let mut records = Vec::new();
        if s == 0 {
            records.push(make_rec(rare_low_pos, b"T", 1, 0)); // 1|0 phased!
        } else if s < 4 {
            records.push(make_rec(rare_low_pos, b"T", 0, 1));
        }
        if s < 3 {
            records.push(make_rec(rare_high_pos, b"T", 0, 1));
        }
        for (i, &pos) in wsyl_sites.iter().enumerate() {
            if !(usize::from(s) + i).is_multiple_of(10) {
                let (a, b) = if s % 5 == 0 { (1, 1) } else { (1, 0) };
                records.push(make_rec(pos, b"T", a, b));
            }
        }
        let global = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(s));
        for eng in [&mut eng_w, &mut eng_d] {
            let mut sub = CallsetSubmission::new(
                CallsetId(u64::from(s) + 1),
                global,
                ModalitySlot::SrsWgs,
                PartitionKind::GermlineDiploid,
            );
            sub.records = records.clone();
            sub.ref_blocks = vec![ReferenceBlockInterval {
                contig: CHR1,
                start_0based: 0,
                end_0based_excl: 65_536,
                band: CallabilityBand::Band3HighPass,
                min_dp: 20,
                min_gq: 30,
                attrs: warptile_core::RefBlockAttrs::default(),
            }];
            eng.ingest_callset(sub).await.unwrap();
        }
    }
    let s0 = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(0));
    for eng in [&mut eng_w, &mut eng_d] {
        let mut wes = CallsetSubmission::new(
            CallsetId(10_000),
            s0,
            ModalitySlot::SrsWes,
            PartitionKind::GermlineDiploid,
        );
        wes.records = vec![make_rec(empty_pos, b"A", 0, 1)];
        wes.ref_blocks = vec![ReferenceBlockInterval {
            contig: CHR1,
            start_0based: 0,
            end_0based_excl: 65_536,
            band: CallabilityBand::Band3HighPass,
            min_dp: 20,
            min_gq: 30,
            attrs: warptile_core::RefBlockAttrs::default(),
        }];
        eng.ingest_callset(wes).await.unwrap();
    }
    // Fail one WSYL site so filtered_wsyl_sites + rare_low + rare_high + empty_pos interleave!
    eng_w.set_modality_site_qc(
        WIN0,
        ModalitySlot::SrsWgs,
        ModalityQcState {
            site_fail: BTreeSet::from([wsyl_sites[4]]),
            ..ModalityQcState::default()
        },
    );
    eng_w
        .compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
        .await
        .unwrap();

    let graph = build_window_haplotype_graph(&eng_w, WIN0, Some(ModalitySlot::SrsWgs))
        .unwrap()
        .unwrap();
    let rt = PhasedHaplotypeGraph::decode_wire(&graph.encode_wire().unwrap()).unwrap();
    assert_eq!(rt, graph);
    assert_eq!(rt.variant_count(), 1 + 1 + (wsyl_sites.len() - 1) + 1);

    // Verify rare 1|0 phase preserved from WPHS (M-B).
    let rare_low_uid = alt_uid(rare_low_pos, b"T");
    let v_rare = rt
        .allele_uids()
        .iter()
        .position(|u| *u == rare_low_uid)
        .unwrap();
    let mut acc = 0_usize;
    let mut found_phase = None;
    for block in rt.wsyl_blocks().unwrap() {
        let len = block.site_keys().len();
        if v_rare < acc + len {
            let bit = u8::try_from(v_rare - acc).unwrap();
            found_phase = Some((block.haplotypes(bit, 0), block.is_phased(bit, 0)));
            break;
        }
        acc += len;
    }
    assert_eq!(found_phase, Some(((true, false), true)));

    // Verify multiply_traits, score_prs, and pairwise_r2 match dense dosages (< 1e-10) after RT!
    let y0: Vec<f64> = (0..usize::from(n))
        .map(|s| (f64::from(u32::try_from(s).unwrap()) * 0.13).sin())
        .collect();
    let xty = rt.multiply_traits(std::slice::from_ref(&y0)).unwrap();
    let exp_rare_xty: f64 = y0[0..4].iter().sum();
    assert!((xty[v_rare][0] - exp_rare_xty).abs() < 1e-10);
    let w = [1.5_f64];
    let prs = rt.score_prs(&[(v_rare, &w)], 1).unwrap();
    for (s, row) in prs.iter().enumerate().take(usize::from(n)) {
        let exp = if s < 4 { 1.5 } else { 0.0 };
        assert!((row[0] - exp).abs() < 1e-10);
    }
    assert!((rt.pairwise_r2(v_rare, v_rare).unwrap() - 1.0).abs() < 1e-10);

    // Clear QC fail before 2-stripe M-A parity check against eng_d.
    eng_w.set_modality_site_qc(WIN0, ModalitySlot::SrsWgs, ModalityQcState::default());

    let s1_subj = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(1), LocalSubjectId(0));
    for eng in [&mut eng_w, &mut eng_d] {
        let mut s1_wgs = CallsetSubmission::new(
            CallsetId(20_000),
            s1_subj,
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        s1_wgs.records = vec![make_rec(wsyl_sites[0], b"G", 0, 1)];
        s1_wgs.ref_blocks = vec![ReferenceBlockInterval {
            contig: CHR1,
            start_0based: 0,
            end_0based_excl: 65_536,
            band: CallabilityBand::Band3HighPass,
            min_dp: 20,
            min_gq: 30,
            attrs: warptile_core::RefBlockAttrs::default(),
        }];
        eng.ingest_callset(s1_wgs).await.unwrap();

        let mut exome_sub = CallsetSubmission::new(
            CallsetId(20_001),
            s1_subj,
            ModalitySlot::SrsWes,
            PartitionKind::GermlineDiploid,
        );
        exome_sub.records = vec![make_rec(12_000, b"A", 0, 1)];
        exome_sub.ref_blocks = vec![ReferenceBlockInterval {
            contig: CHR1,
            start_0based: 0,
            end_0based_excl: 65_536,
            band: CallabilityBand::Band3HighPass,
            min_dp: 20,
            min_gq: 30,
            attrs: warptile_core::RefBlockAttrs::default(),
        }];
        eng.ingest_callset(exome_sub).await.unwrap();
    }
    eng_w
        .compact_stripe(SubjectStripeId(1), CompactionOptions { force: true })
        .await
        .unwrap();

    // Query ONLY stripe-0 subjects via prune (shared_positions=false) -> drops wsyl_sites[0]!
    let stripe0_subjects: Vec<GlobalSubjectId> = (0..n)
        .map(|s| GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(s)))
        .collect();
    let pw = SitePlan::new(stripe0_subjects.clone(), Some(ModalitySlot::SrsWgs)).unwrap();
    let pd = SitePlan::new(stripe0_subjects, Some(ModalitySlot::SrsWgs)).unwrap();
    let pruning = Pruning {
        limits: SiteLimits {
            min_maf: 0.01,
            min_call_rate: 0.9,
        },
        window: PruneWindow::Bases(50_000),
        max_r2: 0.9,
    };
    assert_eq!(
        eng_w.prune(&pw, &pruning).unwrap(),
        eng_d.prune(&pd, &pruning).unwrap()
    );

    // Full-cohort GWAS across both stripes under modality=SrsWgs matches dense oracle!
    let all_n = eng_w
        .live_subjects(Some(ModalitySlot::SrsWgs))
        .unwrap()
        .len();
    let y_all: Vec<Option<f64>> = (0..all_n)
        .map(|i| Some((f64::from(u32::try_from(i).unwrap()) * 0.17).cos()))
        .collect();
    assert_gwas_parity(
        &eng_w
            .gwas_linear(
                std::slice::from_ref(&y_all),
                GwasRegion::default(),
                Some(ModalitySlot::SrsWgs),
            )
            .unwrap(),
        &eng_d
            .gwas_linear(
                std::slice::from_ref(&y_all),
                GwasRegion::default(),
                Some(ModalitySlot::SrsWgs),
            )
            .unwrap(),
    );
}

#[test]
fn whpg_m2_hostile_wire_payloads_and_subset_bounds_are_rejected() {
    // Craft a valid-CRC WHPG v1 header claiming n_samples = 50_000_000 (> MAX_WHPG_SAMPLES).
    let mut w = WireWriter::new();
    w.write_raw(&MAGIC_WHPG_V1);
    w.write_u8(WHPG_VERSION);
    w.write_u8(0); // Clades
    w.write_u8(0); // no window
    w.write_u8(0); // reserved
    w.write_u32(50_000_000);
    w.write_raw(&[0_u8; 32]);
    w.write_u32(0); // clades
    w.write_u32(0); // vars
    w.write_u32(0); // allele_uids
    let crc = w.crc32();
    w.write_u32(crc);
    assert!(PhasedHaplotypeGraph::decode_wire(&w.into_bytes()).is_err());

    // Valid small graph rejects out-of-range subject in multiply_traits_subset (LOW).
    let g = PhasedHaplotypeGraph::build(4, &[vec![(0, 1.0), (2, 2.0)]]).unwrap();
    assert!(g.multiply_traits_subset(&[4], &[vec![1.0]]).is_err());

    // M-C: Hostile WHPG WSYL backing claiming 600 blocks × universe=65536 (~157 MiB > 128 MiB)
    // must be rejected before decoding all blocks.
    let tiny_block = warptile_codec::WsylBlock::encode(
        65_536,
        &[warptile_codec::WsylSiteInput {
            site_key: 0,
            hap0: &[1_u64],
            hap1: &[0_u64],
            unphased: &[],
        }],
    )
    .unwrap()
    .encode_wire()
    .unwrap();
    let mut wb = WireWriter::new();
    wb.write_raw(&MAGIC_WHPG_V1);
    wb.write_u8(WHPG_VERSION);
    wb.write_u8(1); // WSYL
    wb.write_u8(0); // no window
    wb.write_u8(0); // reserved
    wb.write_u32(1); // n_samples
    wb.write_raw(&[0_u8; 32]);
    wb.write_u32(600);
    for _ in 0..600 {
        wb.write_bytes_u32(&tiny_block).unwrap();
    }
    wb.write_u32(0); // allele_uids
    let bcrc = wb.crc32();
    wb.write_u32(bcrc);
    assert!(PhasedHaplotypeGraph::decode_wire(&wb.into_bytes()).is_err());

    // Audit #77 M-1: Hostile WHPG WSYL backing with universe=1 and dict_len=65535 (524 KiB/block
    // × 300 blocks = ~157 MiB > 128 MiB cap) must be rejected before decoding any dictionary!
    let mut big_dict_wsyl = WireWriter::new();
    big_dict_wsyl.write_raw(b"WSYL");
    big_dict_wsyl.write_u8(1); // version
    big_dict_wsyl.write_u8(0); // flags
    big_dict_wsyl.write_u32(1); // universe = 1
    big_dict_wsyl.write_u8(16); // site_count = 16
    big_dict_wsyl.write_u16(u16::MAX); // dict_len = 65535
    big_dict_wsyl.write_u8(16); // bits = 16
    for i in 0..16_u64 {
        big_dict_wsyl.write_varint_u64(u64::from(i > 0));
    }
    let dict_raw = vec![0_u8; usize::from(u16::MAX) * 4];
    let dict_z = warptile_codec::compress_flagged_zstd(&dict_raw).unwrap();
    big_dict_wsyl.write_bytes_u32(&dict_z).unwrap();
    let id_z = warptile_codec::compress_flagged_zstd(&[0_u8; 4]).unwrap();
    big_dict_wsyl.write_bytes_u32(&id_z).unwrap();
    big_dict_wsyl.write_varint_u64(0); // unphased = 0
    let big_dict_bytes = big_dict_wsyl.into_bytes();
    // Sanity check: a single block IS valid WSYL wire!
    let one_block = warptile_codec::WsylBlock::decode_wire(&big_dict_bytes).unwrap();
    assert_eq!(one_block.universe(), 1);
    assert_eq!(one_block.dict().len(), usize::from(u16::MAX));

    let mut wd = WireWriter::new();
    wd.write_raw(&MAGIC_WHPG_V1);
    wd.write_u8(WHPG_VERSION);
    wd.write_u8(1); // WSYL
    wd.write_u8(0);
    wd.write_u8(0);
    wd.write_u32(1); // n_samples
    wd.write_raw(&[0_u8; 32]);
    wd.write_u32(300); // 300 * (4 + 65535 * 8) > 128 MiB
    for _ in 0..300 {
        wd.write_bytes_u32(&big_dict_bytes).unwrap();
    }
    wd.write_u32(0);
    let dcrc = wd.crc32();
    wd.write_u32(dcrc);
    let err = PhasedHaplotypeGraph::decode_wire(&wd.into_bytes()).unwrap_err();
    assert!(
        err.to_string().contains("budget"),
        "expected budget rejection, got: {err}"
    );
}
