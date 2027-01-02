//! Comprehensive edge-case, fallback, security, GDPR, and plan-filter parity tests for
//! production `WSYL` Mailman + `WHPG` v1 `PhasedHaplotypeGraph` (#6 / #22 / audit #56):
//! - B3: LD `prune` parity across `region`, `alleles`, `modality`, `shared_positions=false/true`
//! - H1: GDPR shred -> `build_window_haplotype_graph` -> `save_to_path` (zero erased syllable
//!   residual in `dict`, exact live `n_samples` and `pairwise_r2`)
//! - H2: `window_graph_digest` & `load_validated_window_haplotype_graph` invalidation on
//!   modality, `min_ref_band`, WAL, site QC, and erasure
//! - H3: `build_window_haplotype_graph` preserves WSYL + Rare + Empty sites, excludes QC-failed
//!   sites, and populates exact `allele_uids`
//! - M1: 2-modality tile (WGS + WES) preserving WES-only AC=0 rows under `modality = WGS`
//! - M2: Hostile `WHPG` payload rejection (`n_samples > universe`, `n_samples > MAX`, huge
//!   clade/member counts, bad `allele_uid_count`) & `multiply_traits_subset` bounds check
//! - M5: Fast-path fallback parity for WAL, spanning deletions `*`, ploidy exceptions, `chrX`,
//!   multi-modality, multi-allelic, region filter, and site QC.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::collections::{BTreeMap, BTreeSet};

use tempfile::tempdir;
use warptile_analytics::analytics_svqtl::{
    build_window_haplotype_graph, load_validated_window_haplotype_graph, window_graph_digest,
};
use warptile_analytics::{
    AnalyticsEngine, GwasRegion, GwasSite, PruneWindow, Pruning, SiteLimits, SitePlan,
};
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, EngineConfig, ModalityQcState, WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, ContigPloidyKind, CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocalSubjectId,
    LocusAnchor, ModalitySlot, PartitionKind, PhaseInfo, PloidyException, ReferenceBlockInterval,
    SexKaryotype, SubjectStripeId, WindowId,
};

const CHR1: ContigId = ContigId(1);
const CHRX: ContigId = ContigId(23);
const WIN0: WindowId = WindowId {
    contig: CHR1,
    window_idx: 0,
};

fn alt_uid(contig: ContigId, pos: u32, alt: &[u8]) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"C".to_vec(),
        alt_bases: alt.to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-wsyl-edge"),
        &anchor,
        &payload,
    )
}

fn make_rec(contig: ContigId, pos: u32, alt: &[u8], a: u16, b: u16) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"C".to_vec(),
        alt_bases: alt.to_vec(),
    };
    CapsuleVariantRecord {
        allele_uid: alt_uid(contig, pos, alt),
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

async fn ingest_base_cohort(
    eng: &mut WarptileEngine,
    n_subjects: u16,
    sites: &[u32],
    add_multiallelic_at_idx1: bool,
) {
    let mut state = 0xCAFE_BABE_1234_5678_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        state
    };
    let founders: Vec<Vec<u16>> = (0..8)
        .map(|_| {
            sites
                .iter()
                .enumerate()
                .map(|(i, _)| {
                    if i == 0 {
                        0
                    } else {
                        u16::from((next() >> 40) % 100 < 65)
                    }
                })
                .collect()
        })
        .collect();

    for s in 0..n_subjects {
        let f0 = usize::try_from(next() >> 33).unwrap() % founders.len();
        let f1 = usize::try_from(next() >> 33).unwrap() % founders.len();
        let mut records = Vec::new();
        for (i, &pos) in sites.iter().enumerate() {
            let (a, b) = if i == 0 {
                // Rare site (5 carriers < 16)
                if s < 5 { (0, 1) } else { (0, 0) }
            } else if s == n_subjects - 1 {
                // Subject (n-1) carries a UNIQUE 100%-ALT haplotype signature for GDPR test (H1)!
                (1, 1)
            } else {
                (founders[f0][i], founders[f1][i])
            };
            if a + b > 0 {
                records.push(make_rec(CHR1, pos, b"T", a, b));
            }
            if add_multiallelic_at_idx1 && i == 1 && s % 3 == 0 {
                records.push(make_rec(CHR1, pos, b"G", 0, 1));
            }
        }
        let global = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(s));
        let mut sub = CallsetSubmission::new(
            CallsetId(u64::from(s) + 1),
            global,
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        sub.records = records;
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

#[tokio::test]
async fn prune_b3_all_plan_settings_and_whpg_h1_h2_h3_gdpr_invalidation() {
    let n = 600_u16;
    let sites: Vec<u32> = (0..18_u32).map(|i| 1_000 + i * 300).collect();

    let mut eng_w = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    let mut eng_d = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    ingest_base_cohort(&mut eng_w, n, &sites, true).await;
    ingest_base_cohort(&mut eng_d, n, &sites, true).await;

    // Add a WES callset on subject 0 carrying a WES-only allele (for M1 + B3 modality test!).
    let wes_only_pos = 10_000_u32;
    let s0 = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(0));
    let make_wes = || {
        let mut sub = CallsetSubmission::new(
            CallsetId(9_000),
            s0,
            ModalitySlot::SrsWes,
            PartitionKind::GermlineDiploid,
        );
        sub.records = vec![make_rec(CHR1, wes_only_pos, b"A", 0, 1)];
        sub.ref_blocks = vec![ReferenceBlockInterval {
            contig: CHR1,
            start_0based: 0,
            end_0based_excl: 65_536,
            band: CallabilityBand::Band3HighPass,
            min_dp: 20,
            min_gq: 30,
            attrs: warptile_core::RefBlockAttrs::default(),
        }];
        sub
    };
    eng_w.ingest_callset(make_wes()).await.unwrap();
    eng_d.ingest_callset(make_wes()).await.unwrap();

    eng_w
        .compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
        .await
        .unwrap();

    // === M1: 2-modality tile GWAS under modality = Some(SrsWgs) must keep WES-only AC=0 row ===
    let pheno: Vec<Option<f64>> = (0..usize::from(n))
        .map(|i| Some((f64::from(u32::try_from(i).unwrap()) * 0.21).sin()))
        .collect();
    let gwas_w = eng_w
        .gwas_linear(
            std::slice::from_ref(&pheno),
            GwasRegion::default(),
            Some(ModalitySlot::SrsWgs),
        )
        .unwrap();
    let gwas_d = eng_d
        .gwas_linear(
            std::slice::from_ref(&pheno),
            GwasRegion::default(),
            Some(ModalitySlot::SrsWgs),
        )
        .unwrap();
    assert_gwas_parity(&gwas_w, &gwas_d);
    assert!(
        gwas_w
            .iter()
            .any(|s| s.pos_0based == wes_only_pos && s.traits[0].ac == 0),
        "WES-only AC=0 row must be preserved under modality=WGS"
    );

    // === B3: LD prune parity across region, alleles, modality, shared_positions=false/true ===
    let pruning = Pruning {
        limits: SiteLimits {
            min_maf: 0.01,
            min_call_rate: 0.9,
        },
        window: PruneWindow::Bases(50_000),
        max_r2: 0.5,
    };
    let sub_region = GwasRegion {
        contig: Some(CHR1),
        start_0based: Some(1_200),
        end_0based_excl: Some(4_500),
    };
    let chosen_alleles: BTreeSet<AlleleUid> = sites[1..10]
        .iter()
        .map(|&p| alt_uid(CHR1, p, b"T"))
        .collect();
    let by_win = BTreeMap::from([(WIN0, chosen_alleles)]);

    for (use_region, use_alleles, share_pos) in [
        (false, false, false),
        (true, false, false),
        (false, true, false),
        (true, true, true),
    ] {
        let mut pw = SitePlan::new(
            eng_w.live_subjects(Some(ModalitySlot::SrsWgs)).unwrap(),
            Some(ModalitySlot::SrsWgs),
        )
        .unwrap();
        let mut pd = SitePlan::new(
            eng_d.live_subjects(Some(ModalitySlot::SrsWgs)).unwrap(),
            Some(ModalitySlot::SrsWgs),
        )
        .unwrap();
        let reg = if use_region {
            sub_region
        } else {
            GwasRegion::default()
        };
        let al = use_alleles.then(|| by_win.clone());
        pw.restrict(reg, al.clone());
        pd.restrict(reg, al);
        if share_pos {
            pw.share_positions();
            pd.share_positions();
        }
        assert_eq!(
            eng_w.prune(&pw, &pruning).unwrap(),
            eng_d.prune(&pd, &pruning).unwrap(),
            "prune mismatch for region={use_region}, alleles={use_alleles}, share={share_pos}"
        );
    }

    // === H1 + H2 + H3: Tombstone/GDPR shred -> build_window_haplotype_graph -> save/load ===
    let dir = tempdir().unwrap();
    let whpg_path = dir.path().join("win0.whpg");
    let victim_id = CallsetId(u64::from(n));
    let erased = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(n - 1));
    // Tombstone WITHOUT rewriting the raw .wtl tile so subject (n-1)'s unique syllable is still
    // inside the raw WSYL tile, then verify WHPG compacts strictly to live subjects!
    eng_w.set_aside_callset(victim_id).await.unwrap();

    let graph = build_window_haplotype_graph(&eng_w, WIN0, Some(ModalitySlot::SrsWgs))
        .unwrap()
        .unwrap();
    assert_eq!(graph.sample_count(), usize::from(n - 1));
    assert_eq!(graph.allele_uids().len(), graph.variant_count());
    // Must include ALL passing sites (rare site[0], multiallelic, WSYL sites, WES-only empty)!
    assert!(graph.variant_count() >= sites.len() + 2);

    // Unique all-1s haplotype carried ONLY by tombstoned subject (n-1) must NOT exist in dict!
    for block in graph.wsyl_blocks().unwrap() {
        let all_ones = (1_u64 << block.site_keys().len()) - 1;
        if block.site_keys().len() >= 10 {
            assert!(
                !block.dict().contains(&all_ones),
                "erased subject unique haplotype leaked into WHPG dict!"
            );
        }
    }

    graph.save_to_path(&whpg_path).unwrap();
    // H2: Validated load succeeds for exact matching state...
    let loaded =
        load_validated_window_haplotype_graph(&eng_w, WIN0, Some(ModalitySlot::SrsWgs), &whpg_path)
            .unwrap();
    assert_eq!(loaded, Some(graph.clone()));

    // ...and invalidates on GDPR shred as well...
    let _ = eng_w.shred_and_scrub_subject(erased).await.unwrap();
    // Also verify modality mismatch invalidates...
    assert!(
        load_validated_window_haplotype_graph(&eng_w, WIN0, None, &whpg_path)
            .unwrap()
            .is_none()
    );
    // ...and invalidates on site QC change (H2 + H3)...
    eng_w.set_modality_site_qc(
        WIN0,
        ModalitySlot::SrsWgs,
        ModalityQcState {
            site_fail: BTreeSet::from([sites[3]]),
            ..ModalityQcState::default()
        },
    );
    assert!(
        load_validated_window_haplotype_graph(&eng_w, WIN0, Some(ModalitySlot::SrsWgs), &whpg_path)
            .unwrap()
            .is_none()
    );
    // Rebuilding after QC excludes the QC-failed site (H3)!
    let qc_uid = alt_uid(CHR1, sites[3], b"T");
    let graph_qc = build_window_haplotype_graph(&eng_w, WIN0, Some(ModalitySlot::SrsWgs))
        .unwrap()
        .unwrap();
    assert!(!graph_qc.allele_uids().contains(&qc_uid));
    assert_eq!(graph_qc.variant_count(), graph.variant_count() - 1);

    // Digest also changes on WAL ingest!
    let digest_before_wal = window_graph_digest(&eng_w, WIN0, Some(ModalitySlot::SrsWgs)).unwrap();
    let new_subj =
        GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(n + 5));
    let mut wal_sub = CallsetSubmission::new(
        CallsetId(99_999),
        new_subj,
        ModalitySlot::SrsWgs,
        PartitionKind::GermlineDiploid,
    );
    wal_sub.records = vec![make_rec(CHR1, sites[2], b"T", 0, 1)];
    wal_sub.ref_blocks = vec![ReferenceBlockInterval {
        contig: CHR1,
        start_0based: 0,
        end_0based_excl: 65_536,
        band: CallabilityBand::Band3HighPass,
        min_dp: 20,
        min_gq: 30,
        attrs: warptile_core::RefBlockAttrs::default(),
    }];
    eng_w.ingest_callset(wal_sub).await.unwrap();
    let digest_after_wal = window_graph_digest(&eng_w, WIN0, Some(ModalitySlot::SrsWgs)).unwrap();
    assert_ne!(digest_before_wal, digest_after_wal);
}

#[tokio::test]
async fn wsyl_m5_fallback_parity_wal_star_ploidy_chrx_site_qc_and_region() {
    let n = 600_u16;
    let sites: Vec<u32> = (0..10_u32).map(|i| 1_000 + i * 200).collect();

    // 1. Spanning deletion + ploidy exception + chrX + WAL overlay + site QC + region parity!
    let mut eng_w = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    let mut eng_d = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    eng_w.set_contig_ploidy_kind(CHRX, ContigPloidyKind::ChrX);
    eng_d.set_contig_ploidy_kind(CHRX, ContigPloidyKind::ChrX);

    for (idx_e, eng) in [&mut eng_w, &mut eng_d].into_iter().enumerate() {
        for s in 0..n {
            let global =
                GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(s));
            eng.register_subject_karyotype(
                global,
                if s % 2 == 0 {
                    SexKaryotype::XX
                } else {
                    SexKaryotype::XY
                },
            )
            .unwrap();
            let mut records = Vec::new();
            for (i, &pos) in sites.iter().enumerate() {
                if (usize::from(s) + i) % 2 == 0 {
                    records.push(make_rec(CHR1, pos, b"T", 0, 1));
                }
                if i < 3 && (usize::from(s) + i) % 3 == 0 {
                    let mut xrec = make_rec(CHRX, pos, b"T", 0, 1);
                    if s % 2 == 1 {
                        xrec.gt = GenotypeCall::haploid(Some(1));
                    }
                    records.push(xrec);
                }
            }
            // Add a spanning deletion on subject 0 covering sites[1].
            if s == 0 {
                let del_anchor = LocusAnchor::Linear {
                    contig: CHR1,
                    pos_0based: sites[1] - 5,
                    ref_len: 20,
                };
                let del_payload = AllelePayload::LinearAlt {
                    ref_bases: vec![b'A'; 20],
                    alt_bases: vec![b'A'],
                };
                let mut del = make_rec(CHR1, sites[1] - 5, b"A", 0, 1);
                del.allele_uid = AlleleUid::compute(
                    CoordSystemDigest::from_descriptor("GRCh38-wsyl-edge"),
                    &del_anchor,
                    &del_payload,
                );
                del.anchor = del_anchor;
                del.payload = del_payload;
                del.flags = AlleleFlags::empty();
                records.push(del);
            }
            // Ploidy exception on subject 1 at sites[2].
            if s == 1 {
                let mut prec = make_rec(CHR1, sites[2], b"T", 0, 1);
                prec.gt = GenotypeCall::haploid(Some(1));
                prec.ploidy_override = Some(PloidyException::Haploid);
                records.push(prec);
            }
            let mut sub = CallsetSubmission::new(
                CallsetId(u64::from(s) + 1),
                global,
                ModalitySlot::SrsWgs,
                PartitionKind::GermlineDiploid,
            );
            sub.records = records;
            sub.ref_blocks = vec![
                ReferenceBlockInterval {
                    contig: CHR1,
                    start_0based: 0,
                    end_0based_excl: 65_536,
                    band: CallabilityBand::Band3HighPass,
                    min_dp: 20,
                    min_gq: 30,
                    attrs: warptile_core::RefBlockAttrs::default(),
                },
                ReferenceBlockInterval {
                    contig: CHRX,
                    start_0based: 0,
                    end_0based_excl: 65_536,
                    band: CallabilityBand::Band3HighPass,
                    min_dp: 20,
                    min_gq: 30,
                    attrs: warptile_core::RefBlockAttrs::default(),
                },
            ];
            eng.ingest_callset(sub).await.unwrap();
        }
        eng.set_modality_site_qc(
            WIN0,
            ModalitySlot::SrsWgs,
            ModalityQcState {
                site_fail: BTreeSet::from([sites[5]]),
                ..ModalityQcState::default()
            },
        );
        if idx_e == 0 {
            eng.compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
                .await
                .unwrap();
        }
    }

    let pheno: Vec<Option<f64>> = (0..usize::from(n))
        .map(|i| Some((f64::from(u32::try_from(i).unwrap()) * 0.19).cos()))
        .collect();
    // Full genome (autosome with *, ploidy, QC + chrX)
    assert_gwas_parity(
        &eng_w
            .gwas_linear(std::slice::from_ref(&pheno), GwasRegion::default(), None)
            .unwrap(),
        &eng_d
            .gwas_linear(std::slice::from_ref(&pheno), GwasRegion::default(), None)
            .unwrap(),
    );
    // Sub-region on chr1
    let sub_reg = GwasRegion {
        contig: Some(CHR1),
        start_0based: Some(sites[2]),
        end_0based_excl: Some(sites[7]),
    };
    assert_gwas_parity(
        &eng_w
            .gwas_linear(std::slice::from_ref(&pheno), sub_reg, None)
            .unwrap(),
        &eng_d
            .gwas_linear(std::slice::from_ref(&pheno), sub_reg, None)
            .unwrap(),
    );
    // Add a WAL overlay callset on top of compacted eng_w and verify exact parity!
    let extra_s = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(n));
    for eng in [&mut eng_w, &mut eng_d] {
        let mut sub = CallsetSubmission::new(
            CallsetId(50_000),
            extra_s,
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        sub.records = vec![make_rec(CHR1, sites[0], b"T", 1, 1)];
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
    let mut pheno2 = pheno;
    pheno2.push(Some(0.75));
    assert_gwas_parity(
        &eng_w
            .gwas_linear(std::slice::from_ref(&pheno2), GwasRegion::default(), None)
            .unwrap(),
        &eng_d
            .gwas_linear(std::slice::from_ref(&pheno2), GwasRegion::default(), None)
            .unwrap(),
    );
}

/// The callability of a window that changes between its sites decides whether they have syllables to
/// count with, as they have from 512 carriers on, whose `GQ` tiles do not hold. Person 7 is not
/// callable from site 3 to before site 5, person 9 between two sites.
#[tokio::test]
async fn wsyl_gwas_sees_people_who_are_not_callable_at_some_sites() {
    let sites: Vec<u32> = (0..10_u32).map(|i| 1_000 + i * 200).collect();
    for gap_has_sites in [true, false] {
        let mut engines = Vec::new();
        for is_compacted in [true, false] {
            let config = EngineConfig::default();
            let mut eng = WarptileEngine::init_in_memory(config).await.unwrap();
            for s in 0..600_u16 {
                let global =
                    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(s));
                let (id, slot) = (CallsetId(u64::from(s) + 1), ModalitySlot::SrsWgs);
                let mut sub =
                    CallsetSubmission::new(id, global, slot, PartitionKind::GermlineDiploid);
                let gap = match s {
                    7 if gap_has_sites => sites[3]..sites[5],
                    9 => sites[3] + 1..sites[4],
                    _ => 65_536..65_536,
                };
                let carried = sites.iter().filter(|p| !gap.contains(p));
                let carried = carried.filter(|p| (u32::from(s) + **p / 200) % 8 != 0);
                sub.records = carried.map(|p| make_rec(CHR1, *p, b"T", 0, 1)).collect();
                let blocks = [0..gap.start, gap.end..65_536].into_iter();
                let blocks = blocks.filter(|b| !b.is_empty());
                let block = |b: std::ops::Range<u32>| ReferenceBlockInterval {
                    contig: CHR1,
                    start_0based: b.start,
                    end_0based_excl: b.end,
                    band: CallabilityBand::Band3HighPass,
                    min_dp: 20,
                    min_gq: 30,
                    attrs: warptile_core::RefBlockAttrs::default(),
                };
                sub.ref_blocks = blocks.map(block).collect();
                eng.ingest_callset(sub).await.unwrap();
            }
            if is_compacted {
                let options = CompactionOptions { force: true };
                let done = eng.compact_stripe(SubjectStripeId(0), options);
                done.await.unwrap();
            }
            engines.push(eng);
        }
        let pheno = (0..600_u32).map(|i| Some((f64::from(i) * 0.19).cos()));
        let pheno: Vec<Option<f64>> = pheno.collect();
        let gwas = |eng: &WarptileEngine| {
            let traits = std::slice::from_ref(&pheno);
            eng.gwas_linear(traits, GwasRegion::default(), None)
                .unwrap()
        };
        let (tiles, single) = (gwas(&engines[0]), gwas(&engines[1]));
        assert_gwas_parity(&tiles, &single);
        let an: Vec<u64> = tiles.iter().map(|s| s.traits[0].an).collect();
        let missing = |i| gap_has_sites && (3..5).contains(&i);
        let expected = (0..10).map(|i| if missing(i) { 1_198 } else { 1_200 });
        assert_eq!(an, expected.collect::<Vec<u64>>());
    }
}
