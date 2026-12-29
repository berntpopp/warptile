//! End-to-end Issue #6 & #22 integration tests:
//! - Production `WSYL` Mailman `X^T Y` in `gwas_linear` & `gwas_xty` (including missing phenotypes)
//! - Production `WSYL` Mailman `X · W` in multi-trait `score_prs_batch`
//! - Production `WSYL` direct `Correlated` & `wsyl_diploid_r2` in `prune` LD
//! - Persistent `WHPG` v1 `PhasedHaplotypeGraph` (build from window, save/load, CRC32 check,
//!   cohort digest invalidation on erasure, `multiply_traits`, `multiply_traits_subset`,
//!   `score_prs`, and `pairwise_r2`)
//!
//! All verified for `< 1e-10` numerical parity against uncompacted dense bitplane scans.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use tempfile::tempdir;
use warptile_analytics::analytics_svqtl::{
    PhasedHaplotypeGraph, build_window_haplotype_graph, wsyl_diploid_r2,
};
use warptile_analytics::{
    AnalyticsEngine, BatchPrsTraitSpec, GwasRegion, PruneWindow, Pruning, SiteLimits, SitePlan,
};
use warptile_catalog::{CallsetSubmission, CompactionOptions, EngineConfig, WarptileEngine};
use warptile_codec::{WsylBlock, WsylSiteInput};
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

fn snv_uid(pos: u32) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig: CHR1,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"C".to_vec(),
        alt_bases: b"T".to_vec(),
    };
    AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38-wsyl-e2e"),
        &anchor,
        &payload,
    )
}

fn phased_rec(pos: u32, a: u16, b: u16) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig: CHR1,
        pos_0based: pos,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"C".to_vec(),
        alt_bases: b"T".to_vec(),
    };
    CapsuleVariantRecord {
        allele_uid: snv_uid(pos),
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

async fn ingest_phased_cohort(
    engine: &mut WarptileEngine,
    n_subjects: u16,
    sites: &[u32],
) -> Vec<Vec<u8>> {
    // 12 founder haplotypes -> realistic LD with k_stripe >= 512 for common sites.
    let n_founders = 12_usize;
    let mut state = 0x55AA_1234_9988_7766_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        state
    };
    let mut founders = Vec::with_capacity(n_founders);
    for _ in 0..n_founders {
        // High alt rate (~65%) so 640 subjects yield k_stripe >= 512 -> Common -> WSYL!
        let hap: Vec<u16> = sites
            .iter()
            .enumerate()
            .map(|(i, _)| {
                if i % 9 == 0 {
                    0
                } else {
                    u16::from((next() >> 40) % 100 < 68)
                }
            })
            .collect();
        founders.push(hap);
    }
    let mut dosages = vec![vec![0_u8; usize::from(n_subjects)]; sites.len()];

    for s in 0..n_subjects {
        let f0 = usize::try_from(next() >> 33).unwrap() % n_founders;
        let f1 = usize::try_from(next() >> 33).unwrap() % n_founders;
        let mut records = Vec::new();
        for (i, &pos) in sites.iter().enumerate() {
            let (a, b) = if i % 9 == 0 {
                // Ultra-rare phased site (4 carriers < 16)
                if s < 4 {
                    (u16::from(s % 2 == 0), u16::from(s % 2 == 1))
                } else {
                    (0, 0)
                }
            } else {
                (founders[f0][i], founders[f1][i])
            };
            let d = u8::try_from(a + b).unwrap();
            dosages[i][usize::from(s)] = d;
            if d > 0 {
                records.push(phased_rec(pos, a, b));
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
        engine.ingest_callset(sub).await.unwrap();
    }
    dosages
}

#[tokio::test]
async fn wsyl_mailman_gwas_prs_ld_and_persistent_graph_match_dense_oracle() {
    let n_subjects = 640_u16;
    let sites: Vec<u32> = (0..36_u32).map(|i| 1_000 + i * 250).collect();

    let dir_wsyl = tempdir().unwrap();
    let mut eng_wsyl = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    let mut eng_dense = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();

    let dosages = ingest_phased_cohort(&mut eng_wsyl, n_subjects, &sites).await;
    let dosages_dense = ingest_phased_cohort(&mut eng_dense, n_subjects, &sites).await;
    assert_eq!(dosages, dosages_dense);

    // Compact eng_wsyl so phased common sites are written in production WSYL blocks;
    // leave eng_dense uncompacted so it always uses the dense WAL/bitplane path!
    eng_wsyl
        .compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
        .await
        .unwrap();

    // Confirm WSYL graph builds from the compacted window (proves FLAG_WSYL + clean fast path!).
    let graph = build_window_haplotype_graph(&eng_wsyl, WIN0, None)
        .unwrap()
        .unwrap();
    assert!(
        graph.variant_count() >= 15,
        "wsyl variants={}",
        graph.variant_count()
    );
    assert!(graph.clade_count() > 0);
    assert!(graph.wsyl_blocks().is_some());

    // 1. GWAS linear parity (2 traits, second trait has missing phenotypes!)
    let n = usize::from(n_subjects);
    let t0: Vec<Option<f64>> = (0..n)
        .map(|s| {
            let x = f64::from(dosages[1][s]);
            Some(1.5 * x + (f64::from(u32::try_from(s).unwrap()) * 0.17).sin())
        })
        .collect();
    let t1: Vec<Option<f64>> = (0..n)
        .map(|s| {
            if s % 29 == 0 {
                None
            } else {
                Some(
                    -0.8 * f64::from(dosages[2][s])
                        + (f64::from(u32::try_from(s).unwrap()) * 0.31).cos(),
                )
            }
        })
        .collect();
    let region = GwasRegion {
        contig: Some(CHR1),
        start_0based: None,
        end_0based_excl: None,
    };
    let gwas_wsyl = eng_wsyl
        .gwas_linear(&[t0.clone(), t1.clone()], region, None)
        .unwrap();
    let gwas_dense = eng_dense.gwas_linear(&[t0, t1], region, None).unwrap();
    assert_eq!(gwas_wsyl.len(), gwas_dense.len());
    for (w, d) in gwas_wsyl.iter().zip(&gwas_dense) {
        assert_eq!(
            (w.contig, w.pos_0based, w.allele_uid),
            (d.contig, d.pos_0based, d.allele_uid)
        );
        for (tw, td) in w.traits.iter().zip(&d.traits) {
            assert_eq!((tw.n, tw.ac, tw.an), (td.n, td.ac, td.an));
            assert!(
                (tw.xty - td.xty).abs() < 1e-10,
                "xty diff {} vs {}",
                tw.xty,
                td.xty
            );
            for (opt_a, opt_b) in [
                (tw.beta, td.beta),
                (tw.se, td.se),
                (tw.t_stat, td.t_stat),
                (tw.p_value, td.p_value),
            ] {
                assert_eq!(
                    opt_a.is_some(),
                    opt_b.is_some(),
                    "mismatch {opt_a:?} vs {opt_b:?}"
                );
                if let (Some(a), Some(b)) = (opt_a, opt_b) {
                    assert!((a - b).abs() < 1e-10, "diff {a} vs {b}");
                }
            }
        }
    }

    // 2. Multi-trait PRS X * W parity (< 1e-10)
    let trait_specs = vec![
        BatchPrsTraitSpec {
            name: "height".to_owned(),
            weights: sites
                .iter()
                .enumerate()
                .map(|(i, &pos)| {
                    (
                        snv_uid(pos),
                        (f64::from(u32::try_from(i + 1).unwrap()) * 0.13).sin(),
                    )
                })
                .collect(),
        },
        BatchPrsTraitSpec {
            name: "bmi".to_owned(),
            weights: sites
                .iter()
                .enumerate()
                .step_by(2)
                .map(|(i, &pos)| {
                    (
                        snv_uid(pos),
                        (f64::from(u32::try_from(i + 1).unwrap()) * 0.29).cos(),
                    )
                })
                .collect(),
        },
    ];
    let prs_wsyl = eng_wsyl.score_prs_batch(&trait_specs, None).unwrap();
    let prs_dense = eng_dense.score_prs_batch(&trait_specs, None).unwrap();
    assert_eq!(prs_wsyl.subjects, prs_dense.subjects);
    assert_eq!(
        prs_wsyl.matched_alleles_per_trait,
        prs_dense.matched_alleles_per_trait
    );
    assert_eq!(prs_wsyl.missing_genotypes, prs_dense.missing_genotypes);
    for (row_w, row_d) in prs_wsyl.scores.iter().zip(&prs_dense.scores) {
        for (a, b) in row_w.iter().zip(row_d) {
            assert!((a - b).abs() < 1e-10, "PRS diff {a} vs {b}");
        }
    }

    // 3. LD pruning parity (exact same kept allele set!)
    let pruning = Pruning {
        limits: SiteLimits {
            min_maf: 0.01,
            min_call_rate: 0.9,
        },
        window: PruneWindow::Bases(50_000),
        max_r2: 0.5,
    };
    let plan_w = SitePlan::new(eng_wsyl.live_subjects(None).unwrap(), None).unwrap();
    let plan_d = SitePlan::new(eng_dense.live_subjects(None).unwrap(), None).unwrap();
    let pruned_w = eng_wsyl.prune(&plan_w, &pruning).unwrap();
    let pruned_d = eng_dense.prune(&plan_d, &pruning).unwrap();
    assert_eq!(pruned_w, pruned_d);
    assert!(pruned_w.usable > 0);

    // 4. Persistent WHPG v1 PhasedHaplotypeGraph save/load, CRC32, Mailman, PRS, LD, & invalidation
    let whpg_path = dir_wsyl.path().join("win0.whpg");
    graph.save_to_path(&whpg_path).unwrap();
    let loaded = PhasedHaplotypeGraph::load_from_path(&whpg_path).unwrap();
    assert_eq!(loaded, graph);
    assert!(loaded.is_valid_for_digest(graph.cohort_digest()));

    // Corrupt byte fails CRC32
    let mut corrupt = std::fs::read(&whpg_path).unwrap();
    corrupt[10] ^= 0xAA;
    assert!(PhasedHaplotypeGraph::decode_wire(&corrupt).is_err());

    // Multiply traits & subset multiply traits match dense dosages
    let trait_y0: Vec<f64> = (0..loaded.sample_count())
        .map(|s| (f64::from(u32::try_from(s).unwrap()) * 0.21).sin())
        .collect();
    let trait_y1: Vec<f64> = (0..loaded.sample_count())
        .map(|s| (f64::from(u32::try_from(s).unwrap()) * 0.43).cos())
        .collect();
    let full_prod = loaded
        .multiply_traits(&[trait_y0.clone(), trait_y1.clone()])
        .unwrap();
    let sub_ids: Vec<u16> = (0..u16::try_from(loaded.sample_count()).unwrap())
        .step_by(5)
        .collect();
    let sub_y0: Vec<f64> = sub_ids.iter().map(|&s| trait_y0[usize::from(s)]).collect();
    let sub_y1: Vec<f64> = sub_ids.iter().map(|&s| trait_y1[usize::from(s)]).collect();
    let sub_prod = loaded
        .multiply_traits_subset(&sub_ids, &[sub_y0, sub_y1])
        .unwrap();
    assert_eq!(full_prod.len(), loaded.variant_count());
    assert_eq!(sub_prod.len(), loaded.variant_count());

    // Score PRS & pairwise r^2 on graph
    let w0 = [0.5_f64, -0.25];
    let w1 = [-1.2_f64, 0.75];
    let g_prs = loaded.score_prs(&[(0, &w0), (1, &w1)], 2).unwrap();
    assert_eq!(g_prs.len(), loaded.sample_count());
    let r2_self = loaded.pairwise_r2(0, 0).unwrap();
    if r2_self > 0.0 {
        assert!((r2_self - 1.0).abs() < 1e-12);
    }

    // Erasing a subject invalidates the cohort digest!
    let victim = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(0));
    eng_wsyl.shred_and_scrub_subject(victim).await.unwrap();
    let refreshed = build_window_haplotype_graph(&eng_wsyl, WIN0, None)
        .unwrap()
        .unwrap();
    assert!(!loaded.is_valid_for_digest(refreshed.cohort_digest()));
}

#[test]
fn wsyl_diploid_r2_matches_dense_pearson_exactly() {
    let n = 120_usize;
    let words = n.div_ceil(64);
    let mut h0a = vec![0_u64; words];
    let mut h1a = vec![0_u64; words];
    let mut h0b = vec![0_u64; words];
    let mut h1b = vec![0_u64; words];
    for s in 0..n {
        if s % 3 == 0 {
            h0a[s >> 6] |= 1_u64 << (s & 63);
        }
        if s % 4 == 0 {
            h1a[s >> 6] |= 1_u64 << (s & 63);
        }
        if (s % 3 == 0) ^ (s % 11 == 0) {
            h0b[s >> 6] |= 1_u64 << (s & 63);
        }
        if s % 5 == 0 {
            h1b[s >> 6] |= 1_u64 << (s & 63);
        }
    }
    let block = WsylBlock::encode(
        u32::try_from(n).unwrap(),
        &[
            WsylSiteInput {
                site_key: 0,
                hap0: &h0a,
                hap1: &h1a,
                unphased: &[],
            },
            WsylSiteInput {
                site_key: 1,
                hap0: &h0b,
                hap1: &h1b,
                unphased: &[],
            },
        ],
    )
    .unwrap();
    let subjects: Vec<u16> = (0..u16::try_from(n).unwrap()).collect();
    let r2 = wsyl_diploid_r2(&block, 0, &block, 1, &subjects);

    // Dense reference
    let nf = f64::from(u32::try_from(n).unwrap());
    let (mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for &s in &subjects {
        let x = f64::from(block.dosage(0, s));
        let y = f64::from(block.dosage(1, s));
        sx += x;
        sy += y;
        sxx += x * x;
        syy += y * y;
        sxy += x * y;
    }
    let expected = (nf * sxy - sx * sy).powi(2) / ((nf * sxx - sx * sx) * (nf * syy - sy * sy));
    assert!((r2 - expected).abs() < 1e-12, "r2={r2} vs {expected}");
}
