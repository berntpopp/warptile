//! Differential oracle tests for compressive multi-trait batch PRS (`WarptileEngine::score_prs_batch`)
//! and multi-trait GWAS (`WarptileEngine::gwas_xty`) verified against a brute-force dense `f64`
//! matrix oracle within `1e-12` across Rare sites, Common LD-difflist sites (direct + complement),
//! multiple stripes, multiple windows, multiple modalities, and shredded subjects.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::too_many_lines
)]

use std::collections::BTreeMap;
use warptile_analytics::AnalyticsEngine;

use warptile_analytics::{BatchPrsTraitSpec, PrsOptions};
use warptile_catalog::{CallsetSubmission, CompactionOptions, EngineConfig, WarptileEngine};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocalSubjectId, LocusAnchor,
    ModalitySlot, PartitionKind, PhaseInfo, ReferenceBlockInterval, SubjectStripeId,
};

const CHR1: ContigId = ContigId(1);
const CHR2: ContigId = ContigId(2);
const TOL: f64 = 1e-12;

fn gt_het() -> GenotypeCall {
    GenotypeCall::diploid(Some(0), Some(1), false)
}

fn gt_hom() -> GenotypeCall {
    GenotypeCall::diploid(Some(1), Some(1), false)
}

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
        CoordSystemDigest::from_descriptor("GRCh38-matmul-test"),
        &anchor,
        &payload,
    )
}

fn snv_rec(c: ContigId, pos: u32, alt: &[u8], gt: GenotypeCall) -> CapsuleVariantRecord {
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
        partition: PartitionKind::GermlineDiploid,
        gt,
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq: 50,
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

fn ref_block(c: ContigId, start: u32, end: u32) -> ReferenceBlockInterval {
    ReferenceBlockInterval {
        contig: c,
        start_0based: start,
        end_0based_excl: end,
        band: CallabilityBand::Band3HighPass,
        min_dp: 20,
        min_gq: 30,
        attrs: warptile_core::RefBlockAttrs::default(),
    }
}

#[tokio::test]
async fn batch_prs_and_gwas_xty_match_dense_f64_oracle_across_rare_common_stripes_and_modalities() {
    let mut eng = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();

    // Sites across two contigs and two windows:
    // - s_common_anchor (CHR1:1_000): Common (>= 512 carriers)
    // - s_common_ld_dir (CHR1:1_050): Common, almost identical to anchor (direct LdDifflist)
    // - s_common_ld_cmp (CHR1:1_100): Common, high-AF near-complement pattern
    // - s_rare_1        (CHR1:1_200): Rare (~30 carriers)
    // - s_rare_w1       (CHR1:70_000): Rare in window 1
    // - s_chr2          (CHR2:5_000): Rare on contig 2
    let u_anchor = snv_uid(CHR1, 1_000, b"C");
    let u_ld_dir = snv_uid(CHR1, 1_050, b"G");
    let u_ld_cmp = snv_uid(CHR1, 1_100, b"T");
    let u_rare_1 = snv_uid(CHR1, 1_200, b"G");
    let u_win1_rare = snv_uid(CHR1, 70_000, b"C");
    let u_chr2 = snv_uid(CHR2, 5_000, b"T");
    let u_unmatched = snv_uid(CHR2, 99_999, b"G");

    // Dense oracle genotypes: (GlobalSubjectId, ModalitySlot, AlleleUid) -> dosage (0.0, 1.0, 2.0)
    let mut dense_by_mod: BTreeMap<(GlobalSubjectId, ModalitySlot, AlleleUid), f64> =
        BTreeMap::new();
    let mut next_cid = 1_u64;

    // Stripe 0: 540 subjects on SrsWgs (subject 539 will be shredded later!).
    for local in 0..540_u16 {
        let s = subj(0, local);
        let mut sub = CallsetSubmission::new(
            CallsetId(next_cid),
            s,
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        next_cid += 1;

        // Common anchor: 525 carriers (locals 0..525).
        if local < 525 {
            let hom = local % 4 == 0;
            sub.records.push(snv_rec(
                CHR1,
                1_000,
                b"C",
                if hom { gt_hom() } else { gt_het() },
            ));
            dense_by_mod.insert(
                (s, ModalitySlot::SrsWgs, u_anchor),
                if hom { 2.0 } else { 1.0 },
            );
        }
        // LD-correlated common site: differs from anchor on only 4 subjects (521..525 swapped with 525..529).
        let in_ld_dir = local < 521 || (525..529).contains(&local);
        if in_ld_dir {
            let hom = local % 5 == 0;
            sub.records.push(snv_rec(
                CHR1,
                1_050,
                b"G",
                if hom { gt_hom() } else { gt_het() },
            ));
            dense_by_mod.insert(
                (s, ModalitySlot::SrsWgs, u_ld_dir),
                if hom { 2.0 } else { 1.0 },
            );
        }
        // High-AF common site: 530 carriers (locals 10..540).
        if local >= 10 {
            let hom = local % 3 == 0;
            sub.records.push(snv_rec(
                CHR1,
                1_100,
                b"T",
                if hom { gt_hom() } else { gt_het() },
            ));
            dense_by_mod.insert(
                (s, ModalitySlot::SrsWgs, u_ld_cmp),
                if hom { 2.0 } else { 1.0 },
            );
        }
        // Rare site 1: 30 carriers.
        if local % 18 == 0 {
            let hom = local % 36 == 0;
            sub.records.push(snv_rec(
                CHR1,
                1_200,
                b"G",
                if hom { gt_hom() } else { gt_het() },
            ));
            dense_by_mod.insert(
                (s, ModalitySlot::SrsWgs, u_rare_1),
                if hom { 2.0 } else { 1.0 },
            );
        }
        // Rare site in window 1: 20 carriers.
        if local < 20 {
            sub.records.push(snv_rec(CHR1, 70_000, b"C", gt_het()));
            dense_by_mod.insert((s, ModalitySlot::SrsWgs, u_win1_rare), 1.0);
        }
        // Contig 2 site: 15 carriers.
        if local < 15 {
            let hom = local % 2 == 0;
            sub.records.push(snv_rec(
                CHR2,
                5_000,
                b"T",
                if hom { gt_hom() } else { gt_het() },
            ));
            dense_by_mod.insert(
                (s, ModalitySlot::SrsWgs, u_chr2),
                if hom { 2.0 } else { 1.0 },
            );
        }

        sub.ref_blocks.push(ref_block(CHR1, 900, 1_500));
        sub.ref_blocks.push(ref_block(CHR1, 69_900, 70_100));
        sub.ref_blocks.push(ref_block(CHR2, 4_900, 5_100));
        eng.ingest_callset(sub).await.unwrap();
    }

    // Higher-precedence HiFiWgs modality on stripe 0 subjects 0..5 with DIFFERENT genotypes!
    for local in 0..5_u16 {
        let s = subj(0, local);
        let mut hifi = CallsetSubmission::new(
            CallsetId(next_cid),
            s,
            ModalitySlot::HiFiWgs,
            PartitionKind::GermlineDiploid,
        );
        next_cid += 1;
        hifi.records.push(snv_rec(CHR1, 1_200, b"G", gt_hom()));
        dense_by_mod.insert((s, ModalitySlot::HiFiWgs, u_rare_1), 2.0);
        hifi.ref_blocks.push(ref_block(CHR1, 900, 1_500));
        eng.ingest_callset(hifi).await.unwrap();
    }

    // Stripe 1: 10 subjects on SrsWgs carrying u_rare_1 and u_chr2.
    for local in 0..10_u16 {
        let s = subj(1, local);
        let mut sub = CallsetSubmission::new(
            CallsetId(next_cid),
            s,
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        next_cid += 1;
        if local < 4 {
            sub.records.push(snv_rec(CHR1, 1_200, b"G", gt_het()));
            dense_by_mod.insert((s, ModalitySlot::SrsWgs, u_rare_1), 1.0);
        }
        if local < 6 {
            sub.records.push(snv_rec(CHR2, 5_000, b"T", gt_hom()));
            dense_by_mod.insert((s, ModalitySlot::SrsWgs, u_chr2), 2.0);
        }
        sub.ref_blocks.push(ref_block(CHR1, 900, 1_500));
        sub.ref_blocks.push(ref_block(CHR2, 4_900, 5_100));
        eng.ingest_callset(sub).await.unwrap();
    }

    let stripes = eng.known_stripes();
    eng.compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await
        .unwrap();
    eng.flush().await.unwrap();

    // Shred subject (0, 539) to verify shredded subjects are cleanly excluded from matmul.
    let shredded = subj(0, 539);
    eng.shred_and_scrub_subject(shredded).await.unwrap();

    let traits = vec![
        BatchPrsTraitSpec {
            name: "BMI".to_owned(),
            weights: vec![
                (u_anchor, 0.35),
                (u_ld_dir, -0.125),
                (u_rare_1, 1.75),
                (u_unmatched, 9.9),
            ],
        },
        BatchPrsTraitSpec {
            name: "HDL".to_owned(),
            weights: vec![(u_ld_cmp, 0.42), (u_win1_rare, -0.8), (u_chr2, 0.65)],
        },
        BatchPrsTraitSpec {
            name: "CAD".to_owned(),
            weights: vec![
                (u_anchor, -0.2),
                (u_ld_cmp, 0.15),
                (u_rare_1, 0.5),
                (u_chr2, -1.1),
            ],
        },
    ];

    // Check BOTH modality = Some(SrsWgs) AND modality = None (precedence-resolved HiFiWgs > SrsWgs)!
    for modality in [Some(ModalitySlot::SrsWgs), None] {
        // Stripe 1 has no genotype at CHR1:70_000; the dense matrix holds 0 there.
        let options = PrsOptions {
            mean_imputation: false,
        };
        let prs = eng
            .score_prs_batch_with(&traits, modality, options)
            .unwrap();
        // One missing genotype for each of the ten stripe-1 subjects.
        assert_eq!(prs.missing_genotypes.iter().sum::<u64>(), 10);
        assert_eq!(prs.trait_names, vec!["BMI", "HDL", "CAD"]);
        assert_eq!(prs.subjects.len(), 539 + 10);
        assert!(!prs.subjects.contains(&shredded));
        assert_eq!(prs.matched_alleles_per_trait, vec![3, 3, 4]);

        // HiFi outranks short reads where it has calls: the four sites within CHR1:900-1500.
        let winning_mod = |s: GlobalSubjectId, uid: AlleleUid| -> ModalitySlot {
            if let Some(m) = modality {
                m
            } else if s.stripe_id().unwrap() == SubjectStripeId(0)
                && s.local_id().0 < 5
                && uid != u_win1_rare
                && uid != u_chr2
            {
                ModalitySlot::HiFiWgs
            } else {
                ModalitySlot::SrsWgs
            }
        };

        for (s_idx, &s) in prs.subjects.iter().enumerate() {
            for (t_idx, spec) in traits.iter().enumerate() {
                let expected: f64 = spec
                    .weights
                    .iter()
                    .map(|&(uid, w)| {
                        let d = dense_by_mod
                            .get(&(s, winning_mod(s, uid), uid))
                            .copied()
                            .unwrap_or(0.0);
                        d * w
                    })
                    .sum();
                let got = prs.scores[s_idx][t_idx];
                assert!(
                    (got - expected).abs() <= TOL,
                    "PRS mismatch subj={s:?} trait={t_idx} mod={modality:?}: got={got} expected={expected}"
                );
            }
        }

        // Multi-trait GWAS X^T * Y with 3 continuous phenotypes (signed positive & negative values).
        let n_subj = prs.subjects.len();
        let phenotypes: Vec<Vec<f64>> = (0..3_usize)
            .map(|t| {
                (0..n_subj)
                    .map(|i| {
                        let x = f64::from(u32::try_from(i + 1).unwrap());
                        let k = f64::from(u32::try_from(t + 1).unwrap());
                        (x * 0.13 * k).sin() * 2.5 - 0.3 * k
                    })
                    .collect()
            })
            .collect();

        // Genome-wide gwas_xty.
        let gwas_all = eng
            .gwas_xty(&phenotypes, None, None, None, modality)
            .unwrap();
        assert_eq!(gwas_all.len(), 6);
        for site in &gwas_all {
            for (t_idx, pheno) in phenotypes.iter().enumerate() {
                let expected: f64 = prs
                    .subjects
                    .iter()
                    .enumerate()
                    .map(|(s_idx, &s)| {
                        let wm = winning_mod(s, site.allele_uid);
                        let d = dense_by_mod
                            .get(&(s, wm, site.allele_uid))
                            .copied()
                            .unwrap_or(0.0);
                        d * pheno[s_idx]
                    })
                    .sum();
                let got = site.xty[t_idx];
                assert!(
                    (got - expected).abs() <= TOL,
                    "GWAS X^T Y mismatch at {:?}:{} trait={t_idx} mod={modality:?}: got={got} expected={expected}",
                    site.contig,
                    site.pos_0based
                );
            }
        }

        // Contig + coordinate range filtered gwas_xty: CHR1 [1_020, 1_150) -> only u_ld_dir & u_ld_cmp!
        let gwas_slice = eng
            .gwas_xty(&phenotypes, Some(CHR1), Some(1_020), Some(1_150), modality)
            .unwrap();
        assert_eq!(gwas_slice.len(), 2);
        assert_eq!(gwas_slice[0].allele_uid, u_ld_dir);
        assert_eq!(gwas_slice[1].allele_uid, u_ld_cmp);
    }

    // Error validation: non-finite weight & mismatched phenotype length.
    let bad_trait = [BatchPrsTraitSpec {
        name: "BAD".to_owned(),
        weights: vec![(u_anchor, f64::NAN)],
    }];
    assert!(eng.score_prs_batch(&bad_trait, None).is_err());
    assert!(
        eng.gwas_xty(&[vec![1.0, 2.0]], None, None, None, None)
            .is_err()
    );
    assert!(
        eng.gwas_xty(&[vec![f64::INFINITY; 549]], None, None, None, None)
            .is_err()
    );
}
