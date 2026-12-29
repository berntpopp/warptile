//! Null-calibration regression tests at the new default `collapse_copies = 1` (`#76` M3),
//! covering skewed quantitative traits and unbalanced binary traits (Firth and `--spa`) with
//! uncollapsed `MAC 2..8` rare variants plus singletons.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss
)]

use super::*;
use crate::analytics_case_control::{TraitKind, fit_traits};
use crate::analytics_covariates::GwasCovariates;
use crate::analytics_sites::SubjectIndex;
use warptile_core::{AlleleUid, GlobalSubjectId};

struct Lcg(u64);

impl Lcg {
    fn next_u64(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        self.0
    }

    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) / ((1_u64 << 53) as f64)
    }

    fn next_usize(&mut self, bound: usize) -> usize {
        ((self.next_u64() >> 33) as usize) % bound
    }

    fn next_gauss(&mut self) -> f64 {
        let u1 = self.next_f64().clamp(1e-12, 1.0 - 1e-12);
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }
}

/// Builds a synthetic null gene with 5 rare variants (`MAC 2..8`) + 1 singleton (`MAC = 1`),
/// ensuring `ALLELES == 6` and `COLLAPSED == 1` under the default `collapse_copies = 1`.
fn random_rare_gene(rng: &mut Lcg, n: usize, gene_idx: usize) -> Vec<GeneAllele> {
    let macs = [1_usize, 2, 3, 4, 6, 8];
    let mut alleles = Vec::with_capacity(macs.len());
    for (v_idx, &mac) in macs.iter().enumerate() {
        let mut chosen = Vec::with_capacity(mac);
        while chosen.len() < mac {
            let s = rng.next_usize(n) as u32;
            if !chosen.contains(&s) {
                chosen.push(s);
            }
        }
        chosen.sort_unstable();
        let carriers: Vec<(u32, u8)> = chosen.into_iter().map(|s| (s, 1)).collect();
        let mut uid_bytes = [0_u8; 64];
        uid_bytes[0] = (gene_idx & 0xff) as u8;
        uid_bytes[1] = ((gene_idx >> 8) & 0xff) as u8;
        uid_bytes[2] = v_idx as u8;
        alleles.push(GeneAllele {
            pos_0based: (gene_idx as u32) * 1_000 + (v_idx as u32) * 10,
            allele_uid: AlleleUid::from_bytes(uid_bytes).unwrap(),
            carriers,
            missing: Vec::new(),
            absent: Vec::new(),
            haploid: Vec::new(),
            true_haploid: Vec::new(),
            phased_hap: Vec::new(),
        });
    }
    alleles
}

#[derive(Default)]
struct Tally {
    draws: usize,
    bur_01: usize,
    skat_01: usize,
    skato_01: usize,
    acatv_01: usize,
    p_01: usize,
    skato_001: usize,
    p_001: usize,
}

impl Tally {
    fn record(&mut self, r: GeneTest) {
        assert_eq!(r.alleles, 6, "expected all 6 alleles usable: {r:?}");
        assert_eq!(
            r.collapsed, 1,
            "default collapse_copies=1 collapses only MAC=1: {r:?}"
        );
        for p in [r.p_burden, r.p_skat, r.p_acatv, r.p_skato, r.p] {
            let val = p.unwrap();
            assert!(
                val.is_finite() && (0.0..=1.0).contains(&val),
                "bad p={val} in {r:?}"
            );
        }
        self.draws += 1;
        self.bur_01 += usize::from(r.p_burden.unwrap() < 0.01);
        self.skat_01 += usize::from(r.p_skat.unwrap() < 0.01);
        self.skato_01 += usize::from(r.p_skato.unwrap() < 0.01);
        self.acatv_01 += usize::from(r.p_acatv.unwrap() < 0.01);
        self.p_01 += usize::from(r.p.unwrap() < 0.01);
        self.skato_001 += usize::from(r.p_skato.unwrap() < 0.001);
        self.p_001 += usize::from(r.p.unwrap() < 0.001);
    }

    fn assert_calibrated(&self, label: &str, cap_pct: usize, cap_tail: usize) {
        assert!(
            self.bur_01 <= cap_pct
                && self.skat_01 <= cap_pct
                && self.skato_01 <= cap_pct
                && self.acatv_01 <= cap_pct
                && self.p_01 <= cap_pct,
            "{label}: alpha=0.01 inflated (cap {cap_pct}/{}): bur={} skat={} skato={} acatv={} p={}",
            self.draws,
            self.bur_01,
            self.skat_01,
            self.skato_01,
            self.acatv_01,
            self.p_01
        );
        assert!(
            self.skato_001 <= cap_tail && self.p_001 <= cap_tail,
            "{label}: alpha=0.001 inflated (cap {cap_tail}/{}): skato={} p={}",
            self.draws,
            self.skato_001,
            self.p_001
        );
    }
}

#[test]
fn default_collapse_copies_1_calibrates_skewed_quantitative_null() {
    let opts = GeneTestOptions {
        skat_o: true,
        ..GeneTestOptions::default()
    };
    assert_eq!(opts.collapse_copies, 1);

    let n = 600_usize;
    let n_genes = 500_usize;
    let subjects: Vec<GlobalSubjectId> = (0..n as u64).map(GlobalSubjectId).collect();
    let mut rng = Lcg(0x76_0001);
    let x_col: Vec<Option<f64>> = (0..n).map(|_| Some(rng.next_gauss())).collect();
    let covs = GwasCovariates {
        names: vec!["x1".to_owned()],
        columns: vec![x_col.clone()],
    };
    // Right-skewed quantitative trait (`Z + 0.25*(Z^2 - 1)` + covariate effect, excess kurtosis > 0).
    let y_skewed: Vec<Option<f64>> = (0..n)
        .map(|i| {
            let z = rng.next_gauss();
            Some(0.4 * x_col[i].unwrap() + z + 0.25 * (z * z - 1.0))
        })
        .collect();
    let (traits, _) =
        fit_traits(TraitKind::Quantitative, &[y_skewed], Some(&covs), &[], n).unwrap();
    let plan = GenePlan::for_test(SubjectIndex::new(subjects).unwrap(), traits);
    let set: Vec<usize> = (0..6).collect();
    let mut tally = Tally::default();
    for g in 0..n_genes {
        let alleles = random_rare_gene(&mut rng, n, g);
        let allele_refs: Vec<&GeneAllele> = alleles.iter().collect();
        let out = plan
            .test_sets(0, &allele_refs, std::slice::from_ref(&set), &opts)
            .0[0];
        tally.record(out);
    }
    // Expected ~5/500 at 0.01 (cap 16) and ~0.5/500 at 0.001 (cap 5).
    tally.assert_calibrated("skewed_quantitative_collapse1", 16, 5);
}

#[test]
fn default_collapse_copies_1_calibrates_unbalanced_binary_null_firth_and_spa() {
    // 5% case-control prevalence (50 cases / 950 controls) with MAC 2..8 + singleton at default
    // `collapse_copies = 1`, verifying BOTH Firth default and `--spa` calibration.
    let n = 1_000_usize;
    let n_genes = 250_usize;
    let subjects: Vec<GlobalSubjectId> = (0..n as u64).map(GlobalSubjectId).collect();
    let mut rng = Lcg(0x76_0002);
    let x_col: Vec<Option<f64>> = (0..n).map(|_| Some(rng.next_gauss())).collect();
    let covs = GwasCovariates {
        names: vec!["x1".to_owned()],
        columns: vec![x_col],
    };
    let y_cc: Vec<Option<f64>> = (0..n)
        .map(|i| Some(if i < 50 { 1.0 } else { 0.0 }))
        .collect();
    let (traits, _) = fit_traits(TraitKind::CaseControl, &[y_cc], Some(&covs), &[], n).unwrap();
    let plan = GenePlan::for_test(SubjectIndex::new(subjects).unwrap(), traits);
    let set: Vec<usize> = (0..6).collect();
    let genes: Vec<Vec<GeneAllele>> = (0..n_genes)
        .map(|g| random_rare_gene(&mut rng, n, g))
        .collect();

    for (label, use_spa) in [
        ("unbalanced_binary_firth_collapse1", false),
        ("unbalanced_binary_spa_collapse1", true),
    ] {
        let opts = GeneTestOptions {
            skat_o: true,
            spa: use_spa,
            ..GeneTestOptions::default()
        };
        assert_eq!(opts.collapse_copies, 1);
        let mut tally = Tally::default();
        for alleles in &genes {
            let allele_refs: Vec<&GeneAllele> = alleles.iter().collect();
            let out = plan
                .test_sets(0, &allele_refs, std::slice::from_ref(&set), &opts)
                .0[0];
            tally.record(out);
        }
        // Expected ~2.5/250 at 0.01 (cap 10) and ~0.25/250 at 0.001 (cap 3).
        tally.assert_calibrated(label, 10, 3);
    }
}
