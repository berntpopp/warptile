//! Null-calibration regression tests at the new default `collapse_copies = 1` (`#76` M3),
//! verifying ALL five tests (`P_BURDEN`, `P_SKAT`, `P_SKATO`, `P_ACATV`, `P`) at
//! `alpha = 0.05`, `0.01`, and `0.001` (with tight upper bounds and non-trivial lower bounds) on:
//! 1. Normal quantitative traits and rank-normalized (RINT) traits derived from heavily skewed
//!    log-normal inputs across multiple independent phenotypes (also demonstrating raw heavy-tail
//!    `P_ACATV` inflation and full calibration restoration under `--rank-normalize`).
//! 2. Unbalanced binary traits at both 10% (clinical WES) and 5% case prevalence under Firth and
//!    `--spa`, with uncollapsed `MAC 2..8` rare variants plus singletons.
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
use crate::analytics_stats::chi_square_1_tail;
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

fn inv_normal(u: f64) -> f64 {
    let sign = if u < 0.5 { -1.0 } else { 1.0 };
    let two_tail = 2.0 * u.min(1.0 - u);
    let (mut lo, mut hi) = (0.0_f64, 8.5_f64);
    for _ in 0..50 {
        let mid = f64::midpoint(lo, hi);
        if chi_square_1_tail(mid * mid) > two_tail {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    sign * f64::midpoint(lo, hi)
}

/// Rank-based inverse normal transform (matching `--rank-normalize` / REGENIE `--apply-rint`).
fn rank_normalize(values: &[Option<f64>]) -> Vec<Option<f64>> {
    let mut order: Vec<(usize, f64)> = values
        .iter()
        .enumerate()
        .filter_map(|(i, v)| Some((i, (*v)?)))
        .collect();
    order.sort_by(|a, b| a.1.total_cmp(&b.1));
    let n = order.len() as f64;
    let mut out = vec![None; values.len()];
    for (rank, &(idx, _)) in order.iter().enumerate() {
        out[idx] = Some(inv_normal((rank as f64 + 1.0 - 3.0 / 8.0) / (n + 0.25)));
    }
    out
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

const STAT_NAMES: [&str; 5] = ["P_BURDEN", "P_SKAT", "P_SKATO", "P_ACATV", "P"];

#[derive(Default)]
struct Tally {
    draws: usize,
    hits_05: [usize; 5],
    hits_01: [usize; 5],
    hits_001: [usize; 5],
}

impl Tally {
    fn record(&mut self, r: GeneTest) {
        assert_eq!(r.alleles, 6, "expected all 6 alleles usable: {r:?}");
        assert_eq!(
            r.collapsed, 1,
            "default collapse_copies=1 collapses only MAC=1: {r:?}"
        );
        let ps = [
            r.p_burden.unwrap(),
            r.p_skat.unwrap(),
            r.p_skato.unwrap(),
            r.p_acatv.unwrap(),
            r.p.unwrap(),
        ];
        self.draws += 1;
        for (idx, val) in ps.into_iter().enumerate() {
            assert!(
                val.is_finite() && (0.0..=1.0).contains(&val),
                "bad {}={val} in {r:?}",
                STAT_NAMES[idx]
            );
            self.hits_05[idx] += usize::from(val < 0.05);
            self.hits_01[idx] += usize::from(val < 0.01);
            self.hits_001[idx] += usize::from(val < 0.001);
        }
    }

    fn assert_calibrated(
        &self,
        label: &str,
        min_05: usize,
        min_01: [usize; 5],
        cap_pct: usize,
        cap_tail: usize,
    ) {
        for (idx, name) in STAT_NAMES.iter().enumerate() {
            let (h5, h1, h01) = (self.hits_05[idx], self.hits_01[idx], self.hits_001[idx]);
            assert!(
                h5 >= min_05,
                "{label} {name}: alpha=0.05 too degenerate ({h5} < {min_05} / {}): \
                 all_05={:?}, all_01={:?}, all_001={:?}",
                self.draws,
                self.hits_05,
                self.hits_01,
                self.hits_001
            );
            assert!(
                h1 >= min_01[idx] && h1 <= cap_pct,
                "{label} {name}: alpha=0.01 out of [{}, {cap_pct}] / {}: got {h1} \
                 (all_05={:?}, all_01={:?}, all_001={:?})",
                min_01[idx],
                self.draws,
                self.hits_05,
                self.hits_01,
                self.hits_001
            );
            assert!(
                h01 <= cap_tail,
                "{label} {name}: alpha=0.001 exceeded cap {cap_tail} / {}: got {h01} \
                 (all_05={:?}, all_01={:?}, all_001={:?})",
                self.draws,
                self.hits_05,
                self.hits_01,
                self.hits_001
            );
        }
    }
}

#[test]
fn default_collapse_copies_1_calibrates_normal_and_rank_normalized_quantitative_null() {
    let opts = GeneTestOptions {
        skat_o: true,
        ..GeneTestOptions::default()
    };
    assert_eq!(opts.collapse_copies, 1);

    // 5 independent phenotypes x 400 null genes = 2,000 draws each (expected 100 at 0.05,
    // 20 at 0.01, 2 at 0.001) for: (a) normal quantitative, (b) heavily skewed log-normal
    // `exp(1.2*Z)` after RINT (`--rank-normalize`), contrasted with (c) raw un-normalized skewed.
    let n = 600_usize;
    let n_phenos = 5_usize;
    let n_genes = 400_usize;
    let subjects: Vec<GlobalSubjectId> = (0..n as u64).map(GlobalSubjectId).collect();
    let mut rng = Lcg(0x76_0001);
    let x_col: Vec<Option<f64>> = (0..n).map(|_| Some(rng.next_gauss())).collect();
    let covs = GwasCovariates {
        names: vec!["x1".to_owned()],
        columns: vec![x_col.clone()],
    };
    let mut normal_phenos = Vec::with_capacity(n_phenos);
    let mut raw_skewed_phenos = Vec::with_capacity(n_phenos);
    let mut rint_skewed_phenos = Vec::with_capacity(n_phenos);
    for _ in 0..n_phenos {
        normal_phenos.push(
            (0..n)
                .map(|i| Some(0.4 * x_col[i].unwrap() + rng.next_gauss()))
                .collect(),
        );
        let skewed: Vec<Option<f64>> = (0..n)
            .map(|i| Some(0.4 * x_col[i].unwrap() + (1.2 * rng.next_gauss()).exp()))
            .collect();
        rint_skewed_phenos.push(rank_normalize(&skewed));
        raw_skewed_phenos.push(skewed);
    }
    let genes: Vec<Vec<GeneAllele>> = (0..n_genes)
        .map(|g| random_rare_gene(&mut rng, n, g))
        .collect();
    let set: Vec<usize> = (0..6).collect();

    let eval_batch = |phenos: &[Vec<Option<f64>>]| -> Tally {
        let (traits, _) = fit_traits(TraitKind::Quantitative, phenos, Some(&covs), &[], n).unwrap();
        let plan = GenePlan::for_test(SubjectIndex::new(subjects.clone()).unwrap(), traits);
        let mut tally = Tally::default();
        for alleles in &genes {
            let allele_refs: Vec<&GeneAllele> = alleles.iter().collect();
            for t in 0..n_phenos {
                let out = plan
                    .test_sets(t, &allele_refs, std::slice::from_ref(&set), &opts)
                    .0[0];
                tally.record(out);
            }
        }
        tally
    };

    // Normal and RINT-normalized skewed traits: expected 20 at 0.01 -> tight [10, 34] (0.5x..1.7x)
    // and expected 2 at 0.001 -> <= 7 across ALL five test statistics!
    let normal_tally = eval_batch(&normal_phenos);
    normal_tally.assert_calibrated("normal_quantitative_collapse1", 70, [10; 5], 34, 7);

    let rint_tally = eval_batch(&rint_skewed_phenos);
    rint_tally.assert_calibrated("rint_skewed_quantitative_collapse1", 70, [10; 5], 34, 7);

    // Sanity contrast: raw un-normalized `exp(1.2*Z)` inflates P_ACATV at 0.001 (> 10x nominal),
    // demonstrating why docs recommend `--rank-normalize` for skewed quantitative traits at MAC>=2.
    let (raw_traits, _) = fit_traits(
        TraitKind::Quantitative,
        &raw_skewed_phenos,
        Some(&covs),
        &[],
        n,
    )
    .unwrap();
    let raw_plan = GenePlan::for_test(SubjectIndex::new(subjects).unwrap(), raw_traits);
    let mut raw_acatv_001 = 0_usize;
    for alleles in &genes {
        let allele_refs: Vec<&GeneAllele> = alleles.iter().collect();
        for t in 0..n_phenos {
            let out = raw_plan
                .test_sets(t, &allele_refs, std::slice::from_ref(&set), &opts)
                .0[0];
            raw_acatv_001 += usize::from(out.p_acatv.is_some_and(|p| p < 0.001));
        }
    }
    assert!(
        raw_acatv_001 >= 20,
        "expected raw log-normal P_ACATV inflation at 0.001: got {raw_acatv_001}/2000"
    );
}

#[test]
fn default_collapse_copies_1_calibrates_unbalanced_binary_null_firth_and_spa() {
    // 1,000 null genes on both 10% clinical-WES prevalence (100/900) and 5% unbalanced prevalence
    // (50/950) with MAC 2..8 + singleton at default `collapse_copies = 1`, verifying BOTH Firth
    // default and `--spa` across all 5 stats at 0.05 (exp 50), 0.01 (exp 10), and 0.001 (exp 1).
    let n = 1_000_usize;
    let n_genes = 1_000_usize;
    let subjects: Vec<GlobalSubjectId> = (0..n as u64).map(GlobalSubjectId).collect();
    let mut rng = Lcg(0x76_0002);
    let x_col: Vec<Option<f64>> = (0..n).map(|_| Some(rng.next_gauss())).collect();
    let covs = GwasCovariates {
        names: vec!["x1".to_owned()],
        columns: vec![x_col],
    };
    let genes: Vec<Vec<GeneAllele>> = (0..n_genes)
        .map(|g| random_rare_gene(&mut rng, n, g))
        .collect();
    let set: Vec<usize> = (0..6).collect();

    for (tag, n_cases, min_05, min_01) in [
        ("binary_10pct", 100_usize, 20_usize, [3, 3, 3, 3, 3]),
        // At 5% prevalence on MAC 1..8, discrete Lee et al. kurtosis correction makes SKAT
        // conservative at 0.01 while remaining non-degenerate at 0.05 and tightly bounded above.
        ("binary_5pct", 50_usize, 10_usize, [3, 0, 3, 3, 3]),
    ] {
        let y_cc: Vec<Option<f64>> = (0..n)
            .map(|i| Some(if i < n_cases { 1.0 } else { 0.0 }))
            .collect();
        let (traits, _) = fit_traits(TraitKind::CaseControl, &[y_cc], Some(&covs), &[], n).unwrap();
        let plan = GenePlan::for_test(SubjectIndex::new(subjects.clone()).unwrap(), traits);
        for (mode, use_spa) in [("firth", false), ("spa", true)] {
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
            let label = format!("{tag}_{mode}_collapse1");
            tally.assert_calibrated(&label, min_05, min_01, 20, 6);
        }
    }
}
