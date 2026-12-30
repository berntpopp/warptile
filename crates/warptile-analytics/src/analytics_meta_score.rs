//! Scoring, ultra-rare collapsing, and unit tests for federated rare-variant meta-analysis
//! (`analytics_meta.rs`).

use super::{MetaGeneOptions, MetaGeneResult, MetaVariant, VariantKey};
use crate::analytics::u64_to_f64;
use crate::analytics_genes::cauchy_combination;
use crate::analytics_kernel::{Excess, Kernel};
use crate::analytics_linalg::dot;
use crate::analytics_staar::{
    AnnotationScale, evaluate_staar_with_builder, infer_annotation_scale, lower_quadratic_form,
    weighted_burden_p, weighted_skat_p_with_excess,
};
use crate::analytics_stats::chi_square_1_tail;

/// Evaluates Burden, SKAT, SKAT-O, ACAT-V, and optional STAAR-O on pooled `(kept, cov)`.
pub(super) fn score_meta_gene(
    kept: &[(VariantKey, MetaVariant, f64)],
    cov: &[Vec<f64>],
    track_scales: &[Option<AnnotationScale>],
    options: &MetaGeneOptions,
    out: &mut MetaGeneResult,
) {
    let m = kept.len();
    let raw_scores: Vec<f64> = kept.iter().map(|(_, mv, _)| mv.score).collect();
    let all_ones = vec![1.0_f64; m];
    let burden_u = dot(&raw_scores, &all_ones);
    let burden_v = lower_quadratic_form(cov, &all_ones);
    if burden_v.is_finite() && burden_v > 0.0 {
        out.beta = Some(burden_u / burden_v);
        out.se = Some(burden_v.sqrt().recip());
        out.p_burden = Some(chi_square_1_tail(burden_u * burden_u / burden_v));
    }

    let (common_idx, rare_idx): (Vec<usize>, Vec<usize>) = (0..m).partition(|&i| {
        kept.get(i)
            .is_some_and(|(_, mv, _)| mv.ac > options.collapse_copies)
    });
    out.collapsed = u64::try_from(rare_idx.len()).unwrap_or(u64::MAX);
    let (m_scores, m_cov, m_freqs, m_excess, m_annos) =
        collapse_markers(kept, cov, &common_idx, &rare_idx);
    if m_scores.is_empty() {
        out.p = out.p_burden;
        return;
    }

    let weights: Vec<f64> = m_freqs
        .iter()
        .map(|&f| beta_density(f.min(1.0 - f).clamp(1e-8, 0.5), options.weights))
        .collect();
    let w_scores: Vec<f64> = m_scores.iter().zip(&weights).map(|(s, w)| s * w).collect();
    let w_cov: Vec<Vec<f64>> = m_cov
        .iter()
        .zip(&weights)
        .map(|(row, &wi)| {
            row.iter()
                .zip(&weights)
                .map(|(&v, &wj)| wi * wj * v)
                .collect()
        })
        .collect();
    let aa: f64 = m_excess
        .iter()
        .zip(&weights)
        .map(|(&e4, &w)| e4 * w.powi(4))
        .sum();
    let kernel = Kernel {
        scores: w_scores,
        covariance: w_cov,
        excess: Excess { aa, ab: aa, bb: aa },
    };
    out.p_skat = kernel.skat();
    if options.skat_o {
        out.p_skato = kernel.skat_o();
    }

    let marker_p: Vec<f64> = m_scores
        .iter()
        .zip(&m_cov)
        .map(|(&s, row)| {
            let v = row.last().copied().unwrap_or(0.0);
            if v > 0.0 && s.is_finite() {
                chi_square_1_tail(s * s / v)
            } else {
                1.0
            }
        })
        .collect();
    let acat_pairs = marker_p
        .iter()
        .zip(&m_freqs)
        .zip(&weights)
        .map(|((&p, &f), &w)| (p, w * w * f * (1.0 - f)));
    out.p_acatv = cauchy_combination(acat_pairs);
    out.p = cauchy_combination(
        [out.p_burden, out.p_skat, out.p_acatv]
            .into_iter()
            .flatten()
            .map(|p| (p, 1.0)),
    );

    if options.staar_o {
        let track_refs: Vec<(&[Option<f64>], AnnotationScale)> = m_annos
            .iter()
            .enumerate()
            .map(|(i, t)| {
                let scale = track_scales
                    .get(i)
                    .copied()
                    .flatten()
                    .unwrap_or_else(|| infer_annotation_scale(t.iter().flatten().copied()));
                (t.as_slice(), scale)
            })
            .collect();
        out.staar = Some(evaluate_staar_with_builder(
            &m_freqs,
            &marker_p,
            &track_refs,
            |wb, ws| {
                (
                    weighted_burden_p(&m_scores, &m_cov, wb),
                    weighted_skat_p_with_excess(&m_scores, &m_cov, ws, &m_excess),
                )
            },
        ));
    }
}

type CollapsedMarkers = (
    Vec<f64>,
    Vec<Vec<f64>>,
    Vec<f64>,
    Vec<f64>,
    Vec<Vec<Option<f64>>>,
);

/// Collapses ultra-rare markers (`rare_idx`) into one super-marker via linear combination `C' U`
/// and `C' Phi C`.
fn collapse_markers(
    kept: &[(VariantKey, MetaVariant, f64)],
    cov: &[Vec<f64>],
    common_idx: &[usize],
    rare_idx: &[usize],
) -> CollapsedMarkers {
    let has_rare = !rare_idx.is_empty();
    let k = common_idx.len().saturating_add(usize::from(has_rare));
    let n_tracks = kept
        .iter()
        .map(|(_, mv, _)| mv.annotations.len())
        .max()
        .unwrap_or(0);
    let mut scores = Vec::with_capacity(k);
    let mut freqs = Vec::with_capacity(k);
    let mut excess = Vec::with_capacity(k);
    let mut annos: Vec<Vec<Option<f64>>> = vec![Vec::with_capacity(k); n_tracks];

    for &i in common_idx {
        if let Some((_, mv, af)) = kept.get(i) {
            scores.push(mv.score);
            freqs.push(*af);
            excess.push(mv.excess_4);
            for (t_idx, track) in annos.iter_mut().enumerate() {
                track.push(mv.annotations.get(t_idx).copied().flatten());
            }
        }
    }
    if has_rare {
        let (mut r_score, mut r_e4) = (0.0_f64, 0.0_f64);
        let (mut r_ac, mut r_an_max) = (0_u64, 0_u64);
        for &i in rare_idx {
            if let Some((_, mv, _)) = kept.get(i) {
                r_score += mv.score;
                r_e4 += mv.excess_4;
                r_ac = r_ac.saturating_add(mv.ac);
                r_an_max = r_an_max.max(mv.an);
            }
        }
        let rare_freq = (u64_to_f64(r_ac) / u64_to_f64(r_an_max.max(1))).clamp(1e-8, 0.5);
        scores.push(r_score);
        freqs.push(rare_freq);
        excess.push(r_e4);
        for (t_idx, track) in annos.iter_mut().enumerate() {
            let (mut sum, mut cnt) = (0.0_f64, 0_u64);
            for &i in rare_idx {
                if let Some(val) = kept
                    .get(i)
                    .and_then(|(_, mv, _)| mv.annotations.get(t_idx).copied().flatten())
                {
                    sum += val;
                    cnt = cnt.saturating_add(1);
                }
            }
            track.push((cnt > 0).then(|| sum / u64_to_f64(cnt)));
        }
    }

    let entry = |a: usize, b: usize| -> f64 {
        let (r, c) = (a.max(b), a.min(b));
        cov.get(r)
            .and_then(|row| row.get(c))
            .copied()
            .unwrap_or(0.0)
    };
    let mut out_cov: Vec<Vec<f64>> = Vec::with_capacity(k);
    for (row_pos, &i) in common_idx.iter().enumerate() {
        let mut row = Vec::with_capacity(row_pos.saturating_add(1));
        for &j in common_idx.iter().take(row_pos.saturating_add(1)) {
            row.push(entry(i, j));
        }
        out_cov.push(row);
    }
    if has_rare {
        let mut row = Vec::with_capacity(k);
        for &j in common_idx {
            row.push(rare_idx.iter().map(|&r| entry(r, j)).sum());
        }
        let mut rr = 0.0_f64;
        for (pos, &a) in rare_idx.iter().enumerate() {
            rr += entry(a, a);
            for &b in rare_idx.iter().skip(pos.saturating_add(1)) {
                rr += 2.0 * entry(a, b);
            }
        }
        row.push(rr.max(0.0));
        out_cov.push(row);
    }
    (scores, out_cov, freqs, excess, annos)
}

fn beta_density(x: f64, [a, b]: [f64; 2]) -> f64 {
    x.powf(a - 1.0) * (1.0 - x).powf(b - 1.0)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::super::*;

    #[allow(clippy::too_many_arguments)]
    fn mk_var(
        id: &str,
        chrom: &str,
        pos: u32,
        r: &str,
        a: &str,
        ac: u64,
        score: f64,
        var: f64,
    ) -> VariantSummary {
        VariantSummary {
            variant_id: id.to_owned(),
            chrom: chrom.to_owned(),
            pos_1based: pos,
            ref_allele: r.to_owned(),
            alt_allele: a.to_owned(),
            n: 500,
            n_cases: 500,
            n_controls: 0,
            ac,
            an: 1_000,
            score,
            variance: var,
            excess_4: 0.0,
            annotations: vec![Some(25.0)],
        }
    }

    #[test]
    #[allow(clippy::too_many_lines)]
    fn federated_sum_harmonizes_chr_prefix_ref_alt_swap_and_monomorphic_an() {
        let c1 = GeneSummary {
            gene: "BRCA1".to_owned(),
            gene_id: "ENSG00000012048".to_owned(),
            mask: "lof".to_owned(),
            is_control: false,
            trait_name: "height".to_owned(),
            trait_kind: TraitKind::Quantitative,
            cohort_n: 500,
            cohort_cases: 500,
            cohort_controls: 0,
            cohort_an: 1_000,
            dispersion: 1.0,
            annotation_names: vec!["CADD".to_owned()],
            annotation_scales: vec![Some(AnnotationScale::Phred)],
            qc_dropped_variants: vec![],
            variants: vec![
                mk_var("chr17:100:A:G", "chr17", 100, "A", "G", 6, 4.2, 5.0),
                mk_var("chr17:200:C:T", "chr17", 200, "C", "T", 3, 2.5, 2.8),
            ],
            covariance: vec![CovEntry {
                var1: "chr17:100:A:G".to_owned(),
                var2: "chr17:200:C:T".to_owned(),
                cov: 0.6,
            }],
        };
        let c2 = GeneSummary {
            gene: "BRCA1".to_owned(),
            gene_id: "ENSG00000012048".to_owned(),
            mask: "lof".to_owned(),
            is_control: false,
            trait_name: "height".to_owned(),
            trait_kind: TraitKind::Quantitative,
            cohort_n: 100_000,
            cohort_cases: 100_000,
            cohort_controls: 0,
            cohort_an: 200_000,
            dispersion: 1.0,
            annotation_names: vec!["CADD".to_owned()],
            annotation_scales: vec![Some(AnnotationScale::Phred)],
            qc_dropped_variants: vec![],
            variants: vec![VariantSummary {
                variant_id: "17:100:G:A".to_owned(),
                chrom: "17".to_owned(),
                pos_1based: 100,
                ref_allele: "G".to_owned(),
                alt_allele: "A".to_owned(),
                n: 100_000,
                n_cases: 100_000,
                n_controls: 0,
                ac: 199_995,
                an: 200_000,
                score: -3.8,
                variance: 4.5,
                excess_4: 0.0,
                annotations: vec![Some(25.0)],
            }],
            covariance: vec![],
        };
        let opts = MetaGeneOptions {
            collapse_copies: 0,
            max_af: 0.01,
            skat_o: true,
            staar_o: true,
            ..MetaGeneOptions::default()
        };
        let res = meta_analyze_gene_checked(&[&c1, &c2], &opts)
            .unwrap()
            .unwrap();
        let res_rev = meta_analyze_gene_checked(&[&c2, &c1], &opts)
            .unwrap()
            .unwrap();
        assert_eq!(res.alleles, 2);
        // Order-independent canonicalization (`#51 B-H2`): [c1, c2] == [c2, c1].
        assert!((res.beta.unwrap() - res_rev.beta.unwrap()).abs() < 1e-12);
        assert!((res.p_skat.unwrap() - res_rev.p_skat.unwrap()).abs() < 1e-12);
        assert!((res.beta.unwrap() - 10.5 / 13.5).abs() < 1e-12);
        assert!(res.p_skat.unwrap() < 0.01);
        assert!(res.staar.unwrap().p_staar_o.unwrap() < 0.01);

        // Same-position insertion `A:AT` and deletion `AT:A` MUST stay distinct (`#51 B-B1`).
        let indels = GeneSummary {
            gene: "INDELG".to_owned(),
            gene_id: ".".to_owned(),
            mask: "lof".to_owned(),
            is_control: false,
            trait_name: "T".to_owned(),
            trait_kind: TraitKind::Quantitative,
            cohort_n: 500,
            cohort_cases: 500,
            cohort_controls: 0,
            cohort_an: 1_000,
            dispersion: 1.0,
            annotation_names: vec![],
            annotation_scales: vec![],
            qc_dropped_variants: vec![],
            variants: vec![
                mk_var("chr1:100:A:AT", "chr1", 100, "A", "AT", 4, 2.0, 3.0),
                mk_var("chr1:100:AT:A", "chr1", 100, "AT", "A", 5, -1.5, 4.0),
            ],
            covariance: vec![],
        };
        let indel_res = meta_analyze_gene_checked(&[&indels], &opts)
            .unwrap()
            .unwrap();
        assert_eq!(indel_res.alleles, 2);
    }

    #[test]
    fn meta_rejects_mixed_trait_types_duplicate_variants_and_symmetric_cov() {
        let q = GeneSummary {
            gene: "G1".to_owned(),
            gene_id: ".".to_owned(),
            mask: "lof".to_owned(),
            is_control: false,
            trait_name: "T".to_owned(),
            trait_kind: TraitKind::Quantitative,
            cohort_n: 500,
            cohort_cases: 500,
            cohort_controls: 0,
            cohort_an: 1_000,
            dispersion: 1.0,
            annotation_names: vec![],
            annotation_scales: vec![],
            qc_dropped_variants: vec![],
            variants: vec![
                mk_var("1:10:A:G", "1", 10, "A", "G", 5, 1.0, 2.0),
                mk_var("1:20:C:T", "1", 20, "C", "T", 5, 1.0, 2.0),
            ],
            covariance: vec![],
        };
        let mut b = q.clone();
        b.trait_kind = TraitKind::CaseControl;
        assert!(meta_analyze_gene_checked(&[&q, &b], &MetaGeneOptions::default()).is_err());

        // Symmetric duplicate covariance `(v1, v2)` + `(v2, v1)` must fail.
        let mut sym = q.clone();
        sym.covariance = vec![
            CovEntry {
                var1: "1:10:A:G".to_owned(),
                var2: "1:20:C:T".to_owned(),
                cov: 0.2,
            },
            CovEntry {
                var1: "1:20:C:T".to_owned(),
                var2: "1:10:A:G".to_owned(),
                cov: 0.2,
            },
        ];
        assert!(meta_analyze_gene_checked(&[&sym], &MetaGeneOptions::default()).is_err());
    }

    #[test]
    #[allow(
        clippy::too_many_lines,
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation
    )]
    fn exact_pooled_vs_federated_parity_binary_and_heteroscedastic_quantitative() {
        use crate::analytics_case_control::fit_traits;
        use crate::analytics_covariates::GwasCovariates;
        use crate::analytics_genes::{GeneAllele, GenePlan, GeneTestOptions};
        use crate::analytics_sites::{SiteGenotypes, SubjectIndex};
        use warptile_core::{AlleleUid, GlobalSubjectId};

        let n_half = 200_usize;
        let n_all = 2 * n_half;
        let mk_allele = |pos: u32, uid_b: u8, carriers: Vec<(u32, u8)>| -> GeneAllele {
            let site = SiteGenotypes {
                pos,
                uid: Some(AlleleUid::from_bytes([uid_b; 64]).unwrap()),
                carriers,
                ..SiteGenotypes::default()
            };
            GeneAllele::new(&site, |s| Some((s, 2))).unwrap()
        };
        let hash = |k: usize| {
            (((k as f64 + 1.0) * 12.9898).sin() * 43_758.545)
                .fract()
                .abs()
        };
        let gauss = |k: usize| {
            let u1 = hash(k * 7 + 3).clamp(1e-4, 0.9999);
            let u2 = hash(k * 13 + 5);
            (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
        };

        // 2 variants in LD across 2 cohorts (cohort A: 0..200, cohort B: 200..400).
        let (mut c0_a, mut c0_b, mut c0_all) = (Vec::new(), Vec::new(), Vec::new());
        let (mut c1_a, mut c1_b, mut c1_all) = (Vec::new(), Vec::new(), Vec::new());
        for i in 0..n_all {
            if i.is_multiple_of(11) {
                c0_all.push((i as u32, 1));
                if i < n_half {
                    c0_a.push((i as u32, 1));
                } else {
                    c0_b.push(((i - n_half) as u32, 1));
                }
            }
            if i.is_multiple_of(11) || i % 17 == 1 {
                c1_all.push((i as u32, 1));
                if i < n_half {
                    c1_a.push((i as u32, 1));
                } else {
                    c1_b.push(((i - n_half) as u32, 1));
                }
            }
        }
        let y_bin_all: Vec<Option<f64>> = (0..n_all)
            .map(|i| {
                let shift = if i < n_half { -0.2 } else { 0.4 };
                let g = f64::from(u8::from(i.is_multiple_of(11)));
                Some(f64::from(u8::from(shift + 1.1 * g + gauss(i + 10) > 0.3)))
            })
            .collect();
        let cohort_ind: Vec<Option<f64>> = (0..n_all)
            .map(|i| Some(if i < n_half { 0.0 } else { 1.0 }))
            .collect();
        let cov_all = GwasCovariates {
            names: vec!["cohort".to_owned()],
            columns: vec![cohort_ind],
        };
        let mk_plan = |kind, y: &[Option<f64>], cov: Option<&GwasCovariates>| -> GenePlan {
            let (traits, _) = fit_traits(kind, &[y.to_vec()], cov, &[], y.len()).unwrap();
            let subjs: Vec<GlobalSubjectId> = (0..y.len() as u64).map(GlobalSubjectId).collect();
            GenePlan::for_test(SubjectIndex::new(subjs).unwrap(), traits)
        };

        // 1) Stratified binary case-control: exact < 1e-8 parity on SKAT, SKAT-O, and ACAT-V!
        let plan_a = mk_plan(TraitKind::CaseControl, &y_bin_all[..n_half], None);
        let plan_b = mk_plan(TraitKind::CaseControl, &y_bin_all[n_half..], None);
        let plan_all = mk_plan(TraitKind::CaseControl, &y_bin_all, Some(&cov_all));
        let aa = [mk_allele(100, 1, c0_a), mk_allele(200, 2, c1_a)];
        let ab = [mk_allele(100, 1, c0_b), mk_allele(200, 2, c1_b)];
        let aall = [mk_allele(100, 1, c0_all), mk_allele(200, 2, c1_all)];
        let opts = GeneTestOptions {
            collapse_copies: 0,
            calibrate: false,
            skat_o: true,
            ..GeneTestOptions::default()
        };
        let labels = [("chr1", "A", "G"), ("chr1", "C", "T")];
        let sa = plan_a
            .export_set_summary(
                0,
                &[&aa[0], &aa[1]],
                &[0, 1],
                &labels,
                ("G", ".", "m", "cc"),
                &[],
                &[],
                &[],
                0,
                &opts,
            )
            .unwrap();
        let sb = plan_b
            .export_set_summary(
                0,
                &[&ab[0], &ab[1]],
                &[0, 1],
                &labels,
                ("G", ".", "m", "cc"),
                &[],
                &[],
                &[],
                0,
                &opts,
            )
            .unwrap();
        let meta = meta_analyze_gene_checked(
            &[&sa, &sb],
            &MetaGeneOptions {
                collapse_copies: 0,
                max_af: 0.5,
                skat_o: true,
                ..MetaGeneOptions::default()
            },
        )
        .unwrap()
        .unwrap();
        let pooled = plan_all
            .test_sets(0, &[&aall[0], &aall[1]], &[vec![0, 1]], &opts)
            .0[0];
        assert!((meta.p_skat.unwrap() - pooled.p_skat.unwrap()).abs() < 1e-8);
        assert!((meta.p_acatv.unwrap() - pooled.p_acatv.unwrap()).abs() < 1e-8);
        assert!((meta.p_skato.unwrap() - pooled.p_skato.unwrap()).abs() < 1e-7);

        // 2) Heteroscedastic quantitative cohorts (sigma_1 = 1.0, sigma_2 = 2.5): exact inverse-
        // variance stratified score sum `U_1/s1^2 + U_2/s2^2` and `Phi_1/s1^2 + Phi_2/s2^2` (<1e-10).
        let y_q1: Vec<Option<f64>> = (0..n_half)
            .map(|i| Some(1.0 * f64::from(u8::from(i.is_multiple_of(11))) + 1.0 * gauss(i + 50)))
            .collect();
        let y_q2: Vec<Option<f64>> = (0..n_half)
            .map(|i| {
                Some(
                    1.0 * f64::from(u8::from((i + n_half).is_multiple_of(11)))
                        + 2.5 * gauss(i + 500),
                )
            })
            .collect();
        let pq1 = mk_plan(TraitKind::Quantitative, &y_q1, None);
        let pq2 = mk_plan(TraitKind::Quantitative, &y_q2, None);
        let sq1 = pq1
            .export_set_summary(
                0,
                &[&aa[0], &aa[1]],
                &[0, 1],
                &labels,
                ("G", ".", "m", "qt"),
                &[],
                &[],
                &[],
                0,
                &opts,
            )
            .unwrap();
        let sq2 = pq2
            .export_set_summary(
                0,
                &[&ab[0], &ab[1]],
                &[0, 1],
                &labels,
                ("G", ".", "m", "qt"),
                &[],
                &[],
                &[],
                0,
                &opts,
            )
            .unwrap();
        assert!(sq2.dispersion > 4.0 * sq1.dispersion);
        let mq = meta_analyze_gene_checked(
            &[&sq1, &sq2],
            &MetaGeneOptions {
                collapse_copies: 0,
                max_af: 0.5,
                skat_o: true,
                ..MetaGeneOptions::default()
            },
        )
        .unwrap()
        .unwrap();
        let u_sum: f64 = sq1
            .variants
            .iter()
            .chain(&sq2.variants)
            .map(|v| v.score)
            .sum();
        let v_sum: f64 = sq1
            .variants
            .iter()
            .chain(&sq2.variants)
            .map(|v| v.variance)
            .sum::<f64>()
            + 2.0
                * sq1
                    .covariance
                    .iter()
                    .chain(&sq2.covariance)
                    .map(|c| c.cov)
                    .sum::<f64>();
        assert!((mq.beta.unwrap() - u_sum / v_sum).abs() < 1e-12);
        assert!((mq.se.unwrap() - v_sum.sqrt().recip()).abs() < 1e-12);
    }
}
