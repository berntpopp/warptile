//! Cross-kit gene-level burden IVW meta-analysis (`--mode gene-burden`, `#86.1`).
//!
//! When cohorts use different exome capture kits (e.g. IDT xGen vs Agilent), exon-binned SV
//! breakpoints shift by 50–500 bp so exact `(POS, END)` variant IDs do not match across cohorts.
//! This module filters variants on pooled meta-AF (preserving singletons in small cohorts, M3),
//! computes each cohort's LD-adjusted gene burden score `U_k = 1' U_k` and variance
//! `V_k = 1' Phi_k 1` independently using its own within-cohort covariance matrix `Phi_k`, then
//! pools cohorts via fixed-effect inverse-variance weighted (IVW) meta-analysis:
//! `U_meta = sum_k U_k`, `V_meta = sum_k V_k`, `beta = U_meta / V_meta`, `se = V_meta^-0.5`.

use std::collections::BTreeSet;

use warptile_core::CoreError;

use super::pool::assemble_meta_covariance;
use super::{CohortVariantMap, GeneSummary, MetaGeneResult, MetaVariant, VariantKey};
use crate::analytics_staar::lower_quadratic_form;
use crate::analytics_stats::chi_square_1_tail;

/// Pools per-cohort gene-level burden statistics across `summaries` via fixed-effect IVW
/// meta-analysis using variants that passed pooled `max_af` filtering (`kept`).
///
/// # Errors
/// Propagates per-cohort covariance validation errors.
pub(super) fn score_meta_gene_burden(
    summaries: &[&GeneSummary],
    kept: &[(VariantKey, MetaVariant, f64)],
    cohort_maps: &[CohortVariantMap],
    out: &mut MetaGeneResult,
) -> Result<(), CoreError> {
    if kept.is_empty() {
        return Ok(());
    }
    let kept_keys: BTreeSet<&VariantKey> = kept.iter().map(|(k, _, _)| k).collect();

    let mut u_meta = 0.0_f64;
    let mut v_meta = 0.0_f64;
    let mut total_alleles = 0_u64;
    let mut min_pos: Option<u32> = None;
    let mut max_pos: Option<u32> = None;

    for (summary, vmap) in summaries.iter().zip(cohort_maps) {
        if summary.variants.is_empty() {
            continue;
        }
        let mut cohort_kept: Vec<(VariantKey, MetaVariant, f64)> = Vec::new();
        for v in &summary.variants {
            let Some((ck, sign)) = vmap.get(v.variant_id.as_str()) else {
                continue;
            };
            if !kept_keys.contains(ck) {
                continue;
            }
            if out.chrom.is_empty() {
                out.chrom.clone_from(&v.chrom);
            }
            if v.pos_1based > 0 {
                min_pos = Some(min_pos.map_or(v.pos_1based, |p| p.min(v.pos_1based)));
                max_pos = Some(max_pos.map_or(v.pos_1based, |p| p.max(v.pos_1based)));
            }
            cohort_kept.push((
                ck.clone(),
                MetaVariant {
                    chrom_display: v.chrom.clone(),
                    pos_1based: v.pos_1based,
                    ac: v.ac,
                    an: v.an,
                    seen_cohorts: vec![true],
                    score: *sign * v.score,
                    variance: v.variance,
                    excess_4: v.excess_4,
                    annotations: Vec::new(),
                },
                0.0,
            ));
        }
        if cohort_kept.is_empty() {
            continue;
        }
        let cov = assemble_meta_covariance(&[*summary], &cohort_kept, std::slice::from_ref(vmap))?;
        let ones = vec![1.0_f64; cohort_kept.len()];
        let u_k: f64 = cohort_kept.iter().map(|(_, mv, _)| mv.score).sum();
        let v_k = lower_quadratic_form(&cov, &ones);
        if v_k.is_finite() && v_k > 0.0 && u_k.is_finite() {
            u_meta += u_k;
            v_meta += v_k;
            total_alleles =
                total_alleles.saturating_add(u64::try_from(cohort_kept.len()).unwrap_or(u64::MAX));
        }
    }

    out.alleles = total_alleles;
    out.collapsed = 0;
    if let (Some(lo), Some(hi)) = (min_pos, max_pos) {
        out.start_1based = lo;
        out.end_1based = hi;
    }
    if v_meta.is_finite() && v_meta > 0.0 && u_meta.is_finite() {
        out.beta = Some(u_meta / v_meta);
        out.se = Some(v_meta.sqrt().recip());
        let p = chi_square_1_tail(u_meta * u_meta / v_meta);
        out.p_burden = Some(p);
        out.p = Some(p);
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::super::*;
    use crate::analytics_case_control::TraitKind;

    #[test]
    #[allow(clippy::too_many_lines)]
    fn gene_burden_pools_shifted_cross_kit_sv_breakpoints_and_small_cohort_singletons() {
        // Cohort 1 (kit 1): two nested <DEL>s at chr22:20000100 with within-cohort LD.
        let c1 = GeneSummary {
            gene: "GENEE".to_owned(),
            gene_id: "ENSG00000183628".to_owned(),
            mask: "DEL_HI".to_owned(),
            is_control: false,
            trait_name: "trait_a".to_owned(),
            trait_kind: TraitKind::CaseControl,
            cohort_n: 5_000,
            cohort_cases: 1_000,
            cohort_controls: 4_000,
            cohort_an: 10_000,
            dispersion: 1.0,
            annotation_names: vec![],
            annotation_scales: vec![],
            qc_dropped_variants: vec![],
            variants: vec![
                VariantSummary {
                    variant_id: "chr22:20000100-20020100:C:<DEL>".to_owned(),
                    chrom: "chr22".to_owned(),
                    pos_1based: 20_000_100,
                    ref_allele: "C".to_owned(),
                    alt_allele: "<DEL>".to_owned(),
                    n: 5_000,
                    n_cases: 1_000,
                    n_controls: 4_000,
                    ac: 41,
                    an: 10_000,
                    score: 5.0,
                    variance: 4.0,
                    excess_4: 0.0,
                    annotations: vec![],
                },
                VariantSummary {
                    variant_id: "chr22:20000100-20240100:C:<DEL>".to_owned(),
                    chrom: "chr22".to_owned(),
                    pos_1based: 20_000_100,
                    ref_allele: "C".to_owned(),
                    alt_allele: "<DEL>".to_owned(),
                    n: 5_000,
                    n_cases: 1_000,
                    n_controls: 4_000,
                    ac: 2,
                    an: 10_000,
                    score: 1.0,
                    variance: 1.0,
                    excess_4: 0.0,
                    annotations: vec![],
                },
            ],
            covariance: vec![CovEntry {
                var1: "chr22:20000100-20020100:C:<DEL>".to_owned(),
                var2: "chr22:20000100-20240100:C:<DEL>".to_owned(),
                cov: 0.5,
            }],
        };
        // Cohort 2 (small cohort, N=20 -> AN=40): singleton AC=1 has local AF=0.025 >
        // max_af=0.01, but pooled AF = 1 / 10040 < 0.01, so M3 MUST retain it!
        let c2 = GeneSummary {
            gene: "GENEE".to_owned(),
            gene_id: "ENSG00000183628".to_owned(),
            mask: "DEL_HI".to_owned(),
            is_control: false,
            trait_name: "trait_a".to_owned(),
            trait_kind: TraitKind::CaseControl,
            cohort_n: 20,
            cohort_cases: 5,
            cohort_controls: 15,
            cohort_an: 40,
            dispersion: 1.0,
            annotation_names: vec![],
            annotation_scales: vec![],
            qc_dropped_variants: vec![],
            variants: vec![VariantSummary {
                variant_id: "chr22:19999950-20020250:A:<DEL>".to_owned(),
                chrom: "chr22".to_owned(),
                pos_1based: 19_999_950,
                ref_allele: "A".to_owned(),
                alt_allele: "<DEL>".to_owned(),
                n: 20,
                n_cases: 5,
                n_controls: 15,
                ac: 1,
                an: 40,
                score: 3.0,
                variance: 2.0,
                excess_4: 0.0,
                annotations: vec![],
            }],
            covariance: vec![],
        };

        let opts = MetaGeneOptions {
            mode: MetaGeneMode::GeneBurden,
            max_af: 0.01,
            ..MetaGeneOptions::default()
        };
        let res = meta_analyze_gene_checked(&[&c1, &c2], &opts)
            .unwrap()
            .unwrap();
        // U_1 = 5 + 1 = 6, V_1 = 4 + 1 + 2*0.5 = 6; U_2 = 3, V_2 = 2 -> U = 9, V = 8.
        assert!((res.beta.unwrap() - 9.0 / 8.0).abs() < 1e-12);
        assert!((res.se.unwrap() - 8.0_f64.sqrt().recip()).abs() < 1e-12);
        assert_eq!(res.p, res.p_burden);
        assert!(res.p_skat.is_none());
        assert!(res.p_acatv.is_none());
        assert!(res.p_skato.is_none());
        assert_eq!(res.alleles, 3);
        assert_eq!(res.cohorts, 2);
        assert_eq!(res.start_1based, 19_999_950);
        assert_eq!(res.end_1based, 20_000_100);
    }

    #[test]
    fn mixed_v061_and_v062_sv_summaries_harmonize_or_reject_when_ambiguous() {
        let mk = |vid: &str, ac: u64, score: f64| VariantSummary {
            variant_id: vid.to_owned(),
            chrom: "chr22".to_owned(),
            pos_1based: 20_000_100,
            ref_allele: "C".to_owned(),
            alt_allele: "<DEL>".to_owned(),
            n: 500,
            n_cases: 500,
            n_controls: 0,
            ac,
            an: 1_000,
            score,
            variance: 2.0,
            excess_4: 0.0,
            annotations: vec![],
        };
        let block = |vars: Vec<VariantSummary>| GeneSummary {
            gene: "GENEE".to_owned(),
            gene_id: "ENSG00000183628".to_owned(),
            mask: "DEL_HI".to_owned(),
            is_control: false,
            trait_name: "qt".to_owned(),
            trait_kind: TraitKind::Quantitative,
            cohort_n: 500,
            cohort_cases: 500,
            cohort_controls: 0,
            cohort_an: 1_000,
            dispersion: 1.0,
            annotation_names: vec![],
            annotation_scales: vec![],
            qc_dropped_variants: vec![],
            variants: vars,
            covariance: vec![],
        };
        let legacy = block(vec![mk("chr22:20000100:C:<DEL>", 4, 2.0)]);
        let v062_one = block(vec![mk("chr22:20000100-20020100:C:<DEL>", 3, 2.0)]);
        let res = meta_analyze_gene_checked(
            &[&legacy, &v062_one],
            &MetaGeneOptions {
                max_af: 0.05,
                ..MetaGeneOptions::default()
            },
        )
        .unwrap()
        .unwrap();
        assert_eq!(
            res.alleles, 1,
            "unique v0.6.2 span must merge with legacy v0.6.1 ID"
        );

        let v062_two = block(vec![
            mk("chr22:20000100-20020100:C:<DEL>", 3, 2.0),
            mk("chr22:20000100-20240100:C:<DEL>", 2, 1.0),
        ]);
        let err = meta_analyze_gene_checked(&[&legacy, &v062_two], &MetaGeneOptions::default());
        assert!(
            err.is_err(),
            "ambiguous legacy ID against 2 spans must return clear error"
        );
    }
}
