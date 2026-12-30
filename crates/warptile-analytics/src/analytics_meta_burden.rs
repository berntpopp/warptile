//! Cross-kit gene-level burden IVW meta-analysis (`--mode gene-burden`, `#86.1`).
//!
//! When cohorts use different exome capture kits (e.g. IDT xGen vs Agilent), exon-binned SV
//! breakpoints shift by 50–500 bp so exact `(POS, END)` variant IDs do not match across cohorts.
//! This module computes each cohort's LD-adjusted gene burden score `U_k = 1' U_k` and variance
//! `V_k = 1' Phi_k 1` independently using its own within-cohort covariance matrix `Phi_k`, then
//! pools cohorts via fixed-effect inverse-variance weighted (IVW) meta-analysis:
//! `U_meta = sum_k U_k`, `V_meta = sum_k V_k`, `beta = U_meta / V_meta`, `se = V_meta^-0.5`.

use warptile_core::CoreError;

use super::pool::{assemble_meta_covariance, pool_and_validate_variants};
use super::{GeneSummary, MetaGeneOptions, MetaGeneResult};
use crate::analytics_staar::lower_quadratic_form;
use crate::analytics_stats::chi_square_1_tail;

/// Pools per-cohort gene-level burden statistics across `summaries` via fixed-effect IVW
/// meta-analysis without requiring matching variant IDs across cohorts.
///
/// # Errors
/// Propagates per-cohort variant/covariance validation errors.
pub(super) fn score_meta_gene_burden(
    summaries: &[&GeneSummary],
    cohort_ans: &[u64],
    options: &MetaGeneOptions,
    out: &mut MetaGeneResult,
) -> Result<(), CoreError> {
    let mut u_meta = 0.0_f64;
    let mut v_meta = 0.0_f64;
    let mut total_alleles = 0_u64;
    let mut min_pos: Option<u32> = None;
    let mut max_pos: Option<u32> = None;

    for (c_idx, summary) in summaries.iter().enumerate() {
        if summary.variants.is_empty() {
            continue;
        }
        let c_an = cohort_ans.get(c_idx).copied().unwrap_or(0);
        let (kept, cohort_maps) =
            pool_and_validate_variants(&[*summary], &[c_an], &[], options.max_af)?;
        if kept.is_empty() {
            continue;
        }
        if out.chrom.is_empty()
            && let Some((_, first_v, _)) = kept.first()
        {
            out.chrom.clone_from(&first_v.chrom_display);
        }
        for (_, mv, _) in &kept {
            if mv.pos_1based > 0 {
                min_pos = Some(min_pos.map_or(mv.pos_1based, |p| p.min(mv.pos_1based)));
                max_pos = Some(max_pos.map_or(mv.pos_1based, |p| p.max(mv.pos_1based)));
            }
        }
        let cov = assemble_meta_covariance(&[*summary], &kept, &cohort_maps)?;
        let ones = vec![1.0_f64; kept.len()];
        let u_k: f64 = kept.iter().map(|(_, mv, _)| mv.score).sum();
        let v_k = lower_quadratic_form(&cov, &ones);
        if v_k.is_finite() && v_k > 0.0 && u_k.is_finite() {
            u_meta += u_k;
            v_meta += v_k;
            total_alleles =
                total_alleles.saturating_add(u64::try_from(kept.len()).unwrap_or(u64::MAX));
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
    fn gene_burden_pools_shifted_cross_kit_sv_breakpoints_via_ivw() {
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
        // Cohort 2 (kit 2): breakpoint shifted by ~150 bp; does NOT match Cohort 1's ID.
        let c2 = GeneSummary {
            gene: "GENEE".to_owned(),
            gene_id: "ENSG00000183628".to_owned(),
            mask: "DEL_HI".to_owned(),
            is_control: false,
            trait_name: "trait_a".to_owned(),
            trait_kind: TraitKind::CaseControl,
            cohort_n: 900,
            cohort_cases: 200,
            cohort_controls: 700,
            cohort_an: 1_800,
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
                n: 900,
                n_cases: 200,
                n_controls: 700,
                ac: 8,
                an: 1_800,
                score: 3.0,
                variance: 2.0,
                excess_4: 0.0,
                annotations: vec![],
            }],
            covariance: vec![],
        };

        let opts = MetaGeneOptions {
            mode: MetaGeneMode::GeneBurden,
            max_af: 0.05,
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
}
