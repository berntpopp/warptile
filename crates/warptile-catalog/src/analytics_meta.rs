//! Federated rare-variant meta-analysis (Burden, SKAT, SKAT-O, ACAT-V, and optional STAAR-O)
//! from sparse cohort score vectors and regional LD covariance matrices.
//!
//! Compatible with `MetaSTAARlite` (Li et al. 2023) and `BRaVa` summary-statistic formats:
//! each cohort exports dispersion-standardized scores `U_k = S_k / sigma_k^2` and score covariance
//! `Phi_k = G_k' P_k G_k / sigma_k^2` (zero individual-level data). Across cohorts:
//! `U_meta = sum_k U_k` and `Phi_meta = sum_k Phi_k`, guaranteeing exact fixed-effect parity with
//! stratified pooled analysis.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::analytics::u64_to_f64;
use crate::analytics_genes::cauchy_combination;
use crate::analytics_kernel::{Excess, Kernel};
use crate::analytics_linalg::dot;
use crate::analytics_staar::{StaarInputs, StaarResult, evaluate_staar_o, lower_quadratic_form};
use crate::analytics_stats::chi_square_1_tail;

/// Per-variant summary statistics exported by one cohort for one `(gene, mask, trait)`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VariantSummary {
    /// Canonical variant identifier (`CHROM:POS:REF:ALT`, 1-based position).
    pub variant_id: String,
    /// Contig name.
    pub chrom: String,
    /// 1-based genomic coordinate.
    pub pos_1based: u32,
    /// Reference allele.
    pub ref_allele: String,
    /// Alternate (effect) allele.
    pub alt_allele: String,
    /// Total called subjects in this cohort for this trait.
    pub n: u64,
    /// Cases (equals `n` for quantitative traits).
    pub n_cases: u64,
    /// Controls (`0` for quantitative traits).
    pub n_controls: u64,
    /// Alternate allele count in this cohort.
    pub ac: u64,
    /// Total allele number in this cohort.
    pub an: u64,
    /// Dispersion-standardized score `S / dispersion` (`S` for binary traits).
    pub score: f64,
    /// Dispersion-standardized score variance `Var(S) / dispersion` (with SPA calibration if used).
    pub variance: f64,
    /// Optional functional annotation scores (e.g. CADD, `AlphaMissense`) for STAAR-O.
    #[serde(default)]
    pub annotations: Vec<Option<f64>>,
}

/// Sparse upper-triangular score covariance entry between two variants within one `(gene, mask, trait)`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CovEntry {
    /// First canonical variant ID (`CHROM:POS:REF:ALT`).
    pub var1: String,
    /// Second canonical variant ID (`CHROM:POS:REF:ALT`).
    pub var2: String,
    /// Dispersion-standardized score covariance `Phi[var1, var2]`.
    pub cov: f64,
}

/// Exported regional summary block for one `(gene, mask, trait)` in one cohort.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GeneSummary {
    /// Gene symbol or region name.
    pub gene: String,
    /// Gene identifier (`.` for regions or set-list inputs).
    pub gene_id: String,
    /// Mask name.
    pub mask: String,
    /// Trait name.
    pub trait_name: String,
    /// Residual dispersion `sigma^2` of this cohort (`1.0` for case-control).
    pub dispersion: f64,
    /// Variant-level score summaries.
    pub variants: Vec<VariantSummary>,
    /// Sparse regional score covariance entries (off-diagonal pairs; diagonal is `variant.variance`).
    pub covariance: Vec<CovEntry>,
}

/// Options controlling `warptile meta-gene`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MetaGeneOptions {
    /// Variants with total meta `AC <= collapse_copies` are collapsed into one super-marker for
    /// SKAT, SKAT-O, and ACAT-V (`0` disables collapsing).
    pub collapse_copies: u64,
    /// Maximum meta alternate allele frequency (`AF <= max_af`).
    pub max_af: f64,
    /// Beta density parameters `[a, b]` for MAF weighting.
    pub weights: [f64; 2],
    /// Whether to compute `SKAT-O`.
    pub skat_o: bool,
    /// Whether to compute multi-annotation `STAAR-O` when annotation tracks are present.
    pub staar_o: bool,
}

impl Default for MetaGeneOptions {
    fn default() -> Self {
        Self {
            collapse_copies: 10,
            max_af: 0.01,
            weights: [1.0, 25.0],
            skat_o: true,
            staar_o: false,
        }
    }
}

/// Meta-analysis result for one `(gene, mask, trait)` across cohorts.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct MetaGeneResult {
    /// Gene or region name.
    pub gene: String,
    /// Gene identifier.
    pub gene_id: String,
    /// Mask name.
    pub mask: String,
    /// Trait name.
    pub trait_name: String,
    /// Contig of the first variant.
    pub chrom: String,
    /// 1-based start position of the first variant.
    pub start_1based: u32,
    /// 1-based position of the last variant.
    pub end_1based: u32,
    /// Number of contributing cohorts.
    pub cohorts: u64,
    /// Total sample size summed across cohorts.
    pub n_total: u64,
    /// Total cases summed across cohorts.
    pub n_cases: u64,
    /// Total controls summed across cohorts.
    pub n_controls: u64,
    /// Number of unique variants passing `max_af`.
    pub alleles: u64,
    /// Number of ultra-rare variants collapsed into the super-marker.
    pub collapsed: u64,
    /// Meta-burden effect size (`w' U_meta / (w' Phi_meta w)`).
    pub beta: Option<f64>,
    /// Meta-burden standard error (`(w' Phi_meta w)^-0.5`).
    pub se: Option<f64>,
    /// Meta-Burden p-value (weighted linear burden).
    pub p_burden: Option<f64>,
    /// Meta-SKAT p-value.
    pub p_skat: Option<f64>,
    /// Meta-ACAT-V p-value.
    pub p_acatv: Option<f64>,
    /// Meta-SKAT-O p-value.
    pub p_skato: Option<f64>,
    /// Cauchy combination of Burden, SKAT, and ACAT-V.
    pub p: Option<f64>,
    /// Optional multi-annotation `STAAR-O` result.
    pub staar: Option<StaarResult>,
}

/// Aggregated meta-level data for one unique variant across cohorts.
struct MetaVariant {
    chrom: String,
    pos_1based: u32,
    ac: u64,
    an: u64,
    score: f64,
    variance: f64,
    annotations: Vec<Option<f64>>,
}

/// Runs federated rare-variant meta-analysis across one or more cohort [`GeneSummary`] blocks
/// belonging to the same `(gene, mask, trait)`.
#[must_use]
pub fn meta_analyze_gene(
    summaries: &[&GeneSummary],
    options: &MetaGeneOptions,
) -> Option<MetaGeneResult> {
    let first = summaries.first()?;
    let mut out = MetaGeneResult {
        gene: first.gene.clone(),
        gene_id: first.gene_id.clone(),
        mask: first.mask.clone(),
        trait_name: first.trait_name.clone(),
        cohorts: u64::try_from(summaries.len()).unwrap_or(u64::MAX),
        ..MetaGeneResult::default()
    };

    // Track per-cohort sample size (maximum N across variants in that cohort).
    for summary in summaries {
        let cohort_n = summary.variants.iter().map(|v| v.n).max().unwrap_or(0);
        let cohort_cases = summary
            .variants
            .iter()
            .map(|v| v.n_cases)
            .max()
            .unwrap_or(0);
        let cohort_ctrls = summary
            .variants
            .iter()
            .map(|v| v.n_controls)
            .max()
            .unwrap_or(0);
        out.n_total = out.n_total.saturating_add(cohort_n);
        out.n_cases = out.n_cases.saturating_add(cohort_cases);
        out.n_controls = out.n_controls.saturating_add(cohort_ctrls);
    }

    let kept = pool_and_filter_variants(summaries, options.max_af);
    out.alleles = u64::try_from(kept.len()).unwrap_or(u64::MAX);
    if kept.is_empty() {
        return Some(out);
    }
    if let (Some((_, first_v, _)), Some((_, last_v, _))) = (kept.first(), kept.last()) {
        out.chrom.clone_from(&first_v.chrom);
        out.start_1based = first_v.pos_1based;
        out.end_1based = last_v.pos_1based;
    }

    let cov = assemble_meta_covariance(summaries, &kept);
    score_meta_gene(&kept, &cov, options, &mut out);
    Some(out)
}

/// Pools variant summaries across cohorts and filters by meta `AF <= max_af` and positive variance.
fn pool_and_filter_variants(
    summaries: &[&GeneSummary],
    max_af: f64,
) -> Vec<(String, MetaVariant, f64)> {
    let mut pooled: BTreeMap<String, MetaVariant> = BTreeMap::new();
    for summary in summaries {
        for v in &summary.variants {
            let entry = pooled
                .entry(v.variant_id.clone())
                .or_insert_with(|| MetaVariant {
                    chrom: v.chrom.clone(),
                    pos_1based: v.pos_1based,
                    ac: 0,
                    an: 0,
                    score: 0.0,
                    variance: 0.0,
                    annotations: v.annotations.clone(),
                });
            entry.ac = entry.ac.saturating_add(v.ac);
            entry.an = entry.an.saturating_add(v.an);
            entry.score += v.score;
            entry.variance += v.variance;
            for (dst, src) in entry.annotations.iter_mut().zip(&v.annotations) {
                if dst.is_none() && src.is_some() {
                    *dst = *src;
                }
            }
        }
    }
    let mut kept: Vec<(String, MetaVariant, f64)> = pooled
        .into_iter()
        .filter_map(|(id, mv)| {
            if mv.ac == 0 || mv.an == 0 || !mv.variance.is_finite() || mv.variance <= 0.0 {
                return None;
            }
            let af = u64_to_f64(mv.ac) / u64_to_f64(mv.an);
            let maf = af.min(1.0 - af);
            (maf > 0.0 && af <= max_af).then_some((id, mv, af))
        })
        .collect();
    kept.sort_unstable_by(|a, b| {
        a.1.pos_1based
            .cmp(&b.1.pos_1based)
            .then_with(|| a.0.cmp(&b.0))
    });
    kept
}

/// Assembles the lower-triangular pooled score covariance matrix `Phi_meta = sum_k Phi_k`.
fn assemble_meta_covariance(
    summaries: &[&GeneSummary],
    kept: &[(String, MetaVariant, f64)],
) -> Vec<Vec<f64>> {
    let m = kept.len();
    let idx_of: BTreeMap<&str, usize> = kept
        .iter()
        .enumerate()
        .map(|(i, (id, _, _))| (id.as_str(), i))
        .collect();
    let mut cov: Vec<Vec<f64>> = (0..m)
        .map(|i| {
            let mut row = vec![0.0_f64; i.saturating_add(1)];
            if let (Some(diag), Some((_, mv, _))) = (row.last_mut(), kept.get(i)) {
                *diag = mv.variance;
            }
            row
        })
        .collect();
    for summary in summaries {
        for entry in &summary.covariance {
            if let (Some(&i), Some(&j)) = (
                idx_of.get(entry.var1.as_str()),
                idx_of.get(entry.var2.as_str()),
            ) {
                if i == j {
                    continue;
                }
                let (r, c) = (i.max(j), i.min(j));
                if let Some(slot) = cov.get_mut(r).and_then(|row| row.get_mut(c)) {
                    *slot += entry.cov;
                }
            }
        }
    }
    cov
}

/// Evaluates Burden, SKAT, SKAT-O, ACAT-V, and optional STAAR-O on pooled `(kept, cov)`.
fn score_meta_gene(
    kept: &[(String, MetaVariant, f64)],
    cov: &[Vec<f64>],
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
    let (m_scores, m_cov, m_freqs, m_annos) = collapse_markers(kept, cov, &common_idx, &rare_idx);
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
    let kernel = Kernel {
        scores: w_scores,
        covariance: w_cov,
        excess: Excess::default(),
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
        out.staar = Some(evaluate_staar_o(&StaarInputs {
            scores: &m_scores,
            covariance: &m_cov,
            frequencies: &m_freqs,
            marker_p: &marker_p,
            tracks: &m_annos,
        }));
    }
}

type CollapsedMarkers = (Vec<f64>, Vec<Vec<f64>>, Vec<f64>, Vec<Vec<Option<f64>>>);

/// Collapses ultra-rare markers (`rare_idx`) into one super-marker via linear combination `C' U`
/// and `C' Phi C` without touching any individual-level genotypes.
fn collapse_markers(
    kept: &[(String, MetaVariant, f64)],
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
    let mut annos: Vec<Vec<Option<f64>>> = vec![Vec::with_capacity(k); n_tracks];

    for &i in common_idx {
        if let Some((_, mv, af)) = kept.get(i) {
            scores.push(mv.score);
            freqs.push(*af);
            for (t_idx, track) in annos.iter_mut().enumerate() {
                track.push(mv.annotations.get(t_idx).copied().flatten());
            }
        }
    }
    if has_rare {
        let mut r_score = 0.0_f64;
        let mut r_ac = 0_u64;
        let mut r_an_max = 0_u64;
        for &i in rare_idx {
            if let Some((_, mv, _)) = kept.get(i) {
                r_score += mv.score;
                r_ac = r_ac.saturating_add(mv.ac);
                r_an_max = r_an_max.max(mv.an);
            }
        }
        let rare_freq = (u64_to_f64(r_ac) / u64_to_f64(r_an_max.max(1))).clamp(1e-8, 0.5);
        scores.push(r_score);
        freqs.push(rare_freq);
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
            let c_sum: f64 = rare_idx.iter().map(|&r| entry(r, j)).sum();
            row.push(c_sum);
        }
        let mut rr = 0.0_f64;
        for (pos, &a) in rare_idx.iter().enumerate() {
            for &b in rare_idx.iter().take(pos.saturating_add(1)) {
                let mult = if a == b { 1.0 } else { 2.0 };
                rr += mult * entry(a, b);
            }
        }
        row.push(rr.max(0.0));
        out_cov.push(row);
    }
    (scores, out_cov, freqs, annos)
}

fn beta_density(x: f64, [a, b]: [f64; 2]) -> f64 {
    x.powf(a - 1.0) * (1.0 - x).powf(b - 1.0)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn federated_sum_of_two_cohorts_equals_pooled_score_and_covariance() {
        let make = |n: u64, s1, v1, s2, v2, cov12, ac1, ac2| GeneSummary {
            gene: "BRCA1".to_owned(),
            gene_id: "ENSG00000012048".to_owned(),
            mask: "lof".to_owned(),
            trait_name: "status".to_owned(),
            dispersion: 1.0,
            variants: vec![
                VariantSummary {
                    variant_id: "chr17:100:A:G".to_owned(),
                    chrom: "chr17".to_owned(),
                    pos_1based: 100,
                    ref_allele: "A".to_owned(),
                    alt_allele: "G".to_owned(),
                    n,
                    n_cases: n / 5,
                    n_controls: n - n / 5,
                    ac: ac1,
                    an: n * 2,
                    score: s1,
                    variance: v1,
                    annotations: vec![],
                },
                VariantSummary {
                    variant_id: "chr17:200:C:T".to_owned(),
                    chrom: "chr17".to_owned(),
                    pos_1based: 200,
                    ref_allele: "C".to_owned(),
                    alt_allele: "T".to_owned(),
                    n,
                    n_cases: n / 5,
                    n_controls: n - n / 5,
                    ac: ac2,
                    an: n * 2,
                    score: s2,
                    variance: v2,
                    annotations: vec![],
                },
            ],
            covariance: vec![CovEntry {
                var1: "chr17:100:A:G".to_owned(),
                var2: "chr17:200:C:T".to_owned(),
                cov: cov12,
            }],
        };
        let c1 = make(500, 3.0, 2.0, 1.5, 1.8, 0.25, 12, 8);
        let c2 = make(500, 2.0, 2.5, 2.5, 2.2, 0.15, 10, 9);
        let pooled = make(1000, 5.0, 4.5, 4.0, 4.0, 0.40, 22, 17);
        let opts = MetaGeneOptions {
            collapse_copies: 0,
            max_af: 0.05,
            skat_o: true,
            ..MetaGeneOptions::default()
        };
        let meta = meta_analyze_gene(&[&c1, &c2], &opts).unwrap();
        let direct = meta_analyze_gene(&[&pooled], &opts).unwrap();
        for (a, b) in [
            (meta.beta.unwrap(), direct.beta.unwrap()),
            (meta.se.unwrap(), direct.se.unwrap()),
            (meta.p_burden.unwrap(), direct.p_burden.unwrap()),
            (meta.p_skat.unwrap(), direct.p_skat.unwrap()),
            (meta.p_skato.unwrap(), direct.p_skato.unwrap()),
            (meta.p_acatv.unwrap(), direct.p_acatv.unwrap()),
            (meta.p.unwrap(), direct.p.unwrap()),
        ] {
            assert!((a - b).abs() < 1e-12, "meta={a} direct={b}");
        }
    }
}
