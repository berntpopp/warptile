//! Native biobank analytics directly over `.wtl` Super-Tiles: exact `f64` VRS-keyed Polygenic
//! Risk Scores (with `2p` missing-site imputation) and AF-parameterized Viterbi ROH calling.

#[path = "analytics_roh.rs"]
mod roh;

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, PrecedenceOrder, VariantClass,
};

use crate::analytics_matmul::{allele_frequency, group_by_window};
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, expected_copies, for_each_site};
use crate::engine::WarptileEngine;
use crate::facts::allele_linear_locus;
use crate::query_window::RegionRequest;

pub use crate::analytics_gwas::{GwasRegion, GwasSite, GwasSiteScore, GwasTraitResult};
pub use crate::analytics_matmul::{BatchPrsOutput, BatchPrsTraitSpec, PrsOptions};
pub use roh::{RohParams, RohPreset, RohReport, RohRequest, RohSegment};

/// One weighted allele entry for Polygenic Risk Score evaluation keyed by canonical [`AlleleUid`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PrsWeightEntry {
    /// Contig anchoring the effect allele.
    pub contig: ContigId,
    /// Zero-based genomic start coordinate of the effect allele.
    pub pos_0based: u32,
    /// Canonical VRS-hashed [`AlleleUid`] (supports SNPs, indels, multiallelics, and chrX).
    pub allele_uid: AlleleUid,
    /// Effect size (`beta` / log-odds ratio) accumulated strictly in `f64`.
    pub weight: f64,
    /// Variant class selecting the default cross-technology modality precedence.
    pub class: VariantClass,
}

/// Exact `f64` Polygenic Risk Score summary for one subject.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SubjectPrsScore {
    /// Subject identifier.
    pub subject: GlobalSubjectId,
    /// Sum of `weight * dosage` over callable (non-missing) weight sites.
    pub raw_score: f64,
    /// `raw_score` plus `weight * copies * AC / AN` (mean imputation) at missing sites.
    pub imputed_score: f64,
    /// `imputed_score / (2.0 * (valid_sites + missing_sites))`, or `0.0` when zero sites were scored.
    pub mean_score: f64,
    /// Cohort Z-score `(imputed_score - cohort_mean) / cohort_std_dev` when `cohort_std_dev > 0.0`.
    pub z_score: Option<f64>,
    /// Number of matched weight sites where the subject had a genotype.
    pub valid_sites: u64,
    /// Number of matched weight sites where the subject had no genotype (mean-imputed).
    pub missing_sites: u64,
}

/// Cohort-level Polygenic Risk Score report produced by [`WarptileEngine::score_prs_cohort`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PrsCohortReport {
    /// Per-subject PRS results ordered ascending by [`GlobalSubjectId`].
    pub scores: Vec<SubjectPrsScore>,
    /// Number of weight entries matched to callable cohort loci (`AN_non_star > 0`).
    pub matched_weights: usize,
    /// Population mean of `imputed_score` across `scores` (`0.0` if empty).
    pub cohort_mean: f64,
    /// Population standard deviation of `imputed_score` across `scores` (`0.0` if empty or constant).
    pub cohort_std_dev: f64,
}

/// Lossless-split `u64 -> f64` conversion without truncating or precision-loss `as` casts.
pub(crate) fn u64_to_f64(value: u64) -> f64 {
    let hi = u32::try_from(value >> 32).unwrap_or(0);
    let lo = u32::try_from(value & 0xFFFF_FFFF).unwrap_or(0);
    f64::from(hi).mul_add(4_294_967_296.0, f64::from(lo))
}

/// Converts a `usize` count to `f64`.
pub(crate) fn usize_to_f64(value: usize) -> f64 {
    u64_to_f64(u64::try_from(value).unwrap_or(u64::MAX))
}

#[derive(Debug, Clone, Copy, Default)]
struct ScoreAcc {
    raw_score: f64,
    imputed_score: f64,
    valid_sites: u64,
    missing_sites: u64,
}

impl WarptileEngine {
    /// Evaluates an exact `f64` VRS-keyed Polygenic Risk Score across `subjects` (or all live
    /// cohort subjects when `subjects` is `None`), grouping weights by `64 kb` window.
    ///
    /// * Called subjects accumulate `weight * dosage` (respecting ploidy, multiallelics, `*` alleles
    ///   and modality precedence).
    /// * Subjects without a genotype at a matched site accumulate `weight * copies * AC / AN` into
    ///   `imputed_score`, with the copies expected from their karyotype, and count it in
    ///   `missing_sites`.
    /// * `mean_score` is guaranteed finite (`0.0` when `valid_sites + missing_sites == 0`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for non-finite weights, [`CoreError::InvalidAllele`] if a
    /// weight's [`AlleleUid`] is not anchored at `(contig, pos_0based)`, or `.wtl` storage/codec
    /// errors.
    pub fn score_prs_cohort(
        &self,
        weights: &[PrsWeightEntry],
        subjects: Option<&[GlobalSubjectId]>,
    ) -> Result<PrsCohortReport, CoreError> {
        self.query_context().ensure_hydrated()?;
        for entry in weights {
            if !entry.weight.is_finite() {
                return Err(CoreError::Codec(format!(
                    "non-finite PRS weight {} at {}:{}",
                    entry.weight, entry.contig.0, entry.pos_0based
                )));
            }
        }

        let index = match subjects {
            Some(list) => SubjectIndex::new(list.to_vec())?,
            None => SubjectIndex::live(self, None)?,
        };
        let mut accumulators = vec![ScoreAcc::default(); index.subjects.len()];
        let mut matched_weights: usize = 0;
        let ctx = self.query_context();
        let mut by_class: Vec<(PrecedenceOrder, Vec<&PrsWeightEntry>)> = Vec::new();
        for entry in weights {
            let anchored = allele_linear_locus(&entry.allele_uid)
                .is_some_and(|(c, p, _)| c == entry.contig && p == entry.pos_0based);
            if !anchored {
                return Err(CoreError::InvalidAllele(format!(
                    "allele is not anchored at {}:{}",
                    entry.contig.0, entry.pos_0based
                )));
            }
            let order = PrecedenceOrder::default_for_class(entry.class);
            match by_class.iter_mut().find(|(o, _)| *o == order) {
                Some((_, entries)) => entries.push(entry),
                None => by_class.push((order, vec![entry])),
            }
        }
        for (order, entries) in by_class {
            let mut weight_of: BTreeMap<AlleleUid, Vec<f64>> = BTreeMap::new();
            for entry in entries {
                weight_of
                    .entry(entry.allele_uid)
                    .or_default()
                    .push(entry.weight);
            }
            for (window, alleles) in group_by_window(weight_of.keys()) {
                let request = RegionRequest {
                    contig: window.contig,
                    range: 0..u32::MAX,
                    order,
                    only: None,
                    alleles: Some(&alleles),
                };
                for_each_site(ctx, &index, window, &request, |site| {
                    if site.an <= site.star_ac {
                        return Ok(());
                    }
                    let copies_of = |idx: usize| {
                        index.subjects.get(idx).map_or(0, |&subject| {
                            expected_copies(ctx, window, site.pos, subject)
                        })
                    };
                    let entries = site.uid.and_then(|uid| weight_of.get(&uid));
                    for &weight in entries.into_iter().flatten() {
                        matched_weights = matched_weights.saturating_add(1);
                        accumulate_site(site, weight, &copies_of, &mut accumulators);
                    }
                    Ok(())
                })?;
            }
        }
        let scored = index.subjects.into_iter().zip(accumulators).collect();
        Ok(finalize_prs_report(scored, matched_weights))
    }
}

fn accumulate_site(
    site: &SiteGenotypes,
    weight: f64,
    copies_of: &impl Fn(usize) -> u8,
    accumulators: &mut [ScoreAcc],
) {
    for acc in accumulators.iter_mut() {
        acc.valid_sites = acc.valid_sites.saturating_add(1);
    }
    let slot = |idx: u32| usize::try_from(idx).unwrap_or(usize::MAX);
    for &(subject, dosage) in &site.carriers {
        if let Some(acc) = accumulators.get_mut(slot(subject)) {
            acc.raw_score += weight * f64::from(dosage);
            acc.imputed_score += weight * f64::from(dosage);
        }
    }
    let frequency = allele_frequency(site);
    for &subject in &site.missing {
        if let Some(acc) = accumulators.get_mut(slot(subject)) {
            acc.imputed_score += weight * f64::from(copies_of(slot(subject))) * frequency;
            acc.valid_sites = acc.valid_sites.saturating_sub(1);
            acc.missing_sites = acc.missing_sites.saturating_add(1);
        }
    }
}

fn finalize_prs_report(
    accumulators: Vec<(GlobalSubjectId, ScoreAcc)>,
    matched_weights: usize,
) -> PrsCohortReport {
    let mut scores: Vec<SubjectPrsScore> = Vec::with_capacity(accumulators.len());
    let mut sum_imputed = 0.0_f64;
    for (subject, acc) in accumulators {
        let total_sites = acc.valid_sites.saturating_add(acc.missing_sites);
        let mean_score = if total_sites > 0 {
            acc.imputed_score / (2.0 * u64_to_f64(total_sites))
        } else {
            0.0
        };
        sum_imputed += acc.imputed_score;
        scores.push(SubjectPrsScore {
            subject,
            raw_score: acc.raw_score,
            imputed_score: acc.imputed_score,
            mean_score,
            z_score: None,
            valid_sites: acc.valid_sites,
            missing_sites: acc.missing_sites,
        });
    }

    let (cohort_mean, cohort_std_dev) = if scores.is_empty() {
        (0.0, 0.0)
    } else {
        let n = usize_to_f64(scores.len());
        let mean = sum_imputed / n;
        let variance = scores
            .iter()
            .map(|s| {
                let diff = s.imputed_score - mean;
                diff * diff
            })
            .sum::<f64>()
            / n;
        let std_dev = variance.max(0.0).sqrt();
        if std_dev > 0.0 && std_dev.is_finite() {
            for score in &mut scores {
                score.z_score = Some((score.imputed_score - mean) / std_dev);
            }
        }
        (mean, std_dev)
    };

    PrsCohortReport {
        scores,
        matched_weights,
        cohort_mean,
        cohort_std_dev,
    }
}
