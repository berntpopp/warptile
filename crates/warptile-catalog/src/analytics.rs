//! Native biobank analytics directly over `.wtl` Super-Tiles: exact `f64` VRS-keyed Polygenic
//! Risk Scores (with `2p` missing-site imputation) and AF-parameterized Viterbi ROH calling.

#[path = "analytics_roh.rs"]
mod roh;

use std::collections::{BTreeMap, BTreeSet};

use croaring::Bitmap;
use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, LocalSubjectId, VariantClass, WindowId,
};

use crate::engine::WarptileEngine;
use crate::model::LocusQuery;
use crate::query::ResolvedSubject;

pub use crate::analytics_matmul::{BatchPrsOutput, BatchPrsTraitSpec, GwasSiteScore};
pub use roh::{RohParams, RohSegment};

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
    /// `raw_score` plus `weight * 2.0 * cohort_af` (`2p` mean-dosage imputation) at missing sites.
    pub imputed_score: f64,
    /// `imputed_score / (2.0 * (valid_sites + missing_sites))`, or `0.0` when zero sites were scored.
    pub mean_score: f64,
    /// Cohort Z-score `(imputed_score - cohort_mean) / cohort_std_dev` when `cohort_std_dev > 0.0`.
    pub z_score: Option<f64>,
    /// Number of matched weight sites where the subject had a callable non-star genotype.
    pub valid_sites: u64,
    /// Number of matched weight sites where the subject was uncallable/missing (`2p`-imputed).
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
    /// cohort subjects when `subjects` is `None`), grouping weights by `64 kb` [`WindowId`].
    ///
    /// * Callable subjects accumulate `weight * f64::from(dosage)` (respecting diploid autosomes,
    ///   multiallelics, haploid `chrX` non-PAR, spanning deletions `*`, and modality precedence).
    /// * Uncallable / missing subjects at a matched weight site accumulate `weight * 2.0 * cohort_af`
    ///   (`2p` mean-dosage imputation) into `imputed_score` and increment `missing_sites`.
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
        for entry in weights {
            if !entry.weight.is_finite() {
                return Err(CoreError::Codec(format!(
                    "non-finite PRS weight {} at {}:{}",
                    entry.weight, entry.contig.0, entry.pos_0based
                )));
            }
        }

        let target_subjects = self.collect_target_subjects(subjects);
        let mut accumulators: BTreeMap<GlobalSubjectId, ScoreAcc> = target_subjects
            .into_iter()
            .map(|s| (s, ScoreAcc::default()))
            .collect();

        // Group weights by 64 kb WindowId so touched `.wtl` tiles stay hot in the LRU cache.
        let mut by_window: BTreeMap<WindowId, Vec<&PrsWeightEntry>> = BTreeMap::new();
        for entry in weights {
            let (win, _) = WindowId::from_linear_pos(entry.contig, entry.pos_0based);
            by_window.entry(win).or_default().push(entry);
        }

        let ctx = self.query_context();
        let mut matched_weights: usize = 0;

        for window_entries in by_window.values() {
            for entry in window_entries {
                let query = LocusQuery {
                    contig: entry.contig,
                    pos_0based: entry.pos_0based,
                    allele: Some(entry.allele_uid),
                    class: entry.class,
                    precedence: None,
                };
                let res = ctx.resolve(&query)?;
                if accumulate_prs_locus(entry, &res.resolved, &mut accumulators) {
                    matched_weights = matched_weights.saturating_add(1);
                }
            }
        }

        Ok(finalize_prs_report(accumulators, matched_weights))
    }

    fn collect_target_subjects(
        &self,
        subjects: Option<&[GlobalSubjectId]>,
    ) -> Vec<GlobalSubjectId> {
        if let Some(list) = subjects {
            let unique: BTreeSet<GlobalSubjectId> = list.iter().copied().collect();
            return unique.into_iter().collect();
        }
        let mut out = BTreeSet::new();
        for (&stripe, vector) in &self.vectors {
            let mut active = Bitmap::new();
            for plane in &vector.active_by_modality {
                active.or_inplace(plane);
            }
            active.andnot_inplace(&vector.tombstoned_subjects);
            for raw_local in active.iter() {
                if let Ok(local) = u16::try_from(raw_local) {
                    let sid = GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(local));
                    if !self.staged.shredded_subjects.contains(&sid) {
                        out.insert(sid);
                    }
                }
            }
        }
        out.into_iter().collect()
    }
}

fn accumulate_prs_locus(
    entry: &PrsWeightEntry,
    resolved: &[ResolvedSubject],
    accumulators: &mut BTreeMap<GlobalSubjectId, ScoreAcc>,
) -> bool {
    let mut ac: u64 = 0;
    let mut an_non_star: u64 = 0;
    for r in resolved {
        an_non_star = an_non_star.saturating_add(u64::from(r.ploidy.saturating_sub(r.star)));
        if let Some((_, dosage)) = r.call {
            ac = ac.saturating_add(u64::from(dosage));
        }
    }
    if an_non_star == 0 {
        return false;
    }
    let cohort_af = u64_to_f64(ac) / u64_to_f64(an_non_star);
    let imputed_delta = entry.weight * 2.0 * cohort_af;

    for (&subj, acc) in accumulators {
        let callable = resolved
            .binary_search_by_key(&subj, |r| r.subject)
            .ok()
            .and_then(|idx| resolved.get(idx))
            .filter(|r| r.ploidy > r.star);

        if let Some(res) = callable {
            let dosage = res.call.map_or(0u8, |(_, d)| d);
            let delta = entry.weight * f64::from(dosage);
            acc.raw_score += delta;
            acc.imputed_score += delta;
            acc.valid_sites = acc.valid_sites.saturating_add(1);
        } else {
            acc.imputed_score += imputed_delta;
            acc.missing_sites = acc.missing_sites.saturating_add(1);
        }
    }
    true
}

fn finalize_prs_report(
    accumulators: BTreeMap<GlobalSubjectId, ScoreAcc>,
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
