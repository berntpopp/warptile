//! Multi-trait polygenic scores.
//!
//! They read the shared locus evaluator, so uncompacted data, modality precedence per locus, assay
//! scope, site QC, ploidy and `*` alleles behave exactly as in `AC`/`AN` queries.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, ModalitySlot, PrecedenceOrder, VariantClass, WindowId,
};

use crate::analytics::u64_to_f64;
use crate::analytics_sites::{
    SiteGenotypes, SubjectIndex, expected_copies, for_each_site, map_windows_in_order,
};
use crate::engine::WarptileEngine;
use crate::facts::allele_scan_locus;
use crate::query::QueryContext;
use crate::query_window::RegionRequest;

/// Named per-trait allele effect-size specification for [`WarptileEngine::score_prs_batch`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatchPrsTraitSpec {
    /// Human-readable trait name.
    pub name: String,
    /// `(allele_uid, weight)` pairs accumulated in `f64`.
    pub weights: Vec<(AlleleUid, f64)>,
}

/// How [`WarptileEngine::score_prs_batch_with`] treats missing genotypes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct PrsOptions {
    /// Replace a missing genotype by the cohort mean dosage (`copies * AC / AN`), as
    /// `plink2 --score` does by default. Otherwise it contributes nothing.
    pub mean_imputation: bool,
}

impl Default for PrsOptions {
    fn default() -> Self {
        Self {
            mean_imputation: true,
        }
    }
}

/// Multi-trait batch PRS result returned by [`WarptileEngine::score_prs_batch`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatchPrsOutput {
    /// Trait names in the same order as the input `traits` slice.
    pub trait_names: Vec<String>,
    /// Live scored subjects ordered ascending by [`GlobalSubjectId`].
    pub subjects: Vec<GlobalSubjectId>,
    /// Per-subject multi-trait score matrix indexed as `scores[subject_idx][trait_idx]`.
    pub scores: Vec<Vec<f64>>,
    /// Distinct weighted alleles present in the store per trait.
    pub matched_alleles_per_trait: Vec<u64>,
    /// Matched alleles without a genotype, per subject.
    pub missing_genotypes: Vec<u64>,
}

/// Requested alleles grouped by the window that stores them.
pub(crate) type WindowAlleles = BTreeMap<WindowId, BTreeSet<AlleleUid>>;

pub(crate) fn group_by_window<'u>(uids: impl IntoIterator<Item = &'u AlleleUid>) -> WindowAlleles {
    let mut out = WindowAlleles::new();
    for uid in uids {
        if let Some((contig, pos)) = allele_scan_locus(uid) {
            let (window, _) = WindowId::from_linear_pos(contig, pos);
            out.entry(window).or_default().insert(*uid);
        }
    }
    out
}

type AlleleWeights = BTreeMap<AlleleUid, BTreeMap<usize, f64>>;

fn collect_weights(traits: &[BatchPrsTraitSpec]) -> Result<AlleleWeights, CoreError> {
    let mut out = AlleleWeights::new();
    for (trait_idx, spec) in traits.iter().enumerate() {
        for &(uid, weight) in &spec.weights {
            if !weight.is_finite() {
                return Err(CoreError::Codec(format!(
                    "non-finite batch PRS weight {weight} for trait '{}'",
                    spec.name
                )));
            }
            *out.entry(uid).or_default().entry(trait_idx).or_insert(0.0) += weight;
        }
    }
    Ok(out)
}

/// Scores of one window: a dense `subjects * traits` matrix.
struct WindowScores {
    scores: Vec<f64>,
    missing: Vec<u64>,
    matched: Vec<u64>,
}

impl WindowScores {
    fn new(n_subjects: usize, n_traits: usize) -> Self {
        Self {
            scores: vec![0.0; n_subjects.saturating_mul(n_traits)],
            missing: vec![0; n_subjects],
            matched: vec![0; n_traits],
        }
    }

    fn add(&mut self, n_traits: usize, subject: u32, dosage: f64, weights: &BTreeMap<usize, f64>) {
        let Ok(subject) = usize::try_from(subject) else {
            return;
        };
        let row = subject.saturating_mul(n_traits);
        for (&trait_idx, weight) in weights {
            if let Some(slot) = self.scores.get_mut(row.saturating_add(trait_idx)) {
                *slot += weight * dosage;
            }
        }
    }

    fn merge(&mut self, other: &Self) {
        for (a, b) in self.scores.iter_mut().zip(&other.scores) {
            *a += b;
        }
        for (a, b) in self.missing.iter_mut().zip(&other.missing) {
            *a = a.saturating_add(*b);
        }
        for (a, b) in self.matched.iter_mut().zip(&other.matched) {
            *a = a.saturating_add(*b);
        }
    }
}

/// Mean dosage per gene copy in the cohort.
pub(crate) fn allele_frequency(site: &SiteGenotypes) -> f64 {
    if site.an == 0 {
        0.0
    } else {
        u64_to_f64(site.ac) / u64_to_f64(site.an)
    }
}

impl WarptileEngine {
    /// Multi-trait polygenic scores (`X · W`) with mean imputation of missing genotypes.
    ///
    /// # Errors
    /// Same as [`Self::score_prs_batch_with`].
    pub fn score_prs_batch(
        &self,
        traits: &[BatchPrsTraitSpec],
        modality: Option<ModalitySlot>,
    ) -> Result<BatchPrsOutput, CoreError> {
        self.score_prs_batch_with(traits, modality, PrsOptions::default())
    }

    /// Multi-trait polygenic scores (`X · W`): the sum of `weight * dosage` over alleles.
    ///
    /// Each genotype comes from the highest-precedence modality *that called the locus*, or only
    /// from `modality` when given. `*` alleles count as zero copies of the scored allele, and a
    /// hemizygous genotype as at most one.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any trait weight is non-finite, or `.wtl` storage or
    /// decoding errors.
    pub fn score_prs_batch_with(
        &self,
        traits: &[BatchPrsTraitSpec],
        modality: Option<ModalitySlot>,
        options: PrsOptions,
    ) -> Result<BatchPrsOutput, CoreError> {
        let n_traits = traits.len();
        let weights = collect_weights(traits)?;
        let index = SubjectIndex::live(self, modality)?;
        let ctx = self.query_context();
        let mut total = WindowScores::new(index.subjects.len(), n_traits);
        let windows: Vec<(WindowId, BTreeSet<AlleleUid>)> =
            group_by_window(weights.keys()).into_iter().collect();
        map_windows_in_order(
            &windows,
            |(window, alleles)| {
                score_window(
                    ctx, &index, *window, alleles, &weights, n_traits, modality, options,
                )
            },
            |part| total.merge(&part),
        )?;
        let scores = if n_traits == 0 {
            vec![Vec::new(); index.subjects.len()]
        } else {
            total.scores.chunks(n_traits).map(<[f64]>::to_vec).collect()
        };
        Ok(BatchPrsOutput {
            trait_names: traits.iter().map(|t| t.name.clone()).collect(),
            subjects: index.subjects,
            scores,
            matched_alleles_per_trait: total.matched,
            missing_genotypes: total.missing,
        })
    }

    /// Live subjects in ascending order (those with `modality` when given): the subject order of
    /// phenotype vectors and score matrices.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if a subject cannot map to a stripe.
    pub fn live_subjects(
        &self,
        modality: Option<ModalitySlot>,
    ) -> Result<Vec<GlobalSubjectId>, CoreError> {
        Ok(SubjectIndex::live(self, modality)?.subjects)
    }
}

#[expect(clippy::too_many_arguments, reason = "one parallel work item")]
fn score_window(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    window: WindowId,
    alleles: &BTreeSet<AlleleUid>,
    weights: &AlleleWeights,
    n_traits: usize,
    modality: Option<ModalitySlot>,
    options: PrsOptions,
) -> Result<WindowScores, CoreError> {
    let mut out = WindowScores::new(index.subjects.len(), n_traits);
    let request = RegionRequest {
        contig: window.contig,
        range: 0..u32::MAX,
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: modality,
        alleles: Some(alleles),
    };
    for_each_site(ctx, index, window, &request, |site| {
        let Some(site_weights) = site.uid.and_then(|uid| weights.get(&uid)) else {
            return Ok(());
        };
        if !site.known {
            return Ok(());
        }
        for &trait_idx in site_weights.keys() {
            if let Some(n) = out.matched.get_mut(trait_idx) {
                *n = n.saturating_add(1);
            }
        }
        for &(subject, dosage) in &site.carriers {
            out.add(n_traits, subject, f64::from(dosage), site_weights);
        }
        let frequency = allele_frequency(site);
        for &idx in &site.missing {
            let slot = usize::try_from(idx).unwrap_or(usize::MAX);
            let Some(&subject) = index.subjects.get(slot) else {
                continue;
            };
            let copies = expected_copies(ctx, window, site.pos, subject);
            if copies == 0 {
                continue;
            }
            if let Some(n) = out.missing.get_mut(slot) {
                *n = n.saturating_add(1);
            }
            if options.mean_imputation {
                let dosage = f64::from(copies) * frequency;
                out.add(n_traits, idx, dosage, site_weights);
            }
        }
        Ok(())
    })?;
    Ok(out)
}
