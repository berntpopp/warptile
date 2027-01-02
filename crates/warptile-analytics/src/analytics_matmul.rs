//! Multi-trait polygenic scores.
//!
//! They read the shared locus evaluator, so uncompacted data, modality precedence per locus, assay
//! scope, site QC, ploidy and `*` alleles behave exactly as in `AC`/`AN` queries.

use crate::AnalyticsEngine;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, ModalitySlot, PrecedenceOrder, VariantClass,
    WindowId,
};

use crate::analytics::u64_to_f64;
use crate::analytics_dosages::DosageSource;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, expected_copies, for_each_site};
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::facts::allele_scan_locus;
use warptile_catalog::ordered::map_in_order;
use warptile_catalog::query::QueryContext;
use warptile_catalog::query_window::RegionRequest;

#[path = "analytics_matmul_wsyl.rs"]
mod wsyl_prs;

/// Named per-trait allele effect-size specification for [`crate::AnalyticsEngine::score_prs_batch`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatchPrsTraitSpec {
    /// Human-readable trait name.
    pub name: String,
    /// `(allele_uid, weight)` pairs accumulated in `f64`.
    pub weights: Vec<(AlleleUid, f64)>,
}

/// A weight of the allele that the reference genome has at a position.
#[derive(Debug, Clone, PartialEq)]
pub struct ReferenceWeight {
    /// Index of the trait.
    pub trait_idx: usize,
    /// All alleles of the position that replace the allele. Whoever has none of them and no `*` has it.
    pub others: Vec<AlleleUid>,
    /// Effect size per copy.
    pub weight: f64,
}

/// How [`crate::AnalyticsEngine::score_prs_batch_with`] treats missing genotypes.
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

/// Multi-trait batch PRS result returned by [`crate::AnalyticsEngine::score_prs_batch`].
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

/// An allele with its weights, sorted by trait.
pub(crate) struct WeightedAllele {
    pub(crate) uid: AlleleUid,
    pub(crate) window: WindowId,
    /// Part of [`AlleleWeights::weights`].
    weights: Range<usize>,
}

/// Weights by allele.
pub(crate) struct AlleleWeights {
    /// Ascending by window and identifier.
    alleles: Vec<WeightedAllele>,
    /// Number of the trait and weight.
    weights: Vec<(usize, f64)>,
}

impl AlleleWeights {
    fn new(traits: &[BatchPrsTraitSpec]) -> Result<Self, CoreError> {
        for spec in traits {
            if let Some((_, weight)) = spec.weights.iter().find(|(_, w)| !w.is_finite()) {
                return Err(CoreError::Codec(format!(
                    "non-finite batch PRS weight {weight} for trait '{}'",
                    spec.name
                )));
            }
        }
        let all = traits.par_iter().enumerate().flat_map(|(nth, spec)| {
            let weights = spec.weights.par_iter();
            weights.filter_map(move |(uid, weight)| {
                let (contig, pos) = allele_scan_locus(uid)?;
                let window = WindowId::from_linear_pos(contig, pos).0;
                Some((window, uid, nth, *weight))
            })
        });
        let mut all: Vec<(WindowId, &AlleleUid, usize, f64)> = all.collect();
        // Weights that repeat are added in the order in which they were given.
        all.par_sort_by_key(|&(window, uid, nth, _)| (window, uid, nth));
        let mut out = Self {
            alleles: Vec::new(),
            weights: Vec::with_capacity(all.len()),
        };
        for of_allele in all.chunk_by(|a, b| a.1 == b.1) {
            let Some(&(window, uid, ..)) = of_allele.first() else {
                continue;
            };
            let start = out.weights.len();
            for of_trait in of_allele.chunk_by(|a, b| a.2 == b.2) {
                let sum = of_trait.iter().fold(0.0, |sum, (.., weight)| sum + weight);
                let nth = of_trait.first().map(|&(_, _, nth, _)| nth);
                out.weights.extend(nth.map(|nth| (nth, sum)));
            }
            out.alleles.push(WeightedAllele {
                uid: *uid,
                window,
                weights: start..out.weights.len(),
            });
        }
        Ok(out)
    }

    /// The weights of an allele among `alleles`, which are those of a window.
    pub(crate) fn of(
        &self,
        alleles: &[WeightedAllele],
        uid: &AlleleUid,
    ) -> Option<&[(usize, f64)]> {
        let at = alleles.binary_search_by_key(&uid, |allele| &allele.uid);
        let allele = alleles.get(at.ok()?)?;
        self.weights.get(allele.weights.clone())
    }
}

/// Scores of one window: a dense `subjects * traits` matrix.
pub(crate) struct WindowScores {
    pub(crate) scores: Vec<f64>,
    pub(crate) missing: Vec<u64>,
    pub(crate) matched: Vec<u64>,
}

impl WindowScores {
    pub(crate) fn new(n_subjects: usize, n_traits: usize) -> Self {
        Self {
            scores: vec![0.0; n_subjects.saturating_mul(n_traits)],
            missing: vec![0; n_subjects],
            matched: vec![0; n_traits],
        }
    }

    pub(crate) fn add(
        &mut self,
        n_traits: usize,
        subject: u32,
        dosage: f64,
        weights: &[(usize, f64)],
    ) {
        let Ok(subject) = usize::try_from(subject) else {
            return;
        };
        let start = subject.saturating_mul(n_traits);
        let end = start.saturating_add(n_traits);
        let Some(row) = self.scores.get_mut(start..end) else {
            return;
        };
        if weights.len() == n_traits {
            for (slot, (_, weight)) in row.iter_mut().zip(weights) {
                *slot += weight * dosage;
            }
            return;
        }
        for &(trait_idx, weight) in weights {
            if let Some(slot) = row.get_mut(trait_idx) {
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
        let more: f64 = site.differences.iter().map(|d| d.more).sum();
        (u64_to_f64(site.ac) + more) / u64_to_f64(site.an)
    }
}

/// Implementation of [`crate::AnalyticsEngine::score_prs_batch`].
pub(crate) fn score_prs_batch(
    engine: &WarptileEngine,
    traits: &[BatchPrsTraitSpec],
    modality: Option<ModalitySlot>,
) -> Result<BatchPrsOutput, CoreError> {
    engine.score_prs_batch_with(traits, modality, PrsOptions::default())
}

/// Implementation of [`crate::AnalyticsEngine::score_prs_batch_with`].
pub(crate) fn score_prs_batch_with(
    engine: &WarptileEngine,
    traits: &[BatchPrsTraitSpec],
    modality: Option<ModalitySlot>,
    options: PrsOptions,
) -> Result<BatchPrsOutput, CoreError> {
    engine.score_prs_batch_dosages(traits, &[], modality, options, None)
}

/// Implementation of [`crate::AnalyticsEngine::score_prs_batch_dosages`].
pub(crate) fn score_prs_batch_dosages(
    engine: &WarptileEngine,
    traits: &[BatchPrsTraitSpec],
    references: &[ReferenceWeight],
    modality: Option<ModalitySlot>,
    options: PrsOptions,
    dosages: Option<DosageSource>,
) -> Result<BatchPrsOutput, CoreError> {
    let n_traits = traits.len();
    let weights = AlleleWeights::new(traits)?;
    let mut index = SubjectIndex::live(engine, modality)?;
    if let Some(dosages) = dosages {
        index.use_dosages(dosages)?;
    }
    let ctx = engine.query_context();
    let call_filter_none = engine.call_filter().is_none();
    let mut total = WindowScores::new(index.subjects.len(), n_traits);
    let windows = weights.alleles.chunk_by(|a, b| a.window == b.window);
    let windows: Vec<&[WeightedAllele]> = windows.collect();
    map_in_order(
        &windows,
        |alleles| {
            score_window(
                ctx,
                &index,
                alleles,
                &weights,
                n_traits,
                modality,
                options,
                call_filter_none,
            )
        },
        |part| {
            total.merge(&part);
            Ok(())
        },
    )?;
    let references = ReferenceWeights::new(traits, references)?;
    let windows = references
        .others
        .alleles
        .chunk_by(|a, b| a.window == b.window);
    let windows: Vec<&[WeightedAllele]> = windows.collect();
    map_in_order(
        &windows,
        |others| {
            score_references(
                ctx,
                &index,
                others,
                &references,
                n_traits,
                modality,
                options,
            )
        },
        |part| {
            total.merge(&part);
            Ok(())
        },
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

#[allow(clippy::too_many_arguments)]
fn score_window(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    alleles: &[WeightedAllele],
    weights: &AlleleWeights,
    n_traits: usize,
    modality: Option<ModalitySlot>,
    options: PrsOptions,
    call_filter_none: bool,
) -> Result<WindowScores, CoreError> {
    let mut out = WindowScores::new(index.subjects.len(), n_traits);
    let Some(window) = alleles.first().map(|allele| allele.window) else {
        return Ok(out);
    };
    if call_filter_none
        && let Some(fast) = wsyl_prs::try_score_window_wsyl(
            ctx, index, alleles, weights, n_traits, modality, window,
        )?
    {
        return Ok(fast);
    }
    let wanted: BTreeSet<AlleleUid> = alleles.iter().map(|allele| allele.uid).collect();
    let request = RegionRequest {
        contig: window.contig,
        range: 0..u32::MAX,
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: modality,
        alleles: Some(&wanted),
    };
    for_each_site(ctx, index, window, &request, |site| {
        let Some(site_weights) = site.uid.and_then(|uid| weights.of(alleles, &uid)) else {
            return Ok(());
        };
        if !site.known {
            return Ok(());
        }
        for &(trait_idx, _) in site_weights {
            if let Some(n) = out.matched.get_mut(trait_idx) {
                *n = n.saturating_add(1);
            }
        }
        for &(subject, dosage) in &site.carriers {
            out.add(n_traits, subject, f64::from(dosage), site_weights);
        }
        for d in &site.differences {
            out.add(n_traits, d.subject, d.more, site_weights);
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

/// Weights of reference alleles, whose copies are those that are neither of another allele nor `*`.
struct ReferenceWeights {
    /// The other alleles, with the weights that their copies take away.
    others: AlleleWeights,
    /// Number of the trait and weight by position, sorted by trait.
    at: BTreeMap<(ContigId, u32), Vec<(usize, f64)>>,
}

impl ReferenceWeights {
    fn new(traits: &[BatchPrsTraitSpec], given: &[ReferenceWeight]) -> Result<Self, CoreError> {
        let name = |spec: &BatchPrsTraitSpec| BatchPrsTraitSpec {
            name: spec.name.clone(),
            weights: Vec::new(),
        };
        let mut others: Vec<BatchPrsTraitSpec> = traits.iter().map(name).collect();
        let mut at: BTreeMap<_, BTreeMap<usize, f64>> = BTreeMap::new();
        for reference in given {
            let first = reference.others.first().and_then(allele_scan_locus);
            let (Some(spec), Some(locus)) = (others.get_mut(reference.trait_idx), first) else {
                continue;
            };
            let taken = reference.others.iter().map(|uid| (*uid, -reference.weight));
            spec.weights.extend(taken);
            let weights = at.entry(locus).or_default();
            *weights.entry(reference.trait_idx).or_insert(0.0) += reference.weight;
        }
        let sorted = at.into_iter().map(|(k, w)| (k, w.into_iter().collect()));
        Ok(Self {
            others: AlleleWeights::new(&others)?,
            at: sorted.collect(),
        })
    }
}

/// Scores the reference alleles of a window, where `others` are the alleles that replace them.
fn score_references(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    others: &[WeightedAllele],
    weights: &ReferenceWeights,
    n_traits: usize,
    modality: Option<ModalitySlot>,
    options: PrsOptions,
) -> Result<WindowScores, CoreError> {
    let mut out = WindowScores::new(index.subjects.len(), n_traits);
    let Some(window) = others.first().map(|allele| allele.window) else {
        return Ok(out);
    };
    let wanted: BTreeSet<AlleleUid> = others.iter().map(|allele| allele.uid).collect();
    let request = RegionRequest {
        contig: window.contig,
        range: 0..u32::MAX,
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: modality,
        alleles: Some(&wanted),
    };
    // What two reference alleles at every position so far are worth.
    let mut two_everywhere = vec![0.0; n_traits];
    let mut last = None;
    for_each_site(ctx, index, window, &request, |site| {
        // If nobody has another allele, the tiles may not mention it, but the calls are there.
        let Some(other) = site.uid.and_then(|uid| weights.others.of(others, &uid)) else {
            return Ok(());
        };
        // The copies of the locus count once, with the first of its alleles.
        let locus = (window.contig, site.pos);
        let whole = weights.at.get(&locus).filter(|_| last != Some(locus));
        last = Some(locus);
        for &(subject, dosage) in &site.carriers {
            out.add(n_traits, subject, f64::from(dosage), other);
        }
        for d in &site.differences {
            out.add(n_traits, d.subject, d.more, other);
        }
        if let Some(whole) = whole {
            for &(trait_idx, weight) in whole {
                if let Some(n) = out.matched.get_mut(trait_idx) {
                    *n = n.saturating_add(1);
                }
                if let Some(sum) = two_everywhere.get_mut(trait_idx) {
                    *sum += 2.0 * weight;
                }
            }
            for (subjects, copies) in [
                (&site.haploid, -1.0),
                (&site.star, -1.0),
                (&site.two_stars, -1.0),
                (&site.absent, -2.0),
                (&site.missing, -2.0),
            ] {
                for &subject in subjects {
                    out.add(n_traits, subject, copies, whole);
                }
            }
        }
        let frequency = allele_frequency(site);
        let not_star = 1.0 - u64_to_f64(site.star_ac) / u64_to_f64(site.an.max(1));
        for &idx in &site.missing {
            let slot = usize::try_from(idx).unwrap_or(usize::MAX);
            let Some(&subject) = index.subjects.get(slot) else {
                continue;
            };
            let copies = f64::from(expected_copies(ctx, window, site.pos, subject));
            if copies == 0.0 {
                continue;
            }
            if options.mean_imputation && site.an > 0 {
                out.add(n_traits, idx, copies * frequency, other);
            }
            let Some(whole) = whole else {
                continue;
            };
            if let Some(n) = out.missing.get_mut(slot) {
                *n = n.saturating_add(1);
            }
            if options.mean_imputation && site.an > 0 {
                out.add(n_traits, idx, copies * not_star, whole);
            }
        }
        Ok(())
    })?;
    if n_traits > 0 {
        for row in out.scores.chunks_mut(n_traits) {
            for (score, two) in row.iter_mut().zip(&two_everywhere) {
                *score += two;
            }
        }
    }
    Ok(out)
}
