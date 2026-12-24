//! Multi-trait polygenic scores and single-variant association tests.
//!
//! Both read the shared locus evaluator, so uncompacted data, modality precedence per locus, assay
//! scope, site QC, ploidy and `*` alleles behave exactly as in `AC`/`AN` queries.

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, ModalitySlot, PrecedenceOrder, VariantClass,
    WindowId,
};

use crate::analytics::u64_to_f64;
use crate::analytics_covariates::{AdjustedGwas, AdjustedModel, GwasCovariates};
use crate::analytics_sites::{
    SiteGenotypes, SubjectIndex, expected_copies, for_each_site, map_windows_in_order,
};
use crate::analytics_stats::RegressionSums;
use crate::engine::WarptileEngine;
use crate::facts::allele_scan_locus;
use crate::query::QueryContext;
use crate::query_window::{RegionRequest, windows_in_range};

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

/// Per-site multi-trait `X^T · Y` vector returned by [`WarptileEngine::gwas_xty`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GwasSiteScore {
    /// Contig anchoring the variant site.
    pub contig: ContigId,
    /// Zero-based genomic start coordinate.
    pub pos_0based: u32,
    /// Canonical [`AlleleUid`].
    pub allele_uid: AlleleUid,
    /// Dot product `sum_i x_{i,site} * y_{i,t}` for each trait `t` in `0..phenotypes.len()`.
    pub xty: Vec<f64>,
}

/// Association of one allele with every trait.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GwasSite {
    /// Contig anchoring the variant site.
    pub contig: ContigId,
    /// Zero-based genomic start coordinate.
    pub pos_0based: u32,
    /// Canonical [`AlleleUid`].
    pub allele_uid: AlleleUid,
    /// One result per trait, in input order.
    pub traits: Vec<GwasTraitResult>,
}

/// Linear regression of one trait on the allele dosage, with an intercept.
///
/// Only subjects with a genotype, a phenotype and every covariate take part.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct GwasTraitResult {
    /// Subjects in the regression.
    pub n: u64,
    /// Allele count among them.
    pub ac: u64,
    /// Allele number among them (including `*`).
    pub an: u64,
    /// `sum_i x_i * y_i`.
    pub xty: f64,
    /// Effect per allele copy; `None` when it is undefined: a constant genotype or phenotype, a
    /// genotype collinear with the covariates, or no residual degree of freedom.
    pub beta: Option<f64>,
    /// Standard error of `beta`.
    pub se: Option<f64>,
    /// `beta / se`, Student-t distributed with `n - 2` degrees of freedom, less one per covariate.
    pub t_stat: Option<f64>,
    /// Two-sided p-value of `t_stat`.
    pub p_value: Option<f64>,
}

/// Region filter of a GWAS scan; `None` means unrestricted.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct GwasRegion {
    /// Contig.
    pub contig: Option<ContigId>,
    /// Inclusive zero-based start.
    pub start_0based: Option<u32>,
    /// Exclusive zero-based end.
    pub end_0based_excl: Option<u32>,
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

    /// Multi-trait `X^T · Y` over subjects with a genotype; a thin view of [`Self::gwas_linear`].
    ///
    /// # Errors
    /// Same as [`Self::gwas_linear`], and [`CoreError::Codec`] on non-finite phenotypes.
    pub fn gwas_xty(
        &self,
        phenotypes: &[Vec<f64>],
        contig: Option<ContigId>,
        start_0based: Option<u32>,
        end_0based_excl: Option<u32>,
        modality: Option<ModalitySlot>,
    ) -> Result<Vec<GwasSiteScore>, CoreError> {
        let phenotypes: Vec<Vec<Option<f64>>> = phenotypes
            .iter()
            .map(|t| t.iter().copied().map(Some).collect())
            .collect();
        let region = GwasRegion {
            contig,
            start_0based,
            end_0based_excl,
        };
        let sites = self.gwas_linear(&phenotypes, region, modality)?;
        Ok(sites
            .into_iter()
            .map(|site| GwasSiteScore {
                contig: site.contig,
                pos_0based: site.pos_0based,
                allele_uid: site.allele_uid,
                xty: site.traits.iter().map(|t| t.xty).collect(),
            })
            .collect())
    }

    /// Tests every allele of `region` for association with each trait by ordinary least squares
    /// with an intercept and no covariates (the model of `plink2 --glm allow-no-covars` for
    /// quantitative traits).
    ///
    /// `phenotypes[trait][subject]` follows [`Self::live_subjects`]; `None` marks a missing
    /// phenotype. Subjects lacking the genotype or the phenotype are excluded per trait and site.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on phenotype dimension mismatches or non-finite values, or
    /// `.wtl` storage or decoding errors.
    pub fn gwas_linear(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        region: GwasRegion,
        modality: Option<ModalitySlot>,
    ) -> Result<Vec<GwasSite>, CoreError> {
        let index = SubjectIndex::live(self, modality)?;
        let traits: Vec<TraitColumn> = phenotypes
            .iter()
            .enumerate()
            .map(|(i, column)| TraitColumn::new(i, column, index.subjects.len()))
            .collect::<Result<_, _>>()?;
        if traits.is_empty() || index.subjects.is_empty() {
            return Ok(Vec::new());
        }
        let regress = |site: &_| traits.iter().map(|t| t.regress(site)).collect();
        self.scan_gwas(&index, region, modality, regress)
    }

    /// [`Self::gwas_linear`] with covariates, the model of `plink2 --glm hide-covar`.
    ///
    /// Subjects without a value for every covariate are excluded. A covariate with one value among
    /// the subjects of a trait is left out for that trait. Statistics are undefined where the
    /// predictors at a site exceed the `plink2` collinearity limits (absolute correlation 0.999,
    /// variance inflation factor 50).
    ///
    /// # Errors
    /// Same as [`Self::gwas_linear`], and [`CoreError::Codec`] on covariates of the wrong length,
    /// with non-finite values, or exceeding the collinearity limits among themselves.
    pub fn gwas_linear_covariates(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: &GwasCovariates,
        region: GwasRegion,
        modality: Option<ModalitySlot>,
    ) -> Result<AdjustedGwas, CoreError> {
        let index = SubjectIndex::live(self, modality)?;
        let model = AdjustedModel::new(phenotypes, covariates, index.subjects.len())?;
        let sites = if phenotypes.is_empty() || index.subjects.is_empty() {
            Vec::new()
        } else {
            self.scan_gwas(&index, region, modality, |site| model.regress(site))?
        };
        Ok(AdjustedGwas {
            sites,
            constant_covariates: model.constant_covariates,
        })
    }

    /// Applies `regress` to every allele of `region`.
    fn scan_gwas(
        &self,
        index: &SubjectIndex,
        region: GwasRegion,
        modality: Option<ModalitySlot>,
        regress: impl Fn(&SiteGenotypes) -> Vec<GwasTraitResult> + Sync,
    ) -> Result<Vec<GwasSite>, CoreError> {
        let ctx = self.query_context();
        let range = region.start_0based.unwrap_or(0)..region.end_0based_excl.unwrap_or(u32::MAX);
        let windows: Vec<WindowId> = match region.contig {
            Some(contig) => windows_in_range(ctx, contig, &range),
            None => self
                .contigs_with_data()
                .into_iter()
                .flat_map(|contig| windows_in_range(ctx, contig, &range))
                .collect(),
        };
        let mut out = Vec::new();
        map_windows_in_order(
            &windows,
            |&window| regress_window(ctx, index, window, &range, modality, &regress),
            |part| out.extend(part),
        )?;
        Ok(out)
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

    fn contigs_with_data(&self) -> BTreeSet<ContigId> {
        let ctx = self.query_context();
        let mut out: BTreeSet<ContigId> = self
            .partitions
            .super_tiles
            .keys()
            .map(|id| id.window.contig)
            .collect();
        for &stripe in self.vectors.keys() {
            out.extend(
                ctx.wal
                    .windows_of_stripe(stripe)
                    .into_iter()
                    .map(|w| w.contig),
            );
        }
        out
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

/// One phenotype, centred to keep the regression sums well conditioned.
struct TraitColumn {
    mean: f64,
    /// Centred values; `NaN` marks a missing phenotype.
    centred: Vec<f64>,
    n: u64,
    y: f64,
    yy: f64,
}

impl TraitColumn {
    fn new(idx: usize, values: &[Option<f64>], n_subjects: usize) -> Result<Self, CoreError> {
        if values.len() != n_subjects {
            return Err(CoreError::Codec(format!(
                "phenotype trait {idx} length {} does not match live subject count {n_subjects}",
                values.len()
            )));
        }
        let mut n = 0_u64;
        let mut mean = 0.0;
        for value in values.iter().copied().flatten() {
            if !value.is_finite() {
                return Err(CoreError::Codec(format!(
                    "non-finite phenotype value {value} in trait {idx}"
                )));
            }
            n = n.saturating_add(1);
            mean += (value - mean) / u64_to_f64(n);
        }
        let centred: Vec<f64> = values
            .iter()
            .map(|v| v.map_or(f64::NAN, |v| v - mean))
            .collect();
        let present = || centred.iter().copied().filter(|v| !v.is_nan());
        Ok(Self {
            mean,
            n,
            y: present().sum(),
            yy: present().map(|v| v * v).sum(),
            centred,
        })
    }

    /// Centred phenotype of a subject, `None` when missing.
    fn value(&self, subject: u32) -> Option<f64> {
        self.centred
            .get(usize::try_from(subject).ok()?)
            .copied()
            .filter(|v| !v.is_nan())
    }

    fn regress(&self, site: &SiteGenotypes) -> GwasTraitResult {
        let mut sums = RegressionSums {
            y: self.y,
            yy: self.yy,
            ..RegressionSums::default()
        };
        let (mut n, mut ac) = (self.n, 0_u64);
        for &subject in site.missing.iter().chain(&site.absent) {
            if let Some(y) = self.value(subject) {
                n = n.saturating_sub(1);
                sums.y -= y;
                sums.yy -= y * y;
            }
        }
        let mut xty = 0.0;
        for &(subject, dosage) in &site.carriers {
            if let Some(y) = self.value(subject) {
                let x = f64::from(dosage);
                ac = ac.saturating_add(u64::from(dosage));
                sums.xx += x * x;
                sums.xy += x * y;
                xty += x * (y + self.mean);
            }
        }
        let haploid = site
            .haploid
            .iter()
            .filter(|&&s| self.value(s).is_some())
            .count();
        (sums.n, sums.x) = (u64_to_f64(n), u64_to_f64(ac));
        let slope = sums.slope();
        GwasTraitResult {
            n,
            ac,
            an: n
                .saturating_mul(2)
                .saturating_sub(u64::try_from(haploid).unwrap_or(u64::MAX)),
            xty,
            beta: slope.map(|s| s.beta),
            se: slope.map(|s| s.se),
            t_stat: slope.map(|s| s.t),
            p_value: slope.map(|s| s.p),
        }
    }
}

fn regress_window(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    window: WindowId,
    range: &Range<u32>,
    modality: Option<ModalitySlot>,
    regress: &impl Fn(&SiteGenotypes) -> Vec<GwasTraitResult>,
) -> Result<Vec<GwasSite>, CoreError> {
    let request = RegionRequest {
        contig: window.contig,
        range: range.clone(),
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: modality,
        alleles: None,
    };
    let mut out = Vec::new();
    for_each_site(ctx, index, window, &request, |site| {
        if let Some(allele_uid) = site.uid {
            out.push(GwasSite {
                contig: window.contig,
                pos_0based: site.pos,
                allele_uid,
                traits: regress(site),
            });
        }
        Ok(())
    })?;
    Ok(out)
}
