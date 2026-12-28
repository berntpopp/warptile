//! Single-variant association tests.
//!
//! A [`GwasPlan`] holds what does not depend on the variant. Windows are tested independently, so a
//! caller can write results without holding those of a whole genome.

use std::collections::BTreeSet;
use std::ops::Range;

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, ContigId, CoreError, ModalitySlot, PrecedenceOrder, VariantClass, WindowId,
};

use crate::analytics::u64_to_f64;
use crate::analytics_case_control::{
    CaseControlCounts, CaseControlModel, FirthAccuracy, NullCache, TraitKind,
};
use crate::analytics_covariates::{AdjustedGwas, AdjustedModel, GwasCovariates};
use crate::analytics_dosages::DosageSummary;
use crate::analytics_model::GeneticModel;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use crate::analytics_stats::RegressionSums;
use crate::engine::WarptileEngine;
use crate::ordered::map_in_order;
use crate::query::QueryContext;
use crate::query_window::{RegionRequest, windows_in_range};

/// Alleles that are tested together if few of their dosages are not whole copies, which need much memory.
const SITES_AT_ONCE: usize = 32;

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
    /// For case-control traits, the genotypes of each group per trait; otherwise empty.
    pub case_control: Vec<CaseControlCounts>,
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
    /// Only after [`GwasPlan::use_dosages`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dosage: Option<DosageSummary>,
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

impl GwasRegion {
    pub(crate) fn range(&self) -> Range<u32> {
        self.start_0based.unwrap_or(0)..self.end_0based_excl.unwrap_or(u32::MAX)
    }

    /// Whether the region has this 0-based position.
    #[must_use]
    pub fn contains(&self, contig: ContigId, pos_0based: u32) -> bool {
        self.contig.is_none_or(|c| c == contig) && self.range().contains(&pos_0based)
    }
}

/// Subjects, traits and covariates of a GWAS, ready to be applied to variants.
pub struct GwasPlan {
    pub(crate) index: SubjectIndex,
    modality: Option<ModalitySlot>,
    model: Model,
    pub(crate) genetic_model: GeneticModel,
}

enum Model {
    Simple(Vec<TraitColumn>),
    Adjusted(Box<AdjustedModel>),
    CaseControl(CaseControlModel),
    /// Quantitative traits, which can account for relatives.
    Related(CaseControlModel),
}

impl GwasPlan {
    /// Per trait, the covariates left out because all its subjects share one value.
    #[must_use]
    pub fn constant_covariates(&self) -> &[Vec<String>] {
        match &self.model {
            Model::Simple(_) => &[],
            Model::Adjusted(model) => &model.constant_covariates,
            Model::CaseControl(model) | Model::Related(model) => &model.constant_covariates,
        }
    }

    /// Sets where Firth's test may be approximated. It has no effect on quantitative traits.
    pub fn set_firth(&mut self, accuracy: FirthAccuracy) {
        if let Model::CaseControl(model) | Model::Related(model) = &mut self.model {
            model.firth = accuracy;
        }
    }

    /// The model if it can account for relatives.
    pub(crate) fn related_model_mut(&mut self) -> Result<&mut CaseControlModel, CoreError> {
        match &mut self.model {
            Model::CaseControl(model) | Model::Related(model) => Ok(model),
            Model::Simple(_) | Model::Adjusted(_) => Err(CoreError::Codec(
                "this plan cannot account for relatives".to_owned(),
            )),
        }
    }

    fn is_empty(&self) -> bool {
        let traits = match &self.model {
            Model::Simple(traits) => traits.len(),
            Model::Adjusted(model) => model.n_traits(),
            Model::CaseControl(model) | Model::Related(model) => model.n_traits(),
        };
        traits == 0 || self.index.subjects.is_empty()
    }

    pub(crate) fn regress(
        &self,
        site: &SiteGenotypes,
        copies: impl Fn(u32) -> u8,
        cache: &mut NullCache,
    ) -> (Vec<GwasTraitResult>, Vec<CaseControlCounts>) {
        match &self.model {
            Model::Simple(traits) => (traits.iter().map(|t| t.regress(site)).collect(), Vec::new()),
            Model::Adjusted(model) => {
                let results = model.regress(std::slice::from_ref(site)).pop();
                (results.unwrap_or_default(), Vec::new())
            }
            Model::CaseControl(model) => model.regress(site, copies, cache),
            Model::Related(model) => (model.regress(site, copies, cache).0, Vec::new()),
        }
    }

    /// [`Self::test`] for each of `sites`. Alleles that are tested alike read the subjects only once.
    fn test_all(
        &self,
        ctx: QueryContext<'_>,
        window: WindowId,
        sites: &[SiteGenotypes],
        cache: &mut NullCache,
    ) -> Vec<(Vec<GwasTraitResult>, Vec<CaseControlCounts>)> {
        if let Model::Adjusted(model) = &self.model
            && self.genetic_model == GeneticModel::Additive
        {
            let results = model.regress(sites).into_iter();
            return results.map(|traits| (traits, Vec::new())).collect();
        }
        let test = |site| self.test(ctx, window, site, cache);
        sites.iter().map(test).collect()
    }

    /// What is known of the allele itself per trait, without its effect, and the counts of its groups.
    pub(crate) fn count(&self, site: &SiteGenotypes) -> Vec<(GwasTraitResult, CaseControlCounts)> {
        match &self.model {
            Model::Simple(_) | Model::Adjusted(_) => {
                let (traits, _) = self.regress(site, |_| 2, &mut NullCache::new());
                let count = |t| (t, CaseControlCounts::default());
                traits.into_iter().map(count).collect()
            }
            Model::CaseControl(model) | Model::Related(model) => model.count(site),
        }
    }
}

impl WarptileEngine {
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
    /// # Errors
    /// Same as [`Self::gwas_plan`] and [`Self::gwas_window`].
    pub fn gwas_linear(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        region: GwasRegion,
        modality: Option<ModalitySlot>,
    ) -> Result<Vec<GwasSite>, CoreError> {
        self.gwas_sites(&self.gwas_plan(phenotypes, None, modality)?, region)
    }

    /// [`Self::gwas_linear`] with covariates, the model of `plink2 --glm hide-covar`.
    ///
    /// # Errors
    /// Same as [`Self::gwas_plan`] and [`Self::gwas_window`].
    pub fn gwas_linear_covariates(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: &GwasCovariates,
        region: GwasRegion,
        modality: Option<ModalitySlot>,
    ) -> Result<AdjustedGwas, CoreError> {
        let plan = self.gwas_plan(phenotypes, Some(covariates), modality)?;
        Ok(AdjustedGwas {
            sites: self.gwas_sites(&plan, region)?,
            constant_covariates: plan.constant_covariates().to_vec(),
        })
    }

    /// Prepares the regression of each trait on the allele dosage.
    ///
    /// `phenotypes[trait][subject]` follows [`Self::live_subjects`]; `None` marks a missing
    /// phenotype. Subjects lacking the genotype or the phenotype are excluded per trait and site,
    /// and those without a value for every covariate from all.
    ///
    /// A covariate with one value among the subjects of a trait is left out for that trait. With
    /// covariates, statistics are undefined where the predictors at a site exceed the `plink2`
    /// collinearity limits (absolute correlation 0.999, variance inflation factor 50).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on phenotypes or covariates of the wrong length or with
    /// non-finite values, or on covariates that exceed the collinearity limits among themselves.
    pub fn gwas_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError> {
        let mut index = SubjectIndex::live(self, modality)?;
        let n_subjects = index.subjects.len();
        let model = if let Some(covariates) = covariates {
            index.accept_planes();
            let model = AdjustedModel::new(phenotypes, covariates, n_subjects)?;
            Model::Adjusted(Box::new(model))
        } else {
            let traits = phenotypes.iter().enumerate();
            let traits = traits.map(|(i, column)| TraitColumn::new(i, column, n_subjects));
            Model::Simple(traits.collect::<Result<_, _>>()?)
        };
        Ok(GwasPlan {
            index,
            modality,
            model,
            genetic_model: GeneticModel::Additive,
        })
    }

    /// Prepares the case-control test of each trait: a logistic score test per allele, replaced by
    /// Firth's penalised likelihood ratio test where its p-value is below 0.05.
    ///
    /// With fewer than 10 cases or controls per predictor, every allele gets Firth's test. In a cohort
    /// of at least 1,000 subjects, one with fixed covariate effects comes first and is the result if
    /// its p-value is at least 0.1; see [`GwasPlan::set_firth`].
    ///
    /// Arguments are those of [`Self::gwas_plan`], with 1 for cases and 0 for controls.
    /// [`GwasTraitResult::beta`] is a log odds ratio and [`GwasTraitResult::t_stat`] the signed
    /// root of a chi-square statistic with one degree of freedom.
    ///
    /// # Errors
    /// Same as [`Self::gwas_plan`], and [`CoreError::Codec`] on other phenotype values, on traits
    /// without cases or controls, and on covariates that separate the two.
    pub fn case_control_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError> {
        self.case_control_plan_with(phenotypes, covariates, &[], modality)
    }

    /// [`Self::case_control_plan`] with one more covariate for each trait, such as
    /// [`LocoPrediction::without`](crate::LocoPrediction::without). Its missing values count as 0.
    ///
    /// # Errors
    /// Same as [`Self::case_control_plan`].
    pub fn case_control_plan_with(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        own: &[Vec<Option<f64>>],
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError> {
        let mut index = SubjectIndex::live(self, modality)?;
        index.accept_planes();
        let kind = TraitKind::CaseControl;
        let n = index.subjects.len();
        let model = CaseControlModel::new(kind, phenotypes, covariates, own, n)?;
        Ok(GwasPlan {
            index,
            modality,
            model: Model::CaseControl(model),
            genetic_model: GeneticModel::Additive,
        })
    }

    /// Prepares the same test of quantitative traits as [`Self::gwas_plan`] for
    /// [`GwasPlan::correct_for_relatives`].
    ///
    /// # Errors
    /// Same as [`Self::gwas_plan`].
    pub fn related_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError> {
        let mut index = SubjectIndex::live(self, modality)?;
        index.accept_planes();
        let kind = TraitKind::Quantitative;
        let n = index.subjects.len();
        let model = CaseControlModel::new(kind, phenotypes, covariates, &[], n)?;
        Ok(GwasPlan {
            index,
            modality,
            model: Model::Related(model),
            genetic_model: GeneticModel::Additive,
        })
    }

    /// Windows of `region` that hold data, in the order of results.
    #[must_use]
    pub fn gwas_windows(&self, region: GwasRegion) -> Vec<WindowId> {
        let ctx = self.query_context();
        let contigs = region.contig.map_or_else(
            || self.contigs_with_data(),
            |contig| BTreeSet::from([contig]),
        );
        contigs
            .into_iter()
            .flat_map(|contig| windows_in_range(ctx, contig, &region.range()))
            .collect()
    }

    /// Tests the alleles of `region` in one window, ascending by position and allele: all, or only
    /// `alleles`.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn gwas_window(
        &self,
        plan: &GwasPlan,
        region: GwasRegion,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
    ) -> Result<Vec<GwasSite>, CoreError> {
        let mut out = Vec::new();
        let mut cache = NullCache::new();
        if plan.is_empty() {
            return Ok(out);
        }
        let request = RegionRequest {
            contig: window.contig,
            range: region.range(),
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: plan.modality,
            alleles,
        };
        let ctx = self.query_context();
        self.leaving_tile_cache(window, || {
            let mut test = |sites: &mut Vec<SiteGenotypes>| {
                let results = plan.test_all(ctx, window, sites, &mut cache);
                for (site, (traits, case_control)) in sites.iter().zip(results) {
                    out.extend(site.uid.map(|allele_uid| GwasSite {
                        contig: window.contig,
                        pos_0based: site.pos,
                        allele_uid,
                        traits,
                        case_control,
                    }));
                }
                sites.clear();
            };
            let mut sites = Vec::new();
            let mut dosages = 0_usize;
            for_each_site(ctx, &plan.index, window, &request, |site| {
                // An allele that is asked for can be one that a scan of all does not have.
                if site.known && site.uid.is_some() {
                    dosages = dosages.saturating_add(site.differences.len());
                    sites.push(std::mem::take(site));
                    if sites.len() >= SITES_AT_ONCE || dosages > plan.index.subjects.len() {
                        test(&mut sites);
                        dosages = 0;
                    }
                }
                Ok(())
            })?;
            test(&mut sites);
            Ok::<_, CoreError>(())
        })?;
        Ok(out)
    }

    fn gwas_sites(&self, plan: &GwasPlan, region: GwasRegion) -> Result<Vec<GwasSite>, CoreError> {
        let mut out = Vec::new();
        map_in_order(
            &self.gwas_windows(region),
            |&window| self.gwas_window(plan, region, window, None),
            |part| {
                out.extend(part);
                Ok(())
            },
        )?;
        Ok(out)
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
                ac += u64::from(dosage);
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
        for d in &site.differences {
            if let Some(y) = self.value(d.subject) {
                sums.x += d.more;
                sums.xx += d.more * 2.0_f64.mul_add(d.copies, d.more);
                sums.xy += d.more * y;
                xty += d.more * (y + self.mean);
            }
        }
        let slope = sums.slope();
        let an = n
            .saturating_mul(2)
            .saturating_sub(u64::try_from(haploid).unwrap_or(u64::MAX));
        GwasTraitResult {
            n,
            ac,
            an,
            xty,
            beta: slope.map(|s| s.beta),
            se: slope.map(|s| s.se),
            t_stat: slope.map(|s| s.t),
            p_value: slope.map(|s| s.p),
            dosage: site
                .has_dosages
                .then(|| DosageSummary::new(n, an, sums.x, sums.xx)),
        }
    }
}
