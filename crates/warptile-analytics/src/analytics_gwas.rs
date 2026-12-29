//! Single-variant association tests.
//!
//! A [`GwasPlan`] holds what does not depend on the variant. Windows are tested independently, so a
//! caller can write results without holding those of a whole genome.

use crate::AnalyticsEngine;
use std::collections::BTreeSet;
use std::ops::Range;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, ContigId, CoreError, ModalitySlot, PrecedenceOrder, VariantClass, WindowId,
};

use crate::analytics_case_control::{
    CaseControlCounts, CaseControlModel, FirthAccuracy, NullCache, TraitKind,
};
use crate::analytics_covariates::{AdjustedGwas, AdjustedModel, GwasCovariates};
use crate::analytics_dosages::DosageSummary;
use crate::analytics_model::GeneticModel;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::ordered::map_in_order;
use warptile_catalog::query::QueryContext;
use warptile_catalog::query_window::{RegionRequest, windows_in_range};

/// Alleles tested together without fractional dosages; with them, [`DOSAGE_SITES_AT_ONCE`].
const SITES_AT_ONCE: usize = 128;
const DOSAGE_SITES_AT_ONCE: usize = 32;

/// Per-site multi-trait `X^T · Y` vector returned by [`crate::AnalyticsEngine::gwas_xty`].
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
    pub(crate) model: Model,
    pub(crate) genetic_model: GeneticModel,
}

pub(crate) enum Model {
    Simple(Vec<TraitColumn>),
    Adjusted(Box<AdjustedModel>),
    CaseControl(CaseControlModel),
    /// Quantitative traits, which can account for relatives.
    Related(CaseControlModel),
}

impl GwasPlan {
    const fn new(index: SubjectIndex, modality: Option<ModalitySlot>, model: Model) -> Self {
        Self {
            index,
            modality,
            model,
            genetic_model: GeneticModel::Additive,
        }
    }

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
        let min_par = match &self.model {
            Model::Adjusted(m) if self.genetic_model == GeneticModel::Additive => {
                let res = m.regress(sites);
                return res.into_iter().map(|t| (t, Vec::new())).collect();
            }
            Model::CaseControl(_) | Model::Related(_) => 16,
            Model::Simple(_) => 32,
            Model::Adjusted(_) => usize::MAX,
        };
        if sites.len() >= min_par {
            return sites
                .par_iter()
                .with_min_len(16)
                .map_init(NullCache::new, |c, s| self.test(ctx, window, s, c))
                .collect();
        }
        let test = |s| self.test(ctx, window, s, cache);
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

/// Implementation of [`crate::AnalyticsEngine::gwas_xty`].
pub(crate) fn gwas_xty(
    engine: &WarptileEngine,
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
    let sites = engine.gwas_linear(&phenotypes, region, modality)?;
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

/// Implementation of [`crate::AnalyticsEngine::gwas_linear`].
pub(crate) fn gwas_linear(
    engine: &WarptileEngine,
    phenotypes: &[Vec<Option<f64>>],
    region: GwasRegion,
    modality: Option<ModalitySlot>,
) -> Result<Vec<GwasSite>, CoreError> {
    gwas_sites(
        engine,
        &engine.gwas_plan(phenotypes, None, modality)?,
        region,
    )
}

/// Implementation of [`crate::AnalyticsEngine::gwas_linear_covariates`].
pub(crate) fn gwas_linear_covariates(
    engine: &WarptileEngine,
    phenotypes: &[Vec<Option<f64>>],
    covariates: &GwasCovariates,
    region: GwasRegion,
    modality: Option<ModalitySlot>,
) -> Result<AdjustedGwas, CoreError> {
    let plan = engine.gwas_plan(phenotypes, Some(covariates), modality)?;
    Ok(AdjustedGwas {
        sites: gwas_sites(engine, &plan, region)?,
        constant_covariates: plan.constant_covariates().to_vec(),
    })
}

/// Implementation of [`crate::AnalyticsEngine::gwas_plan`].
pub(crate) fn gwas_plan(
    engine: &WarptileEngine,
    phenotypes: &[Vec<Option<f64>>],
    covariates: Option<&GwasCovariates>,
    modality: Option<ModalitySlot>,
) -> Result<GwasPlan, CoreError> {
    let mut index = SubjectIndex::live(engine, modality)?;
    index.accept_planes();
    let n_subjects = index.subjects.len();
    let model = if let Some(covariates) = covariates {
        let model = AdjustedModel::new(phenotypes, covariates, n_subjects)?;
        Model::Adjusted(Box::new(model))
    } else {
        let traits = phenotypes.iter().enumerate();
        let traits = traits.map(|(i, column)| TraitColumn::new(i, column, n_subjects));
        Model::Simple(traits.collect::<Result<_, _>>()?)
    };
    Ok(GwasPlan::new(index, modality, model))
}

/// Implementation of [`crate::AnalyticsEngine::case_control_plan`].
pub(crate) fn case_control_plan(
    engine: &WarptileEngine,
    phenotypes: &[Vec<Option<f64>>],
    covariates: Option<&GwasCovariates>,
    modality: Option<ModalitySlot>,
) -> Result<GwasPlan, CoreError> {
    engine.case_control_plan_with(phenotypes, covariates, &[], modality)
}

/// Implementation of [`crate::AnalyticsEngine::case_control_plan_with`].
pub(crate) fn case_control_plan_with(
    engine: &WarptileEngine,
    phenotypes: &[Vec<Option<f64>>],
    covariates: Option<&GwasCovariates>,
    own: &[Vec<Option<f64>>],
    modality: Option<ModalitySlot>,
) -> Result<GwasPlan, CoreError> {
    let mut index = SubjectIndex::live(engine, modality)?;
    index.accept_planes();
    let n = index.subjects.len();
    let model = CaseControlModel::new(TraitKind::CaseControl, phenotypes, covariates, own, n)?;
    Ok(GwasPlan::new(index, modality, Model::CaseControl(model)))
}

/// Implementation of [`crate::AnalyticsEngine::related_plan`].
pub(crate) fn related_plan(
    engine: &WarptileEngine,
    phenotypes: &[Vec<Option<f64>>],
    covariates: Option<&GwasCovariates>,
    modality: Option<ModalitySlot>,
) -> Result<GwasPlan, CoreError> {
    let mut index = SubjectIndex::live(engine, modality)?;
    index.accept_planes();
    let n = index.subjects.len();
    let model = CaseControlModel::new(TraitKind::Quantitative, phenotypes, covariates, &[], n)?;
    Ok(GwasPlan::new(index, modality, Model::Related(model)))
}

/// Implementation of [`crate::AnalyticsEngine::gwas_windows`].
pub(crate) fn gwas_windows(engine: &WarptileEngine, region: GwasRegion) -> Vec<WindowId> {
    let ctx = engine.query_context();
    let contigs = region.contig.map_or_else(
        || engine.contigs_with_data(),
        |contig| BTreeSet::from([contig]),
    );
    contigs
        .into_iter()
        .flat_map(|contig| windows_in_range(ctx, contig, &region.range()))
        .collect()
}

/// Implementation of [`crate::AnalyticsEngine::gwas_window`].
pub(crate) fn gwas_window(
    engine: &WarptileEngine,
    plan: &GwasPlan,
    region: GwasRegion,
    window: WindowId,
    alleles: Option<&BTreeSet<AlleleUid>>,
) -> Result<Vec<GwasSite>, CoreError> {
    engine.query_context().ensure_hydrated()?;
    let (mut out, mut cache) = (Vec::new(), NullCache::new());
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
    let ctx = engine.query_context();
    engine.leaving_tile_cache(window, || {
        if let Some(fast) = wsyl::try_gwas_window_wsyl(engine, plan, region, window, alleles)? {
            out = fast;
            return Ok::<_, CoreError>(());
        }
        let mut pool: Vec<SiteGenotypes> = Vec::with_capacity(SITES_AT_ONCE);
        let (mut len, mut dosages) = (0_usize, 0_usize);
        let mut test = |pool: &mut [SiteGenotypes], len: &mut usize| {
            let active = pool.get_mut(..*len).unwrap_or_default();
            if active.is_empty() {
                return;
            }
            let results = plan.test_all(ctx, window, active, &mut cache);
            for (site, (traits, case_control)) in active.iter_mut().zip(results) {
                out.extend(site.uid.map(|allele_uid| GwasSite {
                    contig: window.contig,
                    pos_0based: site.pos,
                    allele_uid,
                    traits,
                    case_control,
                }));
                site.reset();
            }
            *len = 0;
        };
        for_each_site(ctx, &plan.index, window, &request, |site| {
            // An allele that is asked for can be one that a scan of all does not have.
            if site.known && site.uid.is_some() {
                dosages = dosages.saturating_add(site.differences.len());
                if len == pool.len() {
                    pool.push(SiteGenotypes::default());
                }
                if let Some(slot) = pool.get_mut(len) {
                    std::mem::swap(slot, site);
                    len = len.saturating_add(1);
                }
                let limit = if dosages == 0 {
                    SITES_AT_ONCE
                } else {
                    DOSAGE_SITES_AT_ONCE
                };
                if len >= limit || dosages > plan.index.subjects.len() {
                    test(&mut pool, &mut len);
                    dosages = 0;
                }
            }
            Ok(())
        })?;
        test(&mut pool, &mut len);
        Ok::<_, CoreError>(())
    })?;
    Ok(out)
}

fn gwas_sites(
    engine: &WarptileEngine,
    plan: &GwasPlan,
    region: GwasRegion,
) -> Result<Vec<GwasSite>, CoreError> {
    engine.query_context().ensure_hydrated()?;
    let (mut out, windows) = (Vec::new(), engine.gwas_windows(region));
    let map = |&w: &WindowId| engine.gwas_window(plan, region, w, None);
    map_in_order(&windows, map, |part| {
        out.extend(part);
        Ok(())
    })?;
    Ok(out)
}

#[path = "analytics_gwas_trait.rs"]
mod trait_col;
#[path = "analytics_gwas_wsyl.rs"]
pub(crate) mod wsyl;
pub(crate) use trait_col::TraitColumn;
