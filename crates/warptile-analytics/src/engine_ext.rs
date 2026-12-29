//! Extension trait exposing biobank analytics methods on [`warptile_catalog::WarptileEngine`].

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, ModalitySlot, VariantClass, WindowId,
};

use crate::{
    AdjustedGwas, AlleleGroupCounts, BatchPrsOutput, BatchPrsTraitSpec, Clump, ClumpRule,
    CoxNullModel, DepthFilter, DiagnoseParams, DiagnoseReport, DiagnoseRequest, DosageSource,
    GeneAllele, GenePlan, GroupPlan, GroupTest, GwasCovariates, GwasInteractionSite, GwasPlan,
    GwasRegion, GwasSite, GwasSiteScore, GwasSurvivalSite, InteractionPlan, Kinship,
    KinshipOptions, KinshipPlan, KnownReadsByAllele, LocoOptions, LocoPrediction, NewAlleles,
    PairFractions, Pca, PcaLoadings, PcaOptions, Projection, PrsCohortReport, PrsOptions,
    PrsWeightEntry, Pruned, Pruning, RohParams, RohReport, RohRequest, RohSegment, SexEvidence,
    SitePlan, TraitKind, TrioPlan, UpdCalls, UpdParams,
};

/// Native biobank analytics methods implemented for [`warptile_catalog::WarptileEngine`].
pub trait AnalyticsEngine {
    /// Evaluates an exact `f64` VRS-keyed Polygenic Risk Score across `subjects` (or all live
    /// cohort subjects when `subjects` is `None`), grouping weights by `64 kb` window.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for non-finite weights, [`CoreError::InvalidAllele`] if a
    /// weight's [`AlleleUid`] is not anchored at `(contig, pos_0based)`, or `.wtl` storage/codec
    /// errors.
    fn score_prs_cohort(
        &self,
        weights: &[PrsWeightEntry],
        subjects: Option<&[GlobalSubjectId]>,
    ) -> Result<PrsCohortReport, CoreError>;

    /// Groups the alleles of `p_values`, which `plan` has to have. Returns the groups by ascending
    /// p-value and the number of alleles that were found on autosomes.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors, and [`CoreError::Codec`] on memory limits.
    fn clump(
        &self,
        plan: SitePlan,
        p_values: &BTreeMap<AlleleUid, f64>,
        rule: &ClumpRule,
    ) -> Result<(Vec<Clump>, usize), CoreError>;

    /// Copies of each allele in every live subject, or imputed dosages if there are any, `None`
    /// without a genotype. Genotypes that do not pass the depth filter are missing.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors, and [`CoreError::NotFound`] for an allele
    /// without data.
    fn dosages(
        &self,
        alleles: &[AlleleUid],
        modality: Option<ModalitySlot>,
        filters: (Option<DepthFilter>, Option<DosageSource>),
    ) -> Result<Vec<Vec<Option<f64>>>, CoreError>;

    /// Returns the windows in `region` where `proband` carries at least one non-reference allele,
    /// enabling lazy annotation loading on WGS cohorts.
    ///
    /// # Errors
    /// Returns storage or decoding errors.
    fn proband_carried_windows(
        &self,
        proband: GlobalSubjectId,
        region: GwasRegion,
    ) -> Result<Vec<WindowId>, CoreError>;

    /// Evaluates a single proband (singleton or trio) across `.wtl` Super-Tiles using Axis-3
    /// internal cohort AF/AN filtering, clinical annotations, phase-set-aware compound-het,
    /// whole-parent `de novo`, `ROH`, `UPD`, and HPO ranking.
    ///
    /// # Errors
    /// Returns [`CoreError`] on invalid parameters or storage/decoding errors.
    fn diagnose_proband(
        &self,
        request: &DiagnoseRequest<'_>,
        params: &DiagnoseParams,
    ) -> Result<DiagnoseReport, CoreError>;

    /// Prepares gene tests. Arguments are those of [`Self::case_control_plan_with`], also for
    /// quantitative traits.
    ///
    /// # Errors
    /// Same as [`Self::gwas_plan`] and [`Self::case_control_plan`].
    fn gene_plan(
        &self,
        kind: TraitKind,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        own: &[Vec<Option<f64>>],
        modality: Option<ModalitySlot>,
    ) -> Result<GenePlan, CoreError>;

    /// Reads the genotypes of `alleles` in one window, ascending by position and allele. Alleles
    /// that nobody carries are left out.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    fn gene_alleles(
        &self,
        plan: &GenePlan,
        window: WindowId,
        alleles: &BTreeSet<AlleleUid>,
    ) -> Result<Vec<GeneAllele>, CoreError>;

    /// Counts for each test the subjects of its group that meet its condition, for those of
    /// `alleles` that lie in `window`, ascending by position and allele.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if a test names an unknown group or needs coverage without
    /// [`GroupPlan::set_depth`], or errors reading coverage and `.wtl` tiles.
    fn group_genotypes(
        &self,
        plan: &GroupPlan,
        window: WindowId,
        alleles: &BTreeSet<AlleleUid>,
        tests: &[GroupTest],
        class: VariantClass,
    ) -> Result<Vec<AlleleGroupCounts>, CoreError>;

    /// Like [`Self::group_genotypes`], for conditions that depend on the reads of calls without
    /// the allele.
    ///
    /// # Errors
    /// Same as [`Self::group_genotypes`].
    fn group_genotypes_with_reads(
        &self,
        plan: &GroupPlan,
        window: WindowId,
        alleles: &BTreeSet<AlleleUid>,
        tests: &[GroupTest],
        class: VariantClass,
        known: &KnownReadsByAllele,
    ) -> Result<Vec<AlleleGroupCounts>, CoreError>;

    /// Multi-trait `X^T · Y` over subjects with a genotype; a thin view of [`Self::gwas_linear`].
    ///
    /// # Errors
    /// Same as [`Self::gwas_linear`], and [`CoreError::Codec`] on non-finite phenotypes.
    fn gwas_xty(
        &self,
        phenotypes: &[Vec<f64>],
        contig: Option<ContigId>,
        start_0based: Option<u32>,
        end_0based_excl: Option<u32>,
        modality: Option<ModalitySlot>,
    ) -> Result<Vec<GwasSiteScore>, CoreError>;

    /// Tests every allele of `region` for association with each trait by ordinary least squares
    /// with an intercept and no covariates.
    ///
    /// # Errors
    /// Same as [`Self::gwas_plan`] and [`Self::gwas_window`].
    fn gwas_linear(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        region: GwasRegion,
        modality: Option<ModalitySlot>,
    ) -> Result<Vec<GwasSite>, CoreError>;

    /// [`Self::gwas_linear`] with covariates, the model of `plink2 --glm hide-covar`.
    ///
    /// # Errors
    /// Same as [`Self::gwas_plan`] and [`Self::gwas_window`].
    fn gwas_linear_covariates(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: &GwasCovariates,
        region: GwasRegion,
        modality: Option<ModalitySlot>,
    ) -> Result<AdjustedGwas, CoreError>;

    /// Prepares the regression of each trait on the allele dosage.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on invalid phenotypes or covariates.
    fn gwas_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError>;

    /// Prepares the case-control test of each trait (score test + Firth fallback).
    ///
    /// # Errors
    /// Same as [`Self::gwas_plan`], and [`CoreError::Codec`] on invalid binary phenotypes.
    fn case_control_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError>;

    /// [`Self::case_control_plan`] with one additional per-trait covariate (e.g. LOCO offset).
    ///
    /// # Errors
    /// Same as [`Self::case_control_plan`].
    fn case_control_plan_with(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        own: &[Vec<Option<f64>>],
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError>;

    /// Prepares the quantitative trait plan for [`GwasPlan::correct_for_relatives`].
    ///
    /// # Errors
    /// Same as [`Self::gwas_plan`].
    fn related_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError>;

    /// Windows of `region` that hold data, in the order of results.
    fn gwas_windows(&self, region: GwasRegion) -> Vec<WindowId>;

    /// Tests the alleles of `region` in one window, ascending by position and allele.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    fn gwas_window(
        &self,
        plan: &GwasPlan,
        region: GwasRegion,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
    ) -> Result<Vec<GwasSite>, CoreError>;

    /// Mitochondrial heteroplasmy fractions for mother-child pairs at `>= least`.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    fn mitochondrial_fractions(
        &self,
        pairs: &[[GlobalSubjectId; 2]],
        alleles: Option<&BTreeMap<WindowId, BTreeSet<AlleleUid>>>,
        least: f64,
    ) -> Result<Vec<PairFractions>, CoreError>;

    /// Prepares [`Self::kinship`] of the live subjects.
    ///
    /// # Errors
    /// Returns errors of the subject registry.
    fn kinship_plan(
        &self,
        options: KinshipOptions,
        modality: Option<ModalitySlot>,
    ) -> Result<KinshipPlan, CoreError>;

    /// Kinship of all pairs from autosomal biallelic sites.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors, and [`CoreError::IntegerOverflow`] on overflow.
    fn kinship(&self, plan: &KinshipPlan) -> Result<Kinship, CoreError>;

    /// Leave-one-chromosome-out ridge predictions from common autosomal sites.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on insufficient subjects/sites/memory or storage errors.
    fn loco_prediction(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        options: &LocoOptions,
        modality: Option<ModalitySlot>,
        depth: Option<DepthFilter>,
    ) -> Result<LocoPrediction, CoreError>;

    /// Multi-trait polygenic scores (`X · W`) with mean imputation of missing genotypes.
    ///
    /// # Errors
    /// Same as [`Self::score_prs_batch_with`].
    fn score_prs_batch(
        &self,
        traits: &[BatchPrsTraitSpec],
        modality: Option<ModalitySlot>,
    ) -> Result<BatchPrsOutput, CoreError>;

    /// Multi-trait polygenic scores (`X · W`) with explicit [`PrsOptions`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any weight is non-finite, or storage/decoding errors.
    fn score_prs_batch_with(
        &self,
        traits: &[BatchPrsTraitSpec],
        modality: Option<ModalitySlot>,
        options: PrsOptions,
    ) -> Result<BatchPrsOutput, CoreError>;

    /// [`Self::score_prs_batch_with`] with optional imputed dosages.
    ///
    /// # Errors
    /// Same as [`Self::score_prs_batch_with`].
    fn score_prs_batch_dosages(
        &self,
        traits: &[BatchPrsTraitSpec],
        modality: Option<ModalitySlot>,
        options: PrsOptions,
        dosages: Option<DosageSource>,
    ) -> Result<BatchPrsOutput, CoreError>;

    /// Leading principal components of the subjects of `plan`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on invalid dimensions/memory or storage errors.
    fn pca(&self, plan: &SitePlan, options: PcaOptions) -> Result<Pca, CoreError>;

    /// Variant loadings of `pca`, which must correspond to `plan`.
    ///
    /// # Errors
    /// Returns storage/decoding errors or [`CoreError::Codec`] on memory limits.
    fn pca_loadings(&self, plan: &SitePlan, pca: &Pca) -> Result<PcaLoadings, CoreError>;

    /// Projects the subjects of `plan` onto `loadings`.
    ///
    /// # Errors
    /// Returns storage/decoding errors or [`CoreError::Codec`] on memory limits.
    fn project_pca(
        &self,
        plan: &SitePlan,
        loadings: &PcaLoadings,
        correct: bool,
    ) -> Result<Projection, CoreError>;

    /// LD-prunes correlated autosomal alleles of `plan`.
    ///
    /// # Errors
    /// Returns `.wtl` storage/decoding errors or [`CoreError::Codec`] on memory limits.
    fn prune(&self, plan: &SitePlan, pruning: &Pruning) -> Result<Pruned, CoreError>;

    /// Runs of homozygosity of one person in a region.
    ///
    /// # Errors
    /// Same as [`Self::call_roh`].
    fn call_roh_subject(
        &self,
        subject: GlobalSubjectId,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
        params: &RohParams,
    ) -> Result<Vec<RohSegment>, CoreError>;

    /// Runs of homozygosity of each person on autosomes and `chrX`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for invalid [`RohParams`], or storage/decoding errors.
    fn call_roh(
        &self,
        request: &RohRequest<'_>,
        params: &RohParams,
    ) -> Result<Vec<(GlobalSubjectId, Vec<RohSegment>)>, CoreError>;

    /// Runs of homozygosity with gap-excluded autosomal covered span (`F_ROH`) and LD telemetry.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on invalid [`RohParams`] or storage/decoding errors.
    fn call_roh_with_summary(
        &self,
        request: &RohRequest<'_>,
        params: &RohParams,
    ) -> Result<RohReport, CoreError>;

    /// Counts non-PAR sex-chromosome genotypes independent of registered karyotypes.
    ///
    /// # Errors
    /// Returns subject registry or `.wtl` storage/decoding errors.
    fn sex_evidence(
        &self,
        modality: Option<ModalitySlot>,
        depth: Option<DepthFilter>,
        people: Option<&[GlobalSubjectId]>,
    ) -> Result<SexEvidence, CoreError>;

    /// Scans `window` with a fitted [`CoxNullModel`] (`SPACox` survival GWAS).
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    fn gwas_survival_window(
        &self,
        null: &CoxNullModel,
        region: GwasRegion,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
        modality: Option<ModalitySlot>,
    ) -> Result<Vec<GwasSurvivalSite>, CoreError>;

    /// Prepares a `G x E` interaction scan.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on dimension mismatch or too few complete subjects.
    fn interaction_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        env_column: &[Option<f64>],
        modality: Option<ModalitySlot>,
    ) -> Result<InteractionPlan, CoreError>;

    /// Scans `window` for `G x E` interaction effects with Huber-White HC3 sandwich SEs.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    fn gwas_interaction_window(
        &self,
        plan: &InteractionPlan,
        region: GwasRegion,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
    ) -> Result<Vec<GwasInteractionSite>, CoreError>;

    /// De novo alleles in `window` carried by children of `plan` and absent in whole-called parents.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    fn new_alleles(
        &self,
        plan: &TrioPlan,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
    ) -> Result<NewAlleles, CoreError>;

    /// Uniparental disomy of the children of `plan` on autosomes.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on invalid parameters or storage/decoding errors.
    fn uniparental_disomy(
        &self,
        plan: &TrioPlan,
        alleles: Option<&BTreeMap<WindowId, BTreeSet<AlleleUid>>>,
        params: &UpdParams,
    ) -> Result<UpdCalls, CoreError>;

    /// Like [`Self::uniparental_disomy`], restricted to the contig/window span of `region`.
    ///
    /// # Errors
    /// Same as [`Self::uniparental_disomy`].
    fn uniparental_disomy_in_region(
        &self,
        plan: &TrioPlan,
        alleles: Option<&BTreeMap<WindowId, BTreeSet<AlleleUid>>>,
        region: GwasRegion,
        params: &UpdParams,
    ) -> Result<UpdCalls, CoreError>;
}

#[path = "engine_ext_impl.rs"]
mod engine_ext_impl;
