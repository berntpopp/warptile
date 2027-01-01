//! Implementation of [`crate::AnalyticsEngine`] for [`warptile_catalog::WarptileEngine`].

use std::collections::{BTreeMap, BTreeSet};

use warptile_catalog::WarptileEngine;
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, ModalitySlot, VariantClass, WindowId,
};

use super::AnalyticsEngine;
use crate::{
    AdjustedGwas, AlleleGroupCounts, BatchPrsOutput, BatchPrsTraitSpec, Clump, ClumpRule,
    CoxNullModel, DepthFilter, DiagnoseParams, DiagnoseReport, DiagnoseRequest, DosageSource,
    GeneAllele, GenePlan, GroupPlan, GroupTest, GwasCovariates, GwasInteractionSite, GwasPlan,
    GwasRegion, GwasSite, GwasSiteScore, GwasSurvivalSite, InteractionPlan, Kinship,
    KinshipOptions, KinshipPlan, KnownReadsByAllele, LdMatrix, LdMatrixOptions, LocoOptions,
    LocoPrediction, NewAlleles, PairFractions, Pca, PcaLoadings, PcaOptions, Projection,
    PrsCohortReport, PrsOptions, PrsWeightEntry, Pruned, Pruning, QcOptions, QcReport,
    ReferenceWeight, RohParams, RohReport, RohRequest, RohSegment, SexEvidence, SitePlan,
    StatsCountConfig, StatsCountReport, StatsWindowInput, TraitKind, TrioPlan, UpdCalls, UpdParams,
};

impl AnalyticsEngine for WarptileEngine {
    fn score_prs_cohort(
        &self,
        weights: &[PrsWeightEntry],
        subjects: Option<&[GlobalSubjectId]>,
    ) -> Result<PrsCohortReport, CoreError> {
        crate::analytics::score_prs_cohort(self, weights, subjects)
    }

    fn clump(
        &self,
        plan: SitePlan,
        p_values: &BTreeMap<AlleleUid, f64>,
        rule: &ClumpRule,
    ) -> Result<(Vec<Clump>, usize), CoreError> {
        crate::analytics_clump::clump(self, plan, p_values, rule)
    }

    fn dosages(
        &self,
        alleles: &[AlleleUid],
        modality: Option<ModalitySlot>,
        filters: (Option<DepthFilter>, Option<DosageSource>),
    ) -> Result<Vec<Vec<Option<f64>>>, CoreError> {
        crate::analytics_condition::dosages(self, alleles, modality, filters)
    }

    fn proband_carried_windows(
        &self,
        proband: GlobalSubjectId,
        region: GwasRegion,
    ) -> Result<Vec<WindowId>, CoreError> {
        crate::analytics_diagnose::proband_carried_windows(self, proband, region)
    }

    fn diagnose_proband(
        &self,
        request: &DiagnoseRequest<'_>,
        params: &DiagnoseParams,
    ) -> Result<DiagnoseReport, CoreError> {
        crate::analytics_diagnose::diagnose_proband(self, request, params)
    }

    fn gene_plan(
        &self,
        kind: TraitKind,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        own: &[Vec<Option<f64>>],
        modality: Option<ModalitySlot>,
    ) -> Result<GenePlan, CoreError> {
        crate::analytics_genes::gene_plan(self, kind, phenotypes, covariates, own, modality)
    }

    fn gene_alleles(
        &self,
        plan: &GenePlan,
        window: WindowId,
        alleles: &BTreeSet<AlleleUid>,
    ) -> Result<Vec<GeneAllele>, CoreError> {
        crate::analytics_genes::gene_alleles(self, plan, window, alleles)
    }

    fn group_genotypes(
        &self,
        plan: &GroupPlan,
        window: WindowId,
        alleles: &BTreeSet<AlleleUid>,
        tests: &[GroupTest],
        class: VariantClass,
    ) -> Result<Vec<AlleleGroupCounts>, CoreError> {
        crate::analytics_groups::group_genotypes(self, plan, window, alleles, tests, class)
    }

    fn group_genotypes_with_reads(
        &self,
        plan: &GroupPlan,
        window: WindowId,
        alleles: &BTreeSet<AlleleUid>,
        tests: &[GroupTest],
        class: VariantClass,
        known: &KnownReadsByAllele,
    ) -> Result<Vec<AlleleGroupCounts>, CoreError> {
        crate::analytics_groups::group_genotypes_with_reads(
            self, plan, window, alleles, tests, class, known,
        )
    }

    fn gwas_xty(
        &self,
        phenotypes: &[Vec<f64>],
        contig: Option<ContigId>,
        start_0based: Option<u32>,
        end_0based_excl: Option<u32>,
        modality: Option<ModalitySlot>,
    ) -> Result<Vec<GwasSiteScore>, CoreError> {
        crate::analytics_gwas::gwas_xty(
            self,
            phenotypes,
            contig,
            start_0based,
            end_0based_excl,
            modality,
        )
    }

    fn gwas_linear(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        region: GwasRegion,
        modality: Option<ModalitySlot>,
    ) -> Result<Vec<GwasSite>, CoreError> {
        crate::analytics_gwas::gwas_linear(self, phenotypes, region, modality)
    }

    fn gwas_linear_covariates(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: &GwasCovariates,
        region: GwasRegion,
        modality: Option<ModalitySlot>,
    ) -> Result<AdjustedGwas, CoreError> {
        crate::analytics_gwas::gwas_linear_covariates(
            self, phenotypes, covariates, region, modality,
        )
    }

    fn gwas_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError> {
        crate::analytics_gwas::gwas_plan(self, phenotypes, covariates, modality)
    }

    fn case_control_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError> {
        crate::analytics_gwas::case_control_plan(self, phenotypes, covariates, modality)
    }

    fn case_control_plan_with(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        own: &[Vec<Option<f64>>],
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError> {
        crate::analytics_gwas::case_control_plan_with(self, phenotypes, covariates, own, modality)
    }

    fn related_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError> {
        crate::analytics_gwas::related_plan(self, phenotypes, covariates, modality)
    }

    fn gwas_windows(&self, region: GwasRegion) -> Vec<WindowId> {
        crate::analytics_gwas::gwas_windows(self, region)
    }

    fn gwas_window(
        &self,
        plan: &GwasPlan,
        region: GwasRegion,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
    ) -> Result<Vec<GwasSite>, CoreError> {
        crate::analytics_gwas::gwas_window(self, plan, region, window, alleles)
    }

    fn mitochondrial_fractions(
        &self,
        pairs: &[[GlobalSubjectId; 2]],
        alleles: Option<&BTreeMap<WindowId, BTreeSet<AlleleUid>>>,
        least: f64,
    ) -> Result<Vec<PairFractions>, CoreError> {
        crate::analytics_heteroplasmy::mitochondrial_fractions(self, pairs, alleles, least)
    }

    fn kinship_plan(
        &self,
        options: KinshipOptions,
        modality: Option<ModalitySlot>,
    ) -> Result<KinshipPlan, CoreError> {
        crate::analytics_kinship::kinship_plan(self, options, modality)
    }

    fn kinship(&self, plan: &KinshipPlan) -> Result<Kinship, CoreError> {
        crate::analytics_kinship::kinship(self, plan)
    }

    fn loco_prediction(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        options: &LocoOptions,
        modality: Option<ModalitySlot>,
        depth: Option<DepthFilter>,
    ) -> Result<LocoPrediction, CoreError> {
        crate::analytics_loco::loco_prediction(
            self, phenotypes, covariates, options, modality, depth,
        )
    }

    fn score_prs_batch(
        &self,
        traits: &[BatchPrsTraitSpec],
        modality: Option<ModalitySlot>,
    ) -> Result<BatchPrsOutput, CoreError> {
        crate::analytics_matmul::score_prs_batch(self, traits, modality)
    }

    fn score_prs_batch_with(
        &self,
        traits: &[BatchPrsTraitSpec],
        modality: Option<ModalitySlot>,
        options: PrsOptions,
    ) -> Result<BatchPrsOutput, CoreError> {
        crate::analytics_matmul::score_prs_batch_with(self, traits, modality, options)
    }

    fn score_prs_batch_dosages(
        &self,
        traits: &[BatchPrsTraitSpec],
        references: &[ReferenceWeight],
        modality: Option<ModalitySlot>,
        options: PrsOptions,
        dosages: Option<DosageSource>,
    ) -> Result<BatchPrsOutput, CoreError> {
        crate::analytics_matmul::score_prs_batch_dosages(
            self, traits, references, modality, options, dosages,
        )
    }

    fn pca(&self, plan: &SitePlan, options: PcaOptions) -> Result<Pca, CoreError> {
        crate::analytics_pca::pca(self, plan, options)
    }

    fn pca_loadings(&self, plan: &SitePlan, pca: &Pca) -> Result<PcaLoadings, CoreError> {
        crate::analytics_pca::pca_loadings(self, plan, pca)
    }

    fn project_pca(
        &self,
        plan: &SitePlan,
        loadings: &PcaLoadings,
        correct: bool,
    ) -> Result<Projection, CoreError> {
        crate::analytics_pca_project::project_pca(self, plan, loadings, correct)
    }

    fn project_pca_oadp(
        &self,
        plan: &SitePlan,
        loadings: &PcaLoadings,
    ) -> Result<Projection, CoreError> {
        crate::analytics_pca_oadp::project_pca_oadp(self, plan, loadings)
    }

    fn ld_matrix(&self, plan: &SitePlan, options: &LdMatrixOptions) -> Result<LdMatrix, CoreError> {
        crate::analytics_ld_matrix::compute_ld_matrix(self, plan, options)
    }

    fn single_pass_qc(
        &self,
        options: &QcOptions,
        bases_for_window: &mut dyn FnMut(
            WindowId,
        ) -> Result<
            std::collections::HashMap<AlleleUid, Option<bool>>,
            CoreError,
        >,
    ) -> Result<QcReport, CoreError> {
        crate::analytics_qc::run_single_pass_qc(self, options, bases_for_window)
    }

    fn stats_counts(
        &self,
        config: &StatsCountConfig,
        windows: &[StatsWindowInput],
    ) -> Result<StatsCountReport, CoreError> {
        crate::analytics_stats_count::compute_stats_counts(self, config, windows)
    }

    fn stats_counts_stream(
        &self,
        config: &StatsCountConfig,
        next_batch: &mut dyn FnMut() -> Result<Option<Vec<StatsWindowInput>>, CoreError>,
    ) -> Result<StatsCountReport, CoreError> {
        crate::analytics_stats_count::compute_stats_counts_stream(self, config, next_batch)
    }

    fn prune(&self, plan: &SitePlan, pruning: &Pruning) -> Result<Pruned, CoreError> {
        crate::analytics_prune::prune(self, plan, pruning)
    }

    fn call_roh_subject(
        &self,
        subject: GlobalSubjectId,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
        params: &RohParams,
    ) -> Result<Vec<RohSegment>, CoreError> {
        crate::analytics::call_roh_subject(
            self,
            subject,
            contig,
            start_0based,
            end_0based_excl,
            params,
        )
    }

    fn call_roh(
        &self,
        request: &RohRequest<'_>,
        params: &RohParams,
    ) -> Result<Vec<(GlobalSubjectId, Vec<RohSegment>)>, CoreError> {
        crate::analytics::call_roh(self, request, params)
    }

    fn call_roh_with_summary(
        &self,
        request: &RohRequest<'_>,
        params: &RohParams,
    ) -> Result<RohReport, CoreError> {
        crate::analytics::call_roh_with_summary(self, request, params)
    }

    fn sex_evidence(
        &self,
        modality: Option<ModalitySlot>,
        depth: Option<DepthFilter>,
        people: Option<&[GlobalSubjectId]>,
    ) -> Result<SexEvidence, CoreError> {
        crate::analytics_sex::sex_evidence(self, modality, depth, people)
    }

    fn gwas_survival_window(
        &self,
        null: &CoxNullModel,
        region: GwasRegion,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
        modality: Option<ModalitySlot>,
    ) -> Result<Vec<GwasSurvivalSite>, CoreError> {
        crate::analytics_spa_cox::gwas_survival_window(
            self, null, region, window, alleles, modality,
        )
    }

    fn interaction_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        env_column: &[Option<f64>],
        modality: Option<ModalitySlot>,
    ) -> Result<InteractionPlan, CoreError> {
        crate::analytics_spa_gxe::interaction_plan(
            self, phenotypes, covariates, env_column, modality,
        )
    }

    fn gwas_interaction_window(
        &self,
        plan: &InteractionPlan,
        region: GwasRegion,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
    ) -> Result<Vec<GwasInteractionSite>, CoreError> {
        crate::analytics_spa_gxe::gwas_interaction_window(self, plan, region, window, alleles)
    }

    fn new_alleles(
        &self,
        plan: &TrioPlan,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
    ) -> Result<NewAlleles, CoreError> {
        crate::analytics_trios::new_alleles(self, plan, window, alleles)
    }

    fn uniparental_disomy(
        &self,
        plan: &TrioPlan,
        alleles: Option<&BTreeMap<WindowId, BTreeSet<AlleleUid>>>,
        params: &UpdParams,
    ) -> Result<UpdCalls, CoreError> {
        crate::analytics_upd::uniparental_disomy(self, plan, alleles, params)
    }

    fn uniparental_disomy_in_region(
        &self,
        plan: &TrioPlan,
        alleles: Option<&BTreeMap<WindowId, BTreeSet<AlleleUid>>>,
        region: GwasRegion,
        params: &UpdParams,
    ) -> Result<UpdCalls, CoreError> {
        crate::analytics_upd::uniparental_disomy_in_region(self, plan, alleles, region, params)
    }
}
