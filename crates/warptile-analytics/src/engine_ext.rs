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
    KinshipOptions, KinshipPlan, KnownReadsByAllele, LdMatrix, LdMatrixOptions, LocoOptions,
    LocoPrediction, NewAlleles, PairFractions, Pca, PcaLoadings, PcaOptions, Projection,
    PrsCohortReport, PrsOptions, PrsWeightEntry, Pruned, Pruning, QcOptions, QcReport,
    ReferenceWeight, RohParams, RohReport, RohRequest, RohSegment, SexEvidence, SitePlan,
    StatsCountConfig, StatsCountReport, StatsWindowInput, TraitKind, TrioPlan, UpdCalls, UpdParams,
};

/// Native biobank analytics methods implemented for [`warptile_catalog::WarptileEngine`].
pub trait AnalyticsEngine {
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
    fn score_prs_cohort(
        &self,
        weights: &[PrsWeightEntry],
        subjects: Option<&[GlobalSubjectId]>,
    ) -> Result<PrsCohortReport, CoreError>;

    /// Groups the alleles of `p_values`, which `plan` has to have. Returns the groups by ascending p-value
    /// and the number of alleles that were found on autosomes.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors, and [`CoreError::Codec`] if the alleles within the
    /// distance need more than half of the free memory.
    fn clump(
        &self,
        plan: SitePlan,
        p_values: &BTreeMap<AlleleUid, f64>,
        rule: &ClumpRule,
    ) -> Result<(Vec<Clump>, usize), CoreError>;

    /// Copies of each allele in every live subject, or imputed dosages if there are any, `None` without a
    /// genotype. Genotypes that do not pass the depth filter are missing.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors, and [`CoreError::NotFound`] for an allele without data.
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
    /// internal cohort AF/AN filtering, clinical annotations (`AlleleAnnotationTable` / `.wann` /
    /// TSV), phase-set-aware compound-het, whole-parent `de novo`, `ROH`, `UPD`, and HPO ranking.
    ///
    /// # Errors
    /// Returns [`CoreError`] on invalid parameters or storage/decoding errors.
    fn diagnose_proband(
        &self,
        request: &DiagnoseRequest<'_>,
        params: &DiagnoseParams,
    ) -> Result<DiagnoseReport, CoreError>;

    /// Prepares gene tests. Arguments are those of [`Self::case_control_plan_with`],
    /// also for quantitative traits.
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
    /// `alleles` that lie in `window`, ascending by position and allele. Alleles that nobody
    /// carries, or that the store does not know, are counted as well. Carriers that a condition leaves
    /// open are listed.
    ///
    /// Genotypes are those of [`warptile_catalog::WarptileEngine::scan_genotypes`] with the modality precedence of `class`. The
    /// window is read once per technology of the tests. Conditions on the genotype quality and those
    /// that leave carriers open take longest, and coverage is read only for conditions that need it.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if a test names a group that `plan` does not have or needs
    /// coverage without [`GroupPlan::set_depth`], or errors of reading the coverage and `.wtl` tiles.
    fn group_genotypes(
        &self,
        plan: &GroupPlan,
        window: WindowId,
        alleles: &BTreeSet<AlleleUid>,
        tests: &[GroupTest],
        class: VariantClass,
    ) -> Result<Vec<AlleleGroupCounts>, CoreError>;

    /// Like [`Self::group_genotypes`], for conditions that depend on the reads of calls without the
    /// allele. `known` tells which of them are known to have few reads if they have no witness.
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
    /// with an intercept and no covariates (the model of `plink2 --glm allow-no-covars` for
    /// quantitative traits).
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
    /// `phenotypes[trait][subject]` follows [`warptile_catalog::WarptileEngine::live_subjects`]; `None` marks a missing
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
    fn gwas_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError>;

    /// Prepares the case-control test of each trait: a logistic score test per allele, replaced by
    /// Firth's penalised likelihood ratio test where its p-value is below 0.05.
    ///
    /// With fewer than 10 cases or controls per predictor, every allele gets Firth's test. In a cohort
    /// of at least 1,000 subjects, one with fixed covariate effects comes first and is the result if
    /// its p-value is at least 0.1; see [`GwasPlan::set_firth`].
    ///
    /// Arguments are those of [`Self::gwas_plan`], with 1 for cases and 0 for controls.
    /// [`crate::GwasTraitResult::beta`] is a log odds ratio and [`crate::GwasTraitResult::t_stat`] the signed
    /// root of a chi-square statistic with one degree of freedom.
    ///
    /// # Errors
    /// Same as [`Self::gwas_plan`], and [`CoreError::Codec`] on other phenotype values, on traits
    /// without cases or controls, and on covariates that separate the two.
    fn case_control_plan(
        &self,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        modality: Option<ModalitySlot>,
    ) -> Result<GwasPlan, CoreError>;

    /// [`Self::case_control_plan`] with one more covariate for each trait, such as
    /// [`LocoPrediction::without`]. Its missing values count as 0.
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

    /// Prepares the same test of quantitative traits as [`Self::gwas_plan`] for
    /// [`GwasPlan::correct_for_relatives`].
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
    #[must_use]
    fn gwas_windows(&self, region: GwasRegion) -> Vec<WindowId>;

    /// Tests the alleles of `region` in one window, ascending by position and allele: all, or only
    /// `alleles`.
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

    /// The mitochondrial alleles, or those of `alleles`, of which the child or the mother of a pair has
    /// a fraction of at least `least`, ascending by position, allele and pair.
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

    /// Kinship of all pairs, from the positions on autosomes that have one alternative allele.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors, and [`CoreError::IntegerOverflow`] for more than
    /// 2^30 subjects.
    fn kinship(&self, plan: &KinshipPlan) -> Result<Kinship, CoreError>;

    /// Predicts `phenotypes` from common alleles of the autosomes, for people with all covariates.
    /// Arguments are those of [`Self::gwas_plan`]; cases and controls are 1 and 0.
    ///
    /// Everybody's prediction comes from a fit to other people.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are too few people, no usable sites on two autosomes or too
    /// little memory, and `.wtl` storage or decoding errors.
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

    /// Multi-trait polygenic scores (`X · W`): the sum of `weight * dosage` over alleles.
    ///
    /// Each genotype comes from the highest-precedence modality *that called the locus*, or only
    /// from `modality` when given. `*` alleles count as zero copies of the scored allele, and a
    /// hemizygous genotype as at most one.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any trait weight is non-finite, or `.wtl` storage or
    /// decoding errors.
    fn score_prs_batch_with(
        &self,
        traits: &[BatchPrsTraitSpec],
        modality: Option<ModalitySlot>,
        options: PrsOptions,
    ) -> Result<BatchPrsOutput, CoreError>;

    /// [`Self::score_prs_batch_with`] with the weights of `references` too, whose traits are those of
    /// `traits`, and with the dosages of `dosages` instead of whole copies.
    ///
    /// # Errors
    /// Same as [`Self::score_prs_batch_with`] and [`GwasPlan::use_dosages`].
    fn score_prs_batch_dosages(
        &self,
        traits: &[BatchPrsTraitSpec],
        references: &[ReferenceWeight],
        modality: Option<ModalitySlot>,
        options: PrsOptions,
        dosages: Option<DosageSource>,
    ) -> Result<BatchPrsOutput, CoreError>;

    /// The leading principal components of the people of `plan`, from its alleles.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are too few people, alleles or components, if they are not
    /// found, or if there is too little memory, and storage and decoding errors.
    fn pca(&self, plan: &SitePlan, options: PcaOptions) -> Result<Pca, CoreError>;

    /// The loadings of `pca`, which has to be of the same `plan`.
    ///
    /// # Errors
    /// Returns storage and decoding errors, and [`CoreError::Codec`] if there is too little memory.
    fn pca_loadings(&self, plan: &SitePlan, pca: &Pca) -> Result<PcaLoadings, CoreError>;

    /// Places the people of `plan` among the components of `loadings`, whose alleles `plan` has to have.
    /// `correct` removes the pull towards 0.
    ///
    /// # Errors
    /// Returns storage and decoding errors, and [`CoreError::Codec`] if there is too little memory.
    fn project_pca(
        &self,
        plan: &SitePlan,
        loadings: &PcaLoadings,
        correct: bool,
    ) -> Result<Projection, CoreError>;

    /// Places the people of `plan` among the reference components of `loadings` using Online
    /// Augmentation, Decomposition, and Procrustes (OADP) to remove high-dimensional shrinkage bias.
    ///
    /// # Errors
    /// Returns storage and decoding errors, and [`CoreError::Codec`] if there is too little memory.
    fn project_pca_oadp(
        &self,
        plan: &SitePlan,
        loadings: &PcaLoadings,
    ) -> Result<Projection, CoreError>;

    /// Computes a sparse upper-triangle autosomal diploid LD correlation matrix (`r`, `r^2`, `n_obs`)
    /// using bit-sliced Harley-Seal CSA dot products.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on invalid thresholds or `.wtl` storage/decoding errors.
    fn ld_matrix(&self, plan: &SitePlan, options: &LdMatrixOptions) -> Result<LdMatrix, CoreError>;

    /// Executes a single streaming pass over `.wtl` Super-Tiles computing per-sample QC (call rate,
    /// missingness, `Ti/Tv`, `Het/Hom`, singletons, `F_het`, sex-check, inline `F_ROH`, optional
    /// kinship), per-site QC (`GENO`, HWE mid-p), and optional per-trio Mendelian error rates.
    ///
    /// # Errors
    /// Returns [`CoreError`] on storage, decoding, or subject-index errors.
    fn single_pass_qc(
        &self,
        options: &QcOptions,
        bases_for_window: &mut dyn FnMut(
            WindowId,
        ) -> Result<
            std::collections::HashMap<AlleleUid, Option<bool>>,
            CoreError,
        >,
    ) -> Result<QcReport, CoreError>;

    /// Evaluates filtered Axis-2/Axis-3 and `.wsum` variant counts per cohort, contig, group,
    /// consequence, and sample (`warptile stats`).
    ///
    /// # Errors
    /// Returns [`CoreError`] on storage, decoding, or subject-index errors.
    fn stats_counts(
        &self,
        config: &StatsCountConfig,
        windows: &[StatsWindowInput],
    ) -> Result<StatsCountReport, CoreError>;

    /// Streaming/chunked variant of [`Self::stats_counts`]: pulls bounded window batches from
    /// `next_batch`, folds per-thread accumulators into a single running accumulator, and
    /// finalizes summary ratios once at the end.
    ///
    /// # Errors
    /// Returns [`CoreError`] on storage, decoding, subject-index, or batch-producer errors.
    fn stats_counts_stream(
        &self,
        config: &StatsCountConfig,
        next_batch: &mut dyn FnMut() -> Result<Option<Vec<StatsWindowInput>>, CoreError>,
    ) -> Result<StatsCountReport, CoreError>;

    /// Chooses alleles of `plan` on autosomes of which no two that are close are correlated.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors, and [`CoreError::Codec`] if a window of alleles needs
    /// more than half of the free memory.
    fn prune(&self, plan: &SitePlan, pruning: &Pruning) -> Result<Pruned, CoreError>;

    /// Runs of homozygosity of one person in a region, see [`Self::call_roh`].
    ///
    /// # Errors
    /// As [`Self::call_roh`].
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

    /// Runs of homozygosity with gap-excluded autosomal covered span (`F_ROH`) and store-wide
    /// cohort LD weighting telemetry.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on invalid [`RohParams`] or when LD weighting is requested on
    /// a store with fewer than `ld_min_cohort` live subjects.
    fn call_roh_with_summary(
        &self,
        request: &RohRequest<'_>,
        params: &RohParams,
    ) -> Result<RohReport, CoreError>;

    /// Counts the genotypes on the sex chromosomes outside the pseudoautosomal regions, at positions
    /// with one alternative allele. The registered karyotypes have no influence.
    /// Only `people`, ascending, are looked at if they are given.
    ///
    /// # Errors
    /// Returns errors of the subject registry, and `.wtl` storage or decoding errors.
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

    /// Prepares a `G x E` interaction scan for `phenotypes`, `covariates`, and `env_column`
    /// (which is automatically included in the covariate adjustment).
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

    /// The alleles in `window` that children of `plan` have and their parents do not, of all alleles
    /// or only of `alleles`. Every parent who could have passed the allele on must have a whole
    /// genotype without it. On autosomes these are both, on X of a son the mother, on Y the father,
    /// and on the mitochondrial genome the mother.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    fn new_alleles(
        &self,
        plan: &TrioPlan,
        window: WindowId,
        alleles: Option<&BTreeSet<AlleleUid>>,
    ) -> Result<NewAlleles, CoreError>;

    /// Uniparental disomy of the children of `plan` on the autosomes, from the genotypes of all alleles
    /// or only of `alleles`. Of a position with several alleles, the most frequent one counts, against
    /// all others.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an error rate outside of 0 to 0.5, or `.wtl` storage or decoding
    /// errors.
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
