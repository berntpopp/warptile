//! Native biobank analytics directly over `.wtl` Super-Tiles and [`warptile_catalog::WarptileEngine`].
//!
//! Covers exact `f64` Polygenic Risk Scores, linear/logistic/Firth/SPA/LOCO/survival/GxE GWAS,
//! gene-level burden/SKAT/ACAT/STAAR/meta-analysis, PCA & ancestry projection, kinship &
//! relatedness, LD clumping/pruning, ROH, UPD, de novo trio calling, sex inference, tandem repeats,
//! methylation, somatic oncology, CNA, COSMIC SBS96, Panel of Normals, dark-gene SV-QTL, and
//! clinical proband diagnostics.
//!
//! Import [`AnalyticsEngine`] to call analytics methods directly on [`warptile_catalog::WarptileEngine`].
#![forbid(unsafe_code)]

pub mod analytics;
mod analytics_allele_test;
mod analytics_ancestry;
mod analytics_batch;
mod analytics_blocks;
mod analytics_case_control;
mod analytics_clans;
mod analytics_close;
mod analytics_clump;
pub mod analytics_cna;
mod analytics_columns;
mod analytics_condition;
pub mod analytics_cosmic;
mod analytics_covariates;
mod analytics_dense;
mod analytics_depth;
mod analytics_depth_levels;
mod analytics_diagnose;
mod analytics_diagnose_hpo;
mod analytics_dosages;
mod analytics_elimination;
mod analytics_firth;
mod analytics_firth_near;
mod analytics_firth_rare;
mod analytics_folds;
mod analytics_genes;
mod analytics_group_members;
mod analytics_group_reads;
mod analytics_groups;
mod analytics_gwas;
mod analytics_heteroplasmy;
mod analytics_kernel;
mod analytics_kinship;
mod analytics_kinship_tile;
pub mod analytics_ld_matrix;
mod analytics_least;
mod analytics_linalg;
mod analytics_loco;
mod analytics_loco_memory;
mod analytics_loco_sites;
mod analytics_matmul;
mod analytics_meta;
mod analytics_meth;
mod analytics_model;
mod analytics_null;
mod analytics_orders;
mod analytics_pca;
mod analytics_pca_basis;
pub mod analytics_pca_oadp;
mod analytics_pca_project;
mod analytics_pcg;
mod analytics_planes;
pub mod analytics_pon;
mod analytics_projection;
mod analytics_prune;
pub mod analytics_qc;
mod analytics_quadratic;
mod analytics_relatives;
mod analytics_ridge;
mod analytics_ridge_combine;
mod analytics_sbat;
mod analytics_screen;
mod analytics_sex;
mod analytics_shared;
mod analytics_singles;
mod analytics_site_planes;
mod analytics_site_sums;
mod analytics_sites;
pub mod analytics_somatic;
mod analytics_spa;
mod analytics_spa_cox;
mod analytics_spa_gxe;
mod analytics_sparse;
mod analytics_staar;
mod analytics_stats;
pub mod analytics_stats_count;
mod analytics_subset_sums;
pub mod analytics_svqtl;
mod analytics_table;
mod analytics_tr;
mod analytics_trios;
mod analytics_upd;
pub mod engine_ext;
mod hmm;

pub use analytics::{
    PrsCohortReport, PrsWeightEntry, RohParams, RohPreset, RohReport, RohRequest, RohSegment,
    SubjectPrsScore,
};
pub use analytics_ancestry::{AncestryModel, AncestryPlace, AncestryReference, HierarchicalPlace};
pub use analytics_case_control::{
    CaseControlCounts, CaseControlTest, FirthAccuracy, GroupCounts, TraitKind,
};
pub use analytics_clump::{Clump, ClumpRule};
pub use analytics_cna::{
    CnaCallerConfig, CnaMarkerBin, CnaReport, CnaSegment, CnaState, call_cna_segments,
};
pub use analytics_cosmic::{
    COSMIC_GENOME_BUILD, COSMIC_TABLE_SHA256, COSMIC_VERSION, CosmicDecompositionReport,
    CosmicSignature, SBS6_CLASSES, SBS96_CHANNELS, SignatureExposure, builtin_cosmic_sbs96,
    decompose_sbs96_nnls, decompose_sbs96_nnls_with_metadata, parse_cosmic_sbs96_tsv,
    parse_sbs96_label, sbs96_channel_index, sbs96_channel_label, tally_sbs96_spectrum,
};
pub use analytics_covariates::{AdjustedGwas, GwasCovariates, untestable_traits};
pub use analytics_depth::{CoverageChange, DepthFilter};
pub use analytics_depth_levels::{DepthLevelChange, DepthLevels, MAX_DEPTH_LEVELS};
pub use analytics_diagnose::{
    CURATED_GERMLINE_ICRS, DiagnoseAlleleAnnotation, DiagnoseCandidate, DiagnoseParams,
    DiagnoseReport, DiagnoseRequest, InheritanceClass, PedigreeSanity, ProbandPhaseMap,
};
pub use analytics_diagnose_hpo::{
    GeneHpoMatch, HpoPrioritizer, PhenopacketQuery, normalize_hpo_id,
};
pub use analytics_dosages::{DosageSource, DosageSummary, DosageWindow};
pub use analytics_genes::{
    GeneAllele, GeneExportCache, GeneGroup, GenePlan, GeneTest, GeneTestOptions, VariantLabel,
    cauchy_combination, format_export_variant_id,
};
pub use analytics_group_members::AlleleTally;
pub use analytics_group_reads::{KnownReads, KnownReadsByAllele, OpenSubjects};
pub use analytics_groups::{AlleleGroupCounts, GroupCount, GroupPlan, GroupTest, OpenGenotype};
pub use analytics_gwas::{GwasPlan, GwasRegion, GwasSite, GwasSiteScore, GwasTraitResult};
pub use analytics_heteroplasmy::PairFractions;
pub use analytics_kinship::{Kinship, KinshipOptions, KinshipPair, KinshipPlan};
pub use analytics_ld_matrix::{
    LdMatrix, LdMatrixEntry, LdMatrixFormat, LdMatrixOptions, LdMatrixSite, encode_ld_matrix_npz,
    format_ld_matrix_coo, format_ld_matrix_mtx, format_ld_matrix_tsv,
};
pub use analytics_loco::{LocoOptions, LocoPrediction};
pub use analytics_loco_memory::half_of_free_memory;
pub use analytics_matmul::{BatchPrsOutput, BatchPrsTraitSpec, PrsOptions, ReferenceWeight};
pub use analytics_meta::{
    CovEntry, GeneSummary, MAX_META_VARIANTS, MetaGeneMode, MetaGeneOptions, MetaGeneResult,
    VariantSummary, meta_analyze_gene, meta_analyze_gene_checked,
};
pub use analytics_meth::{
    BedMethylParseOptions, HaplotypeTrack, MAGIC_METH_V1, MethAssocOptions, MethAssocReport,
    MethAssocRow, MethAssocScale, MethCatalog, MethModKind, MethQueryOptions, MethRegion,
    MethRegionSummary, MethSampleTrack, MethSite, MethSubjectCounts, MethTrackKey, ParsedMethSite,
    ParsedMethTrack, TrackRegionStats, compute_lambda_gc, fwl_ols_hc3, parse_bedmethyl,
    parse_bedmethyl_exact_reader, parse_bedmethyl_reader, parse_bedmethyl_reader_with_options,
    parse_bedmethyl_with_options, run_meth_assoc,
};
pub use analytics_model::GeneticModel;
pub use analytics_pca::{Pca, PcaLoadings, PcaOptions};
pub use analytics_pca_oadp::{oadp_project_one, symmetric_jacobi_eigen};
pub use analytics_pca_project::Projection;
pub use analytics_pon::{
    MAGIC_PON_V1, NormalSiteObservation, PanelOfNormals, PonBuildConfig, canonical_pon_allele_uid,
};
pub use analytics_prune::{PruneWindow, Pruned, Pruning};
pub use analytics_qc::{
    MAX_INLINE_KINSHIP_SAMPLES, QcAlleleBases, QcOptions, QcReport, QcSampleMetrics, QcSiteMetrics,
    QcTrio, QcTrioMetrics, classify_ts_tv, exact_hwe_mid_p,
};
pub use analytics_relatives::{RelatedPair, RelativesReport, relatives_memory_budget};
pub use analytics_sex::{SexEvidence, SexGenotypes, sex_evidence_filtered};
pub use analytics_site_planes::{AllelesByWindow, SiteLimits, SitePlan, allele_window};
pub use analytics_somatic::{
    FilteredSomaticCall, SomaticCallEvidence, SomaticFilterConfig, SomaticFilterFlag, SpecimenRole,
    TmbReport, TumorNormalPair, compute_tmb, filter_somatic_calls,
};
pub use analytics_spa::DEFAULT_FIRTH_P_THRESHOLD;
pub use analytics_spa_cox::{CoxNullModel, GwasSurvivalSite, SpaCoxResult, SurvivalPlan};
pub use analytics_spa_gxe::{
    GwasInteractionSite, InteractionPlan, InteractionResult, genotypic_2df_f_test, interaction_ols,
};
pub use analytics_staar::{
    AnnotationScale, StaarResult, infer_annotation_scale, normalize_annotation_track,
    normalize_annotation_track_scaled, phred_to_weight, prob_to_weight,
};
pub use analytics_stats_count::{
    RejectedRefIntervals, StatsConsequenceRow, StatsContigRow, StatsCountConfig, StatsCountReport,
    StatsGroupRow, StatsSampleRow, StatsSiteInput, StatsSummary, StatsWindowInput, StatsZygosity,
    VariantAlleleClass, classify_allele, make_stats_site,
};
pub use analytics_svqtl::{
    BubbleOmnibusSummary, PhasedHaplotypeGraph, SvQtlAlleleInput, SvQtlHit, SvQtlReport,
    SvQtlTrait, run_dark_gene_svqtl,
};
pub use analytics_tr::{
    ClinicalRepeatThreshold, MAGIC_TR_V1, MAGIC_TR_V2, RepeatInheritance, TR_ENVELOPE_SUBJECT,
    TrAlleleCall, TrCallFlags, TrCatalog, TrClinicalClass, TrLocusRecord, TrLocusStats,
    TrOutlierHit, TrOutlierQuery, TrSampleCall, TrShardHeaderCounts, TrTrioHit, TrTrioOptions,
    TrVntrMut, WTR_V2_HEADER_LEN, canonical_motif, known_pathogenic_units,
    match_clinical_threshold, parse_trgt_vcf, parse_trgt_vcf_reader,
    parse_trgt_vcf_reader_with_subjects, peek_wtr_v2_header, repeat_motif_digest,
};
pub use analytics_trios::{NewAllele, NewAlleles, Sources, Trio, TrioPlan};
pub use analytics_upd::{TrioSites, UpdCalls, UpdCounts, UpdKind, UpdParams, UpdSegment};
pub use engine_ext::AnalyticsEngine;
pub use warptile_catalog::{AlleleGenotype, GenotypeCondition, GroupVerdict};
