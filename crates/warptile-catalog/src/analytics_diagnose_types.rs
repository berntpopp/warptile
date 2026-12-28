//! Types and composite clinical scoring for [`WarptileEngine::diagnose_proband`](crate::WarptileEngine::diagnose_proband).

use serde::{Deserialize, Serialize};
use warptile_core::{AlleleUid, AlleleUidHashMap, ConsequenceSet, ContigId, GlobalSubjectId};
use warptile_stripe::annotation::{ClinVarSignificance, ClinicalScores};

use crate::analytics::{RohParams, RohSegment};
use crate::analytics_diagnose_hpo::{HpoPrioritizer, PhenopacketQuery};
use crate::analytics_gwas::GwasRegion;
use crate::analytics_upd::{UpdParams, UpdSegment};

/// Per-allele annotation supplied to [`WarptileEngine::diagnose_proband`](crate::WarptileEngine::diagnose_proband).
#[derive(Debug, Clone, Default)]
pub struct DiagnoseAlleleAnnotation {
    /// Canonical functional consequence bitmask.
    pub consequences: ConsequenceSet,
    /// Pre-indexed clinical scores (`AlphaMissense`, `SpliceAI`, `CADD` v1.7, `ClinVar`, `gnomAD` AF, gene).
    pub scores: ClinicalScores,
}

/// Inheritance / segregation classification of a diagnostic candidate variant.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum InheritanceClass {
    /// Absent in both required parents (with whole parent calls).
    DeNovo,
    /// Two rare alleles in the same gene proven in trans (by trio parent-of-origin or read-backed phase).
    CompoundHetTrans,
    /// Homozygous alternate variant inside a uniparental isodisomy segment.
    HomozygousInUpd,
    /// Homozygous alternate variant inside a proband run of homozygosity (ROH).
    HomozygousInRoh,
    /// Homozygous alternate variant (compatible with autosomal recessive inheritance).
    HomozygousRecessive,
    /// Hemizygous variant on non-PAR `chrX` in a male proband.
    HemizygousXL,
    /// Two rare alleles in the same gene without phase or parental proof yet.
    CompoundHetPossible,
    /// Heterozygous rare variant compatible with autosomal dominant / haploinsufficient disease.
    AutosomalDominant,
    /// Two rare alleles in the same gene proven to lie on the same haplotype (in cis).
    CompoundHetCis,
}

impl InheritanceClass {
    /// Canonical TSV/JSON label.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::DeNovo => "de_novo",
            Self::CompoundHetTrans => "compound_het_trans",
            Self::HomozygousInUpd => "hom_in_upd",
            Self::HomozygousInRoh => "hom_in_roh",
            Self::HomozygousRecessive => "hom_recessive",
            Self::HemizygousXL => "hemizygous_xl",
            Self::CompoundHetPossible => "compound_het_possible",
            Self::AutosomalDominant => "autosomal_dominant",
            Self::CompoundHetCis => "compound_het_cis",
        }
    }
}

/// Configuration for [`WarptileEngine::diagnose_proband`](crate::WarptileEngine::diagnose_proband).
#[derive(Debug, Clone)]
pub struct DiagnoseParams {
    /// Maximum Axis-3 internal cohort `AF = AC / AN` for recessive / compound-het candidates.
    pub max_internal_af: f64,
    /// Maximum Axis-3 internal cohort `AF` for dominant / de novo candidates.
    pub max_dominant_af: f64,
    /// Maximum Axis-3 internal cohort homozygous-alt carrier count (`<= 2` default for AR).
    pub max_internal_hom: u64,
    /// Minimum Axis-3 internal `AN` required (0 disables low-AN filtering).
    pub min_internal_an: u64,
    /// Maximum external `gnomAD` AF (when annotated).
    pub max_gnomad_af: f64,
    /// Include `CompoundHetCis` pairs in output (demoted by score).
    pub include_cis: bool,
    /// Evaluate proband ROH and annotate `in_roh` / `F_ROH`.
    pub evaluate_roh: bool,
    /// Evaluate trio UPD when both parents are provided.
    pub evaluate_upd: bool,
    /// Parameters for proband ROH evaluation.
    pub roh_params: RohParams,
    /// Parameters for trio UPD evaluation.
    pub upd_params: UpdParams,
    /// Maximum number of ranked candidates to return (`0` = unlimited).
    pub max_candidates: usize,
}

impl Default for DiagnoseParams {
    fn default() -> Self {
        Self {
            max_internal_af: 0.01,
            max_dominant_af: 0.002,
            max_internal_hom: 2,
            min_internal_an: 0,
            max_gnomad_af: 0.01,
            include_cis: false,
            evaluate_roh: true,
            evaluate_upd: true,
            roh_params: RohParams::default(),
            upd_params: UpdParams::default(),
            max_candidates: 200,
        }
    }
}

/// Request inputs for [`WarptileEngine::diagnose_proband`](crate::WarptileEngine::diagnose_proband).
pub struct DiagnoseRequest<'a> {
    /// Proband subject ID.
    pub proband: GlobalSubjectId,
    /// Optional father subject ID (for trio de novo / compound-het / UPD).
    pub father: Option<GlobalSubjectId>,
    /// Optional mother subject ID (for trio de novo / compound-het / UPD).
    pub mother: Option<GlobalSubjectId>,
    /// Optional genomic region restriction.
    pub region: GwasRegion,
    /// Pre-loaded per-allele clinical annotations (`AlleleAnnotationTable` / `.wann` / TSV).
    pub annotations: &'a AlleleUidHashMap<DiagnoseAlleleAnnotation>,
    /// Optional GA4GH Phenopacket / HPO phenotype context.
    pub phenotype: Option<&'a PhenopacketQuery>,
    /// Optional HPO gene-to-phenotype prioritizer.
    pub hpo: Option<&'a HpoPrioritizer>,
}

/// Pedigree Mendelian calibration sanity summary when both parents are present.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct PedigreeSanity {
    /// Total autosomal informative sites checked across the trio.
    pub sites_checked: u64,
    /// Sites with a Mendelian violation.
    pub mendelian_errors: u64,
    /// Fraction of sites with a Mendelian violation.
    pub mendelian_error_rate: f64,
    /// Flagged if `mendelian_error_rate > 0.05` or UPD spans `> 2` chromosomes.
    pub doubtful_parents: bool,
}

/// One ranked diagnostic candidate variant for the proband.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DiagnoseCandidate {
    /// 1-based rank after composite diagnostic scoring.
    pub rank: u32,
    /// Contig identifier.
    pub contig: ContigId,
    /// 0-based position.
    pub pos_0based: u32,
    /// Canonical [`AlleleUid`].
    pub allele_uid: AlleleUid,
    /// Annotated HGNC gene symbol (or `"."` if intergenic/unannotated).
    pub gene_symbol: String,
    /// Segregation / inheritance classification.
    pub inheritance: InheritanceClass,
    /// Proband alternate allele copies (`1` = het/hemi, `2` = hom-alt).
    pub proband_copies: u8,
    /// Father alternate copies (`None` if missing or singleton).
    pub father_copies: Option<u8>,
    /// Mother alternate copies (`None` if missing or singleton).
    pub mother_copies: Option<u8>,
    /// Axis-3 internal cohort alternate allele count (`AC`).
    pub internal_ac: u64,
    /// Axis-3 internal cohort called allele number (`AN`, excluding `*`).
    pub internal_an: u64,
    /// Axis-3 internal cohort `AF = AC / AN`.
    pub internal_af: f64,
    /// Axis-3 internal cohort homozygous-alt count.
    pub internal_hom_count: u64,
    /// Clinical pathogenicity annotations.
    pub scores: ClinicalScores,
    /// Functional consequence bitmask.
    pub consequences: ConsequenceSet,
    /// Whether this locus lies inside a proband ROH segment.
    pub in_roh: bool,
    /// UPD segment kind overlapping this locus, if any.
    pub in_upd: Option<String>,
    /// Normalized HPO Information-Content similarity score in `[0.0, 1.0]`.
    pub hpo_score: f64,
    /// Matched proband HPO terms for this gene.
    pub matched_hpo: Vec<String>,
    /// Partner variant 0-based position for compound-het pairs.
    pub partner_pos_0based: Option<u32>,
    /// Composite diagnostic score (higher is more likely causal).
    pub diagnostic_score: f64,
}

/// Complete diagnostic report returned by [`WarptileEngine::diagnose_proband`](crate::WarptileEngine::diagnose_proband).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct DiagnoseReport {
    /// Ranked diagnostic candidate variants.
    pub candidates: Vec<DiagnoseCandidate>,
    /// Proband ROH segments (if `evaluate_roh`).
    pub roh_segments: Vec<RohSegment>,
    /// Proband autosomal `F_ROH` (`0.0` if ROH disabled or no autosomal span).
    pub f_roh: f64,
    /// Trio UPD segments (if both parents provided and `evaluate_upd`).
    pub upd_segments: Vec<UpdSegment>,
    /// Trio Mendelian sanity check (if both parents provided).
    pub pedigree_sanity: Option<PedigreeSanity>,
    /// Total proband non-ref variants scanned before Axis-3 cohort filtering.
    pub variants_scanned: u64,
    /// Variants removed by Axis-3 internal cohort `AF`/`AN`/`hom` artifact filters.
    pub filtered_by_internal_cohort: u64,
}

/// Computes the composite diagnostic score combining pathogenicity, inheritance, rarity, and HPO match.
#[must_use]
pub fn score_candidate(
    inheritance: InheritanceClass,
    scores: &ClinicalScores,
    consequences: ConsequenceSet,
    cohort_ac: u64,
    cohort_freq: f64,
    hpo_score: f64,
) -> f64 {
    let mut total = 0.0_f64;

    if let Some(clnsig) = scores.clinvar_clnsig {
        let star_bonus = f64::from(scores.clinvar_review_stars.unwrap_or(1).min(4)) * 1.5;
        total += match clnsig {
            ClinVarSignificance::Pathogenic => 42.0 + star_bonus,
            ClinVarSignificance::LikelyPathogenic => 36.0 + star_bonus,
            ClinVarSignificance::Uncertain | ClinVarSignificance::Conflicting => 2.0,
            ClinVarSignificance::LikelyBenign => -30.0,
            ClinVarSignificance::Benign => -40.0,
            ClinVarSignificance::Other => 0.0,
        };
    }
    if consequences.contains(warptile_core::ConsequenceClass::LossOfFunction) {
        total += 28.0;
    } else if consequences.contains(warptile_core::ConsequenceClass::Splice) {
        total += 22.0;
    } else if consequences.contains(warptile_core::ConsequenceClass::Missense) {
        total += 12.0;
    } else if consequences.contains(warptile_core::ConsequenceClass::Structural)
        || consequences.contains(warptile_core::ConsequenceClass::RepeatExpansion)
    {
        total += 18.0;
    }
    if let Some(am) = scores.alpha_missense {
        let am = f64::from(am.clamp(0.0, 1.0));
        if am >= 0.564 {
            total += 18.0 * am;
        } else if am >= 0.34 {
            total += 6.0 * am;
        }
    }
    if let Some(sai) = scores.spliceai_ds_max {
        let sai = f64::from(sai.clamp(0.0, 1.0));
        if sai >= 0.5 {
            total += 22.0 * sai;
        } else if sai >= 0.2 {
            total += 14.0 * sai;
        }
    }
    if let Some(cadd) = scores.cadd_v17_phred {
        let cadd = f64::from(cadd.max(0.0));
        if cadd >= 20.0 {
            total += ((cadd - 15.0) * 0.75).min(15.0);
        }
    }

    total += match inheritance {
        InheritanceClass::DeNovo => 28.0,
        InheritanceClass::CompoundHetTrans | InheritanceClass::HomozygousInUpd => 26.0,
        InheritanceClass::HomozygousInRoh => 24.0,
        InheritanceClass::HomozygousRecessive | InheritanceClass::HemizygousXL => 20.0,
        InheritanceClass::CompoundHetPossible => 14.0,
        InheritanceClass::AutosomalDominant => 10.0,
        InheritanceClass::CompoundHetCis => -18.0,
    };

    if cohort_ac <= 1 {
        total += 12.0;
    } else if cohort_freq < 0.0005 {
        total += 8.0;
    } else if cohort_freq < 0.005 {
        total += 4.0;
    }

    total += 35.0 * hpo_score.clamp(0.0, 1.0);
    total
}
