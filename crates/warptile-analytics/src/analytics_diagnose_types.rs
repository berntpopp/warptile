//! Types and composite clinical scoring for [`crate::AnalyticsEngine::diagnose_proband`].

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, AlleleUidHashSet, ConsequenceSet, ContigId, GlobalSubjectId,
};
use warptile_stripe::annotation::{ClinVarSignificance, ClinicalScores};

use crate::analytics::{RohParams, RohSegment};
use crate::analytics_diagnose_hpo::{HpoPrioritizer, PhenopacketQuery};
use crate::analytics_gwas::GwasRegion;
use crate::analytics_meth::MethCatalog;
use crate::analytics_tr::TrCatalog;
use crate::analytics_upd::{UpdParams, UpdSegment};

use super::DiagnoseFindings;

/// Per-allele annotation supplied to [`crate::AnalyticsEngine::diagnose_proband`].
#[derive(Debug, Clone, Default)]
pub struct DiagnoseAlleleAnnotation {
    /// Canonical functional consequence bitmask.
    pub consequences: ConsequenceSet,
    /// Pre-indexed clinical scores (`AlphaMissense`, `SpliceAI`, `CADD` v1.7, `ClinVar`, `gnomAD` AF, gene).
    pub scores: ClinicalScores,
    /// All overlapping HGNC gene symbols (preserves multi-gene overlap instead of last-wins).
    pub gene_symbols: Vec<String>,
}

impl DiagnoseAlleleAnnotation {
    /// Returns all non-empty gene symbols associated with this allele.
    #[must_use]
    pub fn all_genes(&self) -> Vec<String> {
        let mut genes = Vec::new();
        for g in &self.gene_symbols {
            let t = g.trim();
            if !t.is_empty()
                && t != "."
                && !genes.iter().any(|x: &String| x.eq_ignore_ascii_case(t))
            {
                genes.push(t.to_owned());
            }
        }
        if let Some(primary) = self.scores.gene_symbol.as_deref() {
            for part in primary.split([',', ';']) {
                let t = part.trim();
                if !t.is_empty()
                    && t != "."
                    && !genes.iter().any(|x: &String| x.eq_ignore_ascii_case(t))
                {
                    genes.push(t.to_owned());
                }
            }
        }
        genes
    }

    /// Whether this allele qualifies for `ClinVar` P/LP rescue (`Pathogenic` or `Likely_pathogenic`
    /// with at least `1` review gold star).
    #[must_use]
    pub fn is_clinvar_plp_rescue(&self) -> bool {
        self.scores
            .clinvar_clnsig
            .is_some_and(ClinVarSignificance::is_pathogenic_or_likely)
            && self.scores.clinvar_review_stars.unwrap_or(0) >= 1
    }
}

/// Inheritance / segregation classification of a diagnostic candidate variant.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum InheritanceClass {
    /// Absent in all required parents (verified with whole non-half-called parent genotypes).
    DeNovo,
    /// Two rare alleles in the same gene proven in trans (by trio parent-of-origin or same-PS phase).
    CompoundHetTrans,
    /// Biallelic (`1/1` or `ALT/*`) variant inside a uniparental isodisomy segment.
    HomozygousInUpd,
    /// Biallelic (`1/1` or `ALT/*`) variant inside a proband run of homozygosity (ROH).
    HomozygousInRoh,
    /// Biallelic (`1/1` or `ALT/*`) variant compatible with autosomal recessive inheritance.
    HomozygousRecessive,
    /// Hemizygous variant on non-PAR `chrX` (XY/XYY male or X0 female).
    HemizygousXL,
    /// Variant on `chrM` (maternal / mitochondrial inheritance).
    Mitochondrial,
    /// Variant on `chrY` (paternal / Y-linked inheritance).
    YLinked,
    /// Two rare alleles in the same gene without same-PS phase or parental proof yet.
    CompoundHetPossible,
    /// Heterozygous rare variant compatible with autosomal dominant / haploinsufficient disease.
    AutosomalDominant,
    /// Heterozygous rare variant on non-PAR `chrX` of a person with two copies, judged like
    /// [`Self::AutosomalDominant`].
    HeterozygousXL,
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
            Self::Mitochondrial => "mitochondrial",
            Self::YLinked => "y_linked",
            Self::CompoundHetPossible => "compound_het_possible",
            Self::AutosomalDominant => "autosomal_dominant",
            Self::HeterozygousXL => "heterozygous_xl",
            Self::CompoundHetCis => "compound_het_cis",
        }
    }
}

/// Configuration for [`crate::AnalyticsEngine::diagnose_proband`].
#[derive(Debug, Clone)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "independent diagnostic pipeline feature switches"
)]
pub struct DiagnoseParams {
    /// Maximum Axis-3 background cohort `AF` for recessive / compound-het candidates.
    pub max_internal_af: f64,
    /// Maximum Axis-3 background cohort `AF` for dominant / de novo candidates.
    pub max_dominant_af: f64,
    /// Minimum background alternate allele count required before `bg_af` filtering applies
    /// (prevents a single background carrier in a tiny cohort from filtering out a causal allele).
    pub min_bg_ac_to_filter: u64,
    /// Maximum Axis-3 background cohort homozygous-alt carrier count (`<= 2` default for AR).
    pub max_internal_hom: u64,
    /// Minimum Axis-3 internal `AN` required (0 disables low-AN filtering).
    pub min_internal_an: u64,
    /// Maximum external `gnomAD` AF (when annotated; bypassed for `ClinVar` P/LP rescue).
    pub max_gnomad_af: f64,
    /// Exclude `ClinVar` Benign / `Likely_benign` variants before compound-het grouping and output.
    pub exclude_benign: bool,
    /// Label cis-only gene pairs as `CompoundHetCis` instead of falling through to single-variant.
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
            min_bg_ac_to_filter: 2,
            max_internal_hom: 2,
            min_internal_an: 0,
            max_gnomad_af: 0.01,
            exclude_benign: true,
            include_cis: false,
            evaluate_roh: true,
            evaluate_upd: true,
            roh_params: RohParams::default(),
            upd_params: UpdParams::default(),
            max_candidates: 200,
        }
    }
}

/// Phase-set-aware haplotype phase for one proband heterozygous allele: `((modality, phase_set), is_first)`.
pub type ProbandPhaseMap = AlleleUidHashMap<((u8, Option<u32>), bool)>;

/// Request inputs for [`crate::AnalyticsEngine::diagnose_proband`].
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
    /// Optional capsule-verified phase sets (`PhaseSource`) for proband heterozygous alleles.
    /// When `None` or when two alleles have different phase sets, compound-het stays `Possible`.
    pub proband_phase: Option<&'a ProbandPhaseMap>,
    /// Optional GA4GH Phenopacket / HPO phenotype context.
    pub phenotype: Option<&'a PhenopacketQuery>,
    /// Optional HPO gene-to-phenotype prioritizer.
    pub hpo: Option<&'a HpoPrioritizer>,
    /// Optional set of structural-variant `AlleleUid`s (`>=50 bp` or symbolic/breakend) that must
    /// be evaluated with `VariantClass::StructuralVariant` modality precedence instead of SNV
    /// precedence.
    pub structural_alleles: Option<&'a AlleleUidHashSet>,
    /// Optional tandem-repeat catalog (`.wtr`) for unscored clinical repeat & `second_hit` findings.
    pub tr_catalog: Option<&'a TrCatalog>,
    /// Optional methylation catalog (`.wmeth`) for curated germline ICR isodisomy checks.
    pub meth_catalog: Option<&'a MethCatalog>,
    /// Optional `ContigId -> name` map for matching curated `GRCh38` germline ICR contigs.
    pub contig_names: Option<&'a BTreeMap<ContigId, String>>,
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
    /// Flagged if `mendelian_error_rate > 0.05` (with `>= 10` informative sites) or UPD spans `> 2` chromosomes.
    pub doubtful_parents: bool,
}

/// One ranked diagnostic candidate variant for the proband.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DiagnoseCandidate {
    /// 1-based rank after composite diagnostic scoring.
    pub rank: u32,
    pub contig: ContigId,
    pub pos_0based: u32,
    pub allele_uid: AlleleUid,
    pub gene_symbol: String,
    pub inheritance: InheritanceClass,
    pub proband_copies: u8,
    pub father_copies: Option<u8>,
    pub mother_copies: Option<u8>,
    pub internal_ac: u64,
    pub internal_an: u64,
    pub internal_af: f64,
    pub internal_hom_count: u64,
    pub scores: ClinicalScores,
    pub consequences: ConsequenceSet,
    pub in_roh: bool,
    pub in_upd: Option<String>,
    /// True if this variant exceeded an AF/hom filter and was rescued by `ClinVar` P/LP (`>=1` star).
    pub clinvar_rescued: bool,
    pub hpo_score: f64,
    pub matched_hpo: Vec<String>,
    pub partner_pos_0based: Option<u32>,
    pub diagnostic_score: f64,
}

/// Complete diagnostic report returned by [`crate::AnalyticsEngine::diagnose_proband`].
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct DiagnoseReport {
    pub candidates: Vec<DiagnoseCandidate>,
    pub roh_segments: Vec<RohSegment>,
    pub f_roh: Option<f64>,
    pub upd_segments: Vec<UpdSegment>,
    pub pedigree_sanity: Option<PedigreeSanity>,
    pub variants_scanned: u64,
    pub filtered_by_internal_cohort: u64,
    /// Unscored multi-omic findings (`.wtr` non-benign calls, UPD × germline ICRs, `second_hit`).
    #[serde(default)]
    pub findings: DiagnoseFindings,
}

/// Computes the composite diagnostic score combining pathogenicity, inheritance, background rarity
/// (awarded only when `bg_an >= 10`), and HPO match.
#[must_use]
pub fn score_candidate(
    inheritance: InheritanceClass,
    scores: &ClinicalScores,
    consequences: ConsequenceSet,
    other_alt: u64,
    other_called: u64,
    bg_freq: f64,
    hpo_score: f64,
) -> f64 {
    let mut total = 0.0_f64;

    if let Some(clnsig) = scores.clinvar_clnsig {
        let star_bonus = f64::from(scores.clinvar_review_stars.unwrap_or(0).min(4)) * 1.5;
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
        InheritanceClass::HomozygousRecessive
        | InheritanceClass::HemizygousXL
        | InheritanceClass::Mitochondrial
        | InheritanceClass::YLinked => 20.0,
        InheritanceClass::CompoundHetPossible => 14.0,
        InheritanceClass::AutosomalDominant | InheritanceClass::HeterozygousXL => 10.0,
        InheritanceClass::CompoundHetCis => -18.0,
    };

    // A-H5: only grant internal cohort rarity bonus when there is real background cohort evidence.
    if other_called >= 10 {
        if other_alt == 0 {
            total += 12.0;
        } else if bg_freq < 0.0005 {
            total += 8.0;
        } else if bg_freq < 0.005 {
            total += 4.0;
        }
    }

    total += 35.0 * hpo_score.clamp(0.0, 1.0);
    total
}
