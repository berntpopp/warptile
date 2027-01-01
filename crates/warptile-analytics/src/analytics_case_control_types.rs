//! Public and internal types for case-control association testing.

use serde::{Deserialize, Serialize};

/// How the statistics of a [`CaseControlCounts`] row were obtained.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum CaseControlTest {
    /// Undefined: no variation in the genotype or trait, or a genotype explained by covariates.
    #[default]
    Undefined,
    /// Score test; the effect is its one-step estimate.
    Score,
    /// Firth penalised likelihood ratio test.
    Firth,
    /// Fixed-covariate Firth approximation for non-significant alleles.
    ApproximateFirth,
    /// Partial-CGF logistic Saddlepoint Approximation (`SPA`).
    Spa,
    /// The genotype varies, but Firth's likelihood has no maximum or none was found.
    Failed,
}

/// Where Firth's test of case-control traits may be approximated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum FirthAccuracy {
    /// Expands non-carrier likelihood to second order for rare alleles.
    Fast,
    /// Uses [`CaseControlTest::ApproximateFirth`] for distant alleles in imbalanced traits.
    #[default]
    Standard,
    /// Exact Firth everywhere.
    Exact,
    /// 3-tier Score -> partial-CGF `SPA` -> exact Firth (`P_SPA < threshold`).
    Spa,
}

/// Genotypes of one group.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct GroupCounts {
    /// Subjects with a genotype.
    pub n: u64,
    /// Allele count.
    pub ac: u64,
    /// Allele number.
    pub an: u64,
    /// Subjects without a genotype.
    pub missing: u64,
}

/// Explicit reason why a trait in a multi-trait case-control batch was skipped and emitted `NA`
/// instead of aborting the run (`#41`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum TraitSkipReason {
    /// Covariates separate cases from controls (almost) completely.
    CovariateSeparation,
    /// Trait lacks either cases or controls among subjects with complete covariates.
    ZeroCasesOrControls,
}

impl TraitSkipReason {
    /// Short machine-readable tag for the `TEST` column of GWAS tables.
    #[must_use]
    pub const fn test_label(self) -> &'static str {
        match self {
            Self::CovariateSeparation => "NA_SEPARATED",
            Self::ZeroCasesOrControls => "NA_NO_CONTRAST",
        }
    }

    /// Human-readable explanation for logs and JSON run summaries.
    #[must_use]
    pub const fn description(self) -> &'static str {
        match self {
            Self::CovariateSeparation => {
                "covariates separate cases from controls (almost) completely"
            }
            Self::ZeroCasesOrControls => {
                "trait has 0 cases or 0 controls among subjects with complete covariates"
            }
        }
    }
}

/// Genotypes of an allele in cases and controls.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct CaseControlCounts {
    /// Test behind the statistics.
    pub test: CaseControlTest,
    /// Subjects with the trait.
    pub cases: GroupCounts,
    /// Subjects without it.
    pub controls: GroupCounts,
    /// Fisher's exact test of missing genotypes against the trait. A small value means that cases
    /// and controls were not observed equally well, which can create or hide an association.
    pub missing_p: f64,
    /// Non-`None` when this trait was skipped in a multi-trait run (`#41`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) skip_reason: Option<TraitSkipReason>,
}

impl CaseControlCounts {
    /// Short `TEST`-column label when this trait was skipped in a multi-trait run (`#41`).
    #[must_use]
    pub const fn skip_reason_label(&self) -> Option<&'static str> {
        match self.skip_reason {
            Some(reason) => Some(reason.test_label()),
            None => None,
        }
    }

    /// Human-readable explanation when this trait was skipped in a multi-trait run (`#41`).
    #[must_use]
    pub const fn skip_reason_description(&self) -> Option<&'static str> {
        match self.skip_reason {
            Some(reason) => Some(reason.description()),
            None => None,
        }
    }

    pub(crate) fn skipped_relatives_report() -> crate::analytics_relatives::RelativesReport {
        crate::analytics_relatives::RelativesReport {
            subjects_with_relatives: 0,
            largest_group: 0,
            polygenic_share: 0.0,
            backend: "skipped".to_owned(),
            pcg_slq_probes: None,
        }
    }

    /// Subjects, allele count and allele number of both groups.
    pub(crate) const fn both(&self) -> (u64, u64, u64) {
        let (a, b) = (&self.cases, &self.controls);
        (
            a.n.saturating_add(b.n),
            a.ac.saturating_add(b.ac),
            a.an.saturating_add(b.an),
        )
    }
}

/// How a trait is modelled.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum TraitKind {
    /// Logistic regression.
    CaseControl,
    /// Linear regression.
    Quantitative,
}

/// How much work an allele needs.
#[derive(Clone, Copy)]
pub(crate) struct Effort {
    pub(crate) always_firth: bool,
    pub(crate) visit_all: bool,
}
