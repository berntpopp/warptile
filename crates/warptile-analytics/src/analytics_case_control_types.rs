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
}

impl CaseControlCounts {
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
