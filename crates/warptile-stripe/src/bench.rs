//! Deterministic synthetic workload for a micro-benchmark of the cascade kernel.
//!
//! One [`StripeCascadeBenchUnit`] holds the prepared bitsets of a single random `65,536`-subject
//! stripe at one locus. Every `run_*` method evaluates that same in-memory stripe repeatedly, so
//! the numbers describe the `ANDNOT` kernel on warm caches only. They include no storage, decoding,
//! or distinct cohort data and are not a measurement of a query over that many people;
//! [`warptile_core::BILLION_SUBJECT_STRIPES`] repetitions merely process as many bitset slots as
//! `10^9` subjects would need.

use std::hint::black_box;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::{
    BILLION_SUBJECT_STRIPES, CohortCount, CoreError, LocalSubjectId, ModalitySlot, PrecedenceOrder,
    VariantClass,
};

use crate::bitset::StripeBitset;
use crate::cascade::{
    CascadeConfig, CascadeCounts, CascadeResult, ModalityCallabilityInputs,
    evaluate_stripe_cascade, evaluate_stripe_cascade_bitsets, evaluate_stripe_cascade_counts,
};

/// `SplitMix64` pseudo-random generator (deterministic, dependency-free).
#[derive(Debug, Clone)]
struct SplitMix64(u64);

impl SplitMix64 {
    const fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Random mask with each subject set independently with probability `permille / 1000`.
    fn mask(&mut self, permille: u16) -> StripeBitset {
        let threshold = u64::from(permille.min(1000));
        StripeBitset::from_ids(
            (0..=u16::MAX)
                .filter(|_| self.next_u64() % 1000 < threshold)
                .map(LocalSubjectId),
        )
    }
}

/// Counts summed over repeated evaluations of one stripe.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct CohortTotals {
    /// Number of evaluations of the synthetic stripe (not of distinct stripes).
    pub stripe_evaluations: u64,
    /// Summed `ALT` allele count.
    pub ac: CohortCount,
    /// Summed non-star allele number.
    pub an_non_star: CohortCount,
    /// Summed callable subjects.
    pub callable_subjects: CohortCount,
}

impl Default for CohortTotals {
    fn default() -> Self {
        Self {
            stripe_evaluations: 0,
            ac: CohortCount(0),
            an_non_star: CohortCount(0),
            callable_subjects: CohortCount(0),
        }
    }
}

impl CohortTotals {
    fn absorb_counts(&mut self, counts: CascadeCounts) -> Result<(), CoreError> {
        self.stripe_evaluations = self.stripe_evaluations.saturating_add(1);
        self.ac = add(self.ac, counts.ac)?;
        self.an_non_star = add(self.an_non_star, counts.an_non_star)?;
        self.callable_subjects = add(self.callable_subjects, counts.callable_subjects)?;
        Ok(())
    }

    fn combine(self, other: Self) -> Result<Self, CoreError> {
        Ok(Self {
            stripe_evaluations: self
                .stripe_evaluations
                .saturating_add(other.stripe_evaluations),
            ac: add(self.ac, other.ac.0)?,
            an_non_star: add(self.an_non_star, other.an_non_star.0)?,
            callable_subjects: add(self.callable_subjects, other.callable_subjects.0)?,
        })
    }
}

/// One synthetic stripe at one locus (config + per-modality inputs), evaluated repeatedly.
#[derive(Debug, Clone)]
pub struct StripeCascadeBenchUnit {
    /// Locus configuration.
    pub config: CascadeConfig,
    /// Per-modality callability inputs.
    pub inputs: Vec<ModalityCallabilityInputs>,
}

impl StripeCascadeBenchUnit {
    /// Builds a deterministic synthetic stripe with `modality_count` (`1..=8`) modalities and an
    /// `ALT` carrier density of `carrier_permille / 1000`.
    #[must_use]
    pub fn synthetic(seed: u64, modality_count: u8, carrier_permille: u16) -> Self {
        let mut rng = SplitMix64(seed);
        let precedence = PrecedenceOrder::default_for_class(VariantClass::Snv);
        let take = usize::from(modality_count.clamp(1, 8));
        let inputs = precedence
            .0
            .iter()
            .take(take)
            .map(|&slot| synthetic_inputs(&mut rng, slot, carrier_permille))
            .collect();
        Self {
            config: CascadeConfig::autosomal(precedence, 1_000_000),
            inputs,
        }
    }

    /// Evaluates the zero-allocation register-fused scalar cascade once.
    ///
    /// # Errors
    /// Propagates [`evaluate_stripe_cascade_counts`] validation errors.
    pub fn run_once_counts(&self) -> Result<CascadeCounts, CoreError> {
        evaluate_stripe_cascade_counts(&self.config, &self.inputs)
    }

    /// Evaluates the cascade once retaining per-modality claims and effective carrier bitsets
    /// (without the $O(M^2)$ concordance matrix).
    ///
    /// # Errors
    /// Propagates [`evaluate_stripe_cascade_bitsets`] validation errors.
    pub fn run_once(&self) -> Result<CascadeResult, CoreError> {
        evaluate_stripe_cascade_bitsets(&self.config, &self.inputs)
    }

    /// Evaluates the full cascade once including the pairwise concordance matrix.
    ///
    /// # Errors
    /// Propagates [`evaluate_stripe_cascade`] validation errors.
    pub fn run_once_with_concordance(&self) -> Result<CascadeResult, CoreError> {
        evaluate_stripe_cascade(&self.config, &self.inputs)
    }

    /// Evaluates the stripe `stripes` times on one thread with the register-fused scalar kernel.
    ///
    /// # Errors
    /// Propagates [`evaluate_stripe_cascade_counts`] errors or [`CoreError::IntegerOverflow`].
    pub fn run_cohort_counts(&self, stripes: u32) -> Result<CohortTotals, CoreError> {
        let mut totals = CohortTotals::default();
        for _ in 0..stripes {
            let counts =
                evaluate_stripe_cascade_counts(black_box(&self.config), black_box(&self.inputs))?;
            totals.absorb_counts(counts)?;
        }
        Ok(totals)
    }

    /// Evaluates the stripe `stripes` times across `rayon` threads with the register-fused scalar
    /// kernel.
    ///
    /// # Errors
    /// Propagates [`evaluate_stripe_cascade_counts`] errors or [`CoreError::IntegerOverflow`].
    pub fn run_cohort_counts_parallel(&self, stripes: u32) -> Result<CohortTotals, CoreError> {
        (0..stripes)
            .into_par_iter()
            .try_fold(CohortTotals::default, |mut acc, _| {
                let counts = evaluate_stripe_cascade_counts(
                    black_box(&self.config),
                    black_box(&self.inputs),
                )?;
                acc.absorb_counts(counts)?;
                Ok(acc)
            })
            .try_reduce(CohortTotals::default, CohortTotals::combine)
    }

    /// Alias of [`Self::run_cohort_counts`].
    ///
    /// # Errors
    /// Propagates [`Self::run_cohort_counts`] errors.
    pub fn run_cohort(&self, stripes: u32) -> Result<CohortTotals, CoreError> {
        self.run_cohort_counts(stripes)
    }

    /// Evaluates the cascade `stripes` times, accumulating overflow-safe `u64` totals.
    ///
    /// # Errors
    /// Propagates [`Self::run_cohort_counts`] errors.
    pub fn run_stripes(&self, stripes: u32) -> Result<CohortTotals, CoreError> {
        self.run_cohort_counts(stripes)
    }

    /// Repeats the stripe `15,259` times on one thread (as many bitset slots as `10^9` subjects).
    ///
    /// # Errors
    /// Propagates [`Self::run_cohort_counts`] errors.
    pub fn run_billion(&self) -> Result<CohortTotals, CoreError> {
        self.run_cohort_counts(BILLION_SUBJECT_STRIPES)
    }

    /// Repeats the stripe `15,259` times across all `rayon` threads.
    ///
    /// # Errors
    /// Propagates [`Self::run_cohort_counts_parallel`] errors.
    pub fn run_billion_parallel(&self) -> Result<CohortTotals, CoreError> {
        self.run_cohort_counts_parallel(BILLION_SUBJECT_STRIPES)
    }
}

fn add(total: CohortCount, value: u64) -> Result<CohortCount, CoreError> {
    total
        .0
        .checked_add(value)
        .map(CohortCount)
        .ok_or(CoreError::IntegerOverflow {
            context: "bench cohort total",
        })
}

fn synthetic_inputs(
    rng: &mut SplitMix64,
    slot: ModalitySlot,
    carrier_permille: u16,
) -> ModalityCallabilityInputs {
    let mut inputs = ModalityCallabilityInputs::new(slot);
    inputs.assay_scope_mask = rng.mask(400);
    inputs.sample_ref_pass_mask = rng.mask(950);
    if slot.is_targeted() {
        inputs.is_targeted_resolution_pass = Some(rng.mask(900));
    }
    let carriers = rng.mask(carrier_permille);
    let hom_draw = rng.mask(250);
    inputs.hom_alt_carriers = carriers.and(&hom_draw);
    inputs.het_carriers = carriers.andnot(&hom_draw);
    inputs.star_het = rng.mask(carrier_permille / 10).andnot(&carriers);
    inputs
}
