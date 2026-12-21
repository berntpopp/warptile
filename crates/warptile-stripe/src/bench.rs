//! Deterministic synthetic workload for benchmarking the billion-subject cascade.
//!
//! One [`StripeCascadeBenchUnit`] models a single `65,536`-subject stripe; evaluating it
//! [`warptile_core::BILLION_SUBJECT_STRIPES`] (`15,259`) times covers `10^9` humans.

use warptile_core::{
    BILLION_SUBJECT_STRIPES, CohortCount, CoreError, LocalSubjectId, ModalitySlot, PrecedenceOrder,
    VariantClass,
};

use crate::bitset::StripeBitset;
use crate::cascade::{
    CascadeConfig, CascadeResult, ModalityCallabilityInputs, evaluate_stripe_cascade,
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

/// Aggregate counts over many evaluated stripes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CohortTotals {
    /// Number of stripes evaluated.
    pub stripes: u64,
    /// Summed `ALT` allele count.
    pub ac: CohortCount,
    /// Summed non-star allele number.
    pub an_non_star: CohortCount,
    /// Summed callable subjects.
    pub callable_subjects: CohortCount,
}

/// A self-contained synthetic stripe workload (config + per-modality inputs).
#[derive(Debug, Clone)]
pub struct StripeCascadeBenchUnit {
    /// Locus configuration.
    pub config: CascadeConfig,
    /// Per-modality callability inputs.
    pub inputs: Vec<ModalityCallabilityInputs>,
}

impl StripeCascadeBenchUnit {
    /// Builds a deterministic synthetic stripe with `modality_count` (`1..=8`) whole-genome
    /// style modalities and an `ALT` carrier density of `carrier_permille / 1000`.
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

    /// Evaluates the cascade once.
    ///
    /// # Errors
    /// Propagates [`evaluate_stripe_cascade`] validation errors.
    pub fn run_once(&self) -> Result<CascadeResult, CoreError> {
        evaluate_stripe_cascade(&self.config, &self.inputs)
    }

    /// Evaluates the cascade `stripes` times, accumulating overflow-safe `u64` totals.
    ///
    /// # Errors
    /// Propagates [`evaluate_stripe_cascade`] errors or [`CoreError::IntegerOverflow`].
    pub fn run_stripes(&self, stripes: u32) -> Result<CohortTotals, CoreError> {
        let mut totals = CohortTotals {
            stripes: 0,
            ac: CohortCount(0),
            an_non_star: CohortCount(0),
            callable_subjects: CohortCount(0),
        };
        for _ in 0..stripes {
            let result = self.run_once()?;
            totals.stripes = totals.stripes.saturating_add(1);
            totals.ac = add(totals.ac, result.ac)?;
            totals.an_non_star = add(totals.an_non_star, result.an_non_star)?;
            totals.callable_subjects = add(totals.callable_subjects, result.callable_subjects)?;
        }
        Ok(totals)
    }

    /// Evaluates the full `10^9`-subject workload (`15,259` stripes).
    ///
    /// # Errors
    /// Propagates [`Self::run_stripes`] errors.
    pub fn run_billion(&self) -> Result<CohortTotals, CoreError> {
        self.run_stripes(BILLION_SUBJECT_STRIPES)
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
