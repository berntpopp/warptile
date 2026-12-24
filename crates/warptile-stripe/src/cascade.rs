//! Three-Factor Callability and the zero-double-counting bitwise `ANDNOT` precedence cascade.
//!
//! `Callable(c, l, k) = AssayScope ∧ SampleRefPass ∧ TechMappabilityAndSitePass`.
//! Modalities are visited strictly in [`PrecedenceOrder`] and each one only claims
//! subjects not yet claimed by a stronger modality:
//!
//! ```text
//! effective_m = (callable_m & cohort_mask) & !claimed
//! claimed    |= effective_m
//! ```
//!
//! so every human contributes at most one genotype to the joint `AC`/`AN`.

use serde::{Deserialize, Serialize};
use warptile_core::{
    ContigPloidyKind, CoreError, LocalSubjectId, LocusAnSummary, ModalitySlot, ParIntervals,
    PrecedenceOrder, SexKaryotype, expected_ploidy,
};

pub use crate::bench::{CohortTotals, StripeCascadeBenchUnit};
pub use crate::bitset::{STRIPE_WORDS, StripeBitset};
use crate::cascade_full::evaluate_borrowed_full;
use crate::cascade_kernel::{BorrowedModalityInputs, evaluate_borrowed_counts};
use crate::inferred_stars::settle_owned;

/// Per-subject sex-karyotype membership masks for one stripe.
///
/// Subjects absent from every mask are treated as [`SexKaryotype::Unknown`]. A subject
/// listed in several masks is resolved in field order (`xx`, `xy`, `xo`, `xxy`, `xyy`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct KaryotypeMasks {
    /// `46,XX` subjects.
    pub xx: StripeBitset,
    /// `46,XY` subjects.
    pub xy: StripeBitset,
    /// `45,X` subjects.
    pub xo: StripeBitset,
    /// `47,XXY` subjects.
    pub xxy: StripeBitset,
    /// `47,XYY` subjects.
    pub xyy: StripeBitset,
}

/// Disjoint expected-ploidy masks (`0`, `1`, `2` callable copies) for one locus.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PloidyMasks {
    /// Subjects with zero expected copies (e.g. `chrY` in `46,XX`).
    pub zero: StripeBitset,
    /// Haploid / hemizygous subjects.
    pub haploid: StripeBitset,
    /// Diploid subjects.
    pub diploid: StripeBitset,
}

impl PloidyMasks {
    /// All `65,536` subjects diploid.
    #[must_use]
    pub const fn uniform_diploid() -> Self {
        Self {
            zero: StripeBitset::new(),
            haploid: StripeBitset::new(),
            diploid: StripeBitset::full(),
        }
    }

    /// All `65,536` subjects haploid.
    #[must_use]
    pub const fn uniform_haploid() -> Self {
        Self {
            zero: StripeBitset::new(),
            haploid: StripeBitset::full(),
            diploid: StripeBitset::new(),
        }
    }
}

impl KaryotypeMasks {
    /// Builds karyotype membership masks from `(LocalSubjectId, SexKaryotype)` assignments.
    #[must_use]
    pub fn from_karyotypes<I>(assignments: I) -> Self
    where
        I: IntoIterator<Item = (LocalSubjectId, SexKaryotype)>,
    {
        let mut masks = Self::default();
        for (local, karyotype) in assignments {
            match karyotype {
                SexKaryotype::XX => masks.xx.set(local),
                SexKaryotype::XY => masks.xy.set(local),
                SexKaryotype::XO => masks.xo.set(local),
                SexKaryotype::XXY => masks.xxy.set(local),
                SexKaryotype::XYY => masks.xyy.set(local),
                SexKaryotype::Unknown => {}
            }
        }
        masks
    }

    /// Builds disjoint expected-ploidy masks at `(kind, pos_0based)` honoring `PAR` intervals.
    #[must_use]
    pub fn expected_ploidy_masks(
        &self,
        kind: ContigPloidyKind,
        pos_0based: u32,
        par: &ParIntervals,
    ) -> PloidyMasks {
        match kind {
            ContigPloidyKind::Autosome => return PloidyMasks::uniform_diploid(),
            ContigPloidyKind::Mitochondrial => return PloidyMasks::uniform_haploid(),
            ContigPloidyKind::ChrX | ContigPloidyKind::ChrY => {}
        }
        let mut out = PloidyMasks::default();
        let mut assigned = StripeBitset::new();
        let unknown = StripeBitset::full();
        let groups: [(&StripeBitset, SexKaryotype); 6] = [
            (&self.xx, SexKaryotype::XX),
            (&self.xy, SexKaryotype::XY),
            (&self.xo, SexKaryotype::XO),
            (&self.xxy, SexKaryotype::XXY),
            (&self.xyy, SexKaryotype::XYY),
            (&unknown, SexKaryotype::Unknown),
        ];
        for (mask, karyotype) in groups {
            let fresh = mask.andnot(&assigned);
            assigned.or_inplace(&fresh);
            match expected_ploidy(karyotype, kind, pos_0based, par) {
                0 => out.zero.or_inplace(&fresh),
                1 => out.haploid.or_inplace(&fresh),
                _ => out.diploid.or_inplace(&fresh),
            }
        }
        out
    }
}

/// Per-modality Three-Factor Callability and genotype inputs at one locus for one stripe.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ModalityCallabilityInputs {
    /// Modality these inputs belong to.
    pub modality: ModalitySlot,
    /// Subjects assayed by this modality whose `AssayScope` covers the locus.
    pub assay_scope_mask: StripeBitset,
    /// Subjects with a passing reference block (or explicit passing call) at the locus.
    pub sample_ref_pass_mask: StripeBitset,
    /// `false` if the modality fails technology mappability or site QC at this locus.
    pub tech_mappability_and_site_pass: bool,
    /// Optional additional locus-level per-subject pass mask.
    pub locus_pass_mask: Option<StripeBitset>,
    /// Targeted-assay resolution pass; `None` for a targeted modality means "unprobed".
    pub is_targeted_resolution_pass: Option<StripeBitset>,
    /// Heterozygous `ALT` carriers.
    pub het_carriers: StripeBitset,
    /// Homozygous `ALT` carriers.
    pub hom_alt_carriers: StripeBitset,
    /// Subjects with an explicit genotype of any quality; overrides inferred `*` alleles even
    /// where the genotype fails `sample_ref_pass_mask`.
    pub called_mask: Option<Box<StripeBitset>>,
    /// Heterozygous explicit spanning-deletion (`*`) carriers.
    pub star_het: StripeBitset,
    /// Homozygous explicit spanning-deletion (`*/*`) carriers.
    pub star_hom: StripeBitset,
    /// Subjects with one `*` inferred from an upstream deletion. The cascade uses it only for
    /// subjects without an explicit genotype in any modality.
    pub inferred_star_het: Option<Box<StripeBitset>>,
    /// Subjects with `*/*` inferred from upstream deletions, used like `inferred_star_het`.
    pub inferred_star_hom: Option<Box<StripeBitset>>,
    /// `PloidyException::ZeroCopy` subjects.
    pub ploidy_zero: StripeBitset,
    /// `PloidyException::Haploid` subjects.
    pub ploidy_haploid: StripeBitset,
    /// `PloidyException::Diploid` subjects.
    pub ploidy_diploid: StripeBitset,
}

/// Normalized, mutually consistent genotype masks of one modality.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct GenotypeMasks {
    /// Heterozygous `ALT` (possibly `ALT/*`).
    pub het: StripeBitset,
    /// Homozygous `ALT`.
    pub hom: StripeBitset,
    /// Heterozygous `*` (never combined with `hom`).
    pub star_het: StripeBitset,
    /// Homozygous `*/*` (never combined with any `ALT`).
    pub star_hom: StripeBitset,
}

impl GenotypeMasks {
    /// Subjects carrying at least one `ALT` allele.
    #[must_use]
    pub fn alt_carriers(&self) -> StripeBitset {
        self.het.or(&self.hom)
    }

    /// Subjects carrying at least one `*` allele.
    #[must_use]
    pub fn star_carriers(&self) -> StripeBitset {
        self.star_het.or(&self.star_hom)
    }

    /// Subjects whose genotype class is identical in `self` and `other`.
    #[must_use]
    pub fn same_as(&self, other: &Self) -> StripeBitset {
        let mut diff = self.het.xor(&other.het);
        diff.or_inplace(&self.hom.xor(&other.hom));
        diff.or_inplace(&self.star_het.xor(&other.star_het));
        diff.or_inplace(&self.star_hom.xor(&other.star_hom));
        diff.not()
    }
}

impl ModalityCallabilityInputs {
    /// Creates empty inputs (nobody assayed) with a passing technology/site factor.
    #[must_use]
    pub const fn new(modality: ModalitySlot) -> Self {
        Self {
            modality,
            assay_scope_mask: StripeBitset::new(),
            sample_ref_pass_mask: StripeBitset::new(),
            tech_mappability_and_site_pass: true,
            locus_pass_mask: None,
            is_targeted_resolution_pass: None,
            het_carriers: StripeBitset::new(),
            hom_alt_carriers: StripeBitset::new(),
            called_mask: None,
            star_het: StripeBitset::new(),
            star_hom: StripeBitset::new(),
            inferred_star_het: None,
            inferred_star_hom: None,
            ploidy_zero: StripeBitset::new(),
            ploidy_haploid: StripeBitset::new(),
            ploidy_diploid: StripeBitset::new(),
        }
    }

    /// Computes `AssayScope ∧ SampleRefPass ∧ TechMappabilityAndSitePass` (plus targeted gating).
    ///
    /// Explicit genotype calls (`ALT` or `*`) count as sample-level evidence, so carriers are
    /// united into `SampleRefPass` before the conjunction.
    #[must_use]
    pub fn callable_mask(&self) -> StripeBitset {
        if !self.tech_mappability_and_site_pass {
            return StripeBitset::new();
        }
        if self.modality.is_targeted() && self.is_targeted_resolution_pass.is_none() {
            return StripeBitset::new();
        }
        let mut sample = self.sample_ref_pass_mask.clone();
        sample.or_inplace(&self.het_carriers);
        sample.or_inplace(&self.hom_alt_carriers);
        sample.or_inplace(&self.star_het);
        sample.or_inplace(&self.star_hom);
        let mut callable = self.assay_scope_mask.and(&sample);
        if let Some(locus) = &self.locus_pass_mask {
            callable.and_inplace(locus);
        }
        if let Some(resolved) = &self.is_targeted_resolution_pass {
            callable.and_inplace(resolved);
        }
        callable
    }

    /// Returns normalized genotype masks (`hom > het`, `ALT > *`, `*/* > */x`).
    #[must_use]
    pub fn genotype_masks(&self) -> GenotypeMasks {
        let hom = self.hom_alt_carriers.clone();
        let het = self.het_carriers.andnot(&hom);
        let alt = het.or(&hom);
        let star_hom = self.star_hom.andnot(&alt);
        let mut star_het = self.star_het.andnot(&hom);
        star_het.andnot_inplace(&star_hom);
        GenotypeMasks {
            het,
            hom,
            star_het,
            star_hom,
        }
    }
}

/// Locus-level cascade configuration shared by all modalities of one stripe.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CascadeConfig {
    /// Active cohort subjects (already intersected with MVCC liveness where applicable).
    pub cohort_mask: StripeBitset,
    /// Total modality precedence order (must be a permutation of all eight slots).
    pub precedence: PrecedenceOrder,
    /// Ploidy classification of the contig.
    pub contig_ploidy_kind: ContigPloidyKind,
    /// Zero-based locus coordinate.
    pub pos_0based: u32,
    /// Pseudoautosomal intervals.
    pub par: ParIntervals,
    /// Per-subject karyotype masks.
    pub karyotypes: KaryotypeMasks,
}

impl CascadeConfig {
    /// Autosomal configuration with a full cohort and unknown karyotypes.
    #[must_use]
    pub fn autosomal(precedence: PrecedenceOrder, pos_0based: u32) -> Self {
        Self {
            cohort_mask: StripeBitset::full(),
            precedence,
            contig_ploidy_kind: ContigPloidyKind::Autosome,
            pos_0based,
            par: ParIntervals::default(),
            karyotypes: KaryotypeMasks::default(),
        }
    }

    /// Expected ploidy masks at this locus.
    #[must_use]
    pub fn expected_ploidy_masks(&self) -> PloidyMasks {
        self.karyotypes
            .expected_ploidy_masks(self.contig_ploidy_kind, self.pos_0based, &self.par)
    }
}

/// Zero-allocation scalar aggregate counts from the register-fused `ANDNOT` cascade.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CascadeCounts {
    /// `ALT` allele count (`2 * hom_alt_count + het_diploid + hemizygous_count`).
    pub ac: u64,
    /// Diploid homozygous `ALT` subjects.
    pub hom_alt_count: u64,
    /// Haploid / hemizygous `ALT` carriers.
    pub hemizygous_count: u64,
    /// Callable non-star allele number (`an_total_with_star - star_ac`).
    pub an_non_star: u64,
    /// Spanning-deletion (`*`) allele count.
    pub star_ac: u64,
    /// `an_non_star + star_ac`.
    pub an_total_with_star: u64,
    /// Unique callable subjects with non-zero ploidy.
    pub callable_subjects: u64,
}

impl CascadeCounts {
    /// Converts these scalar counts into a [`LocusAnSummary`].
    #[must_use]
    pub const fn an_summary(&self) -> LocusAnSummary {
        LocusAnSummary {
            an_non_star: self.an_non_star,
            star_ac: self.star_ac,
            an_total_with_star: self.an_total_with_star,
            callable_subjects: self.callable_subjects,
        }
    }
}

/// Pairwise concordance between two modalities over subjects callable by both.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConcordanceCell {
    /// Higher-precedence modality.
    pub first: ModalitySlot,
    /// Lower-precedence modality.
    pub second: ModalitySlot,
    /// Number of cohort subjects callable by both modalities.
    pub overlap_callable: u64,
    /// Overlapping `ALT` or `*` carriers with identical genotype class in both modalities.
    pub concordant_carriers: StripeBitset,
    /// Overlapping subjects whose genotype class differs between the modalities.
    pub discordant: StripeBitset,
}

/// Exact per-stripe cascade aggregate for one allele (scalar counts, effective bitsets, and
/// optional pairwise concordance matrix).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CascadeResult {
    /// `ALT` allele count.
    pub ac: u64,
    /// Diploid homozygous `ALT` subjects.
    pub hom_alt_count: u64,
    /// Haploid / hemizygous `ALT` carriers.
    pub hemizygous_count: u64,
    /// Callable non-star allele number.
    pub an_non_star: u64,
    /// Spanning-deletion (`*`) allele count.
    pub star_ac: u64,
    /// `an_non_star + star_ac`.
    pub an_total_with_star: u64,
    /// Unique callable subjects with non-zero ploidy.
    pub callable_subjects: u64,
    /// Subjects claimed by each modality, indexed by `ModalitySlot::as_u8()`.
    pub claimed_by_modality: Box<[StripeBitset; 8]>,
    /// Effective heterozygous `ALT` carriers (any non-zero ploidy).
    pub effective_het_carriers: Box<StripeBitset>,
    /// Effective homozygous `ALT` carriers (any non-zero ploidy).
    pub effective_hom_carriers: Box<StripeBitset>,
    /// Effective spanning-deletion (`*`) carriers.
    pub effective_star_carriers: Box<StripeBitset>,
    /// Pairwise concordance between supplied modalities (empty when concordance is disabled).
    pub concordance_matrix: Vec<ConcordanceCell>,
}

impl CascadeResult {
    /// Extracts the seven scalar aggregate counts as a [`CascadeCounts`].
    #[must_use]
    pub const fn counts(&self) -> CascadeCounts {
        CascadeCounts {
            ac: self.ac,
            hom_alt_count: self.hom_alt_count,
            hemizygous_count: self.hemizygous_count,
            an_non_star: self.an_non_star,
            star_ac: self.star_ac,
            an_total_with_star: self.an_total_with_star,
            callable_subjects: self.callable_subjects,
        }
    }

    /// Subjects claimed by `modality`.
    #[must_use]
    pub fn claimed_by(&self, modality: ModalitySlot) -> &StripeBitset {
        static EMPTY: StripeBitset = StripeBitset::new();
        let idx = usize::from(modality.as_u8());
        self.claimed_by_modality.get(idx).unwrap_or(&EMPTY)
    }

    /// Converts this result into a [`LocusAnSummary`].
    #[must_use]
    pub const fn an_summary(&self) -> LocusAnSummary {
        LocusAnSummary {
            an_non_star: self.an_non_star,
            star_ac: self.star_ac,
            an_total_with_star: self.an_total_with_star,
            callable_subjects: self.callable_subjects,
        }
    }

    /// Looks up the concordance cell for an unordered modality pair.
    #[must_use]
    pub fn concordance(&self, a: ModalitySlot, b: ModalitySlot) -> Option<&ConcordanceCell> {
        self.concordance_matrix.iter().find(|cell| {
            (cell.first == a && cell.second == b) || (cell.first == b && cell.second == a)
        })
    }
}

pub(crate) fn validate_precedence(config: &CascadeConfig) -> Result<(), CoreError> {
    let mut seen = 0_u8;
    for slot in config.precedence.0 {
        if seen & slot.bit() != 0 {
            return Err(CoreError::Codec(format!(
                "precedence order repeats modality {slot:?}"
            )));
        }
        seen |= slot.bit();
    }
    Ok(())
}

fn validate_owned<'a>(
    config: &CascadeConfig,
    inputs: &'a [ModalityCallabilityInputs],
) -> Result<[Option<BorrowedModalityInputs<'a>>; 8], CoreError> {
    validate_precedence(config)?;
    let mut supplied = 0_u8;
    let mut borrowed = [None; 8];
    if inputs.len() > 8 {
        return Err(CoreError::Codec(
            "more than 8 modality cascade inputs".to_owned(),
        ));
    }
    for (idx, input) in inputs.iter().enumerate() {
        if supplied & input.modality.bit() != 0 {
            return Err(CoreError::Codec(format!(
                "duplicate cascade inputs for modality {:?}",
                input.modality
            )));
        }
        supplied |= input.modality.bit();
        if let Some(dst) = borrowed.get_mut(idx) {
            *dst = Some(BorrowedModalityInputs::from_owned(input));
        }
    }
    Ok(borrowed)
}

fn pack_borrowed<'a>(
    slots: &[Option<BorrowedModalityInputs<'a>>; 8],
    len: usize,
) -> [BorrowedModalityInputs<'a>; 8] {
    let mut out = [BorrowedModalityInputs::empty(ModalitySlot::HiFiWgs); 8];
    for (dst, src) in out.iter_mut().zip(slots.iter().take(len)) {
        if let Some(b) = src {
            *dst = *b;
        }
    }
    out
}

/// Evaluates the zero-allocation register-fused `ANDNOT` cascade returning only scalar
/// [`CascadeCounts`] (`AC`, `AN_non_star`, `STAR_AC`, `hom_alt`, `hemizygous`, `callable_subjects`).
///
/// # Errors
/// Returns [`CoreError::Codec`] if the precedence order is not a permutation or if two inputs
/// share a modality.
pub fn evaluate_stripe_cascade_counts(
    config: &CascadeConfig,
    inputs: &[ModalityCallabilityInputs],
) -> Result<CascadeCounts, CoreError> {
    let inputs = settle_owned(inputs);
    let slots = validate_owned(config, &inputs)?;
    let packed = pack_borrowed(&slots, inputs.len());
    let slice = packed.get(..inputs.len()).unwrap_or_default();
    Ok(evaluate_borrowed_counts(
        config,
        config.pos_0based,
        &config.cohort_mask,
        slice,
    ))
}

/// Evaluates the `ANDNOT` cascade with explicit concordance control (`compute_concordance`).
///
/// Pass `compute_concordance = false` when only effective carrier bitsets, per-modality claims,
/// and counts are needed so the $O(M^2)$ concordance matrix is not allocated or evaluated.
///
/// # Errors
/// Returns [`CoreError::Codec`] if the precedence order is not a permutation or if two inputs
/// share a modality.
pub fn evaluate_stripe_cascade_options(
    config: &CascadeConfig,
    inputs: &[ModalityCallabilityInputs],
    compute_concordance: bool,
) -> Result<CascadeResult, CoreError> {
    let inputs = settle_owned(inputs);
    let slots = validate_owned(config, &inputs)?;
    let packed = pack_borrowed(&slots, inputs.len());
    let slice = packed.get(..inputs.len()).unwrap_or_default();
    Ok(evaluate_borrowed_full(
        config,
        config.pos_0based,
        &config.cohort_mask,
        slice,
        compute_concordance,
    ))
}

/// Evaluates the `ANDNOT` cascade retaining per-modality claims and effective carrier bitsets
/// while skipping the $O(M^2)$ pairwise concordance matrix.
///
/// # Errors
/// Same as [`evaluate_stripe_cascade_options`].
pub fn evaluate_stripe_cascade_bitsets(
    config: &CascadeConfig,
    inputs: &[ModalityCallabilityInputs],
) -> Result<CascadeResult, CoreError> {
    evaluate_stripe_cascade_options(config, inputs, false)
}

/// Evaluates the full `ANDNOT` cascade including the hoisted, pre-allocated pairwise concordance
/// matrix.
///
/// # Errors
/// Same as [`evaluate_stripe_cascade_options`].
pub fn evaluate_stripe_cascade_with_concordance(
    config: &CascadeConfig,
    inputs: &[ModalityCallabilityInputs],
) -> Result<CascadeResult, CoreError> {
    evaluate_stripe_cascade_options(config, inputs, true)
}

/// Evaluates the full zero-double-counting `ANDNOT` precedence cascade for one stripe and allele
/// (including per-modality claim bitsets and pairwise concordance).
///
/// For cohort aggregation where bitsets and concordance are discarded, prefer
/// [`evaluate_stripe_cascade_counts`] (or [`evaluate_stripe_cascade_bitsets`]).
///
/// # Errors
/// Returns [`CoreError::Codec`] if the precedence order is not a permutation or if two inputs
/// share a modality.
pub fn evaluate_stripe_cascade(
    config: &CascadeConfig,
    inputs: &[ModalityCallabilityInputs],
) -> Result<CascadeResult, CoreError> {
    evaluate_stripe_cascade_options(config, inputs, true)
}
