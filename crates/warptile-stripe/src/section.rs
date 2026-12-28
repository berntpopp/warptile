//! One sparse `(SubjectStripeId, ModalitySlot)` germline section of a `.wtl` Super-Tile.
//!
//! Integrates [`CallabilityPlane`] (`WBSI`), Common/Rare site planes (`WCMP` / `WRAR`),
//! interval-based [`SpanningDeletionPlane`] (`WSDP`) alongside point [`StarEntry`] records,
//! and compact `allele_idx: u32`-keyed [`warptile_codec::WitnessPlane`] (`WWIT`) witness
//! compression.

use std::collections::HashSet;

use croaring::Bitmap;
pub use warptile_codec::{
    LocusPloidyMasks, SpanningDeletionBuilder, SpanningDeletionPlane, locus_an_summary,
    locus_an_summary_masked,
};
use warptile_core::{
    CallabilityBand, CoreError, LocalSubjectId, LogHeteroplasmy, ModalitySlot, PloidyException,
    SubjectStripeId, SubthresholdWitness, WindowId,
};

use crate::bitset::{EMPTY_STRIPE_BITSET, StripeBitset};
use crate::callability::CallabilityPlane;
use crate::cascade::ModalityCallabilityInputs;
use crate::cascade_kernel::BorrowedModalityInputs;
use crate::own_calls::OwnCalls;
use crate::planes::SitePlane;
use crate::section_phase::SectionPhase;

/// Spanning-deletion (`*`) carriers at one locus.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StarEntry {
    /// Zero-based locus.
    pub pos_0based: u32,
    /// `*/x` carriers.
    pub star_het: Bitmap,
    /// `*/*` carriers.
    pub star_hom: Bitmap,
}

/// Sparse per-subject ploidy override over `[start, end)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PloidyExceptionEntry {
    /// Subject.
    pub local: LocalSubjectId,
    /// Zero-based inclusive start.
    pub start_0based: u32,
    /// Zero-based exclusive end.
    pub end_0based_excl: u32,
    /// Override.
    pub exception: PloidyException,
}

/// Sub-threshold `ALT` witness (`GT == 0/0`, `AD_alt >= 2` or `VAF >= 3%`) for one subject.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WitnessEntry {
    /// Subject.
    pub local: LocalSubjectId,
    /// Witness record.
    pub witness: SubthresholdWitness,
}

/// Compact 12-byte witness record referencing an allele by Super-Tile `allele_idx: u32`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct CompactWitness {
    /// Super-Tile allele directory index.
    pub allele_idx: u32,
    /// Stripe-local subject.
    pub local: LocalSubjectId,
    /// Supporting alternate read count.
    pub ad_alt: u16,
    /// Total read depth.
    pub dp: u16,
    /// Variant allele fraction in basis points (`300 == 3.00%`).
    pub vaf_bps: u16,
}

/// Targeted-assay resolution pass mask at one probed locus.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TargetedResolution {
    /// Zero-based probed locus.
    pub pos_0based: u32,
    /// Subjects whose probe resolved.
    pub resolved: Bitmap,
}

/// `chrM` heteroplasmy level for one subject and allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HeteroplasmyEntry {
    /// Allele directory index.
    pub allele_idx: u32,
    /// Subject.
    pub local: LocalSubjectId,
    /// Log-scaled heteroplasmy.
    pub level: LogHeteroplasmy,
}

/// Germline section for one stripe and modality.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ModalitySection {
    /// Stripe.
    pub stripe: SubjectStripeId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Window-clipped `AssayScope` intervals (`[start, end)`), filled by the builder.
    pub scope: Vec<(u32, u32)>,
    /// Window offsets failing technology mappability / site QC.
    pub site_qc_fail: Bitmap,
    /// `BSI` callability plane (also defines the assayed subjects).
    pub callability: CallabilityPlane,
    /// Common / Rare genotype planes.
    pub sites: Vec<SitePlane>,
    /// Interval-based `4 kb`-checkpointed spanning-deletion plane (`WSDP`).
    pub spanning_deletions: SpanningDeletionPlane,
    /// Point-locus spanning-deletion entries.
    pub stars: Vec<StarEntry>,
    /// Sparse ploidy exceptions.
    pub ploidy: Vec<PloidyExceptionEntry>,
    /// Called ploidy of the deletions behind inferred `*`, where the karyotype does not already
    /// say it. Counts only for a subject that is an inferred `*` at the position.
    pub star_ploidy: Vec<PloidyExceptionEntry>,
    /// Calls on the record of an allele that differ from the call at its position, ascending by
    /// allele.
    pub own_calls: Vec<OwnCalls>,
    /// Sub-threshold witnesses (compressed via `allele_idx: u32` `WitnessPlane` on `.wtl` wire).
    pub witnesses: Vec<WitnessEntry>,
    /// Targeted resolution masks.
    pub targeted: Vec<TargetedResolution>,
    /// Optional `chrM` heteroplasmy entries.
    pub heteroplasmy: Vec<HeteroplasmyEntry>,
    /// Phase and allele order of the genotypes.
    pub phase: SectionPhase,
}

/// Lazy heap-on-demand scratch buffers for single-locus queries (zeroing only populated masks).
#[derive(Default)]
pub(crate) struct SparseSectionScratch {
    pub(crate) modality: Option<ModalitySlot>,
    pub(crate) tech_pass: bool,
    pub(crate) scope_mask: Option<Box<StripeBitset>>,
    pub(crate) ref_pass_mask: Option<Box<StripeBitset>>,
    pub(crate) targeted_res: Option<Box<StripeBitset>>,
    pub(crate) het: Option<Box<StripeBitset>>,
    pub(crate) hom: Option<Box<StripeBitset>>,
    /// Subjects with a called genotype of any quality (needed only next to inferred stars).
    pub(crate) called: Option<Box<StripeBitset>>,
    pub(crate) star_het: Option<Box<StripeBitset>>,
    pub(crate) star_hom: Option<Box<StripeBitset>>,
    pub(crate) inferred_het: Option<Box<StripeBitset>>,
    pub(crate) inferred_hom: Option<Box<StripeBitset>>,
    pub(crate) ploidy_zero: Option<Box<StripeBitset>>,
    pub(crate) ploidy_haploid: Option<Box<StripeBitset>>,
    pub(crate) ploidy_diploid: Option<Box<StripeBitset>>,
    pub(crate) has_ploidy_exc: bool,
}

/// Heap mask of `bitmap`, `None` when it is empty.
fn boxed_mask(bitmap: &Bitmap) -> Result<Option<Box<StripeBitset>>, CoreError> {
    if bitmap.is_empty() {
        return Ok(None);
    }
    let mut mask = Box::new(StripeBitset::new());
    mask.fill_from_roaring(bitmap)?;
    Ok(Some(mask))
}

impl SparseSectionScratch {
    /// Records the stars that follow from upstream deletions, kept apart from explicit ones.
    pub(crate) fn set_inferred_stars(
        &mut self,
        het: &Bitmap,
        hom: &Bitmap,
    ) -> Result<(), CoreError> {
        self.inferred_het = boxed_mask(het)?;
        self.inferred_hom = boxed_mask(hom)?;
        Ok(())
    }

    pub(crate) fn as_borrowed(&self) -> Option<BorrowedModalityInputs<'_>> {
        let modality = self.modality?;
        Some(BorrowedModalityInputs {
            modality,
            tech_mappability_and_site_pass: self.tech_pass,
            assay_scope_mask: self.scope_mask.as_deref().unwrap_or(&EMPTY_STRIPE_BITSET),
            sample_ref_pass_mask: self
                .ref_pass_mask
                .as_deref()
                .unwrap_or(&EMPTY_STRIPE_BITSET),
            locus_pass_mask: None,
            is_targeted_resolution_pass: self.targeted_res.as_deref(),
            het_carriers: self.het.as_deref().unwrap_or(&EMPTY_STRIPE_BITSET),
            hom_alt_carriers: self.hom.as_deref().unwrap_or(&EMPTY_STRIPE_BITSET),
            star_het: self.star_het.as_deref().unwrap_or(&EMPTY_STRIPE_BITSET),
            star_hom: self.star_hom.as_deref().unwrap_or(&EMPTY_STRIPE_BITSET),
            ploidy_zero: self.ploidy_zero.as_deref().unwrap_or(&EMPTY_STRIPE_BITSET),
            ploidy_haploid: self
                .ploidy_haploid
                .as_deref()
                .unwrap_or(&EMPTY_STRIPE_BITSET),
            ploidy_diploid: self
                .ploidy_diploid
                .as_deref()
                .unwrap_or(&EMPTY_STRIPE_BITSET),
            known_no_ploidy_exc: !self.has_ploidy_exc,
        })
    }
}

impl ModalitySection {
    /// Creates an empty section around a callability plane.
    #[must_use]
    pub fn new(
        stripe: SubjectStripeId,
        modality: ModalitySlot,
        callability: CallabilityPlane,
    ) -> Self {
        Self {
            stripe,
            modality,
            scope: Vec::new(),
            site_qc_fail: Bitmap::new(),
            callability,
            sites: Vec::new(),
            spanning_deletions: SpanningDeletionPlane::default(),
            stars: Vec::new(),
            ploidy: Vec::new(),
            star_ploidy: Vec::new(),
            own_calls: Vec::new(),
            witnesses: Vec::new(),
            targeted: Vec::new(),
            heteroplasmy: Vec::new(),
            phase: SectionPhase::Unknown,
        }
    }

    /// Attaches a built [`SpanningDeletionPlane`] to this section.
    #[must_use]
    pub fn with_spanning_deletions(mut self, plane: SpanningDeletionPlane) -> Self {
        self.spanning_deletions = plane;
        self
    }

    /// Returns `true` if the clipped `AssayScope` covers `pos_0based`.
    #[must_use]
    pub fn scope_contains(&self, pos_0based: u32) -> bool {
        self.scope
            .iter()
            .any(|&(s, e)| pos_0based >= s && pos_0based < e)
    }

    /// Site plane for `allele_idx` (uses binary search when `sites` is sorted by `allele_idx`).
    #[must_use]
    pub fn site(&self, allele_idx: u32) -> Option<&SitePlane> {
        let is_sorted = self
            .sites
            .windows(2)
            .all(|pair| matches!(pair, [a, b] if a.allele_idx() < b.allele_idx()));
        if is_sorted {
            self.sites
                .binary_search_by_key(&allele_idx, SitePlane::allele_idx)
                .ok()
                .and_then(|i| self.sites.get(i))
        } else {
            self.sites.iter().find(|s| s.allele_idx() == allele_idx)
        }
    }

    fn populate_sparse_callability(
        &self,
        pos_0based: u32,
        min_band: CallabilityBand,
        out: &mut SparseSectionScratch,
    ) -> Result<(), CoreError> {
        let mut scope_mask = Box::new(StripeBitset::new());
        scope_mask.fill_from_roaring(self.callability.active())?;
        let mut ref_pass = Box::new(StripeBitset::new());
        let mut called = Box::new(StripeBitset::new());
        match min_band {
            CallabilityBand::Band0Uncallable => {
                ref_pass.clone_from(&scope_mask);
                self.callability.fill_ref_pass_mask(
                    pos_0based,
                    CallabilityBand::Band1Low,
                    &mut called,
                )?;
            }
            CallabilityBand::Band1Low => {
                self.callability.fill_ref_pass_mask(
                    pos_0based,
                    CallabilityBand::Band1Low,
                    &mut ref_pass,
                )?;
                called.clone_from(&ref_pass);
            }
            CallabilityBand::Band2Medium | CallabilityBand::Band3HighPass => {
                self.callability
                    .fill_slices_at(pos_0based, &mut called, &mut ref_pass)?;
                let require_both = min_band == CallabilityBand::Band3HighPass;
                for ((c, r), &a) in called
                    .words_mut()
                    .iter_mut()
                    .zip(ref_pass.words_mut().iter_mut())
                    .zip(scope_mask.words().iter())
                {
                    let (lo, hi) = (*c, *r);
                    *c = (lo | hi) & a;
                    *r = if require_both { lo & hi } else { hi } & a;
                }
            }
        }
        out.scope_mask = Some(scope_mask);
        out.ref_pass_mask = Some(ref_pass);
        out.called = Some(called);
        Ok(())
    }

    /// Populates sparse scratch inputs for `allele_idx` at `pos_0based` without zeroing unused
    /// `8-KiB` bitsets.
    pub(crate) fn populate_sparse_at(
        &self,
        allele_idx: u32,
        pos_0based: u32,
        min_band: CallabilityBand,
        out: &mut SparseSectionScratch,
    ) -> Result<(), CoreError> {
        *out = SparseSectionScratch {
            modality: Some(self.modality),
            tech_pass: true,
            ..SparseSectionScratch::default()
        };
        if !self.scope_contains(pos_0based) {
            return Ok(());
        }
        let window = self.callability.window();
        let offset = u64::from(pos_0based).saturating_sub(window.start_pos_0based());
        let offset_u32 = u32::try_from(offset).unwrap_or(u32::MAX);
        if self.site_qc_fail.contains(offset_u32) {
            out.tech_pass = false;
            return Ok(());
        }
        if let Some(t) = self.targeted.iter().find(|t| t.pos_0based == pos_0based) {
            let mut mask = Box::new(StripeBitset::new());
            mask.fill_from_roaring(&t.resolved)?;
            out.targeted_res = Some(mask);
        } else if self.modality.is_targeted() {
            return Ok(());
        }
        self.populate_sparse_callability(pos_0based, min_band, out)?;

        if let Some(site) = self.site(allele_idx)
            && site.k_stripe() > 0
        {
            if !site.hom_alt().is_empty() {
                let mut hom = Box::new(StripeBitset::new());
                hom.fill_from_roaring(site.hom_alt())?;
                out.hom = Some(hom);
            }
            let het_bmp = site.het();
            if !het_bmp.is_empty() {
                let mut het = Box::new(StripeBitset::new());
                het.fill_from_roaring(&het_bmp)?;
                out.het = Some(het);
            }
        }

        if !self.spanning_deletions.is_empty()
            && let Ok(off16) = u16::try_from(offset_u32)
        {
            let (s_het, s_hom) = self.spanning_deletions.star_at(off16);
            out.set_inferred_stars(&s_het, &s_hom)?;
        }
        if let Some(star) = self.stars.iter().find(|s| s.pos_0based == pos_0based) {
            if !star.star_het.is_empty() {
                out.star_het
                    .get_or_insert_with(|| Box::new(StripeBitset::new()))
                    .or_from_roaring(&star.star_het)?;
            }
            if !star.star_hom.is_empty() {
                out.star_hom
                    .get_or_insert_with(|| Box::new(StripeBitset::new()))
                    .or_from_roaring(&star.star_hom)?;
            }
        }

        for p in self
            .ploidy
            .iter()
            .filter(|p| pos_0based >= p.start_0based && pos_0based < p.end_0based_excl)
        {
            out.has_ploidy_exc = true;
            match p.exception {
                PloidyException::ZeroCopy => out
                    .ploidy_zero
                    .get_or_insert_with(|| Box::new(StripeBitset::new()))
                    .set(p.local),
                PloidyException::Haploid => out
                    .ploidy_haploid
                    .get_or_insert_with(|| Box::new(StripeBitset::new()))
                    .set(p.local),
                PloidyException::Diploid => out
                    .ploidy_diploid
                    .get_or_insert_with(|| Box::new(StripeBitset::new()))
                    .set(p.local),
            }
        }
        if let Some(own) = self.own_calls_of(allele_idx) {
            own.apply_sparse(out)?;
        }
        Ok(())
    }

    /// Populates `out` in place with cascade inputs for `allele_idx` at `pos_0based`.
    ///
    /// Expects `out` to start freshly initialized for `self.modality`.
    ///
    /// # Errors
    /// Propagates bitmap conversion or position errors.
    pub fn populate_inputs_at(
        &self,
        allele_idx: u32,
        pos_0based: u32,
        min_band: CallabilityBand,
        out: &mut ModalityCallabilityInputs,
    ) -> Result<(), CoreError> {
        out.modality = self.modality;
        if !self.scope_contains(pos_0based) {
            return Ok(());
        }
        let window = self.callability.window();
        let offset = u64::from(pos_0based).saturating_sub(window.start_pos_0based());
        let offset_u32 = u32::try_from(offset).unwrap_or(u32::MAX);
        out.assay_scope_mask
            .fill_from_roaring(self.callability.active())?;
        self.callability
            .fill_ref_pass_mask(pos_0based, min_band, &mut out.sample_ref_pass_mask)?;
        out.tech_mappability_and_site_pass = !self.site_qc_fail.contains(offset_u32);
        if let Some(t) = self.targeted.iter().find(|t| t.pos_0based == pos_0based) {
            let mut mask = StripeBitset::new();
            mask.fill_from_roaring(&t.resolved)?;
            out.is_targeted_resolution_pass = Some(mask);
        }
        if let Some(site) = self.site(allele_idx) {
            out.hom_alt_carriers.fill_from_roaring(site.hom_alt())?;
            out.het_carriers.fill_from_roaring(&site.het())?;
        }
        if !self.spanning_deletions.is_empty()
            && let Ok(off16) = u16::try_from(offset_u32)
        {
            let (s_het, s_hom) = self.spanning_deletions.star_at(off16);
            out.inferred_star_het = boxed_mask(&s_het)?;
            out.inferred_star_hom = boxed_mask(&s_hom)?;
            let mut called = Box::new(StripeBitset::new());
            self.callability.fill_ref_pass_mask(
                pos_0based,
                CallabilityBand::Band1Low,
                &mut called,
            )?;
            out.called_mask = Some(called);
        }
        if let Some(star) = self.stars.iter().find(|s| s.pos_0based == pos_0based) {
            out.star_het.or_from_roaring(&star.star_het)?;
            out.star_hom.or_from_roaring(&star.star_hom)?;
        }
        for p in self
            .ploidy
            .iter()
            .filter(|p| pos_0based >= p.start_0based && pos_0based < p.end_0based_excl)
        {
            match p.exception {
                PloidyException::ZeroCopy => out.ploidy_zero.set(p.local),
                PloidyException::Haploid => out.ploidy_haploid.set(p.local),
                PloidyException::Diploid => out.ploidy_diploid.set(p.local),
            }
        }
        if let Some(own) = self.own_calls_of(allele_idx) {
            own.apply(out)?;
        }
        Ok(())
    }

    /// Builds cascade inputs for `allele_idx` at `pos_0based`.
    ///
    /// # Errors
    /// Propagates bitmap conversion or position errors.
    pub fn inputs_at(
        &self,
        allele_idx: u32,
        pos_0based: u32,
        min_band: CallabilityBand,
    ) -> Result<ModalityCallabilityInputs, CoreError> {
        let mut inputs = ModalityCallabilityInputs::new(self.modality);
        self.populate_inputs_at(allele_idx, pos_0based, min_band, &mut inputs)?;
        Ok(inputs)
    }

    /// Validates internal consistency against the host `window` and allele count.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::InvalidInterval`] on violations.
    pub fn validate(&self, window: WindowId, allele_count: usize) -> Result<(), CoreError> {
        if self.callability.window() != window {
            return Err(CoreError::Codec(
                "callability plane window mismatch".to_owned(),
            ));
        }
        let in_range = |idx: u32| usize::try_from(idx).is_ok_and(|i| i < allele_count);
        let mut seen_sites = HashSet::with_capacity(self.sites.len());
        for site in &self.sites {
            if !in_range(site.allele_idx()) {
                return Err(CoreError::Codec(format!(
                    "site references unknown allele {}",
                    site.allele_idx()
                )));
            }
            if !seen_sites.insert(site.allele_idx()) {
                return Err(CoreError::Codec(
                    "duplicate site plane for allele".to_owned(),
                ));
            }
        }
        if self.heteroplasmy.iter().any(|h| !in_range(h.allele_idx)) {
            return Err(CoreError::Codec(
                "heteroplasmy references unknown allele".to_owned(),
            ));
        }
        self.validate_own_calls(allele_count)?;
        if let Some(max) = self.site_qc_fail.maximum()
            && max > u32::from(u16::MAX)
        {
            return Err(CoreError::Codec("site QC offset beyond window".to_owned()));
        }
        if let Some(p) = self
            .ploidy
            .iter()
            .chain(&self.star_ploidy)
            .find(|p| p.end_0based_excl <= p.start_0based)
        {
            return Err(CoreError::InvalidInterval {
                start: p.start_0based,
                end: p.end_0based_excl,
            });
        }
        Ok(())
    }
}
