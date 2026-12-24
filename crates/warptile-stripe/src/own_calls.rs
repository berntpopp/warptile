//! Subjects whose genotype on an allele's own record is less complete than the call at its position.
//!
//! Callability, `*` and ploidy are stored per position. Several records of one file can describe one
//! position, and a subject may be called on one of them but not, or on fewer copies, on another. The
//! record of an allele decides for that allele, so a section lists the subjects for which it differs
//! from the position. It is empty unless such records disagree.

use croaring::Bitmap;
use warptile_core::CoreError;

use crate::bitset::StripeBitset;
use crate::cascade::ModalityCallabilityInputs;
use crate::section::{ModalitySection, SparseSectionScratch};

/// Less complete calls of one allele.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OwnCalls {
    /// Super-Tile allele directory index.
    pub allele_idx: u32,
    /// Subjects without a call on the allele's record.
    pub missing: Bitmap,
    /// Subjects with one called copy on the allele's record.
    pub single: Bitmap,
}

impl OwnCalls {
    /// `true` when nobody is listed.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.missing.is_empty() && self.single.is_empty()
    }

    /// Forgets `shredded` and adds the subjects that were listed to `touched`.
    pub(crate) fn scrub_subjects(&mut self, shredded: &Bitmap, touched: &mut Bitmap) {
        for set in [&mut self.missing, &mut self.single] {
            touched.or_inplace(&set.and(shredded));
            set.andnot_inplace(shredded);
        }
    }

    /// Applies the calls to the evidence at the position.
    pub(crate) fn apply_sparse(&self, out: &mut SparseSectionScratch) -> Result<(), CoreError> {
        let present = [
            &mut out.scope_mask,
            &mut out.ref_pass_mask,
            &mut out.called,
            &mut out.het,
            &mut out.hom,
            &mut out.star_het,
            &mut out.star_hom,
            &mut out.inferred_het,
            &mut out.inferred_hom,
        ];
        for mask in present.into_iter().flatten() {
            mask.clear_from_roaring(&self.missing)?;
        }
        if self.single.is_empty() {
            return Ok(());
        }
        let single = StripeBitset::from_roaring(&self.single)?;
        // The single copy of a carrier is the allele itself.
        for carriers in [&out.het, &out.hom].into_iter().flatten() {
            let stars = [
                &mut out.star_het,
                &mut out.star_hom,
                &mut out.inferred_het,
                &mut out.inferred_hom,
            ];
            let both = single.and(carriers);
            for mask in stars.into_iter().flatten() {
                mask.andnot_inplace(&both);
            }
        }
        for mask in [&mut out.ploidy_zero, &mut out.ploidy_diploid]
            .into_iter()
            .flatten()
        {
            mask.clear_from_roaring(&self.single)?;
        }
        out.has_ploidy_exc = true;
        out.ploidy_haploid
            .get_or_insert_with(|| Box::new(StripeBitset::new()))
            .or_from_roaring(&self.single)
    }

    /// Same as [`Self::apply_sparse`].
    pub(crate) fn apply(&self, out: &mut ModalityCallabilityInputs) -> Result<(), CoreError> {
        for mask in [
            &mut out.assay_scope_mask,
            &mut out.sample_ref_pass_mask,
            &mut out.het_carriers,
            &mut out.hom_alt_carriers,
            &mut out.star_het,
            &mut out.star_hom,
        ] {
            mask.clear_from_roaring(&self.missing)?;
        }
        let stars = [&mut out.inferred_star_het, &mut out.inferred_star_hom];
        for mask in stars.into_iter().flatten() {
            mask.clear_from_roaring(&self.missing)?;
        }
        // The single copy of a carrier is the allele itself.
        let mut both = out.het_carriers.or(&out.hom_alt_carriers);
        both.and_inplace(&StripeBitset::from_roaring(&self.single)?);
        out.star_het.andnot_inplace(&both);
        out.star_hom.andnot_inplace(&both);
        for mask in [&mut out.inferred_star_het, &mut out.inferred_star_hom]
            .into_iter()
            .flatten()
        {
            mask.andnot_inplace(&both);
        }
        out.ploidy_zero.clear_from_roaring(&self.single)?;
        out.ploidy_diploid.clear_from_roaring(&self.single)?;
        out.ploidy_haploid.or_from_roaring(&self.single)
    }
}

impl ModalitySection {
    /// The less complete calls of allele `allele_idx`, if there are any.
    #[must_use]
    pub fn own_calls_of(&self, allele_idx: u32) -> Option<&OwnCalls> {
        let at = self
            .own_calls
            .binary_search_by_key(&allele_idx, |o| o.allele_idx);
        self.own_calls.get(at.ok()?)
    }

    pub(crate) fn validate_own_calls(&self, allele_count: usize) -> Result<(), CoreError> {
        let known = |idx: u32| usize::try_from(idx).is_ok_and(|i| i < allele_count);
        let ascending = |pair: &[OwnCalls]| matches!(pair, [a, b] if a.allele_idx < b.allele_idx);
        let valid = self.own_calls.windows(2).all(ascending)
            && self
                .own_calls
                .iter()
                .all(|o| known(o.allele_idx) && !o.missing.intersect(&o.single));
        if valid {
            Ok(())
        } else {
            Err(CoreError::Codec("invalid own-record calls".to_owned()))
        }
    }
}
