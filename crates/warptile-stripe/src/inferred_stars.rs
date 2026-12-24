//! Precedence of explicit genotypes over inferred spanning-deletion (`*`) alleles.
//!
//! A `*` that only follows from an upstream deletion applies to a subject only when no modality
//! holds an explicit genotype of that subject at the locus: a called reference or `ALT` genotype,
//! or an explicit `*`, whatever its quality.

use std::borrow::Cow;

use warptile_core::ModalitySlot;

use crate::bitset::StripeBitset;
use crate::cascade::ModalityCallabilityInputs;
use crate::cascade_kernel::BorrowedModalityInputs;
use crate::section::SparseSectionScratch;

/// Adds the subjects of `mask` that pass every gate to `out`.
fn or_gated(out: &mut StripeBitset, mask: &StripeBitset, gates: [Option<&StripeBitset>; 3]) {
    let mut allowed = mask.clone();
    for gate in gates.into_iter().flatten() {
        allowed.and_inplace(gate);
    }
    out.or_inplace(&allowed);
}

/// Moves the inferred stars that remain valid into the star masks of each section, and returns the
/// cascade inputs of all sections.
pub(crate) fn settle_and_borrow(
    sections: &mut [SparseSectionScratch],
) -> ([BorrowedModalityInputs<'_>; 8], usize) {
    let any_inferred = sections
        .iter()
        .any(|s| s.inferred_het.is_some() || s.inferred_hom.is_some());
    if any_inferred {
        let mut explicit = Box::new(StripeBitset::new());
        for s in sections.iter() {
            let gates = [s.scope_mask.as_deref(), s.targeted_res.as_deref(), None];
            let masks = [&s.called, &s.het, &s.hom, &s.star_het, &s.star_hom];
            for mask in masks.into_iter().flatten() {
                or_gated(&mut explicit, mask, gates);
            }
        }
        for s in sections.iter_mut() {
            for (star, inferred) in [
                (&mut s.star_het, s.inferred_het.take()),
                (&mut s.star_hom, s.inferred_hom.take()),
            ] {
                if let Some(mut inferred) = inferred {
                    inferred.andnot_inplace(&explicit);
                    star.get_or_insert_with(|| Box::new(StripeBitset::new()))
                        .or_inplace(&inferred);
                }
            }
        }
    }
    let mut borrowed = [BorrowedModalityInputs::empty(ModalitySlot::HiFiWgs); 8];
    let mut len = 0_usize;
    for (dst, input) in borrowed.iter_mut().zip(
        sections
            .iter()
            .filter_map(SparseSectionScratch::as_borrowed),
    ) {
        *dst = input;
        len += 1;
    }
    (borrowed, len)
}

/// Same as [`settle_and_borrow`] for owned inputs; borrows them when nothing is inferred.
pub(crate) fn settle_owned(
    inputs: &[ModalityCallabilityInputs],
) -> Cow<'_, [ModalityCallabilityInputs]> {
    if inputs
        .iter()
        .all(|i| i.inferred_star_het.is_none() && i.inferred_star_hom.is_none())
    {
        return Cow::Borrowed(inputs);
    }
    let mut explicit = Box::new(StripeBitset::new());
    let usable = inputs.iter().filter(|i| {
        i.tech_mappability_and_site_pass
            && (!i.modality.is_targeted() || i.is_targeted_resolution_pass.is_some())
    });
    for i in usable {
        let gates = [
            Some(&i.assay_scope_mask),
            i.is_targeted_resolution_pass.as_ref(),
            i.locus_pass_mask.as_ref(),
        ];
        let masks = [
            i.called_mask.as_deref(),
            Some(&i.sample_ref_pass_mask),
            Some(&i.het_carriers),
            Some(&i.hom_alt_carriers),
            Some(&i.star_het),
            Some(&i.star_hom),
        ];
        for mask in masks.into_iter().flatten() {
            or_gated(&mut explicit, mask, gates);
        }
    }
    let mut owned = inputs.to_vec();
    for i in &mut owned {
        for (star, inferred) in [
            (&mut i.star_het, i.inferred_star_het.take()),
            (&mut i.star_hom, i.inferred_star_hom.take()),
        ] {
            if let Some(mut inferred) = inferred {
                inferred.andnot_inplace(&explicit);
                star.or_inplace(&inferred);
            }
        }
    }
    Cow::Owned(owned)
}
