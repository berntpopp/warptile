//! Direct in-place `.wtl` subject scrubber for GDPR / consent-withdrawal erasure without
//! `Fact` re-extraction or `BTreeMap` explosion.
//!
//! Mutates [`SuperTile`] sections, complement-polarity `BSI` callability planes, spanning-deletion
//! planes, site planes (preserving rank-aligned `GQ` bins), ploidy overrides, sub-threshold
//! witnesses, heteroplasmy entries, and somatic planes in place, then compacts orphaned alleles
//! and rebuilds the `SoA` allele directory.

use std::collections::{BTreeMap, HashMap};

use croaring::Bitmap;
use warptile_core::{AlleleUid, CoreError, SubjectStripeId};

use crate::section::ModalitySection;
use crate::supertile::{AlleleSoaIndex, SuperTile, TileAllele};
use crate::wirefmt::len_u32;

/// Summary returned by [`SuperTile::scrub_subjects`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ScrubReport {
    /// Total distinct `(stripe, local_subject)` instances removed from this Super-Tile.
    pub scrubbed_subjects: u64,
    /// `AlleleUid`s whose carriers dropped to zero across all sections and were pruned.
    pub pruned_alleles: Vec<AlleleUid>,
    /// Number of alleles remaining in the compacted directory.
    pub remaining_alleles: u32,
}

fn scrub_section(section: &mut ModalitySection, shredded: &Bitmap, touched: &mut Bitmap) {
    let active_hit = section.callability.active().and(shredded);
    if !active_hit.is_empty() {
        touched.or_inplace(&active_hit);
    }
    section.callability.scrub_subjects(shredded);

    for t in &mut section.targeted {
        let hit = t.resolved.and(shredded);
        if !hit.is_empty() {
            touched.or_inplace(&hit);
            t.resolved.andnot_inplace(shredded);
        }
    }
    section.targeted.retain(|t| !t.resolved.is_empty());

    for site in &mut section.sites {
        let hit = site.carriers().and(shredded);
        if !hit.is_empty() {
            touched.or_inplace(&hit);
            site.scrub_subjects(shredded);
        }
    }

    section.spanning_deletions.scrub_subjects(shredded);

    for star in &mut section.stars {
        let het_hit = star.star_het.and(shredded);
        let hom_hit = star.star_hom.and(shredded);
        if !het_hit.is_empty() {
            touched.or_inplace(&het_hit);
            star.star_het.andnot_inplace(shredded);
        }
        if !hom_hit.is_empty() {
            touched.or_inplace(&hom_hit);
            star.star_hom.andnot_inplace(shredded);
        }
    }
    section
        .stars
        .retain(|s| !s.star_het.is_empty() || !s.star_hom.is_empty());

    section.ploidy.retain(|p| {
        let id = u32::from(p.local.0);
        if shredded.contains(id) {
            touched.add(id);
            false
        } else {
            true
        }
    });

    section.witnesses.retain(|w| {
        let id = u32::from(w.local.0);
        if shredded.contains(id) {
            touched.add(id);
            false
        } else {
            true
        }
    });

    section.heteroplasmy.retain(|h| {
        let id = u32::from(h.local.0);
        if shredded.contains(id) {
            touched.add(id);
            false
        } else {
            true
        }
    });
}

fn compact_alleles(tile: &mut SuperTile) -> Result<(Vec<AlleleUid>, u32), CoreError> {
    let mut alive = vec![false; tile.alleles.len()];
    for section in tile.sections.values() {
        for site in &section.sites {
            if site.k_stripe() > 0
                && let Ok(idx) = usize::try_from(site.allele_idx())
                && let Some(flag) = alive.get_mut(idx)
            {
                *flag = true;
            }
        }
    }
    for som in &tile.somatic {
        if !som.entries().is_empty()
            && let Ok(idx) = usize::try_from(som.allele_idx())
            && let Some(flag) = alive.get_mut(idx)
        {
            *flag = true;
        }
    }

    let mut remap: Vec<Option<u32>> = Vec::with_capacity(tile.alleles.len());
    let mut new_alleles: Vec<TileAllele> = Vec::with_capacity(tile.alleles.len());
    let mut new_uid_to_idx: HashMap<AlleleUid, u32> = HashMap::with_capacity(tile.alleles.len());
    let mut pruned_alleles: Vec<AlleleUid> = Vec::new();

    for (old_idx, &allele) in tile.alleles.iter().enumerate() {
        if alive.get(old_idx).copied().unwrap_or(false) {
            let new_idx = len_u32(new_alleles.len(), "compacted allele index")?;
            remap.push(Some(new_idx));
            new_alleles.push(allele);
            new_uid_to_idx.insert(allele.uid, new_idx);
        } else {
            remap.push(None);
            pruned_alleles.push(allele.uid);
        }
    }

    let lookup_new = |old_idx: u32| -> Option<u32> {
        usize::try_from(old_idx)
            .ok()
            .and_then(|i| remap.get(i).copied().flatten())
    };

    for section in tile.sections.values_mut() {
        section.sites.retain_mut(|site| {
            if site.k_stripe() == 0 {
                return false;
            }
            if let Some(new_idx) = lookup_new(site.allele_idx()) {
                site.set_allele_idx(new_idx);
                true
            } else {
                false
            }
        });
        section.heteroplasmy.retain_mut(|h| {
            if let Some(new_idx) = lookup_new(h.allele_idx) {
                h.allele_idx = new_idx;
                true
            } else {
                false
            }
        });
    }

    tile.somatic.retain_mut(|som| {
        if som.entries().is_empty() {
            return false;
        }
        if let Some(new_idx) = lookup_new(som.allele_idx()) {
            som.set_allele_idx(new_idx);
            true
        } else {
            false
        }
    });

    tile.alleles = new_alleles;
    tile.uid_to_idx = new_uid_to_idx;
    tile.soa = AlleleSoaIndex::build(&tile.alleles);

    let remaining_alleles = len_u32(tile.alleles.len(), "remaining alleles")?;
    Ok((pruned_alleles, remaining_alleles))
}

impl SuperTile {
    /// Scrubs all stripe-local subjects in `shredded` from every germline section and somatic
    /// plane in place, then prunes orphaned alleles with zero surviving carriers and rebuilds
    /// the allele directory and `SoA` index.
    ///
    /// Position-keyed metadata (`site_qc_fail`, `scope`, `boundary`) is preserved intact.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if remaining allele counts overflow `u32`.
    pub fn scrub_subjects(&mut self, shredded: &Bitmap) -> Result<ScrubReport, CoreError> {
        if shredded.is_empty() {
            return Ok(ScrubReport {
                scrubbed_subjects: 0,
                pruned_alleles: Vec::new(),
                remaining_alleles: len_u32(self.alleles.len(), "remaining alleles")?,
            });
        }

        let mut touched_by_stripe: BTreeMap<SubjectStripeId, Bitmap> = BTreeMap::new();
        for section in self.sections.values_mut() {
            let touched = touched_by_stripe.entry(section.stripe).or_default();
            scrub_section(section, shredded, touched);
        }
        for som in &mut self.somatic {
            let touched = touched_by_stripe.entry(som.stripe()).or_default();
            for &(local, _) in som.entries() {
                let id = u32::from(local.0);
                if shredded.contains(id) {
                    touched.add(id);
                }
            }
            som.scrub_subjects(shredded);
        }

        let (pruned_alleles, remaining_alleles) = compact_alleles(self)?;
        let scrubbed_subjects: u64 = touched_by_stripe.values().map(Bitmap::cardinality).sum();
        Ok(ScrubReport {
            scrubbed_subjects,
            pruned_alleles,
            remaining_alleles,
        })
    }
}
