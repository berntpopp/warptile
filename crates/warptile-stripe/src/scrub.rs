//! Direct in-place `.wtl` subject scrubber for GDPR / consent-withdrawal erasure without
//! `Fact` re-extraction or `BTreeMap` explosion.
//!
//! Mutates [`SuperTile`] sections, complement-polarity `BSI` callability planes, spanning-deletion
//! planes, site planes (preserving rank-aligned `GQ` bins), ploidy overrides, sub-threshold
//! witnesses, heteroplasmy entries, and somatic planes in place, then compacts orphaned alleles
//! and rebuilds the `SoA` allele directory.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    AlleleUid, AlleleUidBuildHasher, AlleleUidHashMap, CoreError, ModalitySlot, SubjectStripeId,
};

use crate::boundary::{BoundaryIndex, BoundarySurrogate};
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

fn scrub_section(
    section: &mut ModalitySection,
    shredded: &Bitmap,
    touched: &mut Bitmap,
) -> Result<(), CoreError> {
    section.phase.scrub_subjects(shredded, &section.sites)?;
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

    for ploidy in [&mut section.ploidy, &mut section.star_ploidy] {
        ploidy.retain(|p| {
            let id = u32::from(p.local.0);
            if shredded.contains(id) {
                touched.add(id);
                false
            } else {
                true
            }
        });
    }

    for own in &mut section.own_calls {
        own.scrub_subjects(shredded, touched);
    }
    section.own_calls.retain(|o| !o.is_empty());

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
    Ok(())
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
        // Heteroplasmy may name an allele that has no site plane in this tile.
        // So may the calls of others on the records of an allele, also after its last carrier went:
        // without them, the calls at the position would count for the allele.
        let own = section.own_calls.iter().map(|o| o.allele_idx);
        let named = section.heteroplasmy.iter().map(|h| h.allele_idx);
        for allele_idx in named.chain(own) {
            if let Ok(idx) = usize::try_from(allele_idx)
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
    let mut new_uid_to_idx: AlleleUidHashMap<u32> =
        AlleleUidHashMap::with_capacity_and_hasher(tile.alleles.len(), AlleleUidBuildHasher);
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
        section.phase.remap_alleles(lookup_new);
        section
            .own_calls
            .retain_mut(|own| match lookup_new(own.allele_idx) {
                Some(new_idx) => {
                    own.allele_idx = new_idx;
                    true
                }
                None => false,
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
    /// Removes the calls on the records of `alleles` ([`crate::OwnCalls`]), and the alleles that
    /// nothing else names.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if allele counts overflow `u32`.
    pub fn forget_own_calls(&mut self, alleles: &BTreeSet<AlleleUid>) -> Result<(), CoreError> {
        let directory = &self.alleles;
        let is_forgotten = |idx: u32| {
            let allele = usize::try_from(idx).ok().and_then(|i| directory.get(i));
            allele.is_some_and(|a| alleles.contains(&a.uid))
        };
        for section in self.sections.values_mut() {
            section.own_calls.retain(|o| !is_forgotten(o.allele_idx));
        }
        compact_alleles(self)?;
        Ok(())
    }
}

/// Returns `true` if a subject still carries a `*` across the part of `surrogate` that lies in
/// `window`.
fn has_star_across(tile: &SuperTile, surrogate: &BoundarySurrogate) -> bool {
    let window = tile.boundary.window();
    let start = u64::from(surrogate.start_0based)
        .saturating_add(1)
        .max(window.start_pos_0based());
    let last = u64::from(surrogate.end_0based_excl)
        .min(window.end_pos_0based())
        .saturating_sub(1);
    let offset = |pos: u64| u16::try_from(pos.saturating_sub(window.start_pos_0based())).ok();
    let (Some(first), Some(last)) = (offset(start.min(last)), offset(last)) else {
        return false;
    };
    tile.sections.values().any(|section| {
        let carriers = |off| {
            let (het, hom) = section.spanning_deletions.star_at(off);
            het.or(&hom)
        };
        carriers(first).intersect(&carriers(last))
    })
}

impl SuperTile {
    /// Drops the germline sections in which nobody is left.
    pub fn drop_empty_sections(&mut self) {
        let is_used = |s: &ModalitySection| !s.callability.active().is_empty();
        self.sections
            .retain(|_, s| is_used(s) || !s.site_qc_fail.is_empty());
    }

    /// Gives every site that became rare the quality bins that it did not need before. `gq` returns
    /// the quality of a carrier.
    pub fn fill_rare_gq(&mut self, gq: impl Fn(ModalitySlot, &AlleleUid, u16) -> u8) {
        for section in self.sections.values_mut() {
            for site in &mut section.sites {
                let allele = usize::try_from(site.allele_idx()).ok();
                let Some(allele) = allele.and_then(|i| self.alleles.get(i)) else {
                    continue;
                };
                site.fill_rare_gq(|local| gq(section.modality, &allele.uid, local));
            }
        }
    }

    /// Keeps only the boundary surrogates for which `keep` returns `true`.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if a kept surrogate is invalid.
    pub fn retain_boundary<F>(&mut self, mut keep: F) -> Result<(), CoreError>
    where
        F: FnMut(&BoundarySurrogate) -> bool,
    {
        let kept: Vec<BoundarySurrogate> = self
            .boundary
            .surrogates()
            .iter()
            .filter(|s| keep(s))
            .copied()
            .collect();
        if kept.len() < self.boundary.len() {
            self.boundary = BoundaryIndex::build(self.boundary.window(), kept)?;
        }
        Ok(())
    }

    /// Scrubs all stripe-local subjects in `shredded` from every germline section and somatic
    /// plane in place, then prunes orphaned alleles with zero surviving carriers and rebuilds
    /// the allele directory and `SoA` index.
    ///
    /// Boundary surrogates stay only for alleles that still have a carrier here or whose deletion
    /// a remaining subject still spans; `site_qc_fail` and `scope` are preserved intact.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if remaining allele counts overflow `u32`, or the
    /// errors of [`Self::retain_boundary`].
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
            scrub_section(section, shredded, touched)?;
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
        let supported: HashSet<AlleleUid> = self
            .boundary
            .surrogates()
            .iter()
            .filter(|s| {
                self.uid_to_idx.contains_key(&s.allele_uid)
                    || (s.is_spanning_del && has_star_across(self, s))
            })
            .map(|s| s.allele_uid)
            .collect();
        self.retain_boundary(|s| supported.contains(&s.allele_uid))?;
        let scrubbed_subjects: u64 = touched_by_stripe.values().map(Bitmap::cardinality).sum();
        Ok(ScrubReport {
            scrubbed_subjects,
            pruned_alleles,
            remaining_alleles,
        })
    }
}
