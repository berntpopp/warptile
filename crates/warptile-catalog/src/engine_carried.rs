//! The alleles that one subject calls, read from the tiles and the `MemWAL`, so that an erasure
//! finds them in stores with and without capsules alike.

use std::collections::BTreeSet;

use rayon::prelude::*;
use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, LocalSubjectId, SubjectStripeId, WindowId,
};
use warptile_stripe::SuperTile;

use crate::engine::WarptileEngine;
use crate::facts::{CallFact, Fact};
use crate::query::QueryContext;
use crate::query_stripe::load_live_facts;

/// Whether a call says that its subject has the allele: as a genotype, a somatic observation, or a
/// mitochondrial fraction.
pub(crate) const fn is_carrier_call(call: &CallFact) -> bool {
    call.dosage > 0 || call.somatic || call.heteroplasmy.is_some()
}

impl WarptileEngine {
    /// Alleles that `subject` carries in any callset.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn alleles_carried_by(
        &self,
        subject: GlobalSubjectId,
    ) -> Result<BTreeSet<AlleleUid>, CoreError> {
        let stripe = subject.stripe_id()?;
        let ctx = self.query_context();
        let mut windows = ctx.wal.windows_of_stripe(stripe);
        windows.extend(ctx.partitions.compacted_windows_of_stripe(stripe));
        let windows: Vec<WindowId> = windows.into_iter().collect();
        let found: Vec<Vec<AlleleUid>> = windows
            .par_iter()
            .map(|&window| {
                self.leaving_tile_cache(window, || carried_in_window(ctx, window, stripe, subject))
            })
            .collect::<Result<_, _>>()?;
        Ok(found.into_iter().flatten().collect())
    }
}

fn carried_in_window(
    ctx: QueryContext<'_>,
    window: WindowId,
    stripe: SubjectStripeId,
    subject: GlobalSubjectId,
) -> Result<Vec<AlleleUid>, CoreError> {
    match ctx.partitions.tile_stripe_ref(window, stripe) {
        Some(sref) if !ctx.wal.has_entries(window, stripe) => {
            let cached = ctx.tile_cache.get_or_load_tile(sref)?;
            let tile = SuperTile::decode_wire(cached.view.as_bytes())?;
            let mut carried = carried_in_tile(&tile, stripe, subject.local_id());
            if let Some(aux) = cached.aux.as_deref() {
                let calls = aux.extra_somatic.iter().chain(&aux.zero_dosage_calls);
                carried.extend(
                    calls
                        .filter(|c| c.subject == subject && is_carrier_call(c))
                        .map(|c| c.allele_uid),
                );
            }
            Ok(carried)
        }
        _ => Ok(load_live_facts(ctx, window, stripe)?
            .into_iter()
            .filter_map(|fact| match fact {
                Fact::Call(c) if c.subject == subject && is_carrier_call(&c) => Some(c.allele_uid),
                _ => None,
            })
            .collect()),
    }
}

fn carried_in_tile(
    tile: &SuperTile,
    stripe: SubjectStripeId,
    local: LocalSubjectId,
) -> Vec<AlleleUid> {
    let raw = u32::from(local.0);
    let mut indices = Vec::new();
    for section in tile.sections().filter(|s| s.stripe == stripe) {
        let sites = section.sites.iter();
        indices.extend(
            sites
                .filter(|s| s.carriers().contains(raw))
                .map(warptile_stripe::SitePlane::allele_idx),
        );
        let fractions = section.heteroplasmy.iter().filter(|h| h.local == local);
        indices.extend(fractions.map(|h| h.allele_idx));
    }
    for plane in tile.somatic().iter().filter(|p| p.stripe() == stripe) {
        if plane.entries().iter().any(|&(l, _)| l == local) {
            indices.push(plane.allele_idx());
        }
    }
    let alleles = tile.alleles();
    let uid = |index: u32| Some(alleles.get(usize::try_from(index).ok()?)?.uid);
    indices.into_iter().filter_map(uid).collect()
}
