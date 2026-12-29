//! The alleles that one subject calls, read from the tiles and the `MemWAL`, so that an erasure
//! finds them in stores with and without capsules alike.

use std::collections::{BTreeSet, HashSet};

use rayon::prelude::*;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, LocalSubjectId, SubjectStripeId, WindowId,
};
use warptile_stripe::SuperTile;

use crate::engine::WarptileEngine;
use crate::facts::{CallFact, Fact};
use crate::query::QueryContext;
use crate::query_overlay::wal_subjects;
use crate::subject_facts::load_live_facts_of;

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
        let found = self.scan_windows_of(subject, carried_in_window)?;
        Ok(found.into_iter().flatten().collect())
    }

    /// Alleles that `subject` carries and no other live callset does.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn alleles_carried_only_by(
        &self,
        subject: GlobalSubjectId,
    ) -> Result<BTreeSet<AlleleUid>, CoreError> {
        let found = self.scan_windows_of(subject, unshared_in_window)?;
        let mut only = BTreeSet::new();
        let mut undecided = Vec::new();
        for unshared in found {
            only.extend(unshared.settled);
            undecided.extend(unshared.undecided);
        }
        let live = self.alleles_with_live_calls(&undecided, Some(subject))?;
        only.extend(undecided.into_iter().filter(|uid| !live.contains(uid)));
        Ok(only)
    }

    /// Alleles with a carrier that `listed` does not have for their window. Reads every tile once.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors, and those of `listed`.
    pub fn unlisted_alleles(
        &self,
        listed: impl Fn(WindowId) -> Result<Vec<AlleleUid>, CoreError> + Sync,
    ) -> Result<HashSet<AlleleUid>, CoreError> {
        let ctx = self.query_context();
        ctx.ensure_hydrated()?;
        let mut windows: BTreeSet<WindowId> = BTreeSet::new();
        for stripe in self.wal.active_stripes() {
            windows.extend(ctx.wal.windows_of_stripe(stripe));
        }
        windows.extend(ctx.partitions.super_tiles.keys().map(|id| id.window));
        let windows: Vec<WindowId> = windows.into_iter().collect();
        let unlisted = |window: &WindowId| {
            let mut stored: HashSet<AlleleUid> = HashSet::new();
            for tile in ctx.partitions.tiles_of_window(*window) {
                let view = &ctx.tile_cache.get_or_load_tile(tile)?.view;
                let alleles = view.alleles_in_range(0, u32::MAX)?;
                stored.extend(alleles.into_iter().map(|(_, allele)| allele.uid));
            }
            for stripe in ctx.wal.stripes_in_window(*window) {
                for entry in ctx.wal.entries(*window, stripe) {
                    if let Some((_, Fact::Call(call), _)) = Fact::from_record(&entry.record) {
                        stored.insert(call.allele_uid);
                    }
                }
            }
            for uid in listed(*window)? {
                stored.remove(&uid);
            }
            Ok::<_, CoreError>(stored)
        };
        let candidates: Vec<HashSet<AlleleUid>> = windows
            .par_iter()
            .map(|window| self.leaving_tile_cache(*window, || unlisted(window)))
            .collect::<Result<_, _>>()?;
        let candidates: Vec<AlleleUid> = candidates.into_iter().flatten().collect();
        self.alleles_with_live_calls(&candidates, None)
    }

    fn scan_windows_of<T: Send>(
        &self,
        subject: GlobalSubjectId,
        scan: impl Fn(
            QueryContext<'_>,
            WindowId,
            SubjectStripeId,
            GlobalSubjectId,
        ) -> Result<T, CoreError>
        + Sync,
    ) -> Result<Vec<T>, CoreError> {
        let stripe = subject.stripe_id()?;
        let ctx = self.query_context();
        ctx.ensure_hydrated()?;
        let mut windows = ctx.wal.windows_of_stripe(stripe);
        windows.extend(ctx.partitions.compacted_windows_of_stripe(stripe));
        let windows: Vec<WindowId> = windows.into_iter().collect();
        windows
            .par_iter()
            .map(|&window| self.leaving_tile_cache(window, || scan(ctx, window, stripe, subject)))
            .collect()
    }
}

/// Alleles of one window for which the subject's own tile shows no other carrier.
#[derive(Default)]
struct Unshared {
    /// Nobody else has a live call of these.
    settled: Vec<AlleleUid>,
    /// Somebody may have one in another stripe or in the log.
    undecided: Vec<AlleleUid>,
}

fn unshared_in_window(
    ctx: QueryContext<'_>,
    window: WindowId,
    stripe: SubjectStripeId,
    subject: GlobalSubjectId,
) -> Result<Unshared, CoreError> {
    let changed = wal_subjects(window, ctx.wal.entries(window, stripe));
    let local = u32::from(subject.local_id().0);
    if let Some(sref) = ctx.partitions.tile_stripe_ref(window, stripe)
        && ctx.stripes_in_window(window).len() == 1
        && !changed.contains(local)
        && let Some(vector) = ctx.vectors.get(&stripe)
    {
        let cached = ctx.tile_cache.get_or_load_tile(sref)?;
        let tile = cached.view.decode_without_phase()?;
        if cached.aux.is_none() && tile.somatic().is_empty() {
            let mut shared = HashSet::new();
            for section in tile.sections() {
                let mut others = vector.effective_active(section.modality);
                others.remove(local);
                others.andnot_inplace(&changed);
                let sites = section.sites.iter();
                shared.extend(
                    sites
                        .filter(|s| s.carriers().intersect(&others))
                        .map(warptile_stripe::SitePlane::allele_idx),
                );
                let fractions = section.heteroplasmy.iter();
                shared.extend(
                    fractions
                        .filter(|h| others.contains(u32::from(h.local.0)))
                        .map(|h| h.allele_idx),
                );
            }
            // What people with uncompacted data have now, the log and the tile tell only together.
            let mut in_doubt = HashSet::new();
            if !changed.is_empty() {
                for section in tile.sections() {
                    let sites = section.sites.iter();
                    let sites = sites.filter(|s| s.carriers().intersect(&changed));
                    in_doubt.extend(sites.map(warptile_stripe::SitePlane::allele_idx));
                    let fractions = section.heteroplasmy.iter();
                    let fractions = fractions.filter(|h| changed.contains(u32::from(h.local.0)));
                    in_doubt.extend(fractions.map(|h| h.allele_idx));
                }
                for entry in ctx.wal.entries(window, stripe) {
                    if let Some((_, Fact::Call(call), _)) = Fact::from_record(&entry.record) {
                        in_doubt.extend(cached.view.allele_index(&call.allele_uid));
                    }
                }
            }
            let mut indices = carried_indices(&tile, stripe, subject.local_id());
            indices.retain(|index| !shared.contains(index));
            let (undecided, settled) = indices.iter().partition(|index| in_doubt.contains(index));
            return Ok(Unshared {
                settled: alleles_at(&tile, settled),
                undecided: alleles_at(&tile, undecided),
            });
        }
    }
    Ok(Unshared {
        undecided: carried_in_window(ctx, window, stripe, subject)?,
        ..Unshared::default()
    })
}

fn carried_in_window(
    ctx: QueryContext<'_>,
    window: WindowId,
    stripe: SubjectStripeId,
    subject: GlobalSubjectId,
) -> Result<Vec<AlleleUid>, CoreError> {
    let only = Bitmap::of(&[u32::from(subject.local_id().0)]);
    let changed = wal_subjects(window, ctx.wal.entries(window, stripe));
    match ctx.partitions.tile_stripe_ref(window, stripe) {
        // The tile is right about everybody without a change in the log.
        Some(sref) if !changed.intersect(&only) => {
            let cached = ctx.tile_cache.get_or_load_tile(sref)?;
            let tile = cached.view.decode_without_phase()?;
            let mut carried = alleles_at(&tile, carried_indices(&tile, stripe, subject.local_id()));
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
        _ => Ok(load_live_facts_of(ctx, window, stripe, &only)?
            .into_iter()
            .filter_map(|fact| match fact {
                Fact::Call(c) if c.subject == subject && is_carrier_call(&c) => Some(c.allele_uid),
                _ => None,
            })
            .collect()),
    }
}

fn carried_indices(tile: &SuperTile, stripe: SubjectStripeId, local: LocalSubjectId) -> Vec<u32> {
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
    indices
}

fn alleles_at(tile: &SuperTile, indices: Vec<u32>) -> Vec<AlleleUid> {
    let alleles = tile.alleles();
    let uid = |index: u32| Some(alleles.get(usize::try_from(index).ok()?)?.uid);
    indices.into_iter().filter_map(uid).collect()
}
