//! Facts of a few subjects. Changes to one callset concern one subject, so nothing is built for the
//! others that share its tiles.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use rayon::prelude::*;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, ModalitySlot, SubjectStripeId, WindowId,
};

use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::engine_carried::is_carrier_call;
use crate::facts::{
    Fact, SlotKind, WindowFact, fold_counts, fold_facts, is_explicit_star, is_fact_live,
};
use crate::facts_runs::exact_slot_facts;
use crate::query::{QueryContext, collect_cold_somatic};
use crate::query_overlay::wal_subjects;
use crate::query_stripe::load_live_facts;
use crate::tile_cache::CachedSuperTile;
use crate::tile_codec::extract_subject_facts;

/// Facts of `subjects` in a tile. Without `phase` they do not tell the order of alleles.
fn tile_facts(
    cached: &CachedSuperTile,
    stripe: SubjectStripeId,
    subjects: &Bitmap,
    phase: bool,
) -> Result<Vec<Fact>, CoreError> {
    let mut sections = Vec::new();
    for entry in cached.view.section_directory()? {
        if entry.stripe != stripe {
            continue;
        }
        let section = if phase {
            cached
                .view
                .decode_section_with_phase(stripe, entry.modality)?
        } else {
            cached.view.decode_section(stripe, entry.modality)?
        };
        sections.extend(section);
    }
    let aux = cached.aux.as_deref();
    extract_subject_facts(stripe, &cached.view, aux, &sections, Some(subjects), phase)
}

/// Live facts of `subjects` in `(window, stripe)` as [`load_live_facts`] gives them, but without the
/// order of alleles.
///
/// # Errors
/// Returns `.wtl` storage or decoding errors.
pub fn load_live_facts_of(
    ctx: QueryContext<'_>,
    window: WindowId,
    stripe: SubjectStripeId,
    subjects: &Bitmap,
) -> Result<Vec<Fact>, CoreError> {
    let base = match ctx.partitions.tile_stripe_ref(window, stripe) {
        Some(sref) => {
            let cached = ctx.tile_cache.get_or_load_tile(sref)?;
            tile_facts(&cached, stripe, subjects, false)?
        }
        None => Vec::new(),
    };
    let mut facts = fold_facts(base, window, ctx.wal.entries(window, stripe), false);
    let vector = ctx.vectors.get(&stripe);
    facts.retain(|f| {
        !matches!(f, Fact::Cover(_))
            && subjects.contains(u32::from(f.subject().local_id().0))
            && is_fact_live(f, vector)
    });
    Ok(facts)
}

/// Those of `uids` that a live callset other than of `exclude` carries.
pub(crate) fn live_in_window(
    ctx: QueryContext<'_>,
    window: WindowId,
    uids: &HashSet<AlleleUid>,
    exclude: Option<GlobalSubjectId>,
) -> Result<HashSet<AlleleUid>, CoreError> {
    let mut live = HashSet::new();
    for stripe in ctx.stripes_in_window(window) {
        if live.len() == uids.len() {
            break;
        }
        let Some(vector) = ctx.vectors.get(&stripe) else {
            continue;
        };
        let changed = wal_subjects(window, ctx.wal.entries(window, stripe));
        let facts = if let Some(sref) = ctx.partitions.tile_stripe_ref(window, stripe) {
            // The tile is right about everybody without a change in the log.
            let mut skip = changed.clone();
            if let Some(subject) = exclude.filter(|s| s.stripe_id().is_ok_and(|x| x == stripe)) {
                skip.add(u32::from(subject.local_id().0));
            }
            let cached = ctx.tile_cache.get_or_load_tile(sref)?;
            live_in_tile(&cached, stripe, vector, &skip, uids, &mut live)?;
            if changed.is_empty() || live.len() == uids.len() {
                continue;
            }
            load_live_facts_of(ctx, window, stripe, &changed)?
        } else {
            load_live_facts(ctx, window, stripe)?
        };
        live.extend(facts.into_iter().filter_map(|fact| match fact {
            Fact::Call(c)
                if is_carrier_call(&c)
                    && Some(c.subject) != exclude
                    && uids.contains(&c.allele_uid) =>
            {
                Some(c.allele_uid)
            }
            _ => None,
        }));
    }
    Ok(live)
}

/// Adds those of `uids` to `live` that a live subject outside `skip` carries in the tile.
fn live_in_tile(
    cached: &CachedSuperTile,
    stripe: SubjectStripeId,
    vector: &StripeMvccVector,
    skip: &Bitmap,
    uids: &HashSet<AlleleUid>,
    live: &mut HashSet<AlleleUid>,
) -> Result<(), CoreError> {
    // An erased allele is no longer in the tile.
    let mut named = uids.iter().map(|uid| cached.view.allele_index(uid));
    if cached.aux.is_none() && named.all(|index| index.is_none()) {
        return Ok(());
    }
    for entry in cached.view.section_directory()? {
        if entry.stripe != stripe {
            continue;
        }
        let mut active = vector.effective_active(entry.modality);
        active.andnot_inplace(skip);
        let Some(section) = cached.view.decode_section(stripe, entry.modality)? else {
            continue;
        };
        let sites = section.sites.iter();
        let carried = sites
            .filter(|site| site.carriers().intersect(&active))
            .map(warptile_stripe::SitePlane::allele_idx);
        let fractions = section.heteroplasmy.iter();
        let fractions = fractions
            .filter(|h| active.contains(u32::from(h.local.0)))
            .map(|h| h.allele_idx);
        for index in carried.chain(fractions) {
            if let Some(allele) = cached.view.allele(index)?
                && uids.contains(&allele.uid)
            {
                live.insert(allele.uid);
            }
        }
    }
    for uid in uids {
        if live.contains(uid) {
            continue;
        }
        let mut hits = Vec::new();
        let aux = cached.aux.as_deref();
        collect_cold_somatic(stripe, *uid, &cached.view, aux, vector, &mut hits)?;
        let skipped = |s: GlobalSubjectId| skip.contains(u32::from(s.local_id().0));
        if hits.iter().any(|h| !skipped(h.subject)) {
            live.insert(*uid);
        }
    }
    Ok(())
}

/// Those of `positions` at which a live callset calls `*` explicitly.
pub(crate) fn live_stars_in_window(
    ctx: QueryContext<'_>,
    window: WindowId,
    positions: &BTreeSet<u32>,
) -> Result<BTreeSet<(ContigId, u32)>, CoreError> {
    let mut live = BTreeSet::new();
    let mut add = |start: u32, end: u32| {
        let called = positions.range(start..end.max(start));
        live.extend(called.map(|&pos| (window.contig, pos)));
    };
    for stripe in ctx.stripes_in_window(window) {
        let Some(vector) = ctx.vectors.get(&stripe) else {
            continue;
        };
        let changed = wal_subjects(window, ctx.wal.entries(window, stripe));
        let facts = if let Some(sref) = ctx.partitions.tile_stripe_ref(window, stripe) {
            let cached = ctx.tile_cache.get_or_load_tile(sref)?;
            for entry in cached.view.section_directory()? {
                if entry.stripe != stripe {
                    continue;
                }
                let mut active = vector.effective_active(entry.modality);
                active.andnot_inplace(&changed);
                let section = cached.view.decode_section(stripe, entry.modality)?;
                for star in section.iter().flat_map(|s| &s.stars) {
                    if star.star_het.intersect(&active) || star.star_hom.intersect(&active) {
                        add(star.pos_0based, star.pos_0based.saturating_add(1));
                    }
                }
            }
            for star in cached.aux.iter().flat_map(|aux| &aux.star_facts) {
                let unchanged = !changed.contains(u32::from(star.subject.local_id().0));
                if unchanged
                    && is_explicit_star(star)
                    && is_fact_live(&Fact::Star(*star), Some(vector))
                {
                    add(star.start_0based, star.end_0based_excl);
                }
            }
            if changed.is_empty() {
                continue;
            }
            load_live_facts_of(ctx, window, stripe, &changed)?
        } else {
            load_live_facts(ctx, window, stripe)?
        };
        for fact in facts {
            if let Fact::Star(star) = fact
                && is_explicit_star(&star)
            {
                add(star.start_0based, star.end_0based_excl);
            }
        }
    }
    Ok(live)
}

impl WarptileEngine {
    /// The facts of one callset slot in all windows, for retracting them.
    pub(crate) fn collect_slot_facts(
        &self,
        stripe: SubjectStripeId,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
        slot: SlotKind,
    ) -> Result<BTreeSet<WindowFact>, CoreError> {
        let mut found = self.collect_facts_of_slots(stripe, &[(subject, modality, slot)], None)?;
        Ok(found.pop().unwrap_or_default())
    }

    /// The facts of several callset slots of a stripe, in their order, in all windows or in those `within`. Every tile
    /// is read once.
    pub(crate) fn collect_facts_of_slots(
        &self,
        stripe: SubjectStripeId,
        slots: &[(GlobalSubjectId, ModalitySlot, SlotKind)],
        within: Option<&BTreeSet<WindowId>>,
    ) -> Result<Vec<BTreeSet<WindowFact>>, CoreError> {
        let view = self.wal.view();
        let mut windows = view.windows_of_stripe(stripe);
        windows.extend(self.partitions.compacted_windows_of_stripe(stripe));
        windows.retain(|window| within.is_none_or(|some| some.contains(window)));
        let windows: Vec<WindowId> = windows.into_iter().collect();
        let subjects = slots.iter().map(|(subject, ..)| *subject);
        let subjects: BTreeSet<GlobalSubjectId> = subjects.collect();
        let locals = subjects.iter().map(|s| u32::from(s.local_id().0));
        let only = Bitmap::of(&locals.collect::<Vec<_>>());
        let facts_in = |window: WindowId| -> Result<Vec<Vec<WindowFact>>, CoreError> {
            let base: Option<BTreeMap<Fact, i64>> =
                match self.partitions.tile_stripe_ref(window, stripe) {
                    Some(sref) => {
                        let cached = self.tile_cache.get_or_load_tile(sref)?;
                        let facts = tile_facts(&cached, stripe, &only, true)?;
                        Some(facts.into_iter().map(|f| (f, 1)).collect())
                    }
                    None => None,
                };
            let entries = view.entries(window, stripe).filter(|entry| {
                Fact::from_record(&entry.record).is_some_and(|(_, f, _)| {
                    matches!(f, Fact::Cover(_)) || subjects.contains(&f.subject())
                })
            });
            let counts = fold_counts(base.as_ref(), window, entries);
            let of_slot =
                |&(subject, modality, slot): &(GlobalSubjectId, ModalitySlot, SlotKind)| {
                    let facts = exact_slot_facts(&counts, subject, modality, slot);
                    facts.into_iter().map(|fact| (window, fact)).collect()
                };
            Ok(slots.iter().map(of_slot).collect())
        };
        let found: Vec<Vec<Vec<WindowFact>>> = windows
            .par_iter()
            .map(|&window| self.leaving_tile_cache(window, || facts_in(window)))
            .collect::<Result<_, _>>()?;
        let mut out = vec![BTreeSet::new(); slots.len()];
        for of_window in found {
            for (facts, all) in of_window.into_iter().zip(&mut out) {
                all.extend(facts);
            }
        }
        Ok(out)
    }
}
