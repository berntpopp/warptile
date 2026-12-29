//! Window summaries after an import that only added people.
//!
//! Counts add up. So the summary from before the import and the genotypes of the new people give
//! the new one, and the effort does not depend on how many people the store has. This needs proof
//! that nothing changed for the others:
//! * The import notes which tiles it replaced by adding people to their planes, see
//!   `engine_bulk_windows.rs`. Windows that it built again from facts are not noted.
//! * The digests of the old summary must be right for the tiles from before the import and the store
//!   as it is now. This covers active subjects, karyotypes, filters and uncompacted data.
//! * The tiles must still be those that the import wrote.
//!
//! Otherwise the summary is built from the genotypes.

use std::collections::BTreeMap;
use std::sync::atomic::{AtomicU64, Ordering};

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    AlleleUid, CoreError, PrecedenceOrder, SubjectStripeId, VariantClass, WindowId,
};

use crate::engine::WarptileEngine;
use crate::facts::allele_scan_locus;
use crate::manifest::WindowSummaryRef;
use crate::query::{QueryContext, ScanSubjects, StripeSubjectSets};
use crate::window_summary::{Inputs, WindowSummary, allele_list_digest, allele_mark, registered};
use crate::window_summary_extend::{Counts, add_counts, find_marked};
use crate::window_summary_inputs::{StripeSubjects, window_digest};
use crate::window_summary_stripes::{StripeInputs, TilesBefore, stripe_digest};
use crate::window_track::{StripeCounts, count_stripe};

/// What the last import added to windows that had a summary.
#[derive(Debug, Default)]
pub(crate) struct AddedPeople {
    pub(crate) subjects: StripeSubjectSets,
    pub(crate) windows: BTreeMap<WindowId, AddedWindow>,
    /// Summaries that were added to instead of built.
    used: AtomicU64,
}

#[derive(Debug)]
pub(crate) struct AddedWindow {
    /// The summary from before the import.
    pub(crate) summary: WindowSummaryRef,
    /// [Names](crate::manifest::StripeStateRef::data_key) of the tiles that the import wrote or added
    /// to, and of those from before.
    pub(crate) tiles: BTreeMap<SubjectStripeId, (String, Option<String>)>,
}

impl WarptileEngine {
    /// The encoded summary of `window` with the people that the last import added, if its previous
    /// one can be used.
    ///
    /// # Errors
    /// Returns storage or decoding errors of the tiles.
    pub(crate) fn add_to_window_summary(
        &self,
        window: WindowId,
        listed: &[AlleleUid],
    ) -> Result<Option<Vec<u8>>, CoreError> {
        let Some(added) = self.added_people.windows.get(&window) else {
            return Ok(None);
        };
        let ctx = self.query_context();
        let is_still = |stripe: &SubjectStripeId, key: &str| {
            let tile = ctx.partitions.tile_stripe_ref(window, *stripe);
            tile.is_some_and(|t| t.data_key() == key) && !ctx.wal.has_entries(window, *stripe)
        };
        if !added
            .tiles
            .iter()
            .all(|(stripe, (key, _))| is_still(stripe, key))
        {
            return Ok(None);
        }
        // A missing or damaged summary is no obstacle to building a new one.
        let Ok(summary) = self.fetch_summary(&added.summary) else {
            return Ok(None);
        };
        let order = PrecedenceOrder::default_for_class(VariantClass::Snv);
        let before = added.tiles.iter();
        let before: TilesBefore = before.map(|(s, (_, old))| (*s, old.clone())).collect();
        let (now, _) = summary.inputs_now(ctx, window, order, &before)?;
        if !now.is_same || !summary.lacks(&self.added_people.subjects) {
            return Ok(None);
        }
        let subjects = &self.added_people.subjects;
        let bytes = add(ctx, window, order, &summary, added, subjects, listed)?;
        if bytes.is_some() {
            self.added_people.used.fetch_add(1, Ordering::Relaxed);
        }
        Ok(bytes)
    }

    /// Number of window summaries to which the people of the last bulk import were added, instead
    /// of evaluating the genotypes of everybody again.
    #[must_use]
    pub fn window_summaries_added_to(&self) -> u64 {
        self.added_people.used.load(Ordering::Relaxed)
    }
}

impl WindowSummary {
    /// Whether none of `subjects` was registered when the summary was written.
    fn lacks(&self, subjects: &StripeSubjectSets) -> bool {
        let Inputs::Stripes(_, stripes) = &self.inputs else {
            return false;
        };
        stripes.iter().all(|s| {
            let new = subjects.get(&s.subjects.stripe);
            new.is_none_or(|new| !shares(new, &s.subjects))
        })
    }
}

fn shares(subjects: &Bitmap, known: &StripeSubjects) -> bool {
    let mut locals = subjects.iter();
    locals.any(|local| u16::try_from(local).is_ok_and(|local| known.contains(local)))
}

/// Adds those of `uids` that belong to `window` to `alleles`, which stay ascending and distinct.
pub(crate) fn add_alleles<'u>(
    window: WindowId,
    uids: impl Iterator<Item = &'u AlleleUid>,
    alleles: &mut Vec<(u32, AlleleUid)>,
) {
    alleles.extend(uids.filter_map(|uid| {
        let (contig, pos) = allele_scan_locus(uid)?;
        (WindowId::from_linear_pos(contig, pos).0 == window).then_some((pos, *uid))
    }));
    alleles.sort_unstable();
    alleles.dedup();
}

/// The part of `counts` in each of `alleles`, which are ordered by position and identifier. `None` if
/// it has others.
pub(crate) fn counts_of_each(
    alleles: &[(u32, AlleleUid)],
    counts: &StripeCounts,
) -> Option<Vec<Counts>> {
    let mut carried = counts.alleles.iter().peekable();
    let mut out: Vec<Counts> = Vec::with_capacity(alleles.len());
    let mut last: Option<(u32, Counts)> = None;
    for (pos, uid) in alleles {
        if let Some((_, _, own)) = carried.next_if(|(p, u, _)| (p, u) == (pos, uid)) {
            out.push(*own);
            continue;
        }
        let of_others = match last {
            Some((at, counts)) if at == *pos => counts,
            _ => counts.track.levels_at(*pos),
        };
        last = Some((*pos, of_others));
        out.push(of_others);
    }
    carried.next().is_none().then_some(out)
}

fn add(
    ctx: QueryContext<'_>,
    window: WindowId,
    order: PrecedenceOrder,
    summary: &WindowSummary,
    added: &AddedWindow,
    subjects: &StripeSubjectSets,
    listed: &[AlleleUid],
) -> Result<Option<Vec<u8>>, CoreError> {
    let (Inputs::Stripes(_, stripes), Some(track)) = (&summary.inputs, &summary.track) else {
        return Ok(None);
    };
    let only = QueryContext {
        scanned: ScanSubjects::LastImported(subjects),
        ..ctx
    };
    let mut new = StripeCounts::default();
    for stripe in added.tiles.keys() {
        new.add(count_stripe(only, window, *stripe, order)?);
    }
    let listed_digest = allele_list_digest(listed);
    let mut alleles = Vec::with_capacity(listed.len());
    add_alleles(window, listed.iter().chain(&new.listed), &mut alleles);
    let mut uids: Vec<AlleleUid> = alleles.iter().map(|a| a.1).collect();
    let mut found = find_marked(summary, &uids);
    if found.is_none() {
        // Older parts have alleles that nobody listed.
        for stripe in added.tiles.keys() {
            let tile = ctx.partitions.tile_stripe_ref(window, *stripe);
            if let Some(tile) = tile.filter(|t| !t.parts.is_empty()) {
                let view = ctx.tile_cache.get_or_load_view(tile)?;
                let all = view.alleles_in_range(0, u32::MAX)?;
                add_alleles(window, all.iter().map(|(_, a)| &a.uid), &mut alleles);
            }
        }
        uids = alleles.iter().map(|a| a.1).collect();
        found = find_marked(summary, &uids);
    }
    let Some((before, unknown)) = found else {
        return Ok(None);
    };
    let Some(counts) = counts_of_each(&alleles, &new) else {
        return Ok(None);
    };
    let unknown = track.counts_of(window, &unknown);
    let rows = add_counts(summary.distinct(), &unknown, before, &counts);
    let Some((distinct, row_of)) = rows else {
        return Ok(None);
    };
    let modalities = summary.modalities | new.modalities;
    let mut inputs = stripes.clone();
    inputs.retain(|s| !added.tiles.contains_key(&s.subjects.stripe));
    for (stripe, (key, _)) in &added.tiles {
        let Some(subjects) = registered(ctx, *stripe) else {
            return Ok(None);
        };
        let Some((digest, _)) = stripe_digest(ctx, window, modalities, &subjects, key)? else {
            return Ok(None);
        };
        inputs.push(StripeInputs { subjects, digest });
    }
    inputs.sort_unstable_by_key(|s| s.subjects.stripe);
    let summary = WindowSummary {
        inputs: Inputs::Stripes(window_digest(ctx, window, order, modalities)?, inputs),
        alleles: allele_list_digest(&uids),
        listed: listed_digest,
        modalities,
        untiled: Vec::new(),
        marks: uids.iter().map(allele_mark).collect(),
        track: Some(track.plus(&new.track)),
        distinct,
        row_of,
    };
    summary.encode().map(Some)
}

impl StripeCounts {
    /// Adds the counts of another stripe.
    pub(crate) fn add(&mut self, other: Self) {
        let mut alleles: BTreeMap<(u32, AlleleUid), Counts> = BTreeMap::new();
        for (these, others) in [(&*self, &other), (&other, &*self)] {
            for (pos, uid, own) in &these.alleles {
                let key = |(p, u, _): &(u32, AlleleUid, Counts)| (*p, *u);
                let found = others.alleles.binary_search_by_key(&(*pos, *uid), key);
                let found = found.ok().and_then(|at| others.alleles.get(at));
                let theirs = found.map_or_else(|| others.track.levels_at(*pos), |a| a.2);
                let mut sum = *own;
                for (sum, value) in sum.iter_mut().zip(theirs) {
                    *sum = sum.saturating_add(value);
                }
                alleles.insert((*pos, *uid), sum);
            }
        }
        let alleles = alleles.into_iter().map(|((pos, uid), sum)| (pos, uid, sum));
        self.alleles = alleles.collect();
        self.track = self.track.plus(&other.track);
        self.modalities |= other.modalities;
        self.listed.extend(other.listed);
    }
}
