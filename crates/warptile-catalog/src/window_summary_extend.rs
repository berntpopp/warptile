//! Adds the uncompacted data of subjects registered later to a stored window summary.
//!
//! Adding a person to a large store touches almost every window. Their genotypes do not change
//! those of others, so the stored counts stay right for everybody else and only the few new people
//! are evaluated. Alleles seen for the first time also need the evidence of everybody at their
//! positions, which the summary holds. For those of older versions these positions of the tiles are
//! decoded.

use std::collections::HashMap;

use warptile_core::popgen::hwe_mid_p;
use warptile_core::{
    AlleleUid, AlleleUidHashSet, CoreError, PrecedenceOrder, VariantClass, WindowId,
};

use crate::engine::WarptileEngine;
use crate::facts::Fact;
use crate::query::{QueryContext, ScanSubjects, StripeSubjectSets};
use crate::query_region::{RegionSiteSummary, SiteCounts, summarize_window};
use crate::query_window::RegionRequest;
use crate::uncompacted_counts::uncompacted_counts;
use crate::window_summary::{
    DistinctCounts, WindowSummary, allele_check, allele_list_digest, allele_mark,
};

/// Where the counts of a site without the later subjects are.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum Before {
    /// In this row of the distinct counts.
    Stored(u32),
    /// In this row of the counts of new alleles.
    New(u32),
}

pub(crate) type Counts = [u64; SiteCounts::FIELDS];

impl WarptileEngine {
    /// What [`WarptileEngine::query_window_summary`] would return for `class` and the alleles behind
    /// `digest`, if the stored summary of `window` tells, together with the data of subjects added
    /// after it was written. `alleles` gives these alleles, ordered by position, then identifier.
    ///
    /// # Errors
    /// Returns object-store or decoding errors, and those of `alleles`.
    pub fn window_summary_of(
        &self,
        window: WindowId,
        class: VariantClass,
        digest: &[u8; 32],
        alleles: impl FnOnce() -> Result<Vec<AlleleUid>, CoreError>,
    ) -> Result<Option<WindowSummary>, CoreError> {
        let Some((summary, now, _)) = self.read_window_summary(window, class)? else {
            return Ok(None);
        };
        if !now.is_same {
            return Ok(None);
        }
        if now.later.is_empty() && (summary.covers(digest) || summary.track.is_none()) {
            return Ok(summary.covers(digest).then_some(summary));
        }
        let alleles = alleles()?;
        let order = PrecedenceOrder::default_for_class(class);
        let ctx = self.query_context();
        self.leaving_tile_cache(window, || {
            extend(ctx, window, order, summary, &now.later, digest, &alleles)
        })
    }
}

fn extend(
    ctx: QueryContext<'_>,
    window: WindowId,
    order: PrecedenceOrder,
    summary: WindowSummary,
    later: &StripeSubjectSets,
    digest: &[u8; 32],
    alleles: &[AlleleUid],
) -> Result<Option<WindowSummary>, CoreError> {
    let Some((before, new)) = locate(ctx, window, &summary, later, digest, alleles)? else {
        return Ok(None);
    };
    let new_counts = match &summary.track {
        Some(track) => track.counts_of(window, &new),
        None => new_allele_counts(ctx, window, order, later, &new)?,
    };
    if new_counts.len() != new.len() {
        return Ok(None);
    }
    let only = QueryContext {
        scanned: ScanSubjects::OnlyUncompacted(later),
        ..ctx
    };
    let added = uncompacted_counts(only, window, order, alleles)?;
    let rows = add_counts(summary.distinct(), &new_counts, before, &added);
    Ok(rows.map(|(distinct, row_of)| summary.with_rows(*digest, distinct, row_of)))
}

/// Distinct counts and the index into them per allele, for the counts `added` to those that
/// `before` refers to. `None` if it refers to counts that do not exist.
pub(crate) fn add_counts(
    stored: &[SiteCounts],
    new: &[SiteCounts],
    before: Vec<Before>,
    added: &[Counts],
) -> Option<(Vec<SiteCounts>, Vec<u32>)> {
    let mut index: HashMap<(Before, Counts), u32> = HashMap::new();
    let mut distinct = DistinctCounts::default();
    let mut row_of: Vec<u32> = Vec::with_capacity(before.len());
    let mut last = None;
    for key in before.into_iter().zip(added.iter().copied()) {
        if let Some((last, row)) = last
            && last == key
        {
            row_of.push(row);
            continue;
        }
        let row = if let Some(&row) = index.get(&key) {
            row
        } else {
            let (before, added) = key;
            let (counts, row) = match before {
                Before::Stored(row) => (stored, row),
                Before::New(row) => (new, row),
            };
            let counts = counts.get(usize::try_from(row).ok()?)?;
            let row = distinct.index_of(sum(counts, &added));
            index.insert(key, row);
            row
        };
        row_of.push(row);
        last = Some((key, row));
    }
    Some((distinct.distinct, row_of))
}

fn sum(before: &SiteCounts, added: &Counts) -> SiteCounts {
    let mut counts = before.counts();
    for (sum, value) in counts.iter_mut().zip(added) {
        *sum = sum.saturating_add(*value);
    }
    with_counts(before, counts)
}

/// `counts` with their Hardy-Weinberg test, which is that of `before` if the genotypes are the same.
pub(crate) fn with_counts(before: &SiteCounts, counts: Counts) -> SiteCounts {
    let sum = SiteCounts::new(counts, before.hwe_mid_p);
    if sum.hwe == before.hwe {
        return sum;
    }
    let [hom_ref, het, hom_alt] = sum.hwe;
    SiteCounts::new(counts, hwe_mid_p(hom_ref, het, hom_alt))
}

/// Where the counts of each allele are, and the alleles that the summary does not know.
type Located = (Vec<Before>, Vec<AlleleUid>);

/// Finds the stored counts of `alleles`, and those that the summary does not know. `None` if there
/// is more to the difference than the later subjects.
fn locate(
    ctx: QueryContext<'_>,
    window: WindowId,
    summary: &WindowSummary,
    later: &StripeSubjectSets,
    digest: &[u8; 32],
    alleles: &[AlleleUid],
) -> Result<Option<Located>, CoreError> {
    let rows = summary.rows();
    let stored = |rows: &[u32]| rows.iter().map(|&row| Before::Stored(row)).collect();
    if summary.covers(digest) {
        return Ok((rows.len() == alleles.len()).then(|| (stored(rows), Vec::new())));
    }
    if summary.track.is_some() {
        return Ok(find_marked(summary, alleles));
    }
    let mut maybe_new = AlleleUidHashSet::default();
    for (stripe, subjects) in later {
        for entry in ctx.wal.entries(window, *stripe) {
            if let Some((_, fact, _)) = Fact::from_record(&entry.record)
                && subjects.contains(u32::from(fact.subject().local_id().0))
                && let Some(uid) = fact.allele_uid()
            {
                maybe_new.insert(uid);
            }
        }
    }
    let tiles = ctx.partitions.tiles_of_window(window);
    let tiles = tiles.map(|tile| ctx.tile_cache.get_or_load_view(tile));
    let tiles = tiles.collect::<Result<Vec<_>, _>>()?;
    let mut before = Vec::with_capacity(alleles.len());
    let mut new = Vec::new();
    let mut old = Vec::with_capacity(rows.len());
    for uid in alleles {
        let next = u32::try_from(old.len()).unwrap_or(u32::MAX);
        let is_old = !maybe_new.contains(uid)
            || tiles.iter().any(|tile| tile.allele_index(uid).is_some())
            || summary.untiled_check(next) == Some(allele_check(uid));
        if is_old {
            let Some(&row) = rows.get(old.len()) else {
                return Ok(None);
            };
            before.push(Before::Stored(row));
            old.push(uid);
        } else {
            before.push(Before::New(u32::try_from(new.len()).unwrap_or(u32::MAX)));
            new.push(*uid);
        }
    }
    let is_all = old.len() == rows.len() && summary.covers(&allele_list_digest(old));
    Ok(is_all.then_some((before, new)))
}

/// [`locate`] for a summary that has a mark per allele. `None` if `alleles` lack one of its own.
pub(crate) fn find_marked(summary: &WindowSummary, alleles: &[AlleleUid]) -> Option<Located> {
    let mut stored = summary.rows().iter().zip(&summary.marks).peekable();
    let mut before = Vec::with_capacity(alleles.len());
    let (mut new, mut old) = (Vec::new(), Vec::with_capacity(summary.rows().len()));
    for uid in alleles {
        // Both lists have the same order. The digest tells if a new allele has the mark of an old one.
        if let Some((&row, _)) = stored.next_if(|(_, mark)| **mark == allele_mark(uid)) {
            before.push(Before::Stored(row));
            old.push(uid);
        } else {
            before.push(Before::New(u32::try_from(new.len()).unwrap_or(u32::MAX)));
            new.push(*uid);
        }
    }
    let is_all = stored.next().is_none() && summary.covers(&allele_list_digest(old));
    is_all.then_some((before, new))
}

/// Counts of the alleles `new` without the later subjects, ordered by position and identifier.
/// Shorter than `new` if an allele does not lie in `window`.
fn new_allele_counts(
    ctx: QueryContext<'_>,
    window: WindowId,
    order: PrecedenceOrder,
    later: &StripeSubjectSets,
    new: &[AlleleUid],
) -> Result<Vec<SiteCounts>, CoreError> {
    if new.is_empty() {
        return Ok(Vec::new());
    }
    let ctx = QueryContext {
        scanned: ScanSubjects::Except(later),
        ..ctx
    };
    let new = new.iter().copied().collect();
    let request = RegionRequest {
        contig: window.contig,
        range: 0..u32::MAX,
        order,
        only: None,
        alleles: Some(&new),
    };
    let rows = summarize_window(ctx, window, &request)?;
    Ok(rows.iter().map(RegionSiteSummary::site_counts).collect())
}
