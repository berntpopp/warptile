//! Window summaries after callsets were deactivated, as by a deletion.
//!
//! A deleted callset stays in the tiles until these are written again; only the vector of its stripe
//! tells that it does not count. So the summary from before, less what the person had, gives the new one
//! without evaluating the genotypes of everybody else. This needs proof that nothing else changed: the
//! old summary must be right for the store as it is now with the vectors from before. Otherwise the
//! summary is built from the genotypes.

use std::collections::{BTreeMap, HashMap};
use std::sync::atomic::{AtomicU64, Ordering};

use warptile_core::{
    AlleleUid, CoreError, ModalitySlot, PrecedenceOrder, SubjectStripeId, VariantClass, WindowId,
};

use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::query::{QueryContext, ScanSubjects, StripeSubjectSets};
use crate::query_region::SiteCounts;
use crate::window_summary::{
    DistinctCounts, Inputs, StoredSummary, WindowSummary, allele_list_digest,
};
use crate::window_summary_add::{add_alleles, counts_of_each};
use crate::window_summary_extend::{Before, Counts, find_marked, with_counts};
use crate::window_summary_inputs::{wal_digest, window_digest};
use crate::window_summary_stripes::{TilesBefore, stripe_digest};
use crate::window_track::{StripeCounts, count_stripe};

/// What the engine deactivated since the summaries were last written.
#[derive(Debug, Default)]
pub(crate) struct DeactivatedPeople {
    /// Vectors from before the first deactivation in their stripe.
    before: BTreeMap<SubjectStripeId, StripeMvccVector>,
    /// Summaries that were changed instead of built.
    used: AtomicU64,
}

impl DeactivatedPeople {
    /// Must be called before each deactivation.
    pub(crate) fn note(&mut self, vector: &StripeMvccVector) {
        let before = self.before.entry(vector.stripe);
        before.or_insert_with(|| vector.clone());
    }

    /// Must be called when the summaries are up to date.
    pub(crate) fn clear(&mut self) {
        self.before.clear();
    }
}

/// Subjects whose active callsets are not those from before, with all vectors from then.
pub(crate) struct ChangedPeople {
    subjects: StripeSubjectSets,
    before: BTreeMap<SubjectStripeId, StripeMvccVector>,
}

impl WarptileEngine {
    /// The subjects with [`DeactivatedPeople`], if there are any.
    pub(crate) fn changed_people(&self) -> Option<ChangedPeople> {
        let mut subjects = StripeSubjectSets::new();
        for (stripe, before) in &self.deactivated.before {
            let now = self.vectors.get(stripe)?;
            let mut changed = warptile_codec::RoaringBitmap::new();
            for modality in ModalitySlot::ALL {
                let active = [before, now].map(|v| v.effective_active(modality));
                changed.or_inplace(&active[0].xor(&active[1]));
            }
            if !changed.is_empty() {
                subjects.insert(*stripe, changed);
            }
        }
        if subjects.is_empty() {
            return None;
        }
        let mut before = self.vectors.clone();
        before.extend(self.deactivated.before.clone());
        Some(ChangedPeople { subjects, before })
    }

    /// The encoded summary of `window` that follows from the `outdated` one, if only `changed` people
    /// make the difference.
    ///
    /// # Errors
    /// Returns storage or decoding errors of the tiles.
    pub(crate) fn change_window_summary(
        &self,
        window: WindowId,
        listed: &[AlleleUid],
        outdated: &StoredSummary,
        changed: &ChangedPeople,
    ) -> Result<Option<Vec<u8>>, CoreError> {
        let (summary, ..) = outdated;
        let ctx = self.query_context();
        let before = QueryContext {
            vectors: &changed.before,
            ..ctx
        };
        let order = PrecedenceOrder::default_for_class(VariantClass::Snv);
        let (then, _) = summary.inputs_now(before, window, order, &TilesBefore::new())?;
        // The reader adds later people, whose alleles may have no row.
        let has_later = !then.later.is_empty();
        if !then.is_same || !(has_later || summary.lists(&allele_list_digest(listed))) {
            return Ok(None);
        }
        let bytes = change(
            [before, ctx],
            window,
            order,
            summary,
            &changed.subjects,
            (listed, has_later),
        )?;
        if bytes.is_some() {
            self.deactivated.used.fetch_add(1, Ordering::Relaxed);
        }
        Ok(bytes)
    }

    /// Number of window summaries from which the callsets of single people were subtracted, instead of
    /// evaluating the genotypes of everybody again.
    #[must_use]
    pub fn window_summaries_changed(&self) -> u64 {
        self.deactivated.used.load(Ordering::Relaxed)
    }
}

/// The summary for the state of the second context from that for the first. `listed` alleles without a row
/// are only accepted if the flag says that there are people whom the summary leaves out.
fn change(
    contexts: [QueryContext<'_>; 2],
    window: WindowId,
    order: PrecedenceOrder,
    summary: &WindowSummary,
    subjects: &StripeSubjectSets,
    (listed, has_later): (&[AlleleUid], bool),
) -> Result<Option<Vec<u8>>, CoreError> {
    let (Inputs::Stripes(_, stripes), Some(track)) = (&summary.inputs, &summary.track) else {
        return Ok(None);
    };
    let [_, now] = contexts;
    // The summary has nothing of people outside its masks.
    let mut counted = StripeSubjectSets::new();
    for known in stripes.iter().map(|s| &s.subjects) {
        let Some(changed) = subjects.get(&known.stripe) else {
            continue;
        };
        let is_known = |local: &u32| u16::try_from(*local).is_ok_and(|l| known.contains(l));
        let changed: warptile_codec::RoaringBitmap = changed.iter().filter(is_known).collect();
        if changed.is_empty() {
            continue;
        }
        // The tile is right about people without uncompacted data.
        let entries = now.wal.entries(window, known.stripe);
        match wal_digest(window, entries, summary.modalities, known)? {
            Some((None, _)) => counted.insert(known.stripe, changed),
            _ => return Ok(None),
        };
    }
    let subjects = &counted;
    let count = |ctx: QueryContext<'_>| {
        let only = QueryContext {
            scanned: ScanSubjects::Only(subjects),
            ..ctx
        };
        let mut all = StripeCounts::default();
        for (stripe, subjects) in subjects {
            let vector = ctx.vectors.get(stripe);
            let active = ModalitySlot::ALL
                .iter()
                .any(|m| vector.is_some_and(|v| v.effective_active(*m).intersect(subjects)));
            if active {
                all.add(count_stripe(only, window, *stripe, order)?);
            }
        }
        Ok::<_, CoreError>(all)
    };
    let [before, after] = [count(contexts[0])?, count(now)?];

    let mut alleles = Vec::with_capacity(listed.len());
    let of_tiles = before.listed.iter().chain(&after.listed);
    add_alleles(window, listed.iter().chain(of_tiles), &mut alleles);
    let mut rows = alleles_with_rows(summary, &alleles, has_later);
    if rows.is_none() {
        for tile in now.partitions.tiles_of_window(window) {
            let view = now.tile_cache.get_or_load_view(tile)?;
            let of_tile = view.alleles_in_range(0, u32::MAX)?;
            add_alleles(window, of_tile.iter().map(|(_, a)| &a.uid), &mut alleles);
        }
        rows = alleles_with_rows(summary, &alleles, has_later);
    }
    let Some(alleles) = rows else {
        return Ok(None);
    };
    let counts = [&before, &after].map(|counts| counts_of_each(&alleles, counts));
    let ([Some(less), Some(more)], Some(track)) = (counts, track.minus(&before.track)) else {
        return Ok(None);
    };
    let Some((distinct, row_of)) = changed_rows(summary, &less, &more) else {
        return Ok(None);
    };
    let mut inputs = stripes.clone();
    for stripe in &mut inputs {
        let known = &stripe.subjects;
        let Some(tile) = now.partitions.tile_stripe_ref(window, known.stripe) else {
            return Ok(None);
        };
        if subjects.contains_key(&known.stripe) {
            let name = tile.data_key();
            let digest = stripe_digest(now, window, summary.modalities, known, &name)?;
            let Some((digest, _)) = digest else {
                return Ok(None);
            };
            stripe.digest = digest;
        }
    }
    let summary = WindowSummary {
        inputs: Inputs::Stripes(
            window_digest(now, window, order, summary.modalities)?,
            inputs,
        ),
        track: Some(track.plus(&after.track)),
        distinct,
        row_of,
        ..summary.clone()
    };
    summary.encode().map(Some)
}

/// The alleles of the rows of `summary`. `None` if `alleles` lack one, or have others without `more`.
fn alleles_with_rows(
    summary: &WindowSummary,
    alleles: &[(u32, AlleleUid)],
    more: bool,
) -> Option<Vec<(u32, AlleleUid)>> {
    let uids: Vec<AlleleUid> = alleles.iter().map(|a| a.1).collect();
    let (rows, others) = find_marked(summary, &uids)?;
    let stored = alleles.iter().zip(rows);
    let stored = stored.filter(|(_, row)| matches!(row, Before::Stored(_)));
    (more || others.is_empty()).then(|| stored.map(|(allele, _)| *allele).collect())
}

/// The rows of `summary` with `less` taken away and `more` added per allele. `None` if somebody was not
/// counted before.
fn changed_rows(
    summary: &WindowSummary,
    less: &[Counts],
    more: &[Counts],
) -> Option<(Vec<SiteCounts>, Vec<u32>)> {
    let mut index: HashMap<(u32, Counts, Counts), u32> = HashMap::new();
    let mut distinct = DistinctCounts::default();
    let mut row_of = Vec::with_capacity(summary.rows().len());
    for ((&row, &less), &more) in summary.rows().iter().zip(less).zip(more) {
        let key = (row, less, more);
        if let Some(&row) = index.get(&key) {
            row_of.push(row);
            continue;
        }
        let before = summary.distinct().get(usize::try_from(row).ok()?)?;
        let mut counts = before.counts();
        for ((count, less), more) in counts.iter_mut().zip(less).zip(more) {
            *count = count.checked_sub(less)?.checked_add(more)?;
        }
        let row = distinct.index_of(with_counts(before, counts));
        index.insert(key, row);
        row_of.push(row);
    }
    (row_of.len() == summary.rows().len()).then_some((distinct.distinct, row_of))
}
