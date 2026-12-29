//! Stored per-allele counts of one window (`.wsum`), so that summarizing a compacted region needs
//! no genotypes.
//!
//! A summary holds what [`WarptileEngine::query_window_summary`] returned when it was written. It
//! never changes an answer: it carries digests of every input of that query, and a reader whose
//! inputs differ evaluates the genotypes instead. Only the data of subjects registered later is no
//! part of the digests, because their counts can be added, by a reader (`window_summary_extend.rs`)
//! or after an import (`window_summary_add.rs`). The layout is specified in `docs/spec/wsum-v4.md`.

use std::collections::HashMap;

use sha2::{Digest as _, Sha256};
use warptile_core::popgen::hwe_mid_p;
use warptile_core::{
    AlleleUid, CoreError, PrecedenceOrder, SubjectStripeId, VariantClass, WindowId,
};

use crate::engine::WarptileEngine;
use crate::manifest::WindowSummaryRef;
use crate::query::{QueryContext, StripeSubjectSets};
use crate::query_bits::{Bits, words_for};
use crate::query_region::{RegionSiteSummary, SiteCounts};
use crate::window_summary_add::{add_alleles, counts_of_each};
use crate::window_summary_extend::with_counts;
use crate::window_summary_inputs::{StripeSubjects, inputs_digest, window_digest};
use crate::window_summary_stripes::{
    StripeInputs, StripesNow, TilesBefore, compare, stripe_digest,
};
use crate::window_track::{CallableTrack, StripeCounts};

/// Digest identifying a list of alleles, in order.
#[must_use]
pub fn allele_list_digest<'a>(alleles: impl IntoIterator<Item = &'a AlleleUid>) -> [u8; 32] {
    let mut hasher = Sha256::new();
    for uid in alleles {
        hasher.update(uid.to_bytes());
    }
    hasher.finalize().into()
}

/// Tells the alleles of one position apart, up to a collision.
pub(crate) fn allele_check(uid: &AlleleUid) -> u32 {
    crc32fast::hash(&uid.to_bytes())
}

/// Three bytes that tell an allele from its neighbours, up to a collision.
pub(crate) fn allele_mark(uid: &AlleleUid) -> [u8; 3] {
    let [a, b, c, ..] = uid.vrs_digest;
    [a, b, c]
}

/// What the counts depend on, as it was when the summary was written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Inputs {
    /// One digest for everything, as up to version 3.
    Whole([u8; 32], Vec<StripeSubjects>),
    /// Digest of the window and those of its stripes.
    Stripes([u8; 32], Vec<StripeInputs>),
}

/// What the counts depend on, compared with the store as it is now.
#[derive(Debug, Default)]
pub(crate) struct InputsNow {
    /// Whether the counts are still right for the subjects of the summary.
    pub(crate) is_same: bool,
    /// Subjects with uncompacted data that were registered after the summary was written.
    pub(crate) later: StripeSubjectSets,
}

/// Counts of every allele of one window; see the module documentation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WindowSummary {
    pub(crate) inputs: Inputs,
    pub(crate) alleles: [u8; 32],
    /// Digest of the alleles that were to be listed even without carriers.
    pub(crate) listed: [u8; 32],
    /// Bit per modality present in the summarized tiles.
    pub(crate) modalities: u8,
    /// Indices of the alleles that no summarized tile mentions, with [`allele_check`]. Only in
    /// version 3.
    pub(crate) untiled: Vec<(u32, u32)>,
    /// [`allele_mark`] of each allele. Empty before version 4.
    pub(crate) marks: Vec<[u8; 3]>,
    /// Counts for alleles that are not among these. Missing before version 4.
    pub(crate) track: Option<CallableTrack>,
    /// Distinct counts; most alleles are rare and share them with others.
    pub(crate) distinct: Vec<SiteCounts>,
    /// Index into `distinct` per allele.
    pub(crate) row_of: Vec<u32>,
}

impl WindowSummary {
    /// Check of the allele at `index` if no summarized tile mentions it.
    pub(crate) fn untiled_check(&self, index: u32) -> Option<u32> {
        let at = self
            .untiled
            .binary_search_by_key(&index, |(i, _)| *i)
            .ok()?;
        self.untiled.get(at).map(|(_, check)| *check)
    }

    /// The summary of other alleles, which nobody listed, with counts for each of them.
    pub(crate) fn with_rows(
        self,
        alleles: [u8; 32],
        distinct: Vec<SiteCounts>,
        row_of: Vec<u32>,
    ) -> Self {
        Self {
            alleles,
            untiled: Vec::new(),
            marks: Vec::new(),
            distinct,
            row_of,
            ..self
        }
    }

    /// Whether the summary covers exactly the alleles behind `digest`, see
    /// [`allele_list_digest`]. Alleles are ordered by position, then identifier.
    #[must_use]
    pub fn covers(&self, digest: &[u8; 32]) -> bool {
        self.alleles == *digest
    }

    /// Whether the summary was written for the listed alleles behind `digest`.
    pub(crate) fn lists(&self, digest: &[u8; 32]) -> bool {
        self.listed == *digest
    }

    /// The distinct counts, referred to by [`WindowSummary::rows`].
    #[must_use]
    pub fn distinct(&self) -> &[SiteCounts] {
        &self.distinct
    }

    /// Index into [`WindowSummary::distinct`] of each allele.
    #[must_use]
    pub fn rows(&self) -> &[u32] {
        &self.row_of
    }

    /// Compares what the summary depends on with the store, taking the tiles of `before` for the
    /// current ones.
    ///
    /// # Errors
    /// Returns encoding errors.
    pub(crate) fn inputs_now(
        &self,
        ctx: QueryContext<'_>,
        window: WindowId,
        order: PrecedenceOrder,
        before: &TilesBefore,
    ) -> Result<(InputsNow, StripesNow), CoreError> {
        let mut now = StripesNow::default();
        let (is_same, later) = match &self.inputs {
            // Only the later versions are added to, so the tiles of `before` do not matter.
            Inputs::Whole(digest, subjects) => {
                let whole = inputs_digest(ctx, window, order, self.modalities, subjects)?;
                (
                    whole.digest == Some(*digest) && before.is_empty(),
                    whole.later,
                )
            }
            Inputs::Stripes(digest, stripes) => {
                if window_digest(ctx, window, order, self.modalities)? == *digest {
                    now = compare(ctx, window, self.modalities, stripes, before)?;
                }
                (now.are_same, std::mem::take(&mut now.later))
            }
        };
        Ok((InputsNow { is_same, later }, now))
    }
}

/// A stored summary with what [`WindowSummary::inputs_now`] told about it.
pub(crate) type StoredSummary = (WindowSummary, InputsNow, StripesNow);

impl WarptileEngine {
    /// The stored summary of `window`, if there is one and it still equals what
    /// [`WarptileEngine::query_window_summary`] would return for `class`. See
    /// [`WarptileEngine::window_summary_of`] for windows with data of subjects added later.
    ///
    /// # Errors
    /// Returns object-store or decoding errors.
    pub fn window_summary(
        &self,
        window: WindowId,
        class: VariantClass,
    ) -> Result<Option<WindowSummary>, CoreError> {
        let read = self.read_window_summary(window, class)?;
        Ok(read
            .and_then(|(summary, now, _)| (now.is_same && now.later.is_empty()).then_some(summary)))
    }

    /// The stored summary of `window`, outdated or not, with its inputs as they are now.
    pub(crate) fn read_window_summary(
        &self,
        window: WindowId,
        class: VariantClass,
    ) -> Result<Option<StoredSummary>, CoreError> {
        let ctx = self.query_context();
        let stored = ctx
            .partitions
            .window_summary(window)
            .filter(|s| !s.object_key.is_empty());
        let Some(stored) =
            stored.filter(|_| ctx.call_filter.is_none() && ctx.assume_hom_ref.is_none())
        else {
            return Ok(None);
        };
        let summary = self.fetch_summary(stored)?;
        let order = PrecedenceOrder::default_for_class(class);
        let (inputs, stripes) = summary.inputs_now(ctx, window, order, &TilesBefore::new())?;
        Ok(Some((summary, inputs, stripes)))
    }

    pub(crate) fn fetch_summary(
        &self,
        stored: &WindowSummaryRef,
    ) -> Result<WindowSummary, CoreError> {
        let range = 0..stored.byte_len;
        let bytes = self
            .tile_cache
            .fetch_range_tracked(&stored.object_key, range)?;
        WindowSummary::decode(&bytes)
    }

    /// Evaluates `window` and encodes its summary; `None` while a summary cannot
    /// apply, see [`stripe_digest`]. `outdated` is what [`Self::read_window_summary`] returned.
    pub(crate) fn build_window_summary(
        &self,
        window: WindowId,
        listed: &[AlleleUid],
        outdated: Option<&StoredSummary>,
    ) -> Result<Option<Vec<u8>>, CoreError> {
        let ctx = self.query_context();
        let mut modalities = 0_u8;
        let mut stripes = Vec::new();
        for stripe in ctx.stripes_in_window(window) {
            let (Some(subjects), Some(tile)) = (
                registered(ctx, stripe),
                ctx.partitions.tile_stripe_ref(window, stripe),
            ) else {
                return Ok(None);
            };
            stripes.push((subjects, tile.data_key()));
            if let Some(mods) = self.counted_tiles.modalities_of(ctx, window, stripe) {
                modalities |= mods;
            } else {
                for entry in ctx.tile_cache.get_or_load_view(tile)?.section_directory()? {
                    modalities |= entry.modality.bit();
                }
            }
        }
        let mut inputs = Vec::with_capacity(stripes.len());
        for (subjects, tile) in stripes {
            // Reading many uncompacted records twice would take as long as the evaluation.
            let known = outdated.and_then(|old| known_digest(old, modalities, &subjects));
            let digest = match known {
                Some(digest) => digest,
                None => match stripe_digest(ctx, window, modalities, &subjects, &tile)? {
                    Some((digest, _)) => digest,
                    None => return Ok(None),
                },
            };
            inputs.push(StripeInputs { subjects, digest });
        }
        let class = VariantClass::Snv;
        let order = PrecedenceOrder::default_for_class(class);
        let (alleles, counts, track) = match self.count_window(ctx, window, order, listed)? {
            Some(counted) => counted,
            None => self.count_window_with_log(ctx, window, class, listed)?,
        };
        let mut distinct = DistinctCounts::default();
        let row_of = counts.into_iter().map(|c| distinct.index_of(c)).collect();
        let summary = WindowSummary {
            inputs: Inputs::Stripes(window_digest(ctx, window, order, modalities)?, inputs),
            untiled: Vec::new(),
            marks: alleles.iter().map(allele_mark).collect(),
            track: Some(track),
            alleles: allele_list_digest(&alleles),
            listed: allele_list_digest(listed),
            modalities,
            distinct: distinct.distinct,
            row_of,
        };
        summary.encode().map(Some)
    }
}

/// Alleles of a window, ordered by position and identifier, with their counts, and the counts for all
/// others.
type CountedWindow = (Vec<AlleleUid>, Vec<SiteCounts>, CallableTrack);

impl WarptileEngine {
    /// Counts the genotypes of a window in one pass over its tiles. `None` if it has uncompacted data,
    /// which may bring alleles of its own.
    fn count_window(
        &self,
        ctx: QueryContext<'_>,
        window: WindowId,
        order: PrecedenceOrder,
        listed: &[AlleleUid],
    ) -> Result<Option<CountedWindow>, CoreError> {
        let mut all = StripeCounts::default();
        for stripe in ctx.stripes_in_window(window) {
            if ctx.wal.has_entries(window, stripe) {
                return Ok(None);
            }
            all.add(self.count_tile(ctx, window, stripe, order)?);
        }
        let mut alleles = Vec::with_capacity(listed.len());
        add_alleles(window, listed.iter().chain(&all.listed), &mut alleles);
        let Some(counts) = counts_of_each(&alleles, &all) else {
            return Ok(None);
        };
        let nobody = SiteCounts::new([0; SiteCounts::FIELDS], hwe_mid_p(0, 0, 0));
        let counts = counts.into_iter().map(|c| with_counts(&nobody, c));
        let uids = alleles.iter().map(|a| a.1).collect();
        Ok(Some((uids, counts.collect(), all.track)))
    }

    /// [`Self::count_window`] for a window with uncompacted data.
    fn count_window_with_log(
        &self,
        ctx: QueryContext<'_>,
        window: WindowId,
        class: VariantClass,
        listed: &[AlleleUid],
    ) -> Result<CountedWindow, CoreError> {
        let rows = self.query_window_summary(window, &(0..u32::MAX), class, listed)?;
        let order = PrecedenceOrder::default_for_class(class);
        let track = CallableTrack::count(ctx, window, order)?;
        let counts = rows.iter().map(RegionSiteSummary::site_counts).collect();
        Ok((rows.iter().map(|r| r.allele_uid).collect(), counts, track))
    }
}

/// The current digest of a stripe, if it was computed to compare the stored summary.
fn known_digest(
    (summary, _, now): &StoredSummary,
    modalities: u8,
    subjects: &StripeSubjects,
) -> Option<[u8; 32]> {
    let Inputs::Stripes(_, stripes) = &summary.inputs else {
        return None;
    };
    let mut same = stripes.iter().filter(|s| s.subjects == *subjects);
    same.next().filter(|_| summary.modalities == modalities)?;
    now.digests.get(&subjects.stripe).copied()
}

/// The subjects of `stripe` that have been registered so far.
pub(crate) fn registered(ctx: QueryContext<'_>, stripe: SubjectStripeId) -> Option<StripeSubjects> {
    let vector = ctx.vectors.get(&stripe)?;
    let mut known = vector.registered_subjects.clone();
    for active in &vector.active_by_modality {
        known.or_inplace(active);
    }
    let words = Bits::from_bitmap(words_for(&known), &known);
    let words = words.as_words().to_vec();
    Some(StripeSubjects { stripe, words })
}

/// Collects counts without repeating equal ones.
#[derive(Default)]
pub(crate) struct DistinctCounts {
    pub(crate) distinct: Vec<SiteCounts>,
    index: HashMap<([u64; SiteCounts::FIELDS], u64), u32>,
}

impl DistinctCounts {
    pub(crate) fn index_of(&mut self, counts: SiteCounts) -> u32 {
        let next = u32::try_from(self.distinct.len()).unwrap_or(u32::MAX);
        let key = (counts.counts(), counts.hwe_mid_p.to_bits());
        *self.index.entry(key).or_insert_with(|| {
            self.distinct.push(counts);
            next
        })
    }
}
