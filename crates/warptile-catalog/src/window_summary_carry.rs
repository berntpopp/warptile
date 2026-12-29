//! Window summaries when the data of erased people leaves a tile.
//!
//! The tile gets another name and the counts of everybody who is left stay. So the summary needs a
//! new digest for that stripe, and no genotypes have to be read. Alleles that only the erased people
//! had must not stay in it.

use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;
use warptile_core::{AlleleUid, CoreError, SubjectStripeId, VariantClass, WindowId};

use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::engine_repack::{SUMMARIES, SUMMARY_EXTENSION};
use crate::facts::allele_scan_locus;
use crate::frame::len_u64;
use crate::manifest::{StripeStateRef, WindowSummaryRef};
use crate::packed::Packer;
use crate::query::QueryContext;
use crate::window_summary::{
    DistinctCounts, Inputs, WindowSummary, allele_list_digest, allele_mark, registered,
};
use crate::window_summary_add::add_alleles;
use crate::window_summary_extend::{Before, find_marked};
use crate::window_summary_stripes::stripe_digest;

/// The alleles of a window that must have a row, ordered by position and identifier.
pub(crate) type Listed<'a> = &'a (dyn Fn(WindowId) -> Vec<AlleleUid> + Sync);

/// A stripe after people were removed from its tiles, before the commit.
pub(crate) struct ScrubbedStripe<'a> {
    pub(crate) stripe: SubjectStripeId,
    pub(crate) vector: &'a StripeMvccVector,
    pub(crate) tiles: &'a [(WindowId, StripeStateRef)],
    /// Alleles that the tiles no longer name.
    pub(crate) pruned: &'a BTreeSet<AlleleUid>,
}

impl WarptileEngine {
    /// Uploads the summaries of the windows of `scrubbed` whose current one can be carried over.
    ///
    /// # Errors
    /// Returns storage or decoding errors.
    pub(crate) async fn carry_window_summaries(
        &self,
        scrubbed: &ScrubbedStripe<'_>,
        listed: Listed<'_>,
    ) -> Result<Vec<(WindowId, WindowSummaryRef)>, CoreError> {
        let mut vectors = self.vectors.clone();
        vectors.insert(scrubbed.stripe, scrubbed.vector.clone());
        let mut pruned: BTreeMap<WindowId, Vec<AlleleUid>> = BTreeMap::new();
        for uid in scrubbed.pruned {
            if let Some((contig, pos)) = allele_scan_locus(uid) {
                let window = WindowId::from_linear_pos(contig, pos).0;
                pruned.entry(window).or_default().push(*uid);
            }
        }
        let (store, limits) = self.packing();
        let mut packer = Packer::new(store, SUMMARIES.to_owned(), SUMMARY_EXTENSION, limits);
        let batch = rayon::current_num_threads().saturating_mul(4).max(1);
        for tiles in scrubbed.tiles.chunks(batch) {
            let carried = tiles.par_iter().map(|(window, tile)| {
                let gone = pruned.get(window).map(Vec::as_slice).unwrap_or_default();
                let alleles = listed(*window);
                let summary = self.carry(&vectors, *window, tile, (&alleles, gone))?;
                Ok((*window, summary))
            });
            let carried: Vec<_> = carried.collect::<Result<_, CoreError>>()?;
            for (window, bytes) in carried {
                let Some(bytes) = bytes else { continue };
                let byte_len = len_u64(bytes.len(), "window summary length")?;
                packer.add((window, byte_len), &[&bytes]).await?;
            }
        }
        let mut out = Vec::new();
        for ((window, byte_len), keys) in packer.finish().await? {
            out.extend(keys.into_iter().map(|object_key| {
                let summary = WindowSummaryRef {
                    object_key,
                    byte_len,
                    deltas: Vec::new(),
                };
                (window, summary)
            }));
        }
        Ok(out)
    }

    /// The summary of `window` once `tile` is stored and the stripes have `vectors`. `None` if the
    /// stored one is not right for the store as it is now.
    fn carry(
        &self,
        vectors: &BTreeMap<SubjectStripeId, StripeMvccVector>,
        window: WindowId,
        tile: &StripeStateRef,
        (listed, gone): (&[AlleleUid], &[AlleleUid]),
    ) -> Result<Option<Vec<u8>>, CoreError> {
        let Some((summary, now, _)) = self.read_window_summary(window, VariantClass::Snv)? else {
            return Ok(None);
        };
        // The reader adds later people, whose alleles may have no row.
        let has_later = !now.later.is_empty();
        if !now.is_same || !(has_later || summary.lists(&allele_list_digest(listed))) {
            return Ok(None);
        }
        let (Inputs::Stripes(digest, stripes), Some(track)) = (&summary.inputs, &summary.track)
        else {
            return Ok(None);
        };
        let ctx = QueryContext {
            vectors,
            ..self.query_context()
        };
        let mut inputs = stripes.clone();
        for known in &mut inputs {
            if known.subjects.stripe != tile.stripe {
                continue;
            }
            let Some(left) = registered(ctx, tile.stripe) else {
                return Ok(None);
            };
            // Those who are gone must not stay in the mask, as their place could be given again.
            let words = known.subjects.words.iter_mut().enumerate();
            for (i, word) in words {
                *word &= left.words.get(i).copied().unwrap_or(0);
            }
            while known.subjects.words.last() == Some(&0) {
                known.subjects.words.pop();
            }
            let name = tile.data_key();
            let digest = stripe_digest(ctx, window, summary.modalities, &known.subjects, &name)?;
            let Some((digest, _)) = digest else {
                return Ok(None);
            };
            known.digest = digest;
        }

        let mut alleles = Vec::with_capacity(listed.len());
        add_alleles(window, listed.iter().chain(gone), &mut alleles);
        let uids: Vec<AlleleUid> = alleles.iter().map(|a| a.1).collect();
        let Some((rows, others)) = find_marked(&summary, &uids) else {
            return Ok(None);
        };
        if !(has_later || others.is_empty()) {
            return Ok(None);
        }
        let mut counts = DistinctCounts::default();
        let (mut kept, mut row_of) = (Vec::new(), Vec::new());
        let mut without_row = BTreeSet::new();
        for ((pos, uid), row) in alleles.iter().zip(rows) {
            let Before::Stored(row) = row else {
                without_row.insert(*uid);
                continue;
            };
            let row = usize::try_from(row).ok();
            let Some(row) = row.and_then(|row| summary.distinct().get(row)) else {
                return Ok(None);
            };
            // Somebody in another stripe may have it. Otherwise it counts like one nobody ever had.
            if gone.contains(uid) && *row == track.counts_at(*pos) {
                without_row.insert(*uid);
                continue;
            }
            kept.push(*uid);
            row_of.push(counts.index_of(*row));
        }
        let listed = listed.iter().filter(|uid| !without_row.contains(uid));
        let summary = WindowSummary {
            inputs: Inputs::Stripes(*digest, inputs),
            alleles: allele_list_digest(&kept),
            listed: allele_list_digest(listed),
            modalities: summary.modalities,
            untiled: Vec::new(),
            marks: kept.iter().map(allele_mark).collect(),
            track: summary.track.clone(),
            distinct: counts.distinct,
            row_of,
        };
        summary.encode().map(Some)
    }
}
