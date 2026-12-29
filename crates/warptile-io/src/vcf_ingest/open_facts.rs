//! Facts of finished windows on their way from the samples to one list per tile.
//!
//! The parser only separates the facts that later windows still need. Everything else waits until
//! the lists are wanted, so that the next lines are parsed meanwhile.

use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;
use warptile_catalog::{
    ColumnarWindow, CoverFact, Fact, cut_stars_at_no_calls, settle_phase, settle_ploidy,
};
use warptile_core::{SubjectStripeId, WindowId};

use super::bulk_stream_types::WindowFactChunk;

pub(super) type Key = (SubjectStripeId, WindowId);
pub(super) type FactMap = BTreeMap<Key, Vec<Fact>>;

/// Facts of some windows, as the samples left them.
#[derive(Default)]
pub(super) struct OpenFacts {
    /// Facts by sample, in the order of the file.
    pub(super) samples: Vec<(SubjectStripeId, Vec<(WindowId, Fact)>)>,
    /// Number of facts in `samples` by tile.
    pub(super) sizes: BTreeMap<Key, usize>,
    /// Facts from lines of windows before.
    pub(super) earlier: FactMap,
    /// Positions with a line.
    pub(super) coverage: BTreeMap<WindowId, BTreeSet<u32>>,
}

impl OpenFacts {
    pub(super) fn new(samples: Vec<(SubjectStripeId, Vec<(WindowId, Fact)>)>) -> Self {
        let mut sizes: BTreeMap<Key, usize> = BTreeMap::new();
        for (stripe, facts) in &samples {
            for same in facts.chunk_by(|(a, _), (b, _)| a == b) {
                if let Some((window, _)) = same.first() {
                    *sizes.entry((*stripe, *window)).or_default() += same.len();
                }
            }
        }
        Self {
            samples,
            sizes,
            ..Self::default()
        }
    }

    /// Takes out the facts of all windows for which `is_open` holds.
    pub(super) fn split_off(&mut self, is_open: impl Fn(WindowId) -> bool + Sync) -> FactMap {
        let mut open = FactMap::new();
        if !self.sizes.keys().any(|(_, window)| is_open(*window)) {
            return open;
        }
        let taken = self.samples.par_iter_mut().map(|(stripe, facts)| {
            let of_open = facts.extract_if(.., |(window, _)| is_open(*window));
            (*stripe, of_open.collect::<Vec<_>>())
        });
        for (stripe, facts) in taken.collect::<Vec<_>>() {
            for (window, fact) in facts {
                open.entry((stripe, window)).or_default().push(fact);
            }
        }
        self.sizes.retain(|(_, window), _| !is_open(*window));
        open
    }

    /// Tiles that get facts.
    pub(super) fn keys(&self) -> impl Iterator<Item = &Key> {
        self.sizes.keys().chain(self.earlier.keys())
    }

    /// Memory of the facts.
    pub(super) fn bytes(&self) -> usize {
        let earlier = self.earlier.values().map(Vec::len);
        let count = self.sizes.values().copied().chain(earlier).sum::<usize>();
        count.saturating_mul(size_of::<(WindowId, Fact)>())
    }

    /// One list per tile.
    ///
    /// Drains per-sample vectors stripe-by-stripe in parallel without pre-allocating every
    /// destination `Vec` while all source `self.samples` buffers are still live (eliminating
    /// the 2x RSS spike during multi-sample flush, #69).
    fn merge(mut self) -> FactMap {
        let mut by_stripe: BTreeMap<SubjectStripeId, Vec<Vec<(WindowId, Fact)>>> = BTreeMap::new();
        for (stripe, facts) in self.samples {
            if !facts.is_empty() {
                by_stripe.entry(stripe).or_default().push(facts);
            }
        }
        let mut earlier_by_stripe: BTreeMap<SubjectStripeId, Vec<(WindowId, Vec<Fact>)>> =
            BTreeMap::new();
        for ((stripe, window), facts) in self.earlier {
            earlier_by_stripe
                .entry(stripe)
                .or_default()
                .push((window, facts));
            by_stripe.entry(stripe).or_default();
        }
        let coverage = &self.coverage;
        let sizes = &self.sizes;
        let per_stripe: Vec<Vec<(Key, Vec<Fact>)>> = by_stripe
            .into_iter()
            .map(|(stripe, samples)| {
                let earlier = earlier_by_stripe.remove(&stripe).unwrap_or_default();
                (stripe, samples, earlier)
            })
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(|(stripe, mut samples, earlier)| {
                let mut stripe_map: BTreeMap<WindowId, Vec<Fact>> = BTreeMap::new();
                // Drain samples from the back so each sample's Vec is freed immediately upon move.
                while let Some(facts) = samples.pop() {
                    let mut iter = facts.into_iter().peekable();
                    while let Some(&(window, _)) = iter.peek() {
                        let same = std::iter::from_fn(|| iter.next_if(|(w, _)| *w == window));
                        let list = stripe_map.entry(window).or_insert_with(|| {
                            let hint = sizes.get(&(stripe, window)).copied().unwrap_or(0);
                            Vec::with_capacity(hint.min(4096))
                        });
                        list.extend(same.map(|(_, fact)| fact));
                    }
                }
                drop(samples);
                for (window, mut facts) in earlier {
                    let list = stripe_map.entry(window).or_default();
                    settle_ploidy(&mut facts, list);
                    if list.len() < facts.len() {
                        std::mem::swap(list, &mut facts);
                    }
                    list.extend(facts);
                    cut_stars_at_no_calls(list);
                }
                let mut items: Vec<(Key, Vec<Fact>)> = stripe_map
                    .into_iter()
                    .map(|(window, facts)| ((stripe, window), facts))
                    .collect();
                items.par_iter_mut().for_each(|((_, window), facts)| {
                    settle_phase(*window, facts);
                    attach_coverage(facts, coverage.get(window));
                });
                items
            })
            .collect();
        self.sizes.clear();
        per_stripe.into_iter().flatten().collect()
    }
}

/// Adds the covered positions to the facts of a tile with bridged runs.
fn attach_coverage(facts: &mut Vec<Fact>, positions: Option<&BTreeSet<u32>>) {
    // One bulk load has one modality.
    let run = facts.iter().find_map(|f| match f {
        Fact::Run(run) => Some((run.subject, run.modality)),
        _ => None,
    });
    let Some((subject, modality)) = run else {
        return;
    };
    facts.extend(positions.into_iter().flatten().map(|&start_0based| {
        Fact::Cover(CoverFact {
            subject,
            modality,
            start_0based,
            end_0based_excl: start_0based.saturating_add(1),
        })
    }));
}

/// Output of the parser for some windows.
pub(super) struct ParsedChunk {
    pub(super) chunk: WindowFactChunk,
    /// Facts that `chunk` does not have yet.
    pub(super) open: OpenFacts,
}

impl ParsedChunk {
    /// Memory of the facts and calls.
    pub(super) fn bytes(&self) -> usize {
        let facts = self.chunk.facts_by_stripe_window.values();
        let facts = facts.map(Vec::capacity).sum::<usize>();
        let columns = self.chunk.columns_by_stripe_window.values();
        let columns = columns.map(ColumnarWindow::bytes).sum::<usize>();
        let facts = facts.saturating_mul(size_of::<Fact>());
        facts
            .saturating_add(columns)
            .saturating_add(self.open.bytes())
    }

    fn finish(self) -> WindowFactChunk {
        let Self { mut chunk, open } = self;
        chunk.facts_by_stripe_window.extend(open.merge());
        chunk
    }
}

/// Completes `chunks`, which follow each other, and joins them as far as they have no tile in
/// common.
pub(super) fn finish_chunks(chunks: Vec<ParsedChunk>) -> Vec<WindowFactChunk> {
    let chunks: Vec<_> = chunks.into_par_iter().map(ParsedChunk::finish).collect();
    let mut joined: Vec<WindowFactChunk> = Vec::with_capacity(1);
    for chunk in chunks {
        let has = |to: &WindowFactChunk, key: &Key| {
            to.facts_by_stripe_window.contains_key(key)
                || to.columns_by_stripe_window.contains_key(key)
        };
        let facts = chunk.facts_by_stripe_window.keys();
        let mut keys = facts.chain(chunk.columns_by_stripe_window.keys());
        match joined.last_mut() {
            Some(to) if !keys.any(|key| has(to, key)) => {
                to.windows.extend(chunk.windows);
                to.facts_by_stripe_window
                    .extend(chunk.facts_by_stripe_window);
                to.columns_by_stripe_window
                    .extend(chunk.columns_by_stripe_window);
                to.record_count = to.record_count.saturating_add(chunk.record_count);
                to.ref_block_count = to.ref_block_count.saturating_add(chunk.ref_block_count);
            }
            _ => joined.push(chunk),
        }
    }
    joined
}
