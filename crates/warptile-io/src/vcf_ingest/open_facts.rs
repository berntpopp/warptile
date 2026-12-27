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
    fn merge(self) -> FactMap {
        // Facts take much memory, so the lists get their final size at once.
        let lists = self.sizes.into_iter();
        let mut merged: FactMap = lists
            .map(|(key, count)| (key, Vec::with_capacity(count)))
            .collect();
        for (stripe, facts) in self.samples {
            let mut facts = facts.into_iter().peekable();
            while let Some(&(window, _)) = facts.peek() {
                let same = std::iter::from_fn(|| facts.next_if(|(w, _)| *w == window));
                let list = merged.entry((stripe, window)).or_default();
                list.extend(same.map(|(_, fact)| fact));
            }
        }
        for (key, mut facts) in self.earlier {
            let list = merged.entry(key).or_default();
            settle_ploidy(&mut facts, list);
            if list.len() < facts.len() {
                std::mem::swap(list, &mut facts);
            }
            list.extend(facts);
            cut_stars_at_no_calls(list);
        }
        merged.par_iter_mut().for_each(|((_, window), facts)| {
            settle_phase(*window, facts);
            attach_coverage(facts, self.coverage.get(window));
        });
        merged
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
