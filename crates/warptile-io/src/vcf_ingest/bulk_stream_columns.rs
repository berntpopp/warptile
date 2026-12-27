//! Windows of genotype-only lines on their way to per-allele columns.
//!
//! A window is collected as compact lines. When all of its lines qualify it is queued and later
//! transposed together with other windows in parallel; otherwise its lines go through the general
//! per-sample path. Both paths share the deletions that reach into later windows.

use std::collections::BTreeMap;

use rayon::prelude::*;
use warptile_catalog::{
    ColumnarWindow, Fact, OwnFact, StarFact, cut_stars_at_no_calls, settle_phase, split_by_window,
};
use warptile_core::{CoreError, SpanningDeletionInterval, SubjectStripeId, WindowId};

use super::super::bulk::{LineContext, ParsedLine, process_batch};
use super::super::bulk_stream_types::WindowFactChunk;
use super::super::columns::{ListedWindow, TransposedWindow, can_transpose, transpose};
use super::super::open_facts::{FactMap, OpenFacts, ParsedChunk};
use super::super::own_calls::COMPLETE;
use super::super::sample_slots::SampleSlots;
use super::super::sv::{called_ploidy, compute_spanning_deletion};
use super::StreamChunkState;

/// Number of windows, and of listed cells and lines, that are queued before the waiting windows are
/// transposed. Much of the work on a window needs one thread, so that all threads must have some.
fn queue_limits() -> (usize, usize) {
    let threads = rayon::current_num_threads();
    (threads.clamp(8, 64) * 2, threads.clamp(3, 32) * 1_000_000)
}

/// Deletions of `lines` that reach beyond `window`, one interval per carrier.
fn crossing_deletions(
    lines: &[ParsedLine<'_>],
    window: WindowId,
) -> Vec<(u32, SpanningDeletionInterval)> {
    let mut out = Vec::new();
    for line in lines {
        for alt in &line.site.precomputed_alts {
            let Some(span) = compute_spanning_deletion(&line.site, alt, false, 2) else {
                continue;
            };
            if u64::from(span.end_0based_excl) <= window.end_pos_0based() {
                continue;
            }
            for cell in line.all_cells().iter() {
                let Some(gt) = cell.gt.call() else { continue };
                if gt.alt_dosage_for(alt.alt_idx_1based) > 0 {
                    let mut span = span;
                    span.is_hom = gt.is_hom_alt(alt.alt_idx_1based);
                    span.called_ploidy = called_ploidy(&line.site, gt.called_ploidy());
                    out.push((cell.sample, span));
                }
            }
        }
    }
    out
}

/// Columnar side of the stream state.
#[derive(Default)]
pub(super) struct ColumnQueue {
    /// Set when the input may be stored as columns.
    pub(super) slots: Option<SampleSlots>,
    /// Lines of the current window, as long as all of them qualify.
    current: Vec<ParsedLine<'static>>,
    /// The current window takes the general path.
    general: bool,
    waiting: Vec<ListedWindow>,
    waiting_cells: usize,
    /// Facts of windows without lines.
    facts: FactMap,
}

impl StreamChunkState {
    /// Takes the lines of one window; `lines` all belong to the current window.
    pub(super) fn add_lines(
        &mut self,
        mut lines: Vec<ParsedLine<'_>>,
        ctx: LineContext<'_>,
    ) -> Result<(), CoreError> {
        self.store_own_calls(&mut lines)?;
        let listed = |l: &ParsedLine<'_>| l.listed_cells().is_some();
        if self.columns.slots.is_some() && !self.columns.general && lines.iter().all(listed) {
            let detached = lines.into_iter().filter_map(ParsedLine::detach);
            self.columns.current.extend(detached);
            return Ok(());
        }
        self.leave_columns(ctx)?;
        self.process_lines(lines, ctx)
    }

    /// Adds the calls that differ on the line of an allele to the facts of its window. A window sees
    /// its records in parts, which could not tell.
    fn store_own_calls(&mut self, lines: &mut [ParsedLine<'_>]) -> Result<(), CoreError> {
        for line in lines {
            for own in line.own.iter().filter(|o| o.first && o.copies < COMPLETE) {
                let index = usize::try_from(own.sample).unwrap_or(usize::MAX);
                let alts = line.site.precomputed_alts.iter();
                let alt = { alts }.find(|a| a.alt_idx_1based == own.alt);
                let (Some(meta), Some(alt)) = (self.callsets_meta.get(index), alt) else {
                    continue;
                };
                let window = WindowId::from_linear_pos(line.site.contig, alt.pos_0based).0;
                let key = (meta.subject.stripe_id()?, window);
                self.spillover
                    .entry(key)
                    .or_default()
                    .push(Fact::Own(OwnFact {
                        subject: meta.subject,
                        modality: meta.modality,
                        allele_uid: alt.allele_uid,
                        copies: own.copies,
                    }));
            }
            if self.storage_profile.is_locus_only() {
                // Only capsules need the records.
                line.own.clear();
            }
        }
        Ok(())
    }

    /// Sends the current window to the general path.
    fn leave_columns(&mut self, ctx: LineContext<'_>) -> Result<(), CoreError> {
        self.columns.general = true;
        let lines = std::mem::take(&mut self.columns.current);
        self.process_lines(lines, ctx)
    }

    fn process_lines(
        &mut self,
        lines: Vec<ParsedLine<'_>>,
        ctx: LineContext<'_>,
    ) -> Result<(), CoreError> {
        if lines.is_empty() {
            return Ok(());
        }
        self.note_coverage(&lines);
        let lines: Vec<_> = lines.into_iter().map(ParsedLine::without_planes).collect();
        process_batch(&lines, ctx, true, &mut self.capsules, &mut self.run_states)
    }

    /// Completes the current window. Returns `false` when it must be flushed by the general path.
    pub(super) fn queue_window(
        &mut self,
        contig_end: bool,
        ctx: LineContext<'_>,
    ) -> Result<bool, CoreError> {
        let was_general = std::mem::take(&mut self.columns.general);
        let window = self.active_windows.first().copied();
        let (Some(window), false) = (window, self.columns.current.is_empty()) else {
            return Ok(false);
        };
        debug_assert!(!was_general);
        let has_calls = |(key, facts): (&(SubjectStripeId, WindowId), &Vec<Fact>)| {
            key.1 == window
                && facts
                    .iter()
                    .any(|f| matches!(f, Fact::Call(_) | Fact::Phase(_)))
        };
        if !can_transpose(&self.columns.current, window) || self.spillover.iter().any(has_calls) {
            self.leave_columns(ctx)?;
            self.columns.general = false;
            return Ok(false);
        }
        let lines = std::mem::take(&mut self.columns.current);
        let mut spilled = BTreeMap::new();
        let ready = self
            .spillover
            .keys()
            .copied()
            .filter(|(_, w)| w.contig == window.contig && w.window_idx <= window.window_idx);
        for key in ready.collect::<Vec<_>>() {
            let Some(facts) = self.spillover.remove(&key) else {
                continue;
            };
            if key.1 == window {
                spilled.insert(key.0, facts);
            } else {
                self.columns.facts.entry(key).or_default().extend(facts);
            }
        }
        self.pass_on_deletions(&lines, window)?;
        if contig_end {
            let is_ready = |key: &&(SubjectStripeId, WindowId)| key.1.contig == window.contig;
            for key in self
                .spillover
                .keys()
                .filter(is_ready)
                .copied()
                .collect::<Vec<_>>()
            {
                if let Some(facts) = self.spillover.remove(&key) {
                    self.columns.facts.entry(key).or_default().extend(facts);
                }
            }
        }
        self.active_windows.clear();
        let cells = lines.iter().filter_map(|l| Some(l.samples.list()?.len()));
        let size = cells.sum::<usize>().saturating_add(lines.len());
        self.columns.waiting_cells = self.columns.waiting_cells.saturating_add(size);
        self.columns.waiting.push(ListedWindow {
            window,
            lines,
            spilled,
        });
        Ok(true)
    }

    /// Hands the deletions that leave `window` to the windows they reach.
    fn pass_on_deletions(
        &mut self,
        lines: &[ParsedLine<'_>],
        window: WindowId,
    ) -> Result<(), CoreError> {
        for (sample, del) in crossing_deletions(lines, window) {
            let index = usize::try_from(sample).unwrap_or(usize::MAX);
            let (Some(run), Some(meta)) = (
                self.run_states.get_mut(index),
                self.callsets_meta.get(index),
            ) else {
                continue;
            };
            run.note_deletion(del.contig, del.end_0based_excl);
            let stripe = meta.subject.stripe_id()?;
            for (w, start_0based, end_0based_excl) in
                split_by_window(del.contig, del.start_0based, del.end_0based_excl)?
            {
                if w != window {
                    let facts = self.spillover.entry((stripe, w)).or_default();
                    facts.push(Fact::Star(StarFact {
                        subject: meta.subject,
                        modality: meta.modality,
                        start_0based,
                        end_0based_excl,
                        is_hom: del.is_hom,
                        origin_allele: del.origin_allele,
                        written_first: false,
                        called_ploidy: del.called_ploidy,
                    }));
                }
            }
        }
        Ok(())
    }

    /// Transposes and emits the queued windows if there are enough of them, or at the end.
    pub(super) fn emit_queued<F: FnMut(ParsedChunk) -> Result<(), CoreError>>(
        &mut self,
        at_end: bool,
        ctx: LineContext<'_>,
        on_chunk: &mut F,
    ) -> Result<(), CoreError> {
        let queue = &mut self.columns;
        let (windows, cells) = queue_limits();
        let full = queue.waiting_cells >= cells || queue.waiting.len() >= windows;
        let nothing = queue.waiting.is_empty() && queue.facts.is_empty();
        let Some(slots) = queue
            .slots
            .as_ref()
            .filter(|_| !nothing && (full || at_end))
        else {
            return Ok(());
        };
        queue.waiting_cells = 0;
        let waiting = std::mem::take(&mut queue.waiting);
        let mut facts = std::mem::take(&mut queue.facts);
        for ((_, window), facts) in &mut facts {
            cut_stars_at_no_calls(facts);
            settle_phase(*window, facts);
        }
        let capsules = &self.capsules;
        let template = |sample: u32| {
            let (_, capsule) = capsules.get(usize::try_from(sample).ok()?)?;
            Some(capsule.clone())
        };
        let done: Vec<TransposedWindow> = waiting
            .into_par_iter()
            .map(|w| transpose(w, slots, ctx, &template))
            .collect::<Result<_, _>>()?;

        let mut windows: Vec<WindowId> = facts.keys().map(|&(_, w)| w).collect();
        let mut columns: BTreeMap<(SubjectStripeId, WindowId), ColumnarWindow> = BTreeMap::new();
        let (mut record_count, mut ref_block_count) = (0_usize, 0_usize);
        for item in done {
            windows.push(item.window);
            record_count = record_count.saturating_add(item.record_count);
            ref_block_count = ref_block_count.saturating_add(item.ref_block_count);
            let stripes = item.stripes.into_iter();
            columns.extend(stripes.map(|(stripe, c)| ((stripe, item.window), c)));
        }
        windows.sort_unstable();
        windows.dedup();
        let chunk = WindowFactChunk {
            chunk_index: 0,
            windows,
            facts_by_stripe_window: facts,
            columns_by_stripe_window: columns,
            record_count,
            ref_block_count,
            callsets_meta: None,
        };
        let open = OpenFacts::default();
        self.emit_chunk(ParsedChunk { chunk, open }, on_chunk)
    }
}
