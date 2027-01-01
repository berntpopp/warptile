//! Compact callability of sparse cohort files.
//!
//! A cohort `VCF` says something about each sample at its own records only. Storing one
//! [`Fact::Band`] per sample and record is exact but huge, so bulk ingest and tile extraction use
//! a [`Fact::Run`] per stretch of equal band plus one shared list of [`Fact::Cover`] positions. A
//! run counts only where a cover of the same modality contains the position.
//!
//! Runs and covers exist in memory only. Tiles store them as covered callability planes, and
//! [`fold_counts`](crate::facts::fold_counts) turns the runs of an edited subject into exact bands.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    ContigId, GlobalSubjectId, LocalSubjectId, ModalitySlot, ReferenceBlockInterval,
    SubjectStripeId, WindowId,
};

use crate::facts::{BandFact, Fact, SlotKind, WindowFact};
use crate::facts_joined::{exact_lines, lines_apart, replace_counts, replace_list};

/// Positions `[start, end)` at which every run of `modality` in the same stripe and window counts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct CoverFact {
    /// First subject of the stripe; a cover belongs to nobody in particular.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Inclusive start.
    pub start_0based: u32,
    /// Exclusive end.
    pub end_0based_excl: u32,
}

impl CoverFact {
    /// Covers `[start, end)` for `stripe`.
    #[must_use]
    pub const fn new(
        stripe: SubjectStripeId,
        modality: ModalitySlot,
        start_0based: u32,
        end_0based_excl: u32,
    ) -> Self {
        Self {
            subject: GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(0)),
            modality,
            start_0based,
            end_0based_excl,
        }
    }
}

/// Covered positions per modality.
#[derive(Debug, Clone, Default)]
pub(crate) struct CoverIndex(BTreeMap<ModalitySlot, Bitmap>);

impl CoverIndex {
    pub(crate) fn new<'a>(facts: impl IntoIterator<Item = &'a Fact>) -> Self {
        let mut index = Self::default();
        for fact in facts {
            if let Fact::Cover(c) = fact {
                let positions = index.0.entry(c.modality).or_default();
                positions.add_range(c.start_0based..c.end_0based_excl);
            }
        }
        index
    }

    /// `true` when the runs of `modality` count at `pos`.
    pub(crate) fn contains(&self, modality: ModalitySlot, pos: u32) -> bool {
        self.0.get(&modality).is_some_and(|c| c.contains(pos))
    }

    pub(crate) fn covered(&self, modality: ModalitySlot) -> Option<&Bitmap> {
        self.0.get(&modality)
    }

    /// First positions of all covered and uncovered stretches.
    pub(crate) fn changes(&self) -> impl Iterator<Item = u32> {
        self.0.values().flat_map(borders)
    }

    /// The maximal covered pieces of `run` as exact bands.
    pub(crate) fn exact_bands(&self, run: &BandFact) -> Vec<BandFact> {
        self.0
            .get(&run.modality)
            .map(|covered| pieces(run, covered))
            .unwrap_or_default()
    }
}

/// First member of every run of consecutive values in `set`, and the value after its last one.
pub(crate) fn borders(set: &Bitmap) -> impl Iterator<Item = u32> {
    set.iter().flat_map(|value| {
        let after = value.saturating_add(1);
        let is_first = value.checked_sub(1).is_none_or(|v| !set.contains(v));
        let first = is_first.then_some(value);
        first
            .into_iter()
            .chain((!set.contains(after)).then_some(after))
    })
}

/// Splits `run` into its maximal intervals inside `positions`.
pub(crate) fn pieces(run: &BandFact, positions: &Bitmap) -> Vec<BandFact> {
    let mut out: Vec<BandFact> = Vec::new();
    let mut cursor = positions.cursor();
    cursor.reset_at_or_after(run.start_0based);
    while let Some(pos) = cursor.current().filter(|&p| p < run.end_0based_excl) {
        match out.last_mut() {
            Some(prev) if prev.end_0based_excl == pos => {
                prev.end_0based_excl = pos.saturating_add(1);
            }
            _ => out.push(BandFact {
                start_0based: pos,
                end_0based_excl: pos.saturating_add(1),
                ..*run
            }),
        }
        cursor.move_next();
    }
    out
}

/// Removes `holes` from `run`.
pub(crate) fn cut(run: &BandFact, holes: &Bitmap) -> Vec<BandFact> {
    let mut out = Vec::new();
    let mut start = run.start_0based;
    for hole in pieces(run, holes) {
        if start < hole.start_0based {
            out.push(BandFact {
                start_0based: start,
                end_0based_excl: hole.start_0based,
                ..*run
            });
        }
        start = hole.end_0based_excl;
    }
    if start < run.end_0based_excl {
        out.push(BandFact {
            start_0based: start,
            ..*run
        });
    }
    out
}

/// Replaces the runs of the `(subject, modality)` pairs in `edited` by exact bands, so that exact
/// removals cancel against them.
pub(crate) fn expand_runs(
    counts: &mut BTreeMap<Fact, i64>,
    edited: &BTreeSet<(GlobalSubjectId, ModalitySlot)>,
) {
    if edited.is_empty() {
        return;
    }
    let lines = exact_lines(counts.keys(), edited);
    replace_counts(counts, lines);
    let index = CoverIndex::new(counts.keys());
    let runs: Vec<BandFact> = counts
        .keys()
        .filter_map(|f| match f {
            Fact::Run(r) if edited.contains(&(r.subject, r.modality)) => Some(*r),
            _ => None,
        })
        .collect();
    for run in runs {
        counts.remove(&Fact::Run(run));
        for band in index.exact_bands(&run) {
            counts.insert(Fact::Band(band), 1);
        }
    }
}

/// Same as [`expand_runs`] for a list of distinct facts.
pub(crate) fn expand_run_list(
    facts: &mut Vec<Fact>,
    edited: &BTreeSet<(GlobalSubjectId, ModalitySlot)>,
) {
    if edited.is_empty() {
        return;
    }
    let lines = exact_lines(facts.iter(), edited);
    let index = CoverIndex::new(facts.iter());
    let mut exact = Vec::new();
    facts.retain(|fact| match fact {
        Fact::Run(r) if edited.contains(&(r.subject, r.modality)) => {
            exact.extend(index.exact_bands(r).into_iter().map(Fact::Band));
            false
        }
        _ => true,
    });
    if !exact.is_empty() {
        replace_list(facts, lines);
        facts.append(&mut exact);
        facts.sort_unstable();
        facts.dedup();
    }
}

/// The positive facts of one callset slot, with runs as exact bands.
pub(crate) fn exact_slot_facts(
    counts: &BTreeMap<Fact, i64>,
    subject: GlobalSubjectId,
    modality: ModalitySlot,
    slot: SlotKind,
) -> Vec<Fact> {
    let index = CoverIndex::new(counts.keys());
    let lines = exact_lines(counts.keys(), &BTreeSet::from([(subject, modality)]));
    let mut out = Vec::new();
    for (fact, _) in counts.iter().filter(|(f, count)| {
        **count > 0 && f.subject() == subject && f.modality() == modality && f.slot() == slot
    }) {
        match fact {
            Fact::Cover(_) => {}
            Fact::Run(run) => out.extend(index.exact_bands(run).into_iter().map(Fact::Band)),
            _ => out.push(*fact),
        }
    }
    replace_list(&mut out, lines);
    out
}

/// Prepares `added` for merging into `base`: runs of either side must not gain the positions that
/// only the other side covers, nor may joined lines of a subject apply to lines of the other side.
pub(crate) fn separate_covers(base: &mut BTreeMap<Fact, i64>, added: &mut Vec<Fact>) {
    let of_base = lines_apart(base.keys(), added.iter());
    let of_added = lines_apart(added.iter(), base.keys());
    replace_counts(base, of_base);
    replace_list(added, of_added);
    let base_cover = CoverIndex::new(base.keys());
    let added_cover = CoverIndex::new(added.iter());
    for modality in ModalitySlot::ALL {
        let (Some(old), Some(new)) = (base_cover.0.get(&modality), added_cover.0.get(&modality))
        else {
            continue;
        };
        let is_run = |f: &Fact| matches!(f, Fact::Run(r) if r.modality == modality);
        let only_new = new.andnot(old);
        if !only_new.is_empty() {
            let runs: Vec<Fact> = base.keys().copied().filter(is_run).collect();
            for fact in runs {
                if let Fact::Run(run) = fact {
                    base.remove(&fact);
                    base.extend(cut(&run, &only_new).into_iter().map(|r| (Fact::Run(r), 1)));
                }
            }
        }
        let only_old = old.andnot(new);
        if !only_old.is_empty() {
            let (runs, mut rest): (Vec<Fact>, Vec<Fact>) = added.drain(..).partition(is_run);
            for fact in runs {
                if let Fact::Run(run) = fact {
                    rest.extend(cut(&run, &only_old).into_iter().map(Fact::Run));
                }
            }
            *added = rest;
        }
    }
}

/// Bands and coverage of one modality as a tile stores them.
pub(crate) struct CoveredBands {
    pub(crate) bands: Vec<BandFact>,
    /// Pieces of each shared run.
    pub(crate) shared: Vec<Vec<BandFact>>,
    /// Absolute covered positions; `None` when the bands are exact everywhere.
    pub(crate) coverage: Option<Bitmap>,
}

/// Combines exact `bands` with `runs`, and with those that many subjects share, that count at
/// `covered` positions only.
///
/// The result covers both the run positions and the exact bands, so runs are cut where only an
/// exact band of somebody else is evidence.
pub(crate) fn combine_bands(
    mut bands: Vec<BandFact>,
    (runs, shared): (&[BandFact], &[BandFact]),
    covered: &Bitmap,
) -> CoveredBands {
    if runs.is_empty() && shared.is_empty() {
        return CoveredBands {
            bands,
            shared: Vec::new(),
            coverage: None,
        };
    }
    let mut exact = Bitmap::new();
    for band in &bands {
        exact.add_range(band.start_0based..band.end_0based_excl);
    }
    let holes = exact.andnot(covered);
    for run in runs {
        if holes.is_empty() {
            bands.push(*run);
        } else {
            bands.extend(cut(run, &holes));
        }
    }
    CoveredBands {
        bands,
        shared: shared.iter().map(|run| cut(run, &holes)).collect(),
        coverage: Some(covered.or(&exact)),
    }
}

/// Coalesces strictly touching same-band intervals of the same `(subject, modality)` when no other
/// interval starts inside the merged span `[prev.start_0based, next.end_0based_excl)`.
///
/// Preserves both maximum-band and later-start-wins overlap semantics.
pub(crate) fn coalesce_bands(mut bands: Vec<BandFact>) -> Vec<BandFact> {
    if bands.len() < 2 {
        return bands;
    }
    bands.sort_unstable_by_key(|b| {
        (
            b.subject,
            b.modality,
            b.start_0based,
            b.end_0based_excl,
            b.band,
        )
    });
    bands.dedup();
    let mut out: Vec<BandFact> = Vec::with_capacity(bands.len());
    let mut prev_shared_start = false;
    let mut iter = bands.into_iter().peekable();
    while let Some(next) = iter.next() {
        let same_slot =
            |a: &BandFact, b: &BandFact| a.subject == b.subject && a.modality == b.modality;
        let next_starts_inside = iter.peek().is_some_and(|after| {
            same_slot(&next, after) && after.start_0based < next.end_0based_excl
        });
        if !prev_shared_start
            && !next_starts_inside
            && let Some(prev) = out.last_mut()
            && same_slot(prev, &next)
            && prev.band == next.band
            && prev.end_0based_excl == next.start_0based
        {
            prev.end_0based_excl = next.end_0based_excl;
            continue;
        }
        prev_shared_start = out
            .last()
            .is_some_and(|prev| same_slot(prev, &next) && prev.start_0based == next.start_0based);
        out.push(next);
    }
    out
}

/// Window-scoped buffer that coalesces touching same-band [`Fact::Band`]s as blocks arrive,
/// bounding peak memory to active windows while preserving overlap semantics.
pub(crate) struct WindowBandCoalescer {
    sorted: bool,
    by_window: BTreeMap<WindowId, Vec<BandFact>>,
}

impl WindowBandCoalescer {
    /// Creates a coalescer that flushes finished windows on the fly when `blocks` is sorted by
    /// `(contig, start_0based)`.
    pub(crate) fn for_blocks(blocks: &[ReferenceBlockInterval]) -> Self {
        Self {
            sorted: blocks.is_sorted_by_key(|b| (b.contig, b.start_0based)),
            by_window: BTreeMap::new(),
        }
    }

    pub(crate) fn push(&mut self, window: WindowId, band: BandFact) {
        self.by_window.entry(window).or_default().push(band);
    }

    /// Emits completed windows strictly before the window containing `(contig, start_0based)`.
    pub(crate) fn flush_before_block(
        &mut self,
        contig: ContigId,
        start_0based: u32,
        out: &mut Vec<WindowFact>,
    ) {
        if !self.sorted {
            return;
        }
        let before = WindowId::from_linear_pos(contig, start_0based).0;
        while let Some((&window, _)) = self.by_window.first_key_value()
            && window < before
        {
            if let Some(bands) = self.by_window.remove(&window) {
                emit_coalesced(window, bands, out);
            }
        }
    }

    /// Emits all remaining buffered windows into `out`.
    pub(crate) fn finish(self, out: &mut Vec<WindowFact>) {
        for (window, bands) in self.by_window {
            emit_coalesced(window, bands, out);
        }
    }
}

fn emit_coalesced(window: WindowId, bands: Vec<BandFact>, out: &mut Vec<WindowFact>) {
    out.extend(
        coalesce_bands(bands)
            .into_iter()
            .map(|band| (window, Fact::Band(band))),
    );
}

#[cfg(test)]
#[path = "facts_runs_tests.rs"]
mod tests;

#[cfg(test)]
mod coalesce_tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use warptile_core::{
        CallabilityBand, CallsetId, PartitionKind, RefBlockAttrs, ReferenceBlockInterval,
    };

    use super::*;
    use crate::facts_differ::{derive_callset_facts, derive_partial_facts};
    use crate::model::CallsetSubmission;

    const MODALITY: ModalitySlot = ModalitySlot::HiFiWgs;

    fn band(start: u32, end: u32, band: CallabilityBand) -> BandFact {
        BandFact {
            subject: GlobalSubjectId(1),
            modality: MODALITY,
            start_0based: start,
            end_0based_excl: end,
            band,
        }
    }

    /// Resolves per-base bands under "later start wins" (`end = end.min(next_start)`).
    fn resolve_later_start_wins(mut bands: Vec<BandFact>, pos: u32) -> Option<CallabilityBand> {
        bands.sort_unstable_by_key(|b| (b.start_0based, b.end_0based_excl, b.band));
        let mut iter = bands.iter().peekable();
        while let Some(cur) = iter.next() {
            let mut end = cur.end_0based_excl;
            if let Some(next) = iter.peek() {
                end = end.min(next.start_0based);
            }
            if cur.start_0based <= pos && pos < end {
                return Some(cur.band);
            }
        }
        None
    }

    #[test]
    fn coalesces_contiguous_same_band_intervals() {
        let input = vec![
            band(100, 150, CallabilityBand::Band3HighPass),
            band(150, 200, CallabilityBand::Band3HighPass),
            band(200, 260, CallabilityBand::Band3HighPass),
            band(260, 300, CallabilityBand::Band1Low),
            band(300, 350, CallabilityBand::Band1Low),
            band(360, 400, CallabilityBand::Band1Low),
        ];
        let got = coalesce_bands(input);
        assert_eq!(
            got,
            vec![
                band(100, 260, CallabilityBand::Band3HighPass),
                band(260, 350, CallabilityBand::Band1Low),
                band(360, 400, CallabilityBand::Band1Low),
            ]
        );
    }

    #[test]
    fn preserves_later_start_wins_on_overlapping_intervals() {
        let cases = [
            // Interval starting inside the first of two touching same-band blocks.
            vec![
                band(100, 150, CallabilityBand::Band3HighPass),
                band(120, 180, CallabilityBand::Band1Low),
                band(150, 200, CallabilityBand::Band3HighPass),
            ],
            // Interval starting inside the second of two touching same-band blocks.
            vec![
                band(100, 150, CallabilityBand::Band3HighPass),
                band(150, 200, CallabilityBand::Band3HighPass),
                band(170, 220, CallabilityBand::Band1Low),
            ],
            // Co-starting interval at the first block's start.
            vec![
                band(100, 120, CallabilityBand::Band1Low),
                band(100, 150, CallabilityBand::Band3HighPass),
                band(150, 200, CallabilityBand::Band3HighPass),
            ],
            // Earlier interval ending inside a touching pair.
            vec![
                band(50, 170, CallabilityBand::Band1Low),
                band(100, 150, CallabilityBand::Band3HighPass),
                band(150, 200, CallabilityBand::Band3HighPass),
            ],
        ];
        for input in cases {
            let got = coalesce_bands(input.clone());
            for pos in 40..230 {
                assert_eq!(
                    resolve_later_start_wins(got.clone(), pos),
                    resolve_later_start_wins(input.clone(), pos),
                    "mismatch at pos {pos}: {input:?} -> {got:?}"
                );
            }
        }
    }

    #[test]
    fn derive_facts_coalesces_ref_blocks_and_phase_observations() {
        let mut sub = CallsetSubmission::new(
            CallsetId(1),
            GlobalSubjectId(1),
            MODALITY,
            PartitionKind::GermlineDiploid,
        );
        let mk = |start, end, band| ReferenceBlockInterval {
            contig: ContigId(0),
            start_0based: start,
            end_0based_excl: end,
            band,
            min_dp: 30,
            min_gq: 40,
            attrs: RefBlockAttrs::default(),
        };
        sub.ref_blocks = vec![
            mk(100, 200, CallabilityBand::Band3HighPass),
            mk(200, 350, CallabilityBand::Band3HighPass),
            mk(350, 500, CallabilityBand::Band3HighPass),
            mk(500, 600, CallabilityBand::Band1Low),
            mk(600, 700, CallabilityBand::Band1Low),
        ];

        let partial = derive_partial_facts(&sub, 10).unwrap();
        let bands: Vec<BandFact> = partial
            .iter()
            .filter_map(|(_, f)| match *f {
                Fact::Band(b) => Some(b),
                _ => None,
            })
            .collect();
        let phases: Vec<_> = partial
            .iter()
            .filter_map(|(_, f)| match *f {
                Fact::Phase(p) => Some((p.start_0based, p.end_0based_excl)),
                _ => None,
            })
            .collect();
        assert_eq!(
            bands,
            vec![
                band(100, 500, CallabilityBand::Band3HighPass),
                band(500, 700, CallabilityBand::Band1Low),
            ]
        );
        // All 5 touching unphased blocks coalesce into 1 intermediate PhaseFact.
        assert_eq!(phases, vec![(100, 700)]);

        let full = derive_callset_facts(&sub, 10).unwrap();
        let full_bands: Vec<BandFact> = full
            .iter()
            .filter_map(|(_, f)| match *f {
                Fact::Band(b) => Some(b),
                _ => None,
            })
            .collect();
        assert_eq!(full_bands, bands);
    }
}
