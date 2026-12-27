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

use croaring::Bitmap;
use serde::{Deserialize, Serialize};
use warptile_core::{GlobalSubjectId, LocalSubjectId, ModalitySlot, SubjectStripeId};

use crate::facts::{BandFact, Fact, SlotKind};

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
fn pieces(run: &BandFact, positions: &Bitmap) -> Vec<BandFact> {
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
fn cut(run: &BandFact, holes: &Bitmap) -> Vec<BandFact> {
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
    out
}

/// Prepares `added` for merging into `base`: runs of either side must not gain the positions that
/// only the other side covers.
pub(crate) fn separate_covers(base: &mut BTreeMap<Fact, i64>, added: &mut Vec<Fact>) {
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

#[cfg(test)]
#[path = "facts_runs_tests.rs"]
mod tests;
