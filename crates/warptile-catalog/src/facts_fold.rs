//! Folding of uncompacted `MemWAL` deltas over the facts of a compacted tile.

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{GlobalSubjectId, ModalitySlot, WindowId};

use crate::deletion_vectors::StripeMvccVector;
use crate::facts::{Fact, SlotKind};
use crate::facts_joined::{lines_apart, replace_counts, replace_list};
use crate::facts_runs::{expand_run_list, expand_runs};
use crate::memwal::WalEntry;

/// Adds `sign` to the count of `fact`, removing zero counts.
pub fn apply_fact_delta(counts: &mut BTreeMap<Fact, i64>, fact: Fact, sign: i64) {
    let entry = counts.entry(fact).or_insert(0);
    *entry = entry.saturating_add(sign);
    if *entry == 0 {
        counts.remove(&fact);
    }
}

/// Folds `base` counts with the fact-bearing `wal` entries of `window`.
#[must_use]
pub fn fold_counts<'a>(
    base: Option<&BTreeMap<Fact, i64>>,
    window: WindowId,
    wal: impl Iterator<Item = &'a WalEntry>,
) -> BTreeMap<Fact, i64> {
    let mut counts = base.cloned().unwrap_or_default();
    apply_wal(&mut counts, window, wal);
    counts
}

/// Folds distinct `base` facts with the fact-bearing `wal` entries of `window`, returning the facts
/// with a positive count in ascending order.
///
/// Without `phase`, `base` must have been extracted without phase, and the result has none either.
pub(crate) fn fold_facts<'a>(
    mut base: Vec<Fact>,
    window: WindowId,
    wal: impl Iterator<Item = &'a WalEntry>,
    phase: bool,
) -> Vec<Fact> {
    let mut deltas = window_deltas(window, wal);
    if !phase {
        deltas.retain_mut(|(fact, _)| fact.drop_order());
    }
    expand_run_list(&mut base, &edited_slots(&deltas));
    let apart = lines_apart(base.iter(), deltas.iter().map(|(fact, _)| fact));
    replace_list(&mut base, apart);
    let mut signed: Vec<(Fact, i64)> = base.into_iter().map(|f| (f, 1)).collect();
    signed.extend(deltas);
    signed.sort_unstable_by_key(|&(fact, _)| fact);
    signed
        .chunk_by(|a, b| a.0 == b.0)
        .filter(|run| run.iter().map(|(_, sign)| sign).sum::<i64>() > 0)
        .filter_map(|run| run.first().map(|(fact, _)| *fact))
        .collect()
}

/// Applies the fact-bearing `wal` entries of `window` to `counts` in place.
pub(crate) fn apply_wal<'a>(
    counts: &mut BTreeMap<Fact, i64>,
    window: WindowId,
    wal: impl Iterator<Item = &'a WalEntry>,
) {
    let deltas = window_deltas(window, wal);
    expand_runs(counts, &edited_slots(&deltas));
    let apart = lines_apart(counts.keys(), deltas.iter().map(|(fact, _)| fact));
    replace_counts(counts, apart);
    for (fact, sign) in deltas {
        apply_fact_delta(counts, fact, sign);
    }
}

/// Signed facts of `window` among `wal`.
fn window_deltas<'a>(
    window: WindowId,
    wal: impl Iterator<Item = &'a WalEntry>,
) -> Vec<(Fact, i64)> {
    wal.filter_map(|entry| Fact::from_record(&entry.record))
        .filter_map(|(w, fact, sign)| (w == window).then_some((fact, sign)))
        .collect()
}

/// Subjects and modalities that lose a band or a single copy, whose runs must therefore become exact.
fn edited_slots(deltas: &[(Fact, i64)]) -> BTreeSet<(GlobalSubjectId, ModalitySlot)> {
    deltas
        .iter()
        .filter(|(fact, sign)| {
            *sign < 0 && matches!(fact, Fact::Band(_) | Fact::Ploidy(_) | Fact::Phase(_))
        })
        .map(|(fact, _)| (fact.subject(), fact.modality()))
        .collect()
}

/// Returns `true` if `fact` is visible under the stripe MVCC vector.
#[must_use]
pub fn is_fact_live(fact: &Fact, vector: Option<&StripeMvccVector>) -> bool {
    let Some(vector) = vector else {
        return false;
    };
    if matches!(fact, Fact::Cover(_)) {
        return true;
    }
    let local = fact.subject().local_id();
    if vector.is_tombstoned(local) {
        return false;
    }
    match fact.slot() {
        SlotKind::Germline => vector.is_active(local, fact.modality()),
        SlotKind::Somatic => true,
    }
}

/// Effective live facts: positive folded count and visible under `vector`.
#[must_use]
pub fn live_facts(counts: &BTreeMap<Fact, i64>, vector: Option<&StripeMvccVector>) -> Vec<Fact> {
    counts
        .iter()
        .filter(|(f, c)| **c > 0 && is_fact_live(f, vector))
        .map(|(f, _)| *f)
        .collect()
}
