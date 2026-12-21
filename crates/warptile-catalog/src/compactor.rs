//! 5%-tombstone-threshold single-stripe compactor.
//!
//! [`StripeCompactor`] rewrites exactly one [`SubjectStripeId`] across all windows it touches:
//!
//! 1. folds the stripe's compacted [`WindowStripeState`]s with its drained `MemWAL` entries,
//! 2. drops non-positive counts, facts of tombstoned subjects, and germline facts whose
//!    `(subject, modality)` active bit is clear (identical visibility to the query path),
//! 3. re-classifies every germline allele as Common (`k_stripe >= 512`) or Rare (`< 512`),
//!    reporting promotions and demotions against the previous generation,
//! 4. purges tombstoned slots from the stripe MVCC vector and clears its tombstone bitmap,
//! 5. stamps `generation + 1`.
//!
//! Sibling stripes are never read or written.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, LocalSubjectId, SubjectStripeId, WindowId,
};

use crate::deletion_vectors::StripeMvccVector;
use crate::facts::Fact;
use crate::memwal::{CATALOG_WINDOW, WalEntry};
use crate::stripe_state::{
    AllelePlane, PlaneEntry, WindowStripeState, classify_planes, fold_counts, is_fact_live,
};

/// Compaction request options.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CompactionOptions {
    /// Compact even when the tombstone ratio is below 5%.
    pub force: bool,
}

/// Outcome of the compaction eligibility check.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CompactionDecision {
    /// Stripe left untouched.
    Skip {
        /// Observed tombstone ratio.
        tombstone_ratio: f64,
    },
    /// Stripe will be rewritten.
    Compact {
        /// Observed tombstone ratio.
        tombstone_ratio: f64,
        /// `true` if only the `force` option triggered compaction.
        forced: bool,
    },
}

/// Input of one single-stripe compaction.
#[derive(Debug, Clone)]
pub struct StripeCompactionInput {
    /// Target stripe.
    pub stripe: SubjectStripeId,
    /// Current compaction generation.
    pub current_generation: u64,
    /// Stripe MVCC vector before compaction.
    pub vector: StripeMvccVector,
    /// Existing compacted states of the stripe, by window.
    pub states: BTreeMap<WindowId, WindowStripeState>,
    /// Drained `MemWAL` entries of the stripe (LSN order).
    pub wal_entries: Vec<WalEntry>,
    /// Highest LSN covered by `wal_entries`.
    pub folded_lsn: u64,
}

/// One allele plane transition.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct PlaneChange {
    /// Window.
    pub window: WindowId,
    /// Allele.
    pub allele_uid: AlleleUid,
    /// Previous assignment.
    pub before: PlaneEntry,
    /// New assignment.
    pub after: PlaneEntry,
}

/// Result of a single-stripe compaction.
#[derive(Debug, Clone)]
pub struct StripeCompactionResult {
    /// Compacted stripe.
    pub stripe: SubjectStripeId,
    /// New compaction generation.
    pub generation: u64,
    /// Tombstone ratio before purging.
    pub tombstone_ratio_before: f64,
    /// `true` if forced below threshold.
    pub forced: bool,
    /// Purged MVCC vector.
    pub vector: StripeMvccVector,
    /// Rewritten non-empty window states.
    pub states: BTreeMap<WindowId, WindowStripeState>,
    /// Windows whose state became empty.
    pub removed_windows: Vec<WindowId>,
    /// Subjects purged from the stripe.
    pub purged_subjects: Vec<GlobalSubjectId>,
    /// Rare -> Common transitions.
    pub promoted: Vec<PlaneChange>,
    /// Common -> Rare transitions.
    pub demoted: Vec<PlaneChange>,
    /// Folded fact entries before filtering.
    pub facts_before: u64,
    /// Live facts after compaction.
    pub facts_after: u64,
}

/// Single-stripe compactor with the 5% tombstone threshold.
#[derive(Debug, Clone, Copy, Default)]
pub struct StripeCompactor;

impl StripeCompactor {
    /// Creates a compactor.
    #[must_use]
    pub const fn new() -> Self {
        Self
    }

    /// Evaluates `needs_compaction` (`tombstoned / registered >= 5%`) or `force`.
    #[must_use]
    pub fn decide(
        &self,
        vector: &StripeMvccVector,
        options: CompactionOptions,
    ) -> CompactionDecision {
        let tombstone_ratio = vector.tombstone_ratio();
        if vector.needs_compaction() {
            CompactionDecision::Compact {
                tombstone_ratio,
                forced: false,
            }
        } else if options.force {
            CompactionDecision::Compact {
                tombstone_ratio,
                forced: true,
            }
        } else {
            CompactionDecision::Skip { tombstone_ratio }
        }
    }

    /// Compacts one stripe; returns `None` when the stripe is skipped.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `input` mixes stripes, or [`CoreError::IntegerOverflow`].
    pub fn compact(
        &self,
        input: &StripeCompactionInput,
        options: CompactionOptions,
    ) -> Result<Option<StripeCompactionResult>, CoreError> {
        let CompactionDecision::Compact {
            tombstone_ratio,
            forced,
        } = self.decide(&input.vector, options)
        else {
            return Ok(None);
        };
        validate_input(input)?;
        let generation =
            input
                .current_generation
                .checked_add(1)
                .ok_or(CoreError::IntegerOverflow {
                    context: "compaction generation",
                })?;
        let mut windows: BTreeSet<WindowId> = input.states.keys().copied().collect();
        windows.extend(
            input
                .wal_entries
                .iter()
                .map(|e| e.shard.window)
                .filter(|w| *w != CATALOG_WINDOW),
        );
        let mut result = StripeCompactionResult {
            stripe: input.stripe,
            generation,
            tombstone_ratio_before: tombstone_ratio,
            forced,
            vector: input.vector.clone(),
            states: BTreeMap::new(),
            removed_windows: Vec::new(),
            purged_subjects: Vec::new(),
            promoted: Vec::new(),
            demoted: Vec::new(),
            facts_before: 0,
            facts_after: 0,
        };
        for window in windows {
            compact_window(input, window, generation, &mut result)?;
        }
        let purged = result.vector.purge_tombstones();
        result.purged_subjects = purged
            .iter()
            .filter_map(|raw| u16::try_from(raw).ok())
            .map(|local| {
                GlobalSubjectId::from_stripe_and_local(input.stripe, LocalSubjectId(local))
            })
            .collect();
        Ok(Some(result))
    }
}

fn validate_input(input: &StripeCompactionInput) -> Result<(), CoreError> {
    let foreign_state = input.states.values().any(|s| s.stripe != input.stripe);
    let foreign_wal = input
        .wal_entries
        .iter()
        .any(|e| e.shard.stripe != input.stripe);
    if foreign_state || foreign_wal || input.vector.stripe != input.stripe {
        return Err(CoreError::Codec(format!(
            "compaction input for stripe {} references another stripe",
            input.stripe.0
        )));
    }
    Ok(())
}

fn compact_window(
    input: &StripeCompactionInput,
    window: WindowId,
    generation: u64,
    result: &mut StripeCompactionResult,
) -> Result<(), CoreError> {
    let previous = input.states.get(&window);
    let counts = fold_counts(
        previous.map(|s| &s.facts),
        window,
        input
            .wal_entries
            .iter()
            .filter(|e| e.shard.window == window),
    );
    let before = u64::try_from(counts.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "compaction fact count",
    })?;
    result.facts_before = result.facts_before.saturating_add(before);
    let live: BTreeMap<Fact, i64> = counts
        .into_iter()
        .filter(|(fact, count)| *count > 0 && is_fact_live(fact, Some(&input.vector)))
        .map(|(fact, _)| (fact, 1))
        .collect();
    let planes = classify_planes(&live);
    if let Some(prev) = previous {
        record_plane_changes(window, &prev.planes, &planes, result);
    }
    if live.is_empty() {
        result.removed_windows.push(window);
        return Ok(());
    }
    let after = u64::try_from(live.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "compaction fact count",
    })?;
    result.facts_after = result.facts_after.saturating_add(after);
    result.states.insert(
        window,
        WindowStripeState {
            window,
            stripe: input.stripe,
            generation,
            folded_lsn: input.folded_lsn,
            facts: live,
            planes,
        },
    );
    Ok(())
}

fn record_plane_changes(
    window: WindowId,
    before: &BTreeMap<AlleleUid, PlaneEntry>,
    after: &BTreeMap<AlleleUid, PlaneEntry>,
    result: &mut StripeCompactionResult,
) {
    for (allele, old) in before {
        let Some(new) = after.get(allele) else {
            continue;
        };
        let change = PlaneChange {
            window,
            allele_uid: *allele,
            before: *old,
            after: *new,
        };
        match (old.plane, new.plane) {
            (AllelePlane::Rare, AllelePlane::Common) => result.promoted.push(change),
            (AllelePlane::Common, AllelePlane::Rare) => result.demoted.push(change),
            _ => {}
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use warptile_core::{AllelePayload, ContigId, CoordSystemDigest, LocusAnchor, ModalitySlot};

    use super::*;
    use crate::facts::{CallFact, SlotKind};
    use crate::memwal::WalShardKey;

    fn test_allele(pos: u32) -> AlleleUid {
        let coord = CoordSystemDigest::from_descriptor("test");
        let anchor = LocusAnchor::Linear {
            contig: ContigId(1),
            pos_0based: pos,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: b"T".to_vec(),
        };
        AlleleUid::compute(coord, &anchor, &payload)
    }

    fn call_fact(stripe: u32, local: u16, allele: AlleleUid) -> Fact {
        Fact::Call(CallFact {
            allele_uid: allele,
            subject: GlobalSubjectId::from_stripe_and_local(
                SubjectStripeId(stripe),
                LocalSubjectId(local),
            ),
            modality: ModalitySlot::HiFiWgs,
            slot: SlotKind::Germline,
            dosage: 1,
            hom: false,
            phased: false,
            pass: true,
            gq: 40,
            somatic: false,
            somatic_vaf: None,
            heteroplasmy: None,
        })
    }

    #[test]
    fn rare_to_common_promotion_and_foreign_stripe_rejection() {
        let stripe = SubjectStripeId(3);
        let win = WindowId {
            contig: ContigId(1),
            window_idx: 0,
        };
        let allele = test_allele(500);
        let mut vec = StripeMvccVector::new(stripe);
        let mut prev_facts = BTreeMap::new();
        for i in 0_u16..510 {
            vec.activate(LocalSubjectId(i), ModalitySlot::HiFiWgs);
            prev_facts.insert(call_fact(3, i, allele), 1);
        }
        let prev_state = WindowStripeState {
            window: win,
            stripe,
            generation: 1,
            folded_lsn: 510,
            planes: classify_planes(&prev_facts),
            facts: prev_facts,
        };
        assert_eq!(prev_state.planes[&allele].plane, AllelePlane::Rare);

        let mut wal_entries = Vec::new();
        for i in 510_u16..515 {
            vec.activate(LocalSubjectId(i), ModalitySlot::HiFiWgs);
            let f = call_fact(3, i, allele);
            wal_entries.push(WalEntry {
                lsn: u64::from(i) + 1,
                shard: WalShardKey {
                    window: win,
                    stripe,
                },
                record: f.to_record(win, 1).unwrap(),
            });
        }
        let input = StripeCompactionInput {
            stripe,
            current_generation: 1,
            vector: vec,
            states: BTreeMap::from([(win, prev_state)]),
            wal_entries,
            folded_lsn: 515,
        };
        let res = StripeCompactor::new()
            .compact(&input, CompactionOptions { force: true })
            .unwrap()
            .unwrap();
        assert_eq!(res.promoted.len(), 1);
        assert_eq!(res.promoted[0].before.plane, AllelePlane::Rare);
        assert_eq!(res.promoted[0].after.plane, AllelePlane::Common);
        assert_eq!(res.promoted[0].after.k_stripe, 515);

        // Mismatched vector stripe must be rejected.
        let mut bad = input;
        bad.vector = StripeMvccVector::new(SubjectStripeId(9));
        assert!(matches!(
            StripeCompactor::new().compact(&bad, CompactionOptions { force: true }),
            Err(CoreError::Codec(_))
        ));
    }
}
