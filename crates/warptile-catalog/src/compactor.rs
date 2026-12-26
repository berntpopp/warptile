//! 5%-tombstone-threshold and L0-backpressure single-stripe `.wtl` compactor.
//!
//! [`StripeCompactor`] rewrites **only** the target [`SubjectStripeId`] into binary `.wtl`
//! [`warptile_stripe::SuperTile`] objects across its touched `64 kb` windows:
//!
//! 1. folds existing cold `.wtl` facts of the stripe with its `MemWAL` shard deltas,
//! 2. purges non-positive counts, tombstoned subjects, and inactive germline modality slots,
//! 3. encodes real `.wtl` Super-Tiles (`WBSI` callability, `WCMP`/`WRAR` Common/Rare planes,
//!    `WSDP` spanning deletions, `WWIT` witnesses, `BoundaryIndex`, `WSOM` somatic planes),
//! 4. classifies Common (`k_stripe >= 512`) vs. Rare (`< 512`) alleles and reports promotions and
//!    demotions against the previous generation,
//! 5. purges tombstoned slots from the [`StripeMvccVector`] and increments `generation + 1`.
//!
//! Sibling stripes are never read or rewritten.

use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, LocalSubjectId, SubjectStripeId, WindowId,
};

use crate::deletion_vectors::StripeMvccVector;
use crate::facts::{Fact, apply_fact_delta, is_fact_live};
use crate::facts_fold::apply_wal;
use crate::facts_runs::separate_covers;
use crate::frame::len_u64;
use crate::memwal::{CATALOG_WINDOW, WalEntry};
use crate::model::{AllelePlane, PlaneEntry};
use crate::slot_swaps::{SlotSwaps, SwapCount};
use crate::tile_codec::{EncodedStripeTile, TileBuildOptions, build_wtl_supertile_with_options};

/// Compaction request options.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CompactionOptions {
    /// Compact even when the tombstone ratio is below 5% (used for explicit force and L0 backpressure).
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
    /// Stripe will be rewritten into new `.wtl` Super-Tiles.
    Compact {
        /// Observed tombstone ratio.
        tombstone_ratio: f64,
        /// `true` if only the `force` option triggered compaction.
        forced: bool,
    },
}

/// Input of one single-stripe `.wtl` compaction.
#[derive(Debug, Clone)]
pub struct StripeCompactionInput {
    /// Target stripe.
    pub stripe: SubjectStripeId,
    /// Current compaction generation.
    pub current_generation: u64,
    /// Stripe MVCC vector before compaction.
    pub vector: StripeMvccVector,
    /// Existing cold-tier facts extracted from the stripe's `.wtl` tiles, keyed by window.
    pub base_facts: BTreeMap<WindowId, BTreeMap<Fact, i64>>,
    /// Previous Common/Rare plane assignments per window (for promotion/demotion reporting).
    pub previous_planes: BTreeMap<WindowId, BTreeMap<AlleleUid, PlaneEntry>>,
    /// `MemWAL` entries of the stripe up to `folded_lsn` (LSN order).
    pub wal_entries: Vec<WalEntry>,
    /// Highest LSN covered by `wal_entries`.
    pub folded_lsn: u64,
}

/// One allele plane transition across compaction generations.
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

/// Result of a single-stripe `.wtl` compaction.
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
    /// Newly encoded binary `.wtl` Super-Tile payloads by window. The engine stores each tile as
    /// soon as it is encoded and leaves this empty.
    pub tiles: BTreeMap<WindowId, EncodedStripeTile>,
    /// Windows whose state became empty after purging.
    pub removed_windows: Vec<WindowId>,
    /// Subjects purged from the stripe.
    pub purged_subjects: Vec<GlobalSubjectId>,
    /// Rare -> Common transitions (`k_stripe` crossed `>= 512`).
    pub promoted: Vec<PlaneChange>,
    /// Common -> Rare transitions (`k_stripe` dropped `< 512`).
    pub demoted: Vec<PlaneChange>,
    /// Folded fact entries before filtering.
    pub facts_before: u64,
    /// Live facts after compaction.
    pub facts_after: u64,
}

/// Single-stripe `.wtl` compactor with the 5% tombstone threshold.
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

    /// Compacts one stripe into binary `.wtl` Super-Tiles; returns `None` when skipped.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `input` mixes stripes, or `.wtl` encoding errors.
    pub fn compact(
        &self,
        input: &StripeCompactionInput,
        options: CompactionOptions,
    ) -> Result<Option<StripeCompactionResult>, CoreError> {
        self.compact_with_skip_aux(input, options, false)
    }

    /// Compacts one stripe into binary `.wtl` Super-Tiles, optionally skipping `.wtl.col`
    /// auxiliary sidecar construction (`skip_aux = true` for `StorageProfile::LocusGt`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `input` mixes stripes, or `.wtl` encoding errors.
    pub fn compact_with_skip_aux(
        &self,
        input: &StripeCompactionInput,
        options: CompactionOptions,
        skip_aux: bool,
    ) -> Result<Option<StripeCompactionResult>, CoreError> {
        let CompactionDecision::Compact { forced, .. } = self.decide(&input.vector, options) else {
            return Ok(None);
        };
        validate_input(input)?;
        let mut result = empty_stripe_result(&input.vector, input.current_generation, forced)?;
        let mut wal: BTreeMap<WindowId, Vec<WalEntry>> = BTreeMap::new();
        for entry in &input.wal_entries {
            if entry.shard.window != CATALOG_WINDOW {
                let entries = wal.entry(entry.shard.window).or_default();
                entries.push(entry.clone());
            }
        }
        let mut windows: BTreeSet<WindowId> = input.base_facts.keys().copied().collect();
        windows.extend(wal.keys());
        let windows = windows
            .into_iter()
            .map(|window| {
                let window_input = WindowInput {
                    stripe: input.stripe,
                    window,
                    generation: result.generation,
                    base: input.base_facts.get(&window).cloned().unwrap_or_default(),
                    wal: wal.get(&window).map_or(&[], Vec::as_slice),
                    swaps: None,
                };
                compact_window(window_input, &input.vector, skip_aux)
            })
            .collect::<Result<_, _>>()?;
        result.add_encoded_windows(&input.previous_planes, windows);
        Ok(Some(result))
    }
}

type WindowWorkItem = (WindowId, Option<BTreeMap<Fact, i64>>, Vec<Fact>);

/// Output of compacting one `(window, stripe)` slice into an optional `.wtl` Super-Tile.
pub(crate) struct WindowCompactionOutput {
    pub(crate) window: WindowId,
    pub(crate) facts_before: u64,
    pub(crate) facts_after: u64,
    pub(crate) encoded: Option<EncodedStripeTile>,
    /// What the slots of [`WindowInput::swaps`] lost and gained.
    pub(crate) swapped: Vec<SwapCount>,
}

/// Computes `StripeStateRef::aux_needed_for_an` from an encoded tile's optional auxiliary data.
#[must_use]
pub(crate) fn aux_needed_for_an(encoded: &EncodedStripeTile) -> bool {
    encoded.aux_data.as_ref().is_some_and(|a| {
        !a.band0_intervals.is_empty()
            || !a.extra_somatic.is_empty()
            || !a.zero_dosage_calls.is_empty()
    })
}

/// Compacts one `(window, stripe)` directly from pre-partitioned facts, completely bypassing
/// `WalRecord` serialization/deserialization and `ShardedMemWal` buffering.
///
/// When `base_facts` is `None` (fresh bulk ingest), `added_facts` are sorted, deduplicated, and
/// live-filtered in place without constructing an intermediate `BTreeMap<Fact, i64>`.
///
/// # Errors
/// Returns [`CoreError::Codec`] if any fact or `vector` belongs to a different stripe, or `.wtl`
/// encoding errors.
pub(crate) fn compact_window_direct_facts(
    stripe: SubjectStripeId,
    window: WindowId,
    generation: u64,
    base_facts: Option<BTreeMap<Fact, i64>>,
    mut added_facts: Vec<Fact>,
    vector: &StripeMvccVector,
    opts: TileBuildOptions,
) -> Result<WindowCompactionOutput, CoreError> {
    if vector.stripe != stripe {
        return Err(foreign_stripe_err(stripe));
    }
    if let Some(mut counts) = base_facts {
        for fact in counts.keys() {
            if fact.subject().stripe_id().ok() != Some(stripe) {
                return Err(foreign_stripe_err(stripe));
            }
        }
        separate_covers(&mut counts, &mut added_facts);
        for fact in added_facts {
            if fact.subject().stripe_id().ok() != Some(stripe) {
                return Err(foreign_stripe_err(stripe));
            }
            apply_fact_delta(&mut counts, fact, 1);
        }
        return compact_window_from_counts(stripe, window, generation, counts, vector, opts);
    }
    let is_own = |fact: &Fact| fact.subject().stripe_id().ok() == Some(stripe);
    if !added_facts.par_iter().all(is_own) {
        return Err(foreign_stripe_err(stripe));
    }
    // A dense window of a large cohort has millions. Equal facts are the same in every respect.
    added_facts.par_sort_unstable();
    added_facts.dedup();
    let facts_before = len_u64(added_facts.len(), "compaction fact count")?;
    let is_live = |fact: &Fact| is_fact_live(fact, Some(vector));
    if !added_facts.par_iter().all(is_live) {
        added_facts.retain(is_live);
    }
    encode_window_live_facts(stripe, window, generation, facts_before, &added_facts, opts)
}

/// Compacts one stripe directly from pre-partitioned per-window facts (plus any pre-folded
/// cold+WAL `base_facts`), parallelizing window encoding with `rayon` and purging tombstones.
///
/// # Errors
/// Returns [`CoreError::Codec`] on stripe mismatch, [`CoreError::IntegerOverflow`] on generation
/// overflow, or `.wtl` encoding errors.
pub(crate) fn compact_stripe_from_window_facts(
    stripe: SubjectStripeId,
    current_generation: u64,
    vector: &StripeMvccVector,
    mut base_facts: BTreeMap<WindowId, BTreeMap<Fact, i64>>,
    mut added_by_window: BTreeMap<WindowId, Vec<Fact>>,
    previous_planes: &BTreeMap<WindowId, BTreeMap<AlleleUid, PlaneEntry>>,
    skip_aux: bool,
) -> Result<StripeCompactionResult, CoreError> {
    if vector.stripe != stripe {
        return Err(foreign_stripe_err(stripe));
    }
    let mut result = empty_stripe_result(vector, current_generation, true)?;
    let generation = result.generation;
    let mut windows: BTreeSet<WindowId> = base_facts.keys().copied().collect();
    windows.extend(added_by_window.keys().copied());

    let work: Vec<WindowWorkItem> = windows
        .into_iter()
        .map(|w| {
            let base = base_facts.remove(&w);
            let added = added_by_window.remove(&w).unwrap_or_default();
            (w, base, added)
        })
        .collect();

    let tile_opts = TileBuildOptions {
        compute_planes: !previous_planes.is_empty(),
        skip_aux,
    };
    let per_window: Result<Vec<WindowCompactionOutput>, CoreError> = if work.len() <= 1 {
        work.into_iter()
            .map(|(w, base, added)| {
                compact_window_direct_facts(stripe, w, generation, base, added, vector, tile_opts)
            })
            .collect()
    } else {
        work.into_par_iter()
            .map(|(w, base, added)| {
                compact_window_direct_facts(stripe, w, generation, base, added, vector, tile_opts)
            })
            .collect()
    };

    result.add_encoded_windows(previous_planes, per_window?);
    Ok(result)
}

fn foreign_stripe_err(stripe: SubjectStripeId) -> CoreError {
    CoreError::Codec(format!(
        "compaction input for stripe {} references another stripe",
        stripe.0
    ))
}

/// Result of compacting the stripe of `vector` before any window was added.
///
/// # Errors
/// Returns [`CoreError::IntegerOverflow`] if there is no next generation.
pub(crate) fn empty_stripe_result(
    vector: &StripeMvccVector,
    current_generation: u64,
    forced: bool,
) -> Result<StripeCompactionResult, CoreError> {
    let generation = current_generation
        .checked_add(1)
        .ok_or(CoreError::IntegerOverflow {
            context: "compaction generation",
        })?;
    let tombstone_ratio_before = vector.tombstone_ratio();
    let mut vector = vector.clone();
    let stripe = vector.stripe;
    let purged = vector.purge_tombstones();
    Ok(StripeCompactionResult {
        stripe,
        generation,
        tombstone_ratio_before,
        forced,
        vector,
        tiles: BTreeMap::new(),
        removed_windows: Vec::new(),
        purged_subjects: purged
            .iter()
            .filter_map(|raw| u16::try_from(raw).ok())
            .map(|local| GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(local)))
            .collect(),
        promoted: Vec::new(),
        demoted: Vec::new(),
        facts_before: 0,
        facts_after: 0,
    })
}

impl StripeCompactionResult {
    pub(crate) fn add_window(&mut self, before: u64, after: u64, changes: Vec<PlaneChange>) {
        self.facts_before = self.facts_before.saturating_add(before);
        self.facts_after = self.facts_after.saturating_add(after);
        let (promoted, demoted): (Vec<_>, Vec<_>) = changes
            .into_iter()
            .partition(|change| change.after.plane == AllelePlane::Common);
        self.promoted.extend(promoted);
        self.demoted.extend(demoted);
    }

    fn add_encoded_windows(
        &mut self,
        previous_planes: &BTreeMap<WindowId, BTreeMap<AlleleUid, PlaneEntry>>,
        windows: Vec<WindowCompactionOutput>,
    ) {
        for out in windows {
            let previous = previous_planes.get(&out.window);
            let changes = match (previous, &out.encoded) {
                (Some(before), Some(after)) => plane_changes(out.window, before, &after.planes),
                _ => Vec::new(),
            };
            self.add_window(out.facts_before, out.facts_after, changes);
            if let Some(encoded) = out.encoded {
                self.tiles.insert(out.window, encoded);
            } else {
                self.removed_windows.push(out.window);
            }
        }
    }
}

fn validate_input(input: &StripeCompactionInput) -> Result<(), CoreError> {
    let foreign_fact = input
        .base_facts
        .values()
        .flat_map(BTreeMap::keys)
        .any(|f| f.subject().stripe_id().ok() != Some(input.stripe));
    let foreign_wal = input
        .wal_entries
        .iter()
        .any(|e| e.shard.stripe != input.stripe);
    if foreign_fact || foreign_wal || input.vector.stripe != input.stripe {
        return Err(foreign_stripe_err(input.stripe));
    }
    Ok(())
}

/// One window of a stripe to be compacted.
pub(crate) struct WindowInput<'a> {
    pub(crate) stripe: SubjectStripeId,
    pub(crate) window: WindowId,
    /// Generation of the new tile.
    pub(crate) generation: u64,
    /// Facts of the current tile.
    pub(crate) base: BTreeMap<Fact, i64>,
    /// Log entries of the window and stripe to fold in, in log order.
    pub(crate) wal: &'a [WalEntry],
    /// Callset slots that get other facts after that.
    pub(crate) swaps: Option<&'a SlotSwaps>,
}

/// Folds the log entries of one window into its facts and encodes what `vector` keeps.
///
/// # Errors
/// Returns `.wtl` encoding errors.
pub(crate) fn compact_window(
    input: WindowInput<'_>,
    vector: &StripeMvccVector,
    skip_aux: bool,
) -> Result<WindowCompactionOutput, CoreError> {
    let mut counts = input.base;
    apply_wal(&mut counts, input.window, input.wal.iter());
    let swapped = match input.swaps {
        Some(swaps) => swaps.apply(input.window, &mut counts),
        None => Vec::new(),
    };
    let opts = TileBuildOptions {
        compute_planes: true,
        skip_aux,
    };
    let (stripe, window) = (input.stripe, input.window);
    let mut out =
        compact_window_from_counts(stripe, window, input.generation, counts, vector, opts)?;
    out.swapped = swapped;
    Ok(out)
}

fn compact_window_from_counts(
    stripe: SubjectStripeId,
    window: WindowId,
    generation: u64,
    counts: BTreeMap<Fact, i64>,
    vector: &StripeMvccVector,
    opts: TileBuildOptions,
) -> Result<WindowCompactionOutput, CoreError> {
    let facts_before = u64::try_from(counts.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "compaction fact count",
    })?;
    let live: Vec<Fact> = counts
        .into_iter()
        .filter(|(fact, count)| *count > 0 && is_fact_live(fact, Some(vector)))
        .map(|(fact, _)| fact)
        .collect();
    encode_window_live_facts(stripe, window, generation, facts_before, &live, opts)
}

fn encode_window_live_facts(
    stripe: SubjectStripeId,
    window: WindowId,
    generation: u64,
    facts_before: u64,
    live: &[Fact],
    opts: TileBuildOptions,
) -> Result<WindowCompactionOutput, CoreError> {
    if live.iter().all(|f| matches!(f, Fact::Cover(_))) {
        return Ok(WindowCompactionOutput {
            window,
            facts_before,
            facts_after: 0,
            encoded: None,
            swapped: Vec::new(),
        });
    }
    let encoded = build_wtl_supertile_with_options(window, stripe, generation, live, opts)?;
    let facts_after = u64::try_from(live.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "compaction fact count",
    })?;
    Ok(WindowCompactionOutput {
        window,
        facts_before,
        facts_after,
        encoded: Some(encoded),
        swapped: Vec::new(),
    })
}

/// Alleles that moved between the rare and the common plane.
pub(crate) fn plane_changes(
    window: WindowId,
    before: &BTreeMap<AlleleUid, PlaneEntry>,
    after: &BTreeMap<AlleleUid, PlaneEntry>,
) -> Vec<PlaneChange> {
    let moved = before.iter().filter_map(|(allele, old)| {
        let new = after.get(allele)?;
        (old.plane != new.plane).then_some(PlaneChange {
            window,
            allele_uid: *allele,
            before: *old,
            after: *new,
        })
    });
    moved.collect()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use warptile_core::{AllelePayload, ContigId, CoordSystemDigest, LocusAnchor, ModalitySlot};
    use warptile_stripe::SuperTileView;

    use super::*;
    use crate::facts::{CallFact, SlotKind};
    use crate::memwal::WalShardKey;
    use crate::tile_codec::classify_live_planes;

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
            written_first: false,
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
            zero_gq: false,
            somatic: false,
            somatic_vaf: None,
            heteroplasmy: None,
        })
    }

    #[test]
    fn rare_to_common_promotion_into_valid_wtl_and_foreign_stripe_rejection() {
        let stripe = SubjectStripeId(3);
        let win = WindowId {
            contig: ContigId(1),
            window_idx: 0,
        };
        let allele = test_allele(500);
        let mut vec = StripeMvccVector::new(stripe);
        let mut prev_facts = BTreeMap::new();
        let mut prev_vec = Vec::new();
        for i in 0_u16..510 {
            vec.activate(LocalSubjectId(i), ModalitySlot::HiFiWgs);
            let f = call_fact(3, i, allele);
            prev_facts.insert(f, 1);
            prev_vec.push(f);
        }
        let prev_planes = classify_live_planes(&prev_vec);
        assert_eq!(prev_planes[&allele].plane, AllelePlane::Rare);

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
            base_facts: BTreeMap::from([(win, prev_facts)]),
            previous_planes: BTreeMap::from([(win, prev_planes)]),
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

        let encoded = &res.tiles[&win];
        let view = SuperTileView::open(encoded.wtl_bytes.as_slice()).unwrap();
        assert_eq!(view.allele_count(), 1);

        let mut bad = input;
        bad.vector = StripeMvccVector::new(SubjectStripeId(9));
        assert!(matches!(
            StripeCompactor::new().compact(&bad, CompactionOptions { force: true }),
            Err(CoreError::Codec(_))
        ));
    }
}
