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

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, LocalSubjectId, SubjectStripeId, WindowId,
};

use crate::deletion_vectors::StripeMvccVector;
use crate::facts::{Fact, apply_fact_delta, fold_counts, is_fact_live};
use crate::facts_runs::separate_covers;
use crate::memwal::{CATALOG_WINDOW, WalEntry};
use crate::model::{AllelePlane, PlaneEntry};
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
    /// Newly encoded binary `.wtl` Super-Tile payloads by window.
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
        let mut windows: BTreeSet<WindowId> = input.base_facts.keys().copied().collect();
        windows.extend(
            input
                .wal_entries
                .iter()
                .map(|e| e.shard.window)
                .filter(|w| *w != CATALOG_WINDOW),
        );
        let mut wal_by_window: BTreeMap<WindowId, Vec<&WalEntry>> = BTreeMap::new();
        for entry in &input.wal_entries {
            if entry.shard.window != CATALOG_WINDOW {
                wal_by_window
                    .entry(entry.shard.window)
                    .or_default()
                    .push(entry);
            }
        }
        let tile_opts = TileBuildOptions {
            compute_planes: true,
            skip_aux,
        };
        let window_list: Vec<WindowId> = windows.into_iter().collect();
        let per_window: Result<Vec<WindowCompactionOutput>, CoreError> = if window_list.len() <= 1 {
            window_list
                .into_iter()
                .map(|w| {
                    let slice = wal_by_window.get(&w).map_or(&[][..], Vec::as_slice);
                    compact_window_independent(input, w, slice, generation, tile_opts)
                })
                .collect()
        } else {
            use rayon::prelude::*;
            window_list
                .into_par_iter()
                .map(|w| {
                    let slice = wal_by_window.get(&w).map_or(&[][..], Vec::as_slice);
                    compact_window_independent(input, w, slice, generation, tile_opts)
                })
                .collect()
        };

        Ok(Some(assemble_stripe_result(
            input.stripe,
            generation,
            tombstone_ratio,
            forced,
            input.vector.clone(),
            &input.previous_planes,
            per_window?,
        )))
    }
}

type WindowWorkItem = (WindowId, Option<BTreeMap<Fact, i64>>, Vec<Fact>);

/// Output of compacting one `(window, stripe)` slice into an optional `.wtl` Super-Tile.
pub(crate) struct WindowCompactionOutput {
    pub(crate) window: WindowId,
    pub(crate) facts_before: u64,
    pub(crate) facts_after: u64,
    pub(crate) encoded: Option<EncodedStripeTile>,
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
    let mut sorted = added_facts;
    for fact in &sorted {
        if fact.subject().stripe_id().ok() != Some(stripe) {
            return Err(foreign_stripe_err(stripe));
        }
    }
    sorted.sort_unstable();
    sorted.dedup();
    let facts_before = u64::try_from(sorted.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "compaction fact count",
    })?;
    sorted.retain(|fact| is_fact_live(fact, Some(vector)));
    encode_window_live_facts(stripe, window, generation, facts_before, &sorted, opts)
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
    vector: StripeMvccVector,
    mut base_facts: BTreeMap<WindowId, BTreeMap<Fact, i64>>,
    mut added_by_window: BTreeMap<WindowId, Vec<Fact>>,
    previous_planes: &BTreeMap<WindowId, BTreeMap<AlleleUid, PlaneEntry>>,
    skip_aux: bool,
) -> Result<StripeCompactionResult, CoreError> {
    if vector.stripe != stripe {
        return Err(foreign_stripe_err(stripe));
    }
    let generation = current_generation
        .checked_add(1)
        .ok_or(CoreError::IntegerOverflow {
            context: "compaction generation",
        })?;
    let tombstone_ratio = vector.tombstone_ratio();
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
                compact_window_direct_facts(stripe, w, generation, base, added, &vector, tile_opts)
            })
            .collect()
    } else {
        use rayon::prelude::*;
        work.into_par_iter()
            .map(|(w, base, added)| {
                compact_window_direct_facts(stripe, w, generation, base, added, &vector, tile_opts)
            })
            .collect()
    };

    Ok(assemble_stripe_result(
        stripe,
        generation,
        tombstone_ratio,
        true,
        vector,
        previous_planes,
        per_window?,
    ))
}

fn foreign_stripe_err(stripe: SubjectStripeId) -> CoreError {
    CoreError::Codec(format!(
        "compaction input for stripe {} references another stripe",
        stripe.0
    ))
}

fn assemble_stripe_result(
    stripe: SubjectStripeId,
    generation: u64,
    tombstone_ratio_before: f64,
    forced: bool,
    mut vector: StripeMvccVector,
    previous_planes: &BTreeMap<WindowId, BTreeMap<AlleleUid, PlaneEntry>>,
    per_window: Vec<WindowCompactionOutput>,
) -> StripeCompactionResult {
    let mut result = StripeCompactionResult {
        stripe,
        generation,
        tombstone_ratio_before,
        forced,
        vector: StripeMvccVector::new(stripe),
        tiles: BTreeMap::new(),
        removed_windows: Vec::new(),
        purged_subjects: Vec::new(),
        promoted: Vec::new(),
        demoted: Vec::new(),
        facts_before: 0,
        facts_after: 0,
    };
    for out in per_window {
        result.facts_before = result.facts_before.saturating_add(out.facts_before);
        result.facts_after = result.facts_after.saturating_add(out.facts_after);
        if let Some(encoded) = out.encoded {
            if let Some(prev_planes) = previous_planes.get(&out.window) {
                record_plane_changes(out.window, prev_planes, &encoded.planes, &mut result);
            }
            result.tiles.insert(out.window, encoded);
        } else {
            result.removed_windows.push(out.window);
        }
    }
    let purged = vector.purge_tombstones();
    result.purged_subjects = purged
        .iter()
        .filter_map(|raw| u16::try_from(raw).ok())
        .map(|local| GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(local)))
        .collect();
    result.vector = vector;
    result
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

fn compact_window_independent(
    input: &StripeCompactionInput,
    window: WindowId,
    wal_entries: &[&WalEntry],
    generation: u64,
    opts: TileBuildOptions,
) -> Result<WindowCompactionOutput, CoreError> {
    let previous_facts = input.base_facts.get(&window);
    let counts = fold_counts(previous_facts, window, wal_entries.iter().copied());
    compact_window_from_counts(
        input.stripe,
        window,
        generation,
        counts,
        &input.vector,
        opts,
    )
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
    })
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
