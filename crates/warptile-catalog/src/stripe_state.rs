//! Compacted per-`(WindowId, SubjectStripeId)` fact state and Common/Rare plane classification.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, COMMON_PLANE_THRESHOLD, CoreError, GlobalSubjectId, SubjectStripeId, WindowId,
};

use crate::deletion_vectors::StripeMvccVector;
use crate::facts::{Fact, SlotKind};
use crate::frame::{MAGIC_STRIPE_STATE_V1, decode_json_frame, encode_json_frame, map_as_vec};
use crate::memwal::WalEntry;

/// Super-Tile-local allele plane selected by stripe carrier count.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum AllelePlane {
    /// `k_stripe >= 512` carriers.
    Common,
    /// `k_stripe < 512` carriers.
    Rare,
}

impl AllelePlane {
    /// Classifies a stripe-local carrier count.
    #[must_use]
    pub const fn classify(k_stripe: u32) -> Self {
        if k_stripe >= COMMON_PLANE_THRESHOLD {
            Self::Common
        } else {
            Self::Rare
        }
    }
}

/// Plane assignment of one allele inside one compacted stripe state.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct PlaneEntry {
    /// Selected plane.
    pub plane: AllelePlane,
    /// Distinct live germline carriers in the stripe at compaction time.
    pub k_stripe: u32,
}

/// Compacted fact multiset of one stripe within one window.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct WindowStripeState {
    /// Window.
    pub window: WindowId,
    /// Stripe.
    pub stripe: SubjectStripeId,
    /// Compaction generation that produced this state.
    pub generation: u64,
    /// Highest `MemWAL` LSN folded into this state.
    pub folded_lsn: u64,
    /// Effective facts with positive counts.
    #[serde(with = "map_as_vec")]
    pub facts: BTreeMap<Fact, i64>,
    /// Common/Rare plane assignment per allele.
    #[serde(with = "map_as_vec")]
    pub planes: BTreeMap<AlleleUid, PlaneEntry>,
}

impl WindowStripeState {
    /// Creates an empty state.
    #[must_use]
    pub const fn new(window: WindowId, stripe: SubjectStripeId) -> Self {
        Self {
            window,
            stripe,
            generation: 0,
            folded_lsn: 0,
            facts: BTreeMap::new(),
            planes: BTreeMap::new(),
        }
    }

    /// Encodes as a CRC32-framed `.wcs` object.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on serialization failure.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        encode_json_frame(MAGIC_STRIPE_STATE_V1, self)
    }

    /// Decodes and verifies a `.wcs` object.
    ///
    /// # Errors
    /// Returns framing / checksum / JSON errors.
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        decode_json_frame(MAGIC_STRIPE_STATE_V1, bytes)
    }

    /// Object key of the state for `(window, stripe, generation)`.
    #[must_use]
    pub fn object_key(
        prefix: &str,
        window: WindowId,
        stripe: SubjectStripeId,
        generation: u64,
    ) -> String {
        let prefix = prefix.trim_matches('/');
        let tail = format!(
            "stripes/{:010}/w{:05}-{:010}/gen-{generation:020}.wcs",
            stripe.0, window.contig.0, window.window_idx
        );
        if prefix.is_empty() {
            tail
        } else {
            format!("{prefix}/{tail}")
        }
    }
}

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
    for entry in wal {
        if let Some((w, fact, sign)) = Fact::from_record(&entry.record)
            && w == window
        {
            apply_fact_delta(&mut counts, fact, sign);
        }
    }
    counts
}

/// Returns `true` if `fact` is visible under the stripe MVCC vector.
///
/// Facts of tombstoned subjects are never visible. Germline-slot facts additionally require the
/// subject's active bit for the fact's modality; somatic-slot facts only require no tombstone.
#[must_use]
pub fn is_fact_live(fact: &Fact, vector: Option<&StripeMvccVector>) -> bool {
    let Some(vector) = vector else {
        return false;
    };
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

/// Classifies every germline allele by its distinct live carrier count (`k_stripe`).
#[must_use]
pub fn classify_planes(facts: &BTreeMap<Fact, i64>) -> BTreeMap<AlleleUid, PlaneEntry> {
    let mut carriers: BTreeMap<AlleleUid, BTreeSet<GlobalSubjectId>> = BTreeMap::new();
    for (fact, count) in facts {
        if let Fact::Call(call) = fact
            && *count > 0
            && !call.somatic
            && call.slot == SlotKind::Germline
        {
            carriers
                .entry(call.allele_uid)
                .or_default()
                .insert(call.subject);
        }
    }
    carriers
        .into_iter()
        .map(|(allele, subjects)| {
            let k = u32::try_from(subjects.len()).unwrap_or(u32::MAX);
            (
                allele,
                PlaneEntry {
                    plane: AllelePlane::classify(k),
                    k_stripe: k,
                },
            )
        })
        .collect()
}
