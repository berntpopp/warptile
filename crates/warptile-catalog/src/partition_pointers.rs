//! Where the pages of the catalog are, see [`crate::partitions`].

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::{SubjectStripeId, SuperTileId, WindowId};

use crate::frame::map_as_vec;

/// Hierarchical KV partition root pointers (`cs/`, `subj/`, `pack/`, `tile/`, `vec/`, `ann/`).
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct PartitionPointers {
    /// Callset pages of stores from before version 4 (`callset_id >> 10` -> `cs/...` KV key). The next
    /// commit replaces them by `callsets`.
    #[serde(with = "map_as_vec")]
    pub cs: BTreeMap<u64, String>,
    /// Compact callset pages (`callset_id >> 16` -> `cs/...` KV key).
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub callsets: BTreeMap<u64, String>,
    /// Index pages with the callsets of the subjects of a stripe (`subject >> 16` -> `cs/i...` KV
    /// key). If there is none, but callsets, the store has no index, and the next commit writes it.
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub subjects: BTreeMap<u64, String>,
    /// Per-stripe subject karyotype blocks (`stripe` -> `subj/...` KV key).
    #[serde(with = "map_as_vec")]
    pub subj: BTreeMap<SubjectStripeId, String>,
    /// Sealed `.blob` pack descriptor buckets (`pack_id >> 8` -> `pack/...` KV key).
    #[serde(with = "map_as_vec")]
    pub pack: BTreeMap<u64, String>,
    /// Per-Super-Tile `.wtl` descriptors (`tile_id` -> `tile/...` KV key).
    #[serde(with = "map_as_vec")]
    pub tile: BTreeMap<SuperTileId, String>,
    /// Per-stripe MVCC vector + generation records (`stripe` -> `vec/...` KV key).
    #[serde(with = "map_as_vec")]
    pub vec: BTreeMap<SubjectStripeId, String>,
    /// Per-window `.wtl.ann` annotation pointers (`window` -> `ann/...` KV key).
    #[serde(with = "map_as_vec")]
    pub ann: BTreeMap<WindowId, String>,
}

impl PartitionPointers {
    /// Without the pages of callsets, subjects and karyotypes, which refer to no objects.
    pub(crate) fn without_people(&self) -> Self {
        Self {
            pack: self.pack.clone(),
            tile: self.tile.clone(),
            vec: self.vec.clone(),
            ann: self.ann.clone(),
            ..Self::default()
        }
    }

    /// Whether a release that writes compact pages wrote any of callsets, karyotypes or packs.
    pub(crate) fn is_compact(&self) -> bool {
        self.cs.is_empty()
            && !(self.callsets.is_empty() && self.subj.is_empty() && self.pack.is_empty())
    }
}
