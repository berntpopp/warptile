//! Where the pages of the catalog are, see [`crate::partitions`].

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::{SubjectStripeId, SuperTileId, WindowId};

use crate::frame::map_as_vec;
pub use crate::tile_pages::WindowPageId;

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
    /// Where the tiles are, a page per window and stripe group as up to version 6 (`tile_id` ->
    /// `tile/...` KV key). The next commit replaces them by `tiles`.
    #[serde(with = "map_as_vec")]
    pub tile: BTreeMap<SuperTileId, String>,
    /// Per-stripe MVCC vector + generation records, a page per stripe as up to version 7 (`stripe` ->
    /// `vec/...` KV key). The next commit replaces them by `vectors`.
    #[serde(with = "map_as_vec")]
    pub vec: BTreeMap<SubjectStripeId, String>,
    /// Pages with the vectors of 256 stripes (`stripe >> 8` -> `vec/g...` KV key).
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub vectors: BTreeMap<u32, String>,
    /// Where the `.wtl.ann` annotation tables are, a page per window as up to version 6 (`window` ->
    /// `ann/...` KV key). The next commit replaces them by `annotations`.
    #[serde(with = "map_as_vec")]
    pub ann: BTreeMap<WindowId, String>,
    /// Pages that say where the tiles of 256 windows are (-> `tile/p...` KV key).
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub tiles: BTreeMap<WindowPageId, String>,
    /// Pages that say where the annotation tables of 256 windows are (-> `ann/p...` KV key).
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub annotations: BTreeMap<WindowPageId, String>,
}

impl PartitionPointers {
    /// Without the pages of callsets, subjects and karyotypes, which refer to no objects, and of
    /// packs, which [`crate::pack_files`] looks at one after the other.
    pub(crate) fn without_people(&self) -> Self {
        Self {
            tile: self.tile.clone(),
            vec: self.vec.clone(),
            vectors: self.vectors.clone(),
            ann: self.ann.clone(),
            tiles: self.tiles.clone(),
            annotations: self.annotations.clone(),
            ..Self::default()
        }
    }

    /// Whether there are pages of many windows, whose entries can name parts of packed objects.
    pub(crate) fn is_packed(&self) -> bool {
        !(self.tiles.is_empty() && self.annotations.is_empty())
    }

    /// Whether a release that writes compact pages wrote any of callsets, karyotypes or packs.
    pub(crate) fn is_compact(&self) -> bool {
        self.cs.is_empty()
            && !(self.callsets.is_empty() && self.subj.is_empty() && self.pack.is_empty())
    }
}
