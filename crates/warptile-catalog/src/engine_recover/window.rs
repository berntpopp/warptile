//! Read-only open for queries of some windows.

use std::ops::RangeInclusive;

use super::{
    CoreError, EngineConfig, ManifestManager, OPEN_ATTEMPTS, StoreUri, WarptileEngine, WriterState,
    load_existing,
};
use crate::partition_pointers::WindowPageId;
use warptile_core::WindowId;

impl WarptileEngine {
    /// Like [`Self::open_readonly_uri`], but loads the tile descriptors of `windows` alone, of which
    /// a whole catalog has one per window and stripe. Queries of other windows find no tiles.
    ///
    /// # Errors
    /// Returns object-store initialization, [`CoreError::NotFound`], or decoding errors.
    pub async fn open_readonly_windows(
        uri: &StoreUri,
        config: EngineConfig,
        windows: RangeInclusive<WindowId>,
    ) -> Result<Self, CoreError> {
        let (store, kv) = uri.build_existing()?;
        let manifests = ManifestManager::new(kv, "");
        let mut attempt = 1;
        loop {
            let mut snapshot = load_existing(&manifests).await?;
            let seq = snapshot.seq;
            snapshot.partitions = super::resolve_snapshot_pointers(&manifests, &snapshot).await?;
            snapshot
                .partitions
                .tile
                .retain(|id, _| windows.contains(&id.window));
            snapshot.partitions.ann.retain(|id, _| windows.contains(id));
            let has_window = |page: &WindowPageId| {
                let (first, last) = page.windows();
                first <= *windows.end() && last >= *windows.start()
            };
            snapshot.partitions.tiles.retain(|id, _| has_window(id));
            snapshot
                .partitions
                .annotations
                .retain(|id, _| has_window(id));
            match Self::load_query_state(&store, &manifests, snapshot, false).await {
                Ok(mut state) => {
                    // The pages have neighbouring windows too.
                    for parts in [&mut state.partitions, &mut state.committed_partitions] {
                        parts
                            .super_tiles
                            .retain(|id, _| windows.contains(&id.window));
                        parts.annotations.retain(|id, _| windows.contains(id));
                    }
                    let writer = WriterState::new()?;
                    return Ok(Self::from_state(store, manifests, writer, config, state));
                }
                // A writer may have replaced files of the snapshot meanwhile.
                Err(e) if attempt == OPEN_ATTEMPTS => return Err(e),
                Err(CoreError::NotFound(_)) => {}
                Err(e) if !manifests.has_successor(seq).await? => return Err(e),
                Err(_) => {}
            }
            attempt += 1;
        }
    }
}
