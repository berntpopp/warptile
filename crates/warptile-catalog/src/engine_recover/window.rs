//! Read-only open for queries of a single window.

use super::{
    CoreError, EngineConfig, ManifestManager, OPEN_ATTEMPTS, StoreUri, WarptileEngine, WriterState,
    load_existing,
};
use crate::partition_pointers::WindowPageId;
use warptile_core::WindowId;

impl WarptileEngine {
    /// Like [`Self::open_readonly_uri`], but loads the tile descriptors of `window` alone, of which
    /// a whole catalog has one per window. Queries of other windows find no tiles.
    ///
    /// # Errors
    /// Returns object-store initialization, [`CoreError::NotFound`], or decoding errors.
    pub async fn open_readonly_window(
        uri: &StoreUri,
        config: EngineConfig,
        window: WindowId,
    ) -> Result<Self, CoreError> {
        let (store, kv) = uri.build_existing()?;
        let manifests = ManifestManager::new(kv, "");
        let mut attempt = 1;
        loop {
            let mut snapshot = load_existing(&manifests).await?;
            let seq = snapshot.seq;
            snapshot.partitions.tile.retain(|id, _| id.window == window);
            snapshot.partitions.ann.retain(|id, _| *id == window);
            let has_window = |page: &WindowPageId| page.has_window(window);
            snapshot.partitions.tiles.retain(|id, _| has_window(id));
            snapshot
                .partitions
                .annotations
                .retain(|id, _| has_window(id));
            match Self::load_query_state(&store, &manifests, snapshot).await {
                Ok(mut state) => {
                    // The pages have neighbouring windows too.
                    for parts in [&mut state.partitions, &mut state.committed_partitions] {
                        parts.super_tiles.retain(|id, _| id.window == window);
                        parts.annotations.retain(|id, _| *id == window);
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
