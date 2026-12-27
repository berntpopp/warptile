//! Stores new tiles of a stripe, many in one object, see [`crate::packed`].

use std::sync::Arc;

use object_store::ObjectStore;
use warptile_core::{CoreError, SubjectStripeId};

use crate::engine::DATA_PREFIX;
use crate::frame::{fresh_object_uid, len_u64};
use crate::manifest::StripeStateRef;
use crate::packed::{PackLimits, Packer};

/// The files of a new tile.
pub(crate) struct TileFiles<'a> {
    pub(crate) wtl: &'a [u8],
    pub(crate) sidecar: Option<&'a [u8]>,
    pub(crate) aux_needed_for_an: bool,
}

/// Collects the tiles that one compaction of a stripe writes.
pub(crate) struct TileWriter<T> {
    packer: Packer<(StripeStateRef, u64, T)>,
    /// Start of the identifiers of the tiles, followed by their number.
    id: String,
    count: u64,
    /// What every new tile has in common.
    template: StripeStateRef,
}

impl<T> std::fmt::Debug for TileWriter<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("TileWriter")
            .field("tiles", &self.count)
            .finish_non_exhaustive()
    }
}

impl<T: Send + 'static> TileWriter<T> {
    pub(crate) fn new(
        store: &Arc<dyn ObjectStore>,
        (stripe, generation, folded_lsn): (SubjectStripeId, u64, u64),
        limits: PackLimits,
    ) -> Result<Self, CoreError> {
        // Garbage collection reads stripe and generation from the name, see `tile_stripe_generation`.
        let prefix = format!("{DATA_PREFIX}/tiles/s{:010}_gen{generation:010}_", stripe.0);
        let mut id = fresh_object_uid()?;
        id.truncate(16);
        Ok(Self {
            packer: Packer::new(store, prefix, "wtls", limits),
            id,
            count: 0,
            template: StripeStateRef {
                stripe,
                object_key: String::new(),
                aux_column_key: None,
                generation,
                folded_lsn,
                byte_len: 0,
                aux_needed_for_an: None,
                window_summary: None,
                parts: Vec::new(),
            },
        })
    }

    /// Adds a tile, of which [`Self::finish`] returns the reference together with `info`. Tiles of
    /// neighbouring windows should come one after the other.
    /// The reference returned here has no place yet, see [`StripeStateRef::place_newest`].
    pub(crate) async fn add(
        &mut self,
        tile: &TileFiles<'_>,
        info: T,
    ) -> Result<StripeStateRef, CoreError> {
        let state = StripeStateRef {
            byte_len: len_u64(tile.wtl.len(), ".wtl Super-Tile length")?,
            aux_needed_for_an: Some(tile.aux_needed_for_an),
            aux_column_key: tile.sidecar.map(|_| String::new()),
            ..self.template.clone()
        };
        let pieces: Vec<&[u8]> = [tile.wtl].into_iter().chain(tile.sidecar).collect();
        self.count = self.count.saturating_add(1);
        let item = (state.clone(), self.count, info);
        self.packer.add(item, &pieces).await?;
        Ok(state)
    }

    /// Waits for the objects that were full. Tiles after those stay collected.
    pub(crate) async fn wait_for_uploads(&mut self) -> Result<(), CoreError> {
        self.packer.wait_for_uploads().await
    }

    /// Stores what is left and returns the tiles in any order. Nothing refers to them until the
    /// caller commits.
    pub(crate) async fn finish(&mut self) -> Result<Vec<(StripeStateRef, T)>, CoreError> {
        let stored = self.packer.finish().await?.into_iter();
        let stored = stored.map(|((mut state, number, info), keys)| {
            let mut keys = keys.into_iter();
            state.object_key = format!("{}-{}.{number}", keys.next().unwrap_or_default(), self.id);
            state.aux_column_key = keys.next();
            (state, info)
        });
        Ok(stored.collect())
    }
}
