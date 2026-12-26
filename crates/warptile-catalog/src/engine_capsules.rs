//! Access to the capsules of an engine that was opened for queries only.

use bytes::Bytes;
use warptile_core::{CallsetId, CoreError};

use crate::blob_pack_manager::BlobPackManager;
use crate::callset_table::CallsetTable;
use crate::engine::{DATA_PREFIX, WarptileEngine};
use crate::manifest::PartitionPointers;
use crate::partitions::CatalogPartitions;

/// The callsets of a store and where their capsules are.
pub struct CapsuleIndex<'e> {
    engine: &'e WarptileEngine,
    /// What a read-only open leaves out.
    loaded: Option<(CatalogPartitions, BlobPackManager)>,
}

impl WarptileEngine {
    /// Reads where the capsules are, unless this is known from opening the store.
    /// [`Self::open_readonly`] skips it, so that [`Self::callsets`] is empty then.
    ///
    /// # Errors
    /// Returns storage and decoding errors.
    pub async fn capsules(&self) -> Result<CapsuleIndex<'_>, CoreError> {
        let known = &self.committed.partitions;
        if !self.partitions.callsets.is_empty() || known.cs.len().max(known.callsets.len()) == 0 {
            return Ok(CapsuleIndex {
                engine: self,
                loaded: None,
            });
        }
        let pointers = PartitionPointers {
            cs: known.cs.clone(),
            callsets: known.callsets.clone(),
            pack: known.pack.clone(),
            ..PartitionPointers::default()
        };
        let partitions = CatalogPartitions::load(&self.manifests, &pointers).await?;
        let packs = partitions.blob_packs.values().cloned();
        let packs = BlobPackManager::with_descriptors(self.store.clone(), DATA_PREFIX, packs);
        Ok(CapsuleIndex {
            engine: self,
            loaded: Some((partitions, packs)),
        })
    }
}

impl CapsuleIndex<'_> {
    /// All callsets, ascending.
    #[must_use]
    pub fn callsets(&self) -> &CallsetTable {
        let loaded = self.loaded.as_ref().map(|(partitions, _)| partitions);
        &loaded.unwrap_or(&self.engine.partitions).callsets
    }

    /// Same as [`WarptileEngine::read_callset_capsule`].
    ///
    /// # Errors
    /// Same as [`WarptileEngine::read_callset_capsule`].
    pub async fn read(&self, callset: CallsetId) -> Result<Bytes, CoreError> {
        let loaded = self.loaded.as_ref().map(|(_, packs)| packs);
        let packs = loaded.unwrap_or(&self.engine.packs);
        let desc = self.callsets().get(&callset);
        self.engine
            .read_capsule_in(packs, callset, desc.as_ref())
            .await
    }
}
