//! Rewrites and rollback of `.blob` packs: re-stamping under a new id, erasing capsules, and
//! undoing appends that were never acknowledged.

use std::collections::BTreeSet;
use std::sync::Arc;

use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use warptile_core::{BlobPackId, CallsetId, CoreError, PackSlot};

use crate::blob_pack::{
    BlobPackBuilder, BlobPackDescriptor, BlobPackManager, BlobPackReader, CapsuleLocation,
};
use crate::frame::{put_create_bytes, store_err};

/// Append position of a [`BlobPackManager`].
#[derive(Debug, Clone, Copy)]
pub(crate) struct PackMark {
    next_pack_id: u64,
    open: Option<(BlobPackId, usize)>,
}

impl BlobPackManager {
    /// Current append position, for [`Self::rollback_to`].
    pub(crate) fn mark(&self) -> PackMark {
        PackMark {
            next_pack_id: self.next_pack_id,
            open: self.open.as_ref().map(|b| (b.pack_id(), b.len())),
        }
    }

    /// Forgets every capsule appended with [`Self::append_unsealed`] since `mark`.
    pub(crate) fn rollback_to(&mut self, mark: PackMark) {
        self.next_pack_id = mark.next_pack_id;
        match (mark.open, self.open.as_mut()) {
            (Some((id, len)), Some(open)) if open.pack_id() == id => open.truncate(len),
            _ => self.open = None,
        }
    }

    /// Drops the open pack after its sealed copy was committed.
    pub(crate) fn discard_open(&mut self) {
        self.open = None;
    }

    async fn load_builder(
        &self,
        desc: &BlobPackDescriptor,
        pack_id: BlobPackId,
    ) -> Result<BlobPackBuilder, CoreError> {
        let raw = self
            .store
            .get(&Path::from(desc.object_key.as_str()))
            .await
            .map_err(|e| store_err(&e))?
            .bytes()
            .await
            .map_err(|e| store_err(&e))?;
        let reader = BlobPackReader::open(&raw)?;
        let mut builder = BlobPackBuilder::new(pack_id);
        for (idx, entry) in reader.entries().iter().enumerate() {
            let slot = PackSlot(u8::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
                context: "pack slot",
            })?);
            let cap = reader.read_capsule(slot)?;
            builder.append_capsule(entry.callset_id, &cap)?;
        }
        Ok(builder)
    }

    async fn upload(&self, builder: BlobPackBuilder) -> Result<BlobPackDescriptor, CoreError> {
        let key = self.fresh_object_key(builder.pack_id())?;
        let sealed = builder.seal_with_dict(key.clone())?;
        put_create_bytes(&self.store, &key, sealed.bytes).await?;
        Ok(sealed.descriptor)
    }

    /// Copies a sealed pack under `new_pack_id` (another writer claimed `old_desc.pack_id` first).
    /// The original stays in place until garbage collection, because the commit that would replace
    /// it can still fail.
    ///
    /// # Errors
    /// Returns storage or decoding errors.
    pub async fn rebind_pack_id(
        &self,
        old_desc: &BlobPackDescriptor,
        new_pack_id: BlobPackId,
    ) -> Result<BlobPackDescriptor, CoreError> {
        let builder = self.load_builder(old_desc, new_pack_id).await?;
        self.upload(builder).await
    }

    /// Uploads a copy of a sealed pack in which the `erased` capsules are empty. A shared Zstd
    /// dictionary is made again without them.
    pub(crate) async fn rewrite_without(
        &self,
        desc: &BlobPackDescriptor,
        erased: &BTreeSet<CallsetId>,
    ) -> Result<BlobPackDescriptor, CoreError> {
        let builder = self.load_builder(desc, desc.pack_id).await?;
        self.upload(builder.without_capsules(erased)?).await
    }

    /// Empties the `erased` capsules in the open, unsealed pack.
    pub(crate) fn erase_from_open(
        &mut self,
        erased: &BTreeSet<CallsetId>,
    ) -> Result<(), CoreError> {
        if let Some(open) = &self.open {
            self.open = Some(open.without_capsules(erased)?);
        }
        Ok(())
    }

    /// Finds the sealed pack holding `callset_id` at `location` in the object store. Releases
    /// before `WalRecord::SealPack` uploaded full packs without logging them.
    pub(crate) async fn find_unlogged_pack(
        &self,
        location: CapsuleLocation,
        callset_id: CallsetId,
    ) -> Result<BlobPackDescriptor, CoreError> {
        let object_key = self.resolve_pack_key(location.pack).await?;
        let slots = self.read_slot_table(location.pack).await?;
        let holds = slots
            .get(usize::from(location.slot.0))
            .is_some_and(|e| e.callset_id == callset_id);
        if !holds {
            return Err(CoreError::NotFound(format!(
                "capsule of callset {} in blob pack {}",
                callset_id.0, location.pack.0
            )));
        }
        let meta = Arc::clone(&self.store)
            .head(&Path::from(object_key.as_str()))
            .await
            .map_err(|e| store_err(&e))?;
        Ok(BlobPackDescriptor {
            pack_id: location.pack,
            object_key,
            byte_len: meta.size,
            slots,
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use object_store::memory::InMemory;

    use super::*;

    #[tokio::test]
    async fn slot_of_another_callset_is_never_returned() {
        let mut packs = BlobPackManager::new(Arc::new(InMemory::new()), "data");
        let (location, _) = packs.append_capsule(CallsetId(1), b"one").await.unwrap();
        for _ in ["open pack", "sealed pack"] {
            let own = packs.read_callset_capsule(location, CallsetId(1)).await;
            assert_eq!(own.unwrap().as_ref(), b"one");
            let foreign = packs.read_callset_capsule(location, CallsetId(2)).await;
            assert!(matches!(foreign, Err(CoreError::Codec(_))));
            packs.flush_open_pack().await.unwrap();
        }
    }
}
