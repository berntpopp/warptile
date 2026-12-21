//! [`BlobPackManager`]: allocates `.blob` packs, seals them into `object_store`, and serves
//! single-capsule `GetRange` reads.

use std::collections::BTreeMap;
use std::sync::Arc;

use bytes::Bytes;
use object_store::path::Path;
use object_store::{ObjectStore, ObjectStoreExt as _, PutPayload};
use warptile_core::{BlobPackId, CallsetId, CoreError, PackSlot};

use crate::blob_pack::{
    BLOB_DATA_START, BlobPackBuilder, BlobPackDescriptor, BlobPackReader, BlobSlotEntry,
    CapsuleLocation, slot_missing,
};
use crate::frame::{len_u64, store_err};

/// Allocates capsules into `.blob` packs and fetches them by `(BlobPackId, PackSlot)`.
#[derive(Debug)]
pub struct BlobPackManager {
    store: Arc<dyn ObjectStore>,
    prefix: String,
    open: Option<BlobPackBuilder>,
    next_pack_id: u64,
    sealed: BTreeMap<BlobPackId, BlobPackDescriptor>,
}

impl BlobPackManager {
    /// Creates a manager writing packs under `{prefix}/packs/`.
    #[must_use]
    pub fn new(store: Arc<dyn ObjectStore>, prefix: &str) -> Self {
        Self {
            store,
            prefix: prefix.trim_matches('/').to_owned(),
            open: None,
            next_pack_id: 0,
            sealed: BTreeMap::new(),
        }
    }

    /// Restores a manager from manifest pack descriptors (next id = max sealed id + 1).
    #[must_use]
    pub fn with_descriptors(
        store: Arc<dyn ObjectStore>,
        prefix: &str,
        descriptors: impl IntoIterator<Item = BlobPackDescriptor>,
    ) -> Self {
        let mut manager = Self::new(store, prefix);
        for d in descriptors {
            manager.next_pack_id = manager.next_pack_id.max(d.pack_id.0.saturating_add(1));
            manager.sealed.insert(d.pack_id, d);
        }
        manager
    }

    /// Object-store key of `pack_id`.
    #[must_use]
    pub fn object_key(&self, pack_id: BlobPackId) -> String {
        if self.prefix.is_empty() {
            format!("packs/{:020}.blob", pack_id.0)
        } else {
            format!("{}/packs/{:020}.blob", self.prefix, pack_id.0)
        }
    }

    /// Sealed pack directory.
    #[must_use]
    pub const fn descriptors(&self) -> &BTreeMap<BlobPackId, BlobPackDescriptor> {
        &self.sealed
    }

    /// Number of capsules buffered in the open (unsealed) pack.
    #[must_use]
    pub fn open_capsule_count(&self) -> usize {
        self.open.as_ref().map_or(0, BlobPackBuilder::len)
    }

    /// Appends a capsule, sealing and uploading the pack as soon as it holds 64 capsules.
    ///
    /// Returns the capsule location and, if the append sealed a pack, its descriptor.
    ///
    /// # Errors
    /// Returns builder errors or [`CoreError::Storage`] if the sealed upload fails.
    pub async fn append_capsule(
        &mut self,
        callset_id: CallsetId,
        capsule: &[u8],
    ) -> Result<(CapsuleLocation, Option<BlobPackDescriptor>), CoreError> {
        if self.open.as_ref().is_some_and(BlobPackBuilder::is_full) {
            self.seal_open().await?;
        }
        let mut builder = if let Some(b) = self.open.take() {
            b
        } else {
            let id = BlobPackId(self.next_pack_id);
            self.next_pack_id =
                self.next_pack_id
                    .checked_add(1)
                    .ok_or(CoreError::IntegerOverflow {
                        context: "blob pack id",
                    })?;
            BlobPackBuilder::new(id)
        };
        let appended = builder.append_capsule(callset_id, capsule);
        let pack = builder.pack_id();
        let full = builder.is_full();
        self.open = Some(builder);
        let slot = appended?;
        let sealed = if full { self.seal_open().await? } else { None };
        Ok((CapsuleLocation { pack, slot }, sealed))
    }

    /// Seals and uploads the open pack (even if partially filled).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the upload fails (the pack stays open for retry).
    pub async fn seal_open(&mut self) -> Result<Option<BlobPackDescriptor>, CoreError> {
        let Some(builder) = self.open.take() else {
            return Ok(None);
        };
        if builder.is_empty() {
            return Ok(None);
        }
        let key = self.object_key(builder.pack_id());
        let sealed = builder.clone().finish(key.clone())?;
        let payload = PutPayload::from(sealed.bytes);
        if let Err(e) = self.store.put(&Path::from(key.as_str()), payload).await {
            self.open = Some(builder);
            return Err(store_err(&e));
        }
        let descriptor = sealed.descriptor;
        self.sealed.insert(descriptor.pack_id, descriptor.clone());
        Ok(Some(descriptor))
    }

    /// Reads one capsule with a single `get_range` (or from the open pack buffer).
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for unknown packs/slots, [`CoreError::Storage`] on I/O
    /// failure, or [`CoreError::ChecksumMismatch`] on corruption.
    pub async fn read_capsule(&self, location: CapsuleLocation) -> Result<Bytes, CoreError> {
        if let Some(open) = self.open.as_ref().filter(|b| b.pack_id() == location.pack) {
            return open
                .get_capsule(location.slot)
                .map(Bytes::copy_from_slice)
                .ok_or_else(|| slot_missing(location.pack, location.slot));
        }
        let descriptor = self
            .sealed
            .get(&location.pack)
            .ok_or_else(|| CoreError::NotFound(format!("blob pack {}", location.pack.0)))?;
        let entry = descriptor
            .entry(location.slot)
            .ok_or_else(|| slot_missing(location.pack, location.slot))?;
        self.fetch_entry(&descriptor.object_key, entry).await
    }

    /// Fetches the slot table of a sealed pack directly from the object store (`1560` bytes).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or header decoding errors.
    pub async fn read_slot_table(
        &self,
        pack_id: BlobPackId,
    ) -> Result<Vec<BlobSlotEntry>, CoreError> {
        let key = self.object_key(pack_id);
        let end = len_u64(BLOB_DATA_START, "pack header length")?;
        let header = self
            .store
            .get_range(&Path::from(key.as_str()), 0..end)
            .await
            .map_err(|e| store_err(&e))?;
        let (found, entries) = BlobPackReader::parse_header(&header)?;
        if found != pack_id {
            return Err(CoreError::Codec(format!(
                "pack object {key} declares id {}",
                found.0
            )));
        }
        Ok(entries)
    }

    /// Reads a capsule without a cached descriptor (slot-table read + capsule `get_range`).
    ///
    /// # Errors
    /// Same as [`BlobPackManager::read_capsule`].
    pub async fn read_capsule_uncached(
        &self,
        pack_id: BlobPackId,
        slot: PackSlot,
    ) -> Result<Bytes, CoreError> {
        let entries = self.read_slot_table(pack_id).await?;
        let entry = entries
            .get(usize::from(slot.0))
            .ok_or_else(|| slot_missing(pack_id, slot))?;
        self.fetch_entry(&self.object_key(pack_id), entry).await
    }

    async fn fetch_entry(&self, key: &str, entry: &BlobSlotEntry) -> Result<Bytes, CoreError> {
        let bytes = self
            .store
            .get_range(&Path::from(key), entry.byte_range()?)
            .await
            .map_err(|e| store_err(&e))?;
        entry.verify(&bytes)?;
        Ok(bytes)
    }
}
