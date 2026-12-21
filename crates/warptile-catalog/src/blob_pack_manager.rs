//! [`BlobPackManager`]: allocates `.blob` packs, seals them into `object_store` strictly with
//! `PutMode::Create` and collision-free 128-bit IDs, and serves single-capsule `GetRange` reads.

use std::collections::BTreeMap;
use std::sync::Arc;

use bytes::Bytes;
use object_store::path::Path;
use object_store::{ObjectStore, ObjectStoreExt as _};
use warptile_core::{BlobPackId, CallsetId, CoreError, PackSlot};

use crate::blob_pack::{
    BLOB_DATA_START, BlobPackBuilder, BlobPackDescriptor, BlobPackReader, BlobSlotEntry,
    CapsuleLocation, slot_missing,
};
use crate::frame::{fresh_object_uid, len_u64, put_create_bytes, store_err};

/// Allocates capsules into `.blob` packs and fetches them by `(BlobPackId, PackSlot)`.
#[derive(Debug, Clone)]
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

    /// Restores a manager from manifest pack descriptors (`next_pack_id = max + 1`).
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

    fn packs_dir(&self) -> String {
        if self.prefix.is_empty() {
            "packs".to_owned()
        } else {
            format!("{}/packs", self.prefix)
        }
    }

    /// Generates a fresh collision-free object key for `pack_id`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if CSPRNG generation fails.
    pub fn fresh_object_key(&self, pack_id: BlobPackId) -> Result<String, CoreError> {
        let uid = fresh_object_uid()?;
        Ok(format!("{}/{:020}_{uid}.blob", self.packs_dir(), pack_id.0))
    }

    /// Returns the known object-store key of `pack_id`, if registered.
    #[must_use]
    pub fn object_key(&self, pack_id: BlobPackId) -> Option<&str> {
        self.sealed.get(&pack_id).map(|d| d.object_key.as_str())
    }

    /// Sealed pack directory.
    #[must_use]
    pub const fn descriptors(&self) -> &BTreeMap<BlobPackId, BlobPackDescriptor> {
        &self.sealed
    }

    /// Registers an externally loaded or rebased sealed pack descriptor.
    pub fn register_descriptor(&mut self, descriptor: BlobPackDescriptor) {
        self.next_pack_id = self
            .next_pack_id
            .max(descriptor.pack_id.0.saturating_add(1));
        self.sealed.insert(descriptor.pack_id, descriptor);
    }

    /// Number of capsules buffered in the open (unsealed) pack.
    #[must_use]
    pub fn open_capsule_count(&self) -> usize {
        self.open.as_ref().map_or(0, BlobPackBuilder::len)
    }

    /// Borrows the open unsealed builder, if any.
    #[must_use]
    pub const fn open_builder(&self) -> Option<&BlobPackBuilder> {
        self.open.as_ref()
    }

    /// Appends a capsule, sealing and uploading the pack (`PutMode::Create`) once it holds 64 capsules.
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

    /// Restores an unsealed capsule recovered from a durable `.wal` segment before `flush()`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the slot sequence does not match.
    pub fn restore_open_capsule(
        &mut self,
        location: CapsuleLocation,
        callset_id: CallsetId,
        capsule: &[u8],
    ) -> Result<(), CoreError> {
        if self.sealed.contains_key(&location.pack) {
            return Ok(());
        }
        self.next_pack_id = self.next_pack_id.max(location.pack.0.saturating_add(1));
        if self
            .open
            .as_ref()
            .is_some_and(|b| b.pack_id() != location.pack)
        {
            self.open = None;
        }
        let builder = self
            .open
            .get_or_insert_with(|| BlobPackBuilder::new(location.pack));
        if builder.find_callset(callset_id).is_some() {
            return Ok(());
        }
        let slot = builder.append_capsule(callset_id, capsule)?;
        if slot != location.slot {
            return Err(CoreError::Codec(format!(
                "recovered open capsule slot {} mismatches expected {}",
                slot.0, location.slot.0
            )));
        }
        Ok(())
    }

    /// Seals and uploads a copy of the open pack (`PutMode::Create`) WITHOUT clearing `self.open`,
    /// allowing the caller to clear `self.open` only after a manifest CAS commit succeeds.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on upload failure.
    pub async fn stage_seal_open(&self) -> Result<Option<BlobPackDescriptor>, CoreError> {
        let Some(builder) = self.open.as_ref() else {
            return Ok(None);
        };
        if builder.is_empty() {
            return Ok(None);
        }
        let key = self.fresh_object_key(builder.pack_id())?;
        let sealed = builder.clone().finish(key.clone())?;
        put_create_bytes(&self.store, &key, sealed.bytes).await?;
        Ok(Some(sealed.descriptor))
    }

    /// Marks a previously staged open-pack seal as committed in memory.
    pub fn commit_staged_seal(&mut self, descriptor: BlobPackDescriptor) {
        if self
            .open
            .as_ref()
            .is_some_and(|b| b.pack_id() == descriptor.pack_id)
        {
            self.open = None;
        }
        self.register_descriptor(descriptor);
    }

    /// Seals and uploads the open pack immediately (`PutMode::Create`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the upload fails (the pack stays open for retry).
    pub async fn seal_open(&mut self) -> Result<Option<BlobPackDescriptor>, CoreError> {
        let Some(desc) = self.stage_seal_open().await? else {
            return Ok(None);
        };
        self.commit_staged_seal(desc.clone());
        Ok(Some(desc))
    }

    /// Re-stamps a newly sealed pack under `new_pack_id` (used during concurrent multi-writer CAS
    /// rebase when another writer already claimed `old_desc.pack_id`).
    ///
    /// # Errors
    /// Returns storage or decoding errors.
    pub async fn rebind_pack_id(
        &self,
        old_desc: &BlobPackDescriptor,
        new_pack_id: BlobPackId,
    ) -> Result<BlobPackDescriptor, CoreError> {
        let raw = self
            .store
            .get(&Path::from(old_desc.object_key.as_str()))
            .await
            .map_err(|e| store_err(&e))?
            .bytes()
            .await
            .map_err(|e| store_err(&e))?;
        let reader = BlobPackReader::open(&raw)?;
        let mut builder = BlobPackBuilder::new(new_pack_id);
        for (idx, entry) in reader.entries().iter().enumerate() {
            let slot = PackSlot(u8::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
                context: "pack slot",
            })?);
            let cap = reader.read_slot(slot)?;
            builder.append_capsule(entry.callset_id, cap)?;
        }
        let new_key = self.fresh_object_key(new_pack_id)?;
        let sealed = builder.finish(new_key.clone())?;
        put_create_bytes(&self.store, &new_key, sealed.bytes).await?;
        let _ = self
            .store
            .delete(&Path::from(old_desc.object_key.as_str()))
            .await;
        Ok(sealed.descriptor)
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

    async fn resolve_pack_key(&self, pack_id: BlobPackId) -> Result<String, CoreError> {
        if let Some(d) = self.sealed.get(&pack_id) {
            return Ok(d.object_key.clone());
        }
        let dir = Path::from(self.packs_dir().as_str());
        let listing = self
            .store
            .list_with_delimiter(Some(&dir))
            .await
            .map_err(|e| store_err(&e))?;
        let prefix = format!("{:020}_", pack_id.0);
        listing
            .objects
            .iter()
            .find(|m| {
                m.location
                    .filename()
                    .is_some_and(|f| f.starts_with(&prefix))
            })
            .map(|m| m.location.as_ref().to_owned())
            .ok_or_else(|| CoreError::NotFound(format!("blob pack {}", pack_id.0)))
    }

    /// Fetches the slot table of a sealed pack directly from the object store (`1560` bytes).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or header decoding errors.
    pub async fn read_slot_table(
        &self,
        pack_id: BlobPackId,
    ) -> Result<Vec<BlobSlotEntry>, CoreError> {
        let key = self.resolve_pack_key(pack_id).await?;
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

    /// Reads a capsule without relying on cached slot entries (slot-table read + capsule `get_range`).
    ///
    /// # Errors
    /// Same as [`BlobPackManager::read_capsule`].
    pub async fn read_capsule_uncached(
        &self,
        pack_id: BlobPackId,
        slot: PackSlot,
    ) -> Result<Bytes, CoreError> {
        let key = self.resolve_pack_key(pack_id).await?;
        let entries = self.read_slot_table(pack_id).await?;
        let entry = entries
            .get(usize::from(slot.0))
            .ok_or_else(|| slot_missing(pack_id, slot))?;
        self.fetch_entry(&key, entry).await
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
