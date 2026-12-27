//! [`BlobPackManager`]: allocates `.blob` packs, seals them into `object_store` strictly with
//! `PutMode::Create` and collision-free 128-bit IDs, and serves single-capsule `GetRange` reads.

use std::sync::Arc;

use bytes::Bytes;
use object_store::path::Path;
use object_store::{ObjectStore, ObjectStoreExt as _};
use tokio::task::JoinSet;
use warptile_core::{BlobPackId, CAPSULES_PER_BLOB_PACK, CallsetId, CoreError, PackSlot};

use crate::blob_pack::{
    BLOB_DATA_START, BlobPackBuilder, BlobPackDescriptor, BlobPackReader, BlobSlotEntry,
    CapsuleLocation, PackDictCache, SealedBlobPack, fetch_verified_slot, slot_missing,
};
use crate::frame::{fresh_object_uid, len_u64, put_create_bytes, store_err};
use crate::pack_table::PackTable;

/// Maximum concurrent object-store `.blob` pack uploads during batch ingest.
const MAX_CONCURRENT_PACK_UPLOADS: usize = 16;
/// Number of full 64-capsule `.blob` packs built per bounded-memory rayon wave.
const PACK_BUILD_WAVE_SIZE: usize = 32;

/// Allocates capsules into `.blob` packs and fetches them by `(BlobPackId, PackSlot)`.
#[derive(Debug, Clone)]
pub struct BlobPackManager {
    pub(super) store: Arc<dyn ObjectStore>,
    prefix: String,
    pub(super) open: Option<BlobPackBuilder>,
    /// Lower limit of the id of the next pack, see [`Self::next_free_id`].
    pub(super) next_pack_id: u64,
    pub(super) sealed: PackTable,
    dict_cache: PackDictCache,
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
            sealed: PackTable::default(),
            dict_cache: PackDictCache::default(),
        }
    }

    /// Restores a manager from manifest pack descriptors (`next_pack_id = max + 1`).
    #[must_use]
    pub fn with_descriptors(
        store: Arc<dyn ObjectStore>,
        prefix: &str,
        descriptors: impl IntoIterator<Item = BlobPackDescriptor>,
    ) -> Self {
        Self::with_packs(store, prefix, descriptors.into_iter().collect())
    }

    /// Restores a manager for the `sealed` packs. The first new pack follows the last of them.
    pub(crate) fn with_packs(store: Arc<dyn ObjectStore>, prefix: &str, sealed: PackTable) -> Self {
        Self {
            sealed,
            ..Self::new(store, prefix)
        }
    }

    /// Takes the packs of a commit over.
    pub(crate) fn adopt(&mut self, sealed: &PackTable) {
        self.sealed = sealed.clone();
    }

    /// Id of the next pack. Only now this needs the last page of the packs.
    fn next_free_id(&self) -> Result<u64, CoreError> {
        let next = self.next_pack_id.max(self.sealed.next_id());
        self.sealed.ensure_read()?;
        Ok(next)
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
        self.sealed.get(pack_id).map(|d| d.object_key.as_str())
    }

    /// Sealed pack directory.
    #[must_use]
    pub const fn descriptors(&self) -> &PackTable {
        &self.sealed
    }

    /// Registers an externally loaded or rebased sealed pack descriptor.
    pub fn register_descriptor(&mut self, descriptor: BlobPackDescriptor) {
        self.sealed.insert(descriptor);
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
        let (location, full) = self.append_unsealed(callset_id, capsule)?;
        let sealed = if full { self.seal_open().await? } else { None };
        Ok((location, sealed))
    }

    /// Appends a capsule to the open pack in memory, returning its location and whether the pack is
    /// now full and must be sealed by the caller.
    pub(crate) fn append_unsealed(
        &mut self,
        callset_id: CallsetId,
        capsule: &[u8],
    ) -> Result<(CapsuleLocation, bool), CoreError> {
        if self.open.is_none() {
            let mut next = self.next_free_id()?;
            self.open = Some(BlobPackBuilder::new(alloc_pack_id(&mut next)?));
            self.next_pack_id = next;
        }
        let builder = self
            .open
            .as_mut()
            .ok_or_else(|| CoreError::Storage("no open blob pack".to_owned()))?;
        let slot = builder.append_capsule(callset_id, capsule)?;
        let pack = builder.pack_id();
        Ok((CapsuleLocation { pack, slot }, builder.is_full()))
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
        if self.sealed.get(location.pack).is_some() {
            return Ok(());
        }
        self.next_pack_id = self.next_pack_id.max(location.pack.0.saturating_add(1));
        if let Some(open) = &self.open
            && open.pack_id() != location.pack
        {
            return Err(CoreError::Codec(format!(
                "WAL registers callset {} in blob pack {} while pack {} was never sealed",
                callset_id.0,
                location.pack.0,
                open.pack_id().0
            )));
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
        let sealed = builder.clone().seal_with_dict(key.clone())?;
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

    /// Seals and uploads any open partial pack (`PutMode::Create`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the upload fails (the pack stays open for retry).
    pub async fn flush_open_pack(&mut self) -> Result<Option<BlobPackDescriptor>, CoreError> {
        self.seal_open().await
    }

    /// Appends a batch of capsules, filling any open partial pack first, building full 64-capsule
    /// `.blob` packs in parallel with `rayon`, and uploading sealed packs concurrently via
    /// `tokio::task::JoinSet` (bounded concurrency = 16).
    ///
    /// Any trailing partial pack (`< 64` capsules) remains in `self.open` until filled or flushed
    /// via [`Self::flush_open_pack`]. Preserves deterministic `BlobPackId` ordering and exact
    /// [`CapsuleLocation`] mapping matching `items` order.
    ///
    /// # Errors
    /// Returns builder validation errors, overflow errors, or [`CoreError::Storage`] on upload
    /// failure.
    pub async fn append_capsules_batch(
        &mut self,
        items: Vec<(CallsetId, Vec<u8>)>,
    ) -> Result<(Vec<CapsuleLocation>, Vec<BlobPackDescriptor>), CoreError> {
        if items.is_empty() {
            return Ok((Vec::new(), Vec::new()));
        }
        let mut locations = Vec::with_capacity(items.len());
        let mut next_pack_id = self.next_free_id()?;
        let mut open_builder = self.open.clone();
        let mut pre_sealed: Vec<(BlobPackBuilder, String)> = Vec::new();

        if open_builder.as_ref().is_some_and(BlobPackBuilder::is_full)
            && let Some(full_open) = open_builder.take()
        {
            let key = self.fresh_object_key(full_open.pack_id())?;
            pre_sealed.push((full_open, key));
        }

        let mut iter = items.into_iter();
        if let Some(mut builder) = open_builder.take() {
            while !builder.is_full() {
                let Some((callset_id, capsule)) = iter.next() else {
                    break;
                };
                let slot = builder.append_capsule(callset_id, &capsule)?;
                locations.push(CapsuleLocation {
                    pack: builder.pack_id(),
                    slot,
                });
            }
            if builder.is_full() {
                let key = self.fresh_object_key(builder.pack_id())?;
                pre_sealed.push((builder, key));
            } else {
                open_builder = Some(builder);
            }
        }

        let (full_chunks, trailing_items) = self.partition_full_chunks(iter, &mut next_pack_id)?;
        let (trailing_open, trailing_locs) =
            build_trailing_pack(trailing_items, &mut next_pack_id)?;
        if trailing_open.is_some() {
            open_builder = trailing_open;
        }

        let sealed_descriptors = self
            .build_and_upload_waves(pre_sealed, full_chunks, &mut locations)
            .await?;
        locations.extend(trailing_locs);

        self.open = open_builder;
        self.next_pack_id = next_pack_id;
        for desc in &sealed_descriptors {
            self.register_descriptor(desc.clone());
        }
        Ok((locations, sealed_descriptors))
    }

    fn partition_full_chunks(
        &self,
        mut iter: impl Iterator<Item = CapsuleItem>,
        next_pack_id: &mut u64,
    ) -> Result<PartitionedChunks, CoreError> {
        let cap = usize::from(CAPSULES_PER_BLOB_PACK);
        let mut full_chunks = Vec::new();
        let mut trailing_items = Vec::new();
        loop {
            let mut chunk = Vec::with_capacity(cap);
            for item in iter.by_ref().take(cap) {
                chunk.push(item);
            }
            if chunk.is_empty() {
                break;
            }
            if chunk.len() == cap {
                let pack_id = alloc_pack_id(next_pack_id)?;
                let key = self.fresh_object_key(pack_id)?;
                full_chunks.push((pack_id, key, chunk));
            } else {
                trailing_items = chunk;
                break;
            }
        }
        Ok((full_chunks, trailing_items))
    }

    async fn build_and_upload_waves(
        &self,
        pre_sealed: Vec<(BlobPackBuilder, String)>,
        full_chunks: Vec<FullPackChunk>,
        locations: &mut Vec<CapsuleLocation>,
    ) -> Result<Vec<BlobPackDescriptor>, CoreError> {
        let mut sealed_descriptors =
            Vec::with_capacity(pre_sealed.len().saturating_add(full_chunks.len()));
        let mut pending_first_wave: Vec<SealedBlobPack> = Vec::with_capacity(pre_sealed.len());
        for (builder, key) in pre_sealed {
            pending_first_wave.push(builder.seal_with_dict(key)?);
        }

        if full_chunks.is_empty() {
            if !pending_first_wave.is_empty() {
                let uploaded = upload_packs_concurrent(&self.store, pending_first_wave).await?;
                sealed_descriptors.extend(uploaded);
            }
            return Ok(sealed_descriptors);
        }

        let mut chunk_iter = full_chunks.into_iter();
        loop {
            let wave: Vec<FullPackChunk> = chunk_iter.by_ref().take(PACK_BUILD_WAVE_SIZE).collect();
            if wave.is_empty() {
                break;
            }
            let built = build_full_packs_parallel(wave)?;
            let mut to_upload =
                Vec::with_capacity(pending_first_wave.len().saturating_add(built.len()));
            to_upload.append(&mut pending_first_wave);
            for (sealed, chunk_locs) in built {
                locations.extend(chunk_locs);
                to_upload.push(sealed);
            }
            let uploaded = upload_packs_concurrent(&self.store, to_upload).await?;
            sealed_descriptors.extend(uploaded);
        }
        Ok(sealed_descriptors)
    }

    /// Reads the capsule at `location`, verifying that the slot belongs to `callset_id`, so a stale
    /// or reused slot can never return another subject's capsule.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the slot holds a different callset, and otherwise the errors
    /// of [`Self::read_capsule`].
    pub async fn read_callset_capsule(
        &self,
        location: CapsuleLocation,
        callset_id: CallsetId,
    ) -> Result<Bytes, CoreError> {
        let slot = usize::from(location.slot.0);
        let entry = match &self.open {
            Some(open) if open.pack_id() == location.pack => open.entries().get(slot),
            _ => self
                .sealed
                .get(location.pack)
                .and_then(|d| d.slots.get(slot)),
        };
        if let Some(found) = entry
            && found.callset_id != callset_id
        {
            return Err(CoreError::Codec(format!(
                "blob pack {} slot {slot} holds callset {}, expected {}",
                location.pack.0, found.callset_id.0, callset_id.0
            )));
        }
        self.read_capsule(location).await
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
        let descriptor = self.sealed.get(location.pack);
        // Otherwise a page that could not be read looks like a missing pack.
        self.sealed.ensure_read()?;
        let descriptor = descriptor
            .ok_or_else(|| CoreError::NotFound(format!("blob pack {}", location.pack.0)))?;
        let entry = descriptor
            .entry(location.slot)
            .ok_or_else(|| slot_missing(location.pack, location.slot))?;
        fetch_verified_slot(
            &self.store,
            &self.dict_cache,
            &descriptor.object_key,
            &descriptor.slots,
            entry,
            true,
        )
        .await
    }

    pub(super) async fn resolve_pack_key(&self, pack_id: BlobPackId) -> Result<String, CoreError> {
        if let Some(d) = self.sealed.get(pack_id) {
            return Ok(d.object_key.clone());
        }
        self.sealed.ensure_read()?;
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
        fetch_verified_slot(&self.store, &self.dict_cache, &key, &entries, entry, false).await
    }
}

type CapsuleItem = (CallsetId, Vec<u8>);
type FullPackChunk = (BlobPackId, String, Vec<CapsuleItem>);
type PartitionedChunks = (Vec<FullPackChunk>, Vec<CapsuleItem>);

fn alloc_pack_id(next_pack_id: &mut u64) -> Result<BlobPackId, CoreError> {
    let id = BlobPackId(*next_pack_id);
    *next_pack_id = next_pack_id
        .checked_add(1)
        .ok_or(CoreError::IntegerOverflow {
            context: "blob pack id",
        })?;
    Ok(id)
}

fn build_trailing_pack(
    items: Vec<(CallsetId, Vec<u8>)>,
    next_pack_id: &mut u64,
) -> Result<(Option<BlobPackBuilder>, Vec<CapsuleLocation>), CoreError> {
    if items.is_empty() {
        return Ok((None, Vec::new()));
    }
    let pack_id = alloc_pack_id(next_pack_id)?;
    let mut builder = BlobPackBuilder::new(pack_id);
    let mut locs = Vec::with_capacity(items.len());
    for (callset_id, capsule) in items {
        let slot = builder.append_capsule(callset_id, &capsule)?;
        locs.push(CapsuleLocation {
            pack: pack_id,
            slot,
        });
    }
    Ok((Some(builder), locs))
}

fn build_full_packs_parallel(
    chunks: Vec<FullPackChunk>,
) -> Result<Vec<(SealedBlobPack, Vec<CapsuleLocation>)>, CoreError> {
    use rayon::prelude::*;
    if chunks.len() <= 1 {
        chunks
            .into_iter()
            .map(|(pack_id, key, items)| build_one_pack(pack_id, key, items))
            .collect()
    } else {
        chunks
            .into_par_iter()
            .map(|(pack_id, key, items)| build_one_pack(pack_id, key, items))
            .collect()
    }
}

fn build_one_pack(
    pack_id: BlobPackId,
    key: String,
    items: Vec<(CallsetId, Vec<u8>)>,
) -> Result<(SealedBlobPack, Vec<CapsuleLocation>), CoreError> {
    let mut builder = BlobPackBuilder::new(pack_id);
    let mut locs = Vec::with_capacity(items.len());
    for (callset_id, capsule) in items {
        let slot = builder.append_capsule(callset_id, &capsule)?;
        locs.push(CapsuleLocation {
            pack: pack_id,
            slot,
        });
    }
    let sealed = builder.seal_with_dict(key)?;
    Ok((sealed, locs))
}

async fn upload_packs_concurrent(
    store: &Arc<dyn ObjectStore>,
    packs: Vec<SealedBlobPack>,
) -> Result<Vec<BlobPackDescriptor>, CoreError> {
    let total = packs.len();
    if total == 0 {
        return Ok(Vec::new());
    }
    let mut ordered: Vec<Option<BlobPackDescriptor>> = vec![None; total];
    let mut join_set: JoinSet<Result<(usize, BlobPackDescriptor), CoreError>> = JoinSet::new();

    for (idx, sealed) in packs.into_iter().enumerate() {
        while join_set.len() >= MAX_CONCURRENT_PACK_UPLOADS {
            collect_one_upload(&mut join_set, &mut ordered).await?;
        }
        let store_ref = Arc::clone(store);
        join_set.spawn(async move {
            let key = sealed.descriptor.object_key.clone();
            put_create_bytes(&store_ref, &key, sealed.bytes).await?;
            Ok((idx, sealed.descriptor))
        });
    }
    while !join_set.is_empty() {
        collect_one_upload(&mut join_set, &mut ordered).await?;
    }
    Ok(ordered.into_iter().flatten().collect())
}

async fn collect_one_upload(
    join_set: &mut JoinSet<Result<(usize, BlobPackDescriptor), CoreError>>,
    ordered: &mut [Option<BlobPackDescriptor>],
) -> Result<(), CoreError> {
    let Some(joined) = join_set.join_next().await else {
        return Ok(());
    };
    match joined {
        Ok(Ok((idx, desc))) => {
            if let Some(slot) = ordered.get_mut(idx) {
                *slot = Some(desc);
            }
            Ok(())
        }
        Ok(Err(err)) => {
            join_set.abort_all();
            Err(err)
        }
        Err(join_err) => {
            join_set.abort_all();
            Err(CoreError::Storage(format!(
                "blob pack upload task failed: {join_err}"
            )))
        }
    }
}
