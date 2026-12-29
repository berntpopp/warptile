//! Pack building and bounded-concurrency object-store upload helpers for [`super::BlobPackManager`].

use std::sync::Arc;

use object_store::ObjectStore;
use tokio::task::JoinSet;
use warptile_core::{BlobPackId, CallsetId, CoreError};

use super::{FullPackChunk, MAX_CONCURRENT_PACK_UPLOADS};
use crate::blob_pack::{BlobPackBuilder, BlobPackDescriptor, CapsuleLocation, SealedBlobPack};
use crate::frame::put_create_bytes;

pub(super) fn alloc_pack_id(next_pack_id: &mut u64) -> Result<BlobPackId, CoreError> {
    let id = BlobPackId(*next_pack_id);
    *next_pack_id = next_pack_id
        .checked_add(1)
        .ok_or(CoreError::IntegerOverflow {
            context: "blob pack id",
        })?;
    Ok(id)
}

pub(super) fn build_trailing_pack(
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

pub(super) fn build_full_packs_parallel(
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

pub(super) fn build_one_pack(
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

pub(super) async fn upload_packs_concurrent(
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

pub(super) async fn collect_one_upload(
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
