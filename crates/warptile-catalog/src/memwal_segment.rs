//! Durable `MAGIC_WAL_V1` `.wal` segment encoding, `PutMode::Create` persistence, and crash-tail
//! discovery for [`ShardedMemWal`].

use std::collections::BTreeSet;
use std::sync::Arc;

use object_store::ObjectStore;
use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use warptile_core::CoreError;
use warptile_core::wire::{MAGIC_WAL_V1, WireCursor, WireWriter, verify_crc32};

use crate::frame::{
    fresh_object_uid, json_err, len_u32, len_u64, put_create_bytes, store_err, to_usize,
};
use crate::memwal::{ShardedMemWal, WalEntry, WalSegmentRef};

impl ShardedMemWal {
    /// Persists pending entries as an immutable `.wal` segment (`MAGIC_WAL_V1`, `PutMode::Create`)
    /// with a collision-free random key, marking them durable.
    ///
    /// # Errors
    /// Returns encoding errors or [`CoreError::Storage`] on upload failure.
    pub async fn persist_pending(
        &mut self,
        store: &Arc<dyn ObjectStore>,
        prefix: &str,
        segment_id: u64,
    ) -> Result<Option<WalSegmentRef>, CoreError> {
        let pending = self.pending();
        let (Some(first), Some(last)) = (pending.first(), pending.last()) else {
            return Ok(None);
        };
        let (first_lsn, last_lsn) = (first.lsn, last.lsn);
        let stripes = pending.iter().map(|e| e.shard.stripe).collect();
        let bytes = encode_segment(segment_id, &pending)?;
        let entry_count = len_u32(pending.len(), "WAL segment entry count")?;
        let object_key = fresh_segment_key(prefix, segment_id)?;
        let byte_len = len_u64(bytes.len(), "WAL segment length")?;
        put_create_bytes(store, &object_key, bytes).await?;
        self.durable_lsn = self.durable_lsn.max(last_lsn);
        Ok(Some(WalSegmentRef {
            segment_id,
            object_key,
            first_lsn,
            last_lsn,
            entry_count,
            stripes,
            byte_len,
        }))
    }

    /// Recovers a WAL from durable segments, skipping entries already folded into compacted `.wtl`
    /// state (`is_folded(entry) == true`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O failure or segment decoding errors.
    pub async fn recover(
        store: &Arc<dyn ObjectStore>,
        segments: &[WalSegmentRef],
        is_folded: impl Fn(&WalEntry) -> bool,
    ) -> Result<Self, CoreError> {
        let mut wal = Self::new(1);
        for seg in segments {
            let result = store
                .get(&Path::from(seg.object_key.as_str()))
                .await
                .map_err(|e| store_err(&e))?;
            let raw = result.bytes().await.map_err(|e| store_err(&e))?;
            let (segment_id, entries) = decode_segment(&raw)?;
            if segment_id != seg.segment_id {
                return Err(CoreError::Codec(format!(
                    "WAL segment object {} declares id {segment_id}",
                    seg.object_key
                )));
            }
            wal.next_lsn = wal.next_lsn.max(seg.last_lsn.saturating_add(1));
            wal.durable_lsn = wal.durable_lsn.max(seg.last_lsn);
            wal.restore(entries.into_iter().filter(|e| !is_folded(e)));
        }
        Ok(wal)
    }

    /// Discovers and decodes durable `.wal` segments under `{prefix}/wal/` whose `last_lsn > after_lsn`
    /// (recovering mutations acknowledged with `durable_wal = true` prior to an explicit `flush()`).
    ///
    /// # Errors
    /// Returns storage or segment CRC/codec errors.
    pub async fn discover_unflushed_tail(
        store: &Arc<dyn ObjectStore>,
        prefix: &str,
        after_lsn: u64,
        known_keys: &BTreeSet<String>,
    ) -> Result<Vec<(WalSegmentRef, Vec<WalEntry>)>, CoreError> {
        let clean = prefix.trim_matches('/');
        let wal_dir = if clean.is_empty() {
            Path::from("wal")
        } else {
            Path::from(format!("{clean}/wal").as_str())
        };
        let listing = match store.list_with_delimiter(Some(&wal_dir)).await {
            Ok(l) => l,
            Err(object_store::Error::NotFound { .. }) => return Ok(Vec::new()),
            Err(e) => return Err(store_err(&e)),
        };
        let mut found = Vec::new();
        for meta in listing.objects {
            let key = meta.location.as_ref().to_owned();
            if known_keys.contains(&key) {
                continue;
            }
            if meta.size >= 32 {
                let hdr = store
                    .get_range(&meta.location, 0..32)
                    .await
                    .map_err(|e| store_err(&e))?;
                if let Ok((_, _, hdr_last_lsn)) = peek_segment_header(&hdr)
                    && hdr_last_lsn <= after_lsn
                {
                    continue;
                }
            }
            let raw = store
                .get(&meta.location)
                .await
                .map_err(|e| store_err(&e))?
                .bytes()
                .await
                .map_err(|e| store_err(&e))?;
            let (segment_id, entries) = decode_segment(&raw)?;
            let (Some(first), Some(last)) = (entries.first(), entries.last()) else {
                continue;
            };
            if last.lsn <= after_lsn {
                continue;
            }
            let seg_ref = WalSegmentRef {
                segment_id,
                object_key: key,
                first_lsn: first.lsn,
                last_lsn: last.lsn,
                entry_count: len_u32(entries.len(), "recovered WAL entry count")?,
                stripes: entries.iter().map(|e| e.shard.stripe).collect(),
                byte_len: meta.size,
            };
            found.push((seg_ref, entries));
        }
        found.sort_by_key(|(s, _)| (s.first_lsn, s.segment_id));
        Ok(found)
    }
}

fn peek_segment_header(hdr: &[u8]) -> Result<(u64, u64, u64), CoreError> {
    let mut cur = WireCursor::new(hdr);
    cur.expect_magic(MAGIC_WAL_V1)?;
    let segment_id = cur.read_u64()?;
    let first_lsn = cur.read_u64()?;
    let last_lsn = cur.read_u64()?;
    Ok((segment_id, first_lsn, last_lsn))
}

/// Generates a collision-free object key for WAL segment `segment_id`.
///
/// # Errors
/// Returns [`CoreError::Storage`] if CSPRNG generation fails.
pub fn fresh_segment_key(prefix: &str, segment_id: u64) -> Result<String, CoreError> {
    let uid = fresh_object_uid()?;
    let prefix = prefix.trim_matches('/');
    if prefix.is_empty() {
        Ok(format!("wal/seg_{segment_id:020}_{uid}.wal"))
    } else {
        Ok(format!("{prefix}/wal/seg_{segment_id:020}_{uid}.wal"))
    }
}

/// Encodes `entries` (LSN-ordered) as a CRC32-framed `MAGIC_WAL_V1` segment.
///
/// # Errors
/// Returns [`CoreError::Codec`] on JSON failure or [`CoreError::IntegerOverflow`].
pub fn encode_segment(segment_id: u64, entries: &[&WalEntry]) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    w.write_raw(&MAGIC_WAL_V1);
    w.write_u64(segment_id);
    w.write_u64(entries.first().map_or(0, |e| e.lsn));
    w.write_u64(entries.last().map_or(0, |e| e.lsn));
    w.write_u32(len_u32(entries.len(), "WAL segment entry count")?);
    for entry in entries {
        let json = serde_json::to_vec(entry).map_err(|e| json_err(&e))?;
        w.write_bytes_u32(&json)?;
        w.write_u32(crc32fast::hash(&json));
    }
    let crc = w.crc32();
    w.write_u32(crc);
    Ok(w.into_bytes())
}

/// Decodes and verifies a `MAGIC_WAL_V1` segment into `(segment_id, entries)`.
///
/// # Errors
/// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], [`CoreError::WireEof`],
/// or [`CoreError::Codec`] for malformed entries.
pub fn decode_segment(bytes: &[u8]) -> Result<(u64, Vec<WalEntry>), CoreError> {
    let body_len = bytes.len().checked_sub(4).ok_or(CoreError::WireEof {
        needed: 4,
        remaining: bytes.len(),
    })?;
    let body = bytes.get(..body_len).unwrap_or_default();
    let mut tail = WireCursor::new(bytes.get(body_len..).unwrap_or_default());
    verify_crc32(body, tail.read_u32()?)?;
    let mut cur = WireCursor::new(body);
    cur.expect_magic(MAGIC_WAL_V1)?;
    let segment_id = cur.read_u64()?;
    let first_lsn = cur.read_u64()?;
    let last_lsn = cur.read_u64()?;
    let count = to_usize(u64::from(cur.read_u32()?), "WAL segment entry count")?;
    let mut entries = Vec::with_capacity(count.min(1 << 16));
    for _ in 0..count {
        let json = cur.read_bytes_u32()?;
        verify_crc32(json, cur.read_u32()?)?;
        let entry: WalEntry = serde_json::from_slice(json).map_err(|e| json_err(&e))?;
        if entry.lsn < first_lsn || entry.lsn > last_lsn {
            return Err(CoreError::Codec(format!(
                "WAL entry lsn {} outside segment range {first_lsn}..={last_lsn}",
                entry.lsn
            )));
        }
        entries.push(entry);
    }
    if !cur.is_eof() {
        return Err(CoreError::Codec("trailing bytes in WAL segment".to_owned()));
    }
    Ok((segment_id, entries))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use warptile_core::{ContigId, GlobalSubjectId, SubjectStripeId, WindowId};

    use super::*;
    use crate::memwal::{WalRecord, WalShardKey};

    #[test]
    fn segment_encode_decode_crc_and_range_lookup() {
        let win = WindowId {
            contig: ContigId(1),
            window_idx: 0,
        };
        let mut wal = ShardedMemWal::new(1);
        wal.append(
            WalShardKey {
                window: win,
                stripe: SubjectStripeId(0),
            },
            WalRecord::TombstoneSubject {
                subject: GlobalSubjectId(5),
                shredded: false,
            },
        );
        assert!(
            wal.view()
                .stripes_in_window(win)
                .contains(&SubjectStripeId(0))
        );
        assert!(
            wal.view()
                .windows_of_stripe(SubjectStripeId(0))
                .contains(&win)
        );
        let raw = encode_segment(7, &wal.pending()).unwrap();
        let (id, entries) = decode_segment(&raw).unwrap();
        assert_eq!((id, entries.len()), (7, 1));

        let mut bad = raw;
        bad[10] ^= 0x04;
        assert!(matches!(
            decode_segment(&bad),
            Err(CoreError::ChecksumMismatch { .. })
        ));
    }
}
