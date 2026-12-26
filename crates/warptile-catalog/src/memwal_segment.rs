//! Durable `.wal` segment encoding, `PutMode::Create` persistence, and crash-tail discovery for
//! [`ShardedMemWal`].
//!
//! Segments are written as [`MAGIC_WAL_V2`]: one Zstd body holding each entry's metadata followed
//! by its raw capsule bytes. Segments with records about several callsets of one slot have the same
//! layout and [`MAGIC_WAL_V3`], so that releases without such records refuse them. `MAGIC_WAL_V1`
//! segments (JSON byte arrays) remain readable.

use std::borrow::Cow;
use std::collections::BTreeSet;
use std::io::{BufReader, Read as _};
use std::sync::Arc;

use object_store::ObjectStore;
use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use rayon::prelude::*;
use warptile_core::CoreError;
use warptile_core::wire::{MAGIC_WAL_V1, WireCursor, WireWriter, verify_crc32};

use crate::engine_slot_capsules::CapsuleAttachment;
use crate::frame::{
    MAX_CONCURRENT_IO, fresh_object_uid, json_err, len_u32, len_u64, put_create_bytes, run_bounded,
    store_err, to_usize,
};
use crate::memwal::{
    CallsetRegistration, RetireReason, ShardedMemWal, WalEntry, WalRecord, WalSegmentRef,
};
use crate::memwal_fast_entry::read_delta;

/// Magic of binary Zstd `.wal` segments.
pub const MAGIC_WAL_V2: [u8; 8] = *b"WWAL\x02\x00\x00\x00";
/// Magic of segments that keep a callset beside the current one, or change which one is current.
pub const MAGIC_WAL_V3: [u8; 8] = *b"WWAL\x03\x00\x00\x00";
/// Zstd level of `.wal` segment bodies (written once per acknowledged ingest).
const WAL_ZSTD_LEVEL: i32 = 1;
/// Largest entry metadata a V2 segment may hold. The largest legitimate one is an assay scope.
const MAX_ENTRY_JSON_BYTES: u64 = 256 << 20;
/// Largest capsule a V2 segment may hold.
const MAX_JOURNALED_CAPSULE_BYTES: u64 = 1 << 30;
/// Marks a key segment written by `flush()`, which is live only while a manifest references it.
const FLUSH_MARKER: &str = "flush";

/// Uploads `entries` as one immutable segment and returns its manifest reference.
///
/// `epoch` is `Some` for segments that acknowledge a write by themselves and are therefore
/// recovered from the unreferenced tail, and `None` for segments staged for a manifest commit.
pub(crate) async fn write_segment(
    store: &Arc<dyn ObjectStore>,
    prefix: &str,
    segment_id: u64,
    epoch: Option<u64>,
    entries: &[&WalEntry],
) -> Result<Option<WalSegmentRef>, CoreError> {
    let (Some(first), Some(last)) = (entries.first(), entries.last()) else {
        return Ok(None);
    };
    let marker = epoch.map_or_else(|| FLUSH_MARKER.to_owned(), |e| format!("e{e:010}"));
    let object_key = segment_key(prefix, &format!("{segment_id:020}_{marker}"))?;
    let bytes = encode_segment(segment_id, entries)?;
    let seg = WalSegmentRef {
        segment_id,
        object_key,
        first_lsn: first.lsn,
        last_lsn: last.lsn,
        entry_count: len_u32(entries.len(), "WAL segment entry count")?,
        stripes: entries.iter().map(|e| e.shard.stripe).collect(),
        byte_len: len_u64(bytes.len(), "WAL segment length")?,
    };
    put_create_bytes(store, &seg.object_key, bytes).await?;
    Ok(Some(seg))
}

pub(crate) fn is_segment_key(object_key: &str) -> bool {
    object_key.contains("wal/seg_")
}

/// Fencing epoch of an acknowledged segment key (`0` for legacy keys), or `None` for segments
/// staged by `flush()`.
pub(crate) fn segment_epoch(object_key: &str) -> Option<u64> {
    let name = object_key.rsplit('/').next().unwrap_or(object_key);
    let parts: Vec<&str> = name.split('_').collect();
    match parts.as_slice() {
        ["seg", _, marker, _] => marker.strip_prefix('e')?.parse().ok(),
        _ => Some(0),
    }
}

/// Fetches and decodes `segments` concurrently, returning them in input order.
pub(crate) async fn fetch_segments(
    store: &Arc<dyn ObjectStore>,
    segments: &[WalSegmentRef],
) -> Result<Vec<Vec<WalEntry>>, CoreError> {
    let mut loaded = run_bounded(
        segments.iter().enumerate(),
        MAX_CONCURRENT_IO,
        |(idx, seg)| async move {
            let raw = crate::engine_recover::fetch(store, &seg.object_key).await?;
            Ok((idx, seg, raw))
        },
    )
    .await?;
    loaded.sort_unstable_by_key(|(idx, _, _)| *idx);
    let decode = |(_, seg, raw): &(usize, &WalSegmentRef, bytes::Bytes)| {
        let (segment_id, entries) = decode_segment(raw)?;
        if segment_id != seg.segment_id {
            return Err(CoreError::Codec(format!(
                "WAL segment object {} declares id {segment_id}",
                seg.object_key
            )));
        }
        Ok(entries)
    };
    loaded.par_iter().map(decode).collect()
}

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
        let epoch = Some(self.writer_epoch);
        let seg = write_segment(store, prefix, segment_id, epoch, &pending).await?;
        if let Some(seg) = &seg {
            self.durable_lsn = self.durable_lsn.max(seg.last_lsn);
        }
        Ok(seg)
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
        let loaded = fetch_segments(store, segments).await?;
        wal.restore(loaded.into_iter().flatten().filter(|e| !is_folded(e)));
        if let Some(last) = segments.iter().map(|s| s.last_lsn).max() {
            wal.ensure_next_lsn(last.saturating_add(1));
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
        Self::discover_tail(store, prefix, after_lsn, 0, known_keys).await
    }

    /// Like [`Self::discover_unflushed_tail`], ignoring segments of fenced-off writers
    /// (`epoch < min_epoch`) and segments staged by `flush()` that no manifest references.
    ///
    /// Returns [`CoreError::NotFound`] if a listed segment was deleted before it could be read; the
    /// caller must then reload the snapshot, because a newer one may contain the segment's entries.
    pub(crate) async fn discover_tail(
        store: &Arc<dyn ObjectStore>,
        prefix: &str,
        after_lsn: u64,
        min_epoch: u64,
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
        let candidates = listing.objects.into_iter().filter(|meta| {
            let key = meta.location.as_ref();
            !known_keys.contains(key) && segment_epoch(key).is_some_and(|e| e >= min_epoch)
        });
        let read_err = |e: &object_store::Error| match e {
            object_store::Error::NotFound { path, .. } => {
                CoreError::NotFound(format!("WAL segment {path} was deleted while opening"))
            }
            other => store_err(other),
        };
        let fetched = run_bounded(candidates, MAX_CONCURRENT_IO, |meta| async move {
            if meta.size >= 32 {
                let hdr = store
                    .get_range(&meta.location, 0..32)
                    .await
                    .map_err(|e| read_err(&e))?;
                if let Ok((_, _, hdr_last_lsn)) = peek_segment_header(&hdr)
                    && hdr_last_lsn <= after_lsn
                {
                    return Ok(None);
                }
            }
            let raw = async { store.get(&meta.location).await?.bytes().await }
                .await
                .map_err(|e| read_err(&e))?;
            Ok(Some((meta, raw)))
        })
        .await?;
        let decode = |(meta, raw): &(object_store::ObjectMeta, bytes::Bytes)| {
            let (segment_id, entries) = decode_segment(raw)?;
            let (Some(first), Some(last)) = (entries.first(), entries.last()) else {
                return Ok(None);
            };
            if last.lsn <= after_lsn {
                return Ok(None);
            }
            let seg_ref = WalSegmentRef {
                segment_id,
                object_key: meta.location.as_ref().to_owned(),
                first_lsn: first.lsn,
                last_lsn: last.lsn,
                entry_count: len_u32(entries.len(), "recovered WAL entry count")?,
                stripes: entries.iter().map(|e| e.shard.stripe).collect(),
                byte_len: meta.size,
            };
            Ok(Some((seg_ref, entries)))
        };
        let fetched: Vec<_> = fetched.into_iter().flatten().collect();
        let decoded = fetched.par_iter().map(decode);
        let decoded = decoded.collect::<Result<Vec<_>, CoreError>>()?;
        let mut found: Vec<_> = decoded.into_iter().flatten().collect();
        found.sort_by_key(|(s, _)| (s.first_lsn, s.segment_id));
        Ok(found)
    }
}

fn peek_segment_header(hdr: &[u8]) -> Result<(u64, u64, u64), CoreError> {
    let mut cur = WireCursor::new(hdr);
    let _ = read_magic(&mut cur)?;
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
    segment_key(prefix, &format!("{segment_id:020}"))
}

fn segment_key(prefix: &str, stem: &str) -> Result<String, CoreError> {
    let uid = fresh_object_uid()?;
    let prefix = prefix.trim_matches('/');
    let sep = if prefix.is_empty() { "" } else { "/" };
    Ok(format!("{prefix}{sep}wal/seg_{stem}_{uid}.wal"))
}

/// Whether releases that know one callset per slot would misread `record`.
fn needs_v3(record: &WalRecord) -> bool {
    match record {
        WalRecord::RegisterCallset(reg) => reg.kept,
        WalRecord::UseCallset { .. } | WalRecord::AttachCapsule(_) => true,
        WalRecord::RetireCallset { reason, .. } => *reason == RetireReason::SetAside,
        _ => false,
    }
}

/// Returns `true` for [`MAGIC_WAL_V2`] and [`MAGIC_WAL_V3`], and `false` for `MAGIC_WAL_V1`.
fn read_magic(cur: &mut WireCursor<'_>) -> Result<bool, CoreError> {
    match cur.read_array::<8>()? {
        MAGIC_WAL_V1 => Ok(false),
        MAGIC_WAL_V2 | MAGIC_WAL_V3 => Ok(true),
        actual => Err(CoreError::unknown_magic(MAGIC_WAL_V3, actual)),
    }
}

/// Splits the raw capsule journal out of `entry` so that it is not serialized as JSON.
fn split_capsule(entry: &WalEntry) -> (Cow<'_, WalEntry>, Option<&[u8]>) {
    let split = match &entry.record {
        WalRecord::RegisterCallset(reg) => reg.unsealed_capsule.as_ref().map(|capsule| {
            let reg = CallsetRegistration {
                unsealed_capsule: None,
                ..*reg
            };
            (WalRecord::RegisterCallset(reg), capsule)
        }),
        WalRecord::AttachCapsule(attached) => attached.unsealed_capsule.as_ref().map(|capsule| {
            let attached = CapsuleAttachment {
                unsealed_capsule: None,
                ..*attached
            };
            (WalRecord::AttachCapsule(attached), capsule)
        }),
        _ => None,
    };
    let Some((record, capsule)) = split else {
        return (Cow::Borrowed(entry), None);
    };
    let meta = WalEntry {
        lsn: entry.lsn,
        shard: entry.shard,
        record,
    };
    (Cow::Owned(meta), Some(capsule))
}

/// Encodes `entries` (LSN-ordered) as a CRC32-framed [`MAGIC_WAL_V2`] or [`MAGIC_WAL_V3`] segment.
///
/// Layout: magic, `segment_id`, `first_lsn`, `last_lsn` (`u64`), entry count (`u32`), raw body
/// length (`u64`), Zstd body, CRC32. The body repeats `(len: u32, entry metadata JSON,
/// has_capsule: u8, [len: u32, capsule bytes])`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on JSON or Zstd failure or [`CoreError::IntegerOverflow`].
pub fn encode_segment(segment_id: u64, entries: &[&WalEntry]) -> Result<Vec<u8>, CoreError> {
    let mut body = WireWriter::new();
    for entry in entries {
        let (meta, capsule) = split_capsule(entry);
        let json = serde_json::to_vec(meta.as_ref()).map_err(|e| json_err(&e))?;
        let json_len = len_u64(json.len(), "WAL entry length")?;
        check_entry_len(json_len, MAX_ENTRY_JSON_BYTES, "WAL entry")?;
        body.write_bytes_u32(&json)?;
        body.write_u8(u8::from(capsule.is_some()));
        if let Some(capsule) = capsule {
            let capsule_len = len_u64(capsule.len(), "WAL capsule length")?;
            check_entry_len(capsule_len, MAX_JOURNALED_CAPSULE_BYTES, "WAL capsule")?;
            body.write_bytes_u32(capsule)?;
        }
    }
    let body = body.into_bytes();
    let packed = zstd::bulk::compress(&body, WAL_ZSTD_LEVEL)
        .map_err(|e| CoreError::Codec(format!("WAL segment compression failed: {e}")))?;
    let mut w = WireWriter::with_capacity(packed.len().saturating_add(64));
    w.write_raw(if entries.iter().any(|e| needs_v3(&e.record)) {
        &MAGIC_WAL_V3
    } else {
        &MAGIC_WAL_V2
    });
    w.write_u64(segment_id);
    w.write_u64(entries.first().map_or(0, |e| e.lsn));
    w.write_u64(entries.last().map_or(0, |e| e.lsn));
    w.write_u32(len_u32(entries.len(), "WAL segment entry count")?);
    w.write_u64(len_u64(body.len(), "WAL segment body length")?);
    w.write_raw(&packed);
    let crc = w.crc32();
    w.write_u32(crc);
    Ok(w.into_bytes())
}

fn read_v1_entry(cur: &mut WireCursor<'_>) -> Result<WalEntry, CoreError> {
    let json = cur.read_bytes_u32()?;
    verify_crc32(json, cur.read_u32()?)?;
    serde_json::from_slice(json).map_err(|e| json_err(&e))
}

/// Decompresses a V2 body entry by entry, so that a damaged segment cannot demand more memory than
/// its entries may take.
struct BodyReader<'a> {
    zstd: BufReader<zstd::stream::read::Decoder<'a, BufReader<&'a [u8]>>>,
    /// Bytes that the header promises and that were not read yet.
    remaining: u64,
}

impl<'a> BodyReader<'a> {
    fn new(cur: &mut WireCursor<'a>) -> Result<Self, CoreError> {
        let remaining = cur.read_u64()?;
        let packed = cur.read_slice(cur.remaining())?;
        Ok(Self {
            zstd: BufReader::new(
                zstd::stream::read::Decoder::new(packed).map_err(|e| body_err(&e))?,
            ),
            remaining,
        })
    }

    fn read_exact<const N: usize>(&mut self) -> Result<[u8; N], CoreError> {
        let mut out = [0_u8; N];
        self.zstd.read_exact(&mut out).map_err(|e| body_err(&e))?;
        self.consume(len_u64(N, "WAL segment field")?)?;
        Ok(out)
    }

    fn consume(&mut self, bytes: u64) -> Result<(), CoreError> {
        self.remaining = self.remaining.checked_sub(bytes).ok_or_else(|| {
            CoreError::Codec("WAL segment body is longer than its header states".to_owned())
        })?;
        Ok(())
    }

    fn read_bytes(&mut self, limit: u64, what: &'static str) -> Result<Vec<u8>, CoreError> {
        let len = u64::from(u32::from_le_bytes(self.read_exact()?));
        check_entry_len(len, limit, what)?;
        self.consume(len)?;
        let mut out = Vec::new();
        (&mut self.zstd)
            .take(len)
            .read_to_end(&mut out)
            .map_err(|e| body_err(&e))?;
        if len_u64(out.len(), what)? != len {
            return Err(CoreError::Codec(format!("{what} is truncated")));
        }
        Ok(out)
    }

    fn read_entry(&mut self) -> Result<WalEntry, CoreError> {
        let json = self.read_bytes(MAX_ENTRY_JSON_BYTES, "WAL entry")?;
        let mut entry = match read_delta(&json) {
            Some(entry) => entry,
            None => serde_json::from_slice(&json).map_err(|e| json_err(&e))?,
        };
        let [has_capsule] = self.read_exact()?;
        if has_capsule != 0 {
            let Some((_, capsule)) = entry.record.capsule_mut() else {
                return Err(CoreError::Codec(
                    "WAL capsule bytes on a non-registration entry".to_owned(),
                ));
            };
            *capsule = Some(self.read_bytes(MAX_JOURNALED_CAPSULE_BYTES, "WAL capsule")?);
        }
        Ok(entry)
    }

    fn finish(mut self) -> Result<(), CoreError> {
        let mut extra = [0_u8; 1];
        if self.remaining != 0 || self.zstd.read(&mut extra).map_err(|e| body_err(&e))? != 0 {
            return Err(CoreError::Codec("trailing bytes in WAL segment".to_owned()));
        }
        Ok(())
    }
}

fn body_err(e: &std::io::Error) -> CoreError {
    CoreError::Codec(format!("WAL segment body: {e}"))
}

fn check_entry_len(len: u64, limit: u64, what: &str) -> Result<(), CoreError> {
    if len > limit {
        return Err(CoreError::Codec(format!(
            "{what} of {len} bytes exceeds the limit of {limit}"
        )));
    }
    Ok(())
}

/// Decodes and verifies a [`MAGIC_WAL_V2`] or `MAGIC_WAL_V1` segment into `(segment_id, entries)`.
///
/// # Errors
/// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], [`CoreError::WireEof`],
/// or [`CoreError::Codec`] for malformed entries.
pub fn decode_segment(bytes: &[u8]) -> Result<(u64, Vec<WalEntry>), CoreError> {
    CoreError::reject_newer(MAGIC_WAL_V3, bytes)?;
    let body_len = bytes.len().checked_sub(4).ok_or(CoreError::WireEof {
        needed: 4,
        remaining: bytes.len(),
    })?;
    let body = bytes.get(..body_len).unwrap_or_default();
    let mut tail = WireCursor::new(bytes.get(body_len..).unwrap_or_default());
    verify_crc32(body, tail.read_u32()?)?;
    let mut cur = WireCursor::new(body);
    let is_v2 = read_magic(&mut cur)?;
    let segment_id = cur.read_u64()?;
    let first_lsn = cur.read_u64()?;
    let last_lsn = cur.read_u64()?;
    let count = to_usize(u64::from(cur.read_u32()?), "WAL segment entry count")?;
    let mut v2 = is_v2.then(|| BodyReader::new(&mut cur)).transpose()?;
    let mut entries = Vec::with_capacity(count.min(1 << 16));
    for _ in 0..count {
        let entry = match &mut v2 {
            Some(body) => body.read_entry()?,
            None => read_v1_entry(&mut cur)?,
        };
        if entry.lsn < first_lsn || entry.lsn > last_lsn {
            return Err(CoreError::Codec(format!(
                "WAL entry lsn {} outside segment range {first_lsn}..={last_lsn}",
                entry.lsn
            )));
        }
        entries.push(entry);
    }
    if let Some(body) = v2 {
        body.finish()?;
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

    /// A V2 segment with one entry whose body is `body`, declared as `raw_len` bytes long.
    fn segment_with_body(raw_len: u64, packed: &[u8]) -> Vec<u8> {
        let mut w = WireWriter::new();
        w.write_raw(&MAGIC_WAL_V2);
        for value in [1, 1, 1] {
            w.write_u64(value);
        }
        w.write_u32(1);
        w.write_u64(raw_len);
        w.write_raw(packed);
        let crc = w.crc32();
        w.write_u32(crc);
        w.into_bytes()
    }

    #[test]
    fn a_segment_cannot_demand_unbounded_memory() {
        // One entry of 4 GiB of zeros, a few hundred kilobytes when compressed.
        let mut encoder = zstd::stream::write::Encoder::new(Vec::new(), 1).unwrap();
        std::io::Write::write_all(&mut encoder, &u32::MAX.to_le_bytes()).unwrap();
        std::io::copy(
            &mut std::io::repeat(0).take(u64::from(u32::MAX)),
            &mut encoder,
        )
        .unwrap();
        let packed = encoder.finish().unwrap();
        let raw = segment_with_body(u64::from(u32::MAX) + 4, &packed);
        let err = decode_segment(&raw).unwrap_err().to_string();
        assert!(err.contains("exceeds the limit"), "{err}");

        // An entry longer than the declared body, and a body shorter than declared.
        let small = |body: &[u8]| zstd::bulk::compress(body, 1).unwrap();
        for raw in [
            segment_with_body(8, &small(&[9, 0, 0, 0, b'{', b'}', 0, 0, 0, 0, 0, 0, 0])),
            segment_with_body(400, &small(&[200, 0, 0, 0, b'{'])),
        ] {
            assert!(matches!(decode_segment(&raw), Err(CoreError::Codec(_))));
        }
    }
}
