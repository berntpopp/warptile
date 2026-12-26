//! `SlateDB`-ready catalog key-value contract with atomic compare-and-swap semantics.
//!
//! [`CatalogKvStore`] is the narrow boundary every catalog component (manifest pointer, snapshot
//! objects, and hierarchical `cs/`/`subj/`/`pack/`/`tile/`/`vec/`/`ann/` partitions) is written
//! against. Two production backends are provided:
//!
//! - [`ObjectStoreCatalogKv`]: backed by any `Arc<dyn object_store::ObjectStore>` using single-RTT
//!   `PutMode::Create` / `PutMode::Update` conditional writes, `head()` existence checks, and
//!   `/`-preserving prefix hierarchies.
//! - [`InMemoryCatalogKv`]: a lock-protected ordered map for fast deterministic unit tests.

use std::collections::BTreeMap;
use std::future::Future;
use std::sync::Mutex;

use bytes::Bytes;
use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};

pub use crate::kv_object_store::{CasStrategy, ObjectStoreCatalogKv};

/// 4-byte magic prefix of every value frame persisted by object-store backends.
pub const MAGIC_KV_VALUE_V1: [u8; 4] = *b"WKV1";

/// Version token of one catalog key.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct KvVersion {
    /// Monotonic per-key sequence (`1` after creation, `+1` per successful swap).
    pub seq: u64,
    /// Backend `ETag` (object stores supporting conditional updates).
    pub e_tag: Option<String>,
    /// Backend object version identifier, if any.
    pub object_version: Option<String>,
}

impl KvVersion {
    /// Creates a version token carrying only a sequence number.
    #[must_use]
    pub const fn from_seq(seq: u64) -> Self {
        Self {
            seq,
            e_tag: None,
            object_version: None,
        }
    }
}

/// One versioned catalog value.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KvValue {
    /// Logical key.
    pub key: String,
    /// Opaque value bytes.
    pub value: Bytes,
    /// Version token required for a subsequent [`CatalogKvStore::compare_and_swap`].
    pub version: KvVersion,
}

/// Narrow atomic key-value contract (`SlateDB`-compatible) backing the MVCC catalog.
///
/// Conflicts are reported as [`CoreError::CasConflict`] with `expected` set to the caller's
/// expected sequence (`0` for creation) and `actual` set to the observed sequence (`0` if absent).
pub trait CatalogKvStore: Send + Sync {
    /// Reads the current value of `key`, or `None` if the key was never written.
    fn get(&self, key: &str) -> impl Future<Output = Result<Option<KvValue>, CoreError>> + Send;

    /// Metadata-only (`HEAD`) existence check avoiding full payload downloads.
    fn exists(&self, key: &str) -> impl Future<Output = Result<bool, CoreError>> + Send;

    /// Atomically creates `key` with `value`, failing if it already exists.
    fn put_if_not_exists(
        &self,
        key: &str,
        value: Bytes,
    ) -> impl Future<Output = Result<KvVersion, CoreError>> + Send;

    /// Atomically replaces `key` only if its current version equals `expected`.
    fn compare_and_swap(
        &self,
        key: &str,
        expected: &KvVersion,
        value: Bytes,
    ) -> impl Future<Output = Result<KvVersion, CoreError>> + Send;

    /// Lists all keys starting with `prefix` in ascending lexicographic order.
    fn list_prefix(
        &self,
        prefix: &str,
    ) -> impl Future<Output = Result<Vec<String>, CoreError>> + Send;
}

/// Encodes a value frame `WKV1 | seq (u64) | crc32 (u32) | payload`.
#[must_use]
pub fn encode_kv_frame(seq: u64, payload: &[u8]) -> Vec<u8> {
    let mut w = WireWriter::with_capacity(payload.len().saturating_add(16));
    w.write_raw(&MAGIC_KV_VALUE_V1);
    w.write_u64(seq);
    w.write_u32(crc32fast::hash(payload));
    w.write_raw(payload);
    w.into_bytes()
}

/// Decodes a value frame into `(seq, payload)`, verifying magic and CRC32.
///
/// # Errors
/// Returns [`CoreError::Codec`] on bad magic, [`CoreError::WireEof`] on truncation, or
/// [`CoreError::ChecksumMismatch`] on corruption.
pub fn decode_kv_frame(bytes: &[u8]) -> Result<(u64, Bytes), CoreError> {
    let mut cur = WireCursor::new(bytes);
    let magic = cur.read_array::<4>()?;
    if let [b'W', b'K', b'V', version @ b'2'..=b'9'] = magic {
        return Err(CoreError::NewerFormat {
            kind: magic,
            needs: u32::from(version - b'0'),
            reads: 1,
        });
    }
    if magic != MAGIC_KV_VALUE_V1 {
        return Err(CoreError::Codec(format!(
            "invalid catalog KV value magic {magic:?}"
        )));
    }
    let seq = cur.read_u64()?;
    let crc = cur.read_u32()?;
    let payload = cur.read_slice(cur.remaining())?;
    verify_crc32(payload, crc)?;
    Ok((seq, Bytes::copy_from_slice(payload)))
}

/// Lock-protected ordered in-memory [`CatalogKvStore`] for deterministic unit tests.
#[derive(Debug, Default)]
pub struct InMemoryCatalogKv {
    entries: Mutex<BTreeMap<String, (u64, Bytes)>>,
}

impl InMemoryCatalogKv {
    /// Creates an empty store.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    fn with_entries<R>(
        &self,
        f: impl FnOnce(&mut BTreeMap<String, (u64, Bytes)>) -> Result<R, CoreError>,
    ) -> Result<R, CoreError> {
        let mut guard = self
            .entries
            .lock()
            .map_err(|_| CoreError::Storage("in-memory catalog KV lock poisoned".to_owned()))?;
        f(&mut guard)
    }

    fn get_sync(&self, key: &str) -> Result<Option<KvValue>, CoreError> {
        self.with_entries(|map| {
            Ok(map.get(key).map(|(seq, value)| KvValue {
                key: key.to_owned(),
                value: value.clone(),
                version: KvVersion::from_seq(*seq),
            }))
        })
    }

    fn exists_sync(&self, key: &str) -> Result<bool, CoreError> {
        self.with_entries(|map| Ok(map.contains_key(key)))
    }

    fn create_sync(&self, key: &str, value: Bytes) -> Result<KvVersion, CoreError> {
        self.with_entries(|map| {
            if let Some((seq, _)) = map.get(key) {
                return Err(CoreError::CasConflict {
                    expected: 0,
                    actual: *seq,
                });
            }
            map.insert(key.to_owned(), (1, value));
            Ok(KvVersion::from_seq(1))
        })
    }

    fn cas_sync(
        &self,
        key: &str,
        expected: &KvVersion,
        value: Bytes,
    ) -> Result<KvVersion, CoreError> {
        self.with_entries(|map| {
            let Some(slot) = map.get_mut(key) else {
                return Err(CoreError::CasConflict {
                    expected: expected.seq,
                    actual: 0,
                });
            };
            if slot.0 != expected.seq {
                return Err(CoreError::CasConflict {
                    expected: expected.seq,
                    actual: slot.0,
                });
            }
            let next = slot.0.checked_add(1).ok_or(CoreError::IntegerOverflow {
                context: "catalog KV sequence",
            })?;
            *slot = (next, value);
            Ok(KvVersion::from_seq(next))
        })
    }

    fn list_sync(&self, prefix: &str) -> Result<Vec<String>, CoreError> {
        self.with_entries(|map| {
            Ok(map
                .range(prefix.to_owned()..)
                .map(|(k, _)| k)
                .take_while(|k| k.starts_with(prefix))
                .cloned()
                .collect())
        })
    }
}

impl CatalogKvStore for InMemoryCatalogKv {
    fn get(&self, key: &str) -> impl Future<Output = Result<Option<KvValue>, CoreError>> + Send {
        std::future::ready(self.get_sync(key))
    }

    fn exists(&self, key: &str) -> impl Future<Output = Result<bool, CoreError>> + Send {
        std::future::ready(self.exists_sync(key))
    }

    fn put_if_not_exists(
        &self,
        key: &str,
        value: Bytes,
    ) -> impl Future<Output = Result<KvVersion, CoreError>> + Send {
        std::future::ready(self.create_sync(key, value))
    }

    fn compare_and_swap(
        &self,
        key: &str,
        expected: &KvVersion,
        value: Bytes,
    ) -> impl Future<Output = Result<KvVersion, CoreError>> + Send {
        std::future::ready(self.cas_sync(key, expected, value))
    }

    fn list_prefix(
        &self,
        prefix: &str,
    ) -> impl Future<Output = Result<Vec<String>, CoreError>> + Send {
        std::future::ready(self.list_sync(prefix))
    }
}
