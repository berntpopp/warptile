//! Binary Zstd-compressed `WMDR` wire codec for L1 manifest directory shards.

use std::collections::BTreeMap;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{ContigId, CoreError};

use crate::compact_pages::{read_near, write_near};
use crate::frame::{decode_frame, encode_frame, len_u64, to_usize};
use crate::manifest_directory::MAGIC_MANIFEST_DIR_V1;
use crate::tile_pages::WindowPageId;

const ZSTD_LEVEL: i32 = 3;
const KIND_TILE_L1: u8 = 1;
const KIND_U64_L1: u8 = 2;
/// Maximum uncompressed L1 directory shard payload (`64 MiB`).
pub const MAX_DIR_BYTES: usize = 64 << 20;
/// Maximum single decoded KV key length in bytes (`4 KiB`, prevents prefix-expansion bombs).
pub const MAX_DIR_KEY_LEN: usize = 4_096;
/// Maximum total decoded key bytes across one L1 shard (`64 MiB`, prevents prefix-expansion bombs).
pub const MAX_DIR_TOTAL_KEY_BYTES: usize = 64 << 20;

/// Decoded L1 tile/annotation directory shard mapping [`WindowPageId`] -> L2 KV key.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct WindowDirShard {
    /// Sorted L2 page pointers inside this L1 shard.
    pub entries: BTreeMap<WindowPageId, String>,
}

impl WindowDirShard {
    /// Encodes the shard into a CRC32-verified Zstd-compressed `WMDR` binary frame.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::IntegerOverflow`] on encoding failure.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::with_capacity(self.entries.len().saturating_mul(24).max(64));
        w.write_u8(KIND_TILE_L1);
        w.write_varint_u64(len_u64(self.entries.len(), "L1 directory entries")?);
        let (mut prev_contig, mut prev_win, mut prev_stripe) = (0_u64, 0_u64, 0_u64);
        let mut prev_key = String::new();
        for (page, key) in &self.entries {
            if key.len() > MAX_DIR_KEY_LEN {
                return Err(CoreError::Codec(format!(
                    "manifest directory key length {} exceeds limit {MAX_DIR_KEY_LEN}",
                    key.len()
                )));
            }
            write_near(&mut w, u64::from(page.contig.0), prev_contig);
            prev_contig = u64::from(page.contig.0);
            write_near(&mut w, u64::from(page.windows), prev_win);
            prev_win = u64::from(page.windows);
            write_near(&mut w, u64::from(page.stripes), prev_stripe);
            prev_stripe = u64::from(page.stripes);
            let shared = common_prefix_len(&prev_key, key);
            w.write_varint_u64(len_u64(shared, "prefix length")?);
            let suffix = key.get(shared..).unwrap_or("");
            w.write_str_u32(suffix)?;
            prev_key.clone_from(key);
        }
        compress_dir_frame(w.as_slice())
    }

    /// Decodes a `WMDR` binary frame produced by [`Self::encode`].
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], or [`CoreError::Codec`].
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let raw = decompress_dir_frame(bytes)?;
        let mut r = WireCursor::new(&raw);
        let kind = r.read_u8()?;
        if kind != KIND_TILE_L1 {
            return Err(CoreError::Codec(format!(
                "manifest directory shard kind {kind} != {KIND_TILE_L1}"
            )));
        }
        let count = to_usize(r.read_varint_u64()?, "L1 directory entries")?;
        let mut entries = BTreeMap::new();
        let (mut contig, mut win, mut stripe) = (0_u64, 0_u64, 0_u64);
        let mut prev_key = String::new();
        let mut total_key_bytes = 0_usize;
        for _ in 0..count {
            contig = read_near(&mut r, contig)?;
            win = read_near(&mut r, win)?;
            stripe = read_near(&mut r, stripe)?;
            let shared = to_usize(r.read_varint_u64()?, "prefix length")?;
            let suffix = r.read_str_u32()?;
            let key_len = shared.checked_add(suffix.len()).ok_or_else(|| {
                CoreError::Codec("manifest directory key length overflow".to_owned())
            })?;
            if key_len > MAX_DIR_KEY_LEN {
                return Err(CoreError::Codec(format!(
                    "manifest directory key length {key_len} exceeds limit {MAX_DIR_KEY_LEN}"
                )));
            }
            total_key_bytes = total_key_bytes.checked_add(key_len).ok_or_else(|| {
                CoreError::Codec("manifest directory total key bytes overflow".to_owned())
            })?;
            if total_key_bytes > MAX_DIR_TOTAL_KEY_BYTES {
                return Err(CoreError::Codec(format!(
                    "manifest directory decoded key bytes {total_key_bytes} exceeds limit {MAX_DIR_TOTAL_KEY_BYTES}"
                )));
            }
            let prefix = prev_key.get(..shared).ok_or_else(|| {
                CoreError::Codec("manifest directory prefix exceeds previous key".to_owned())
            })?;
            let mut key = String::with_capacity(key_len);
            key.push_str(prefix);
            key.push_str(&suffix);
            let page = WindowPageId {
                contig: ContigId(u16::try_from(contig).map_err(|_| {
                    CoreError::Codec("manifest directory contig id overflow".to_owned())
                })?),
                windows: u32::try_from(win).map_err(|_| {
                    CoreError::Codec("manifest directory window group overflow".to_owned())
                })?,
                stripes: u32::try_from(stripe).map_err(|_| {
                    CoreError::Codec("manifest directory stripe group overflow".to_owned())
                })?,
            };
            prev_key.clone_from(&key);
            entries.insert(page, key);
        }
        if !r.is_eof() {
            return Err(CoreError::Codec(
                "trailing bytes in manifest directory shard".to_owned(),
            ));
        }
        Ok(Self { entries })
    }
}

/// Decoded L1 `u64`-keyed directory shard (`callsets`, `subjects`, `karyotypes`, `packs`, `vectors`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct U64DirShard {
    /// Sorted L2 page pointers inside this L1 shard.
    pub entries: BTreeMap<u64, String>,
}

impl U64DirShard {
    /// Encodes the shard into a CRC32-verified Zstd-compressed `WMDR` binary frame.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::IntegerOverflow`] on encoding failure.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::with_capacity(self.entries.len().saturating_mul(24).max(64));
        w.write_u8(KIND_U64_L1);
        w.write_varint_u64(len_u64(self.entries.len(), "L1 u64 directory entries")?);
        let mut prev_id = 0_u64;
        let mut prev_key = String::new();
        for (&id, key) in &self.entries {
            if key.len() > MAX_DIR_KEY_LEN {
                return Err(CoreError::Codec(format!(
                    "manifest directory key length {} exceeds limit {MAX_DIR_KEY_LEN}",
                    key.len()
                )));
            }
            write_near(&mut w, id, prev_id);
            prev_id = id;
            let shared = common_prefix_len(&prev_key, key);
            w.write_varint_u64(len_u64(shared, "prefix length")?);
            let suffix = key.get(shared..).unwrap_or("");
            w.write_str_u32(suffix)?;
            prev_key.clone_from(key);
        }
        compress_dir_frame(w.as_slice())
    }

    /// Decodes a `WMDR` binary frame produced by [`Self::encode`].
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], or [`CoreError::Codec`].
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let raw = decompress_dir_frame(bytes)?;
        let mut r = WireCursor::new(&raw);
        let kind = r.read_u8()?;
        if kind != KIND_U64_L1 {
            return Err(CoreError::Codec(format!(
                "manifest u64 directory shard kind {kind} != {KIND_U64_L1}"
            )));
        }
        let count = to_usize(r.read_varint_u64()?, "L1 u64 directory entries")?;
        let mut entries = BTreeMap::new();
        let mut id = 0_u64;
        let mut prev_key = String::new();
        let mut total_key_bytes = 0_usize;
        for _ in 0..count {
            id = read_near(&mut r, id)?;
            let shared = to_usize(r.read_varint_u64()?, "prefix length")?;
            let suffix = r.read_str_u32()?;
            let key_len = shared.checked_add(suffix.len()).ok_or_else(|| {
                CoreError::Codec("manifest directory key length overflow".to_owned())
            })?;
            if key_len > MAX_DIR_KEY_LEN {
                return Err(CoreError::Codec(format!(
                    "manifest directory key length {key_len} exceeds limit {MAX_DIR_KEY_LEN}"
                )));
            }
            total_key_bytes = total_key_bytes.checked_add(key_len).ok_or_else(|| {
                CoreError::Codec("manifest directory total key bytes overflow".to_owned())
            })?;
            if total_key_bytes > MAX_DIR_TOTAL_KEY_BYTES {
                return Err(CoreError::Codec(format!(
                    "manifest directory decoded key bytes {total_key_bytes} exceeds limit {MAX_DIR_TOTAL_KEY_BYTES}"
                )));
            }
            let prefix = prev_key.get(..shared).ok_or_else(|| {
                CoreError::Codec("manifest directory prefix exceeds previous key".to_owned())
            })?;
            let mut key = String::with_capacity(key_len);
            key.push_str(prefix);
            key.push_str(&suffix);
            prev_key.clone_from(&key);
            entries.insert(id, key);
        }
        if !r.is_eof() {
            return Err(CoreError::Codec(
                "trailing bytes in manifest u64 directory shard".to_owned(),
            ));
        }
        Ok(Self { entries })
    }
}

fn common_prefix_len(a: &str, b: &str) -> usize {
    let mut matched = 0;
    for (ca, cb) in a.chars().zip(b.chars()) {
        if ca != cb {
            break;
        }
        matched += ca.len_utf8();
    }
    matched
}

fn compress_dir_frame(raw: &[u8]) -> Result<Vec<u8>, CoreError> {
    if raw.len() > MAX_DIR_BYTES {
        return Err(CoreError::Codec(format!(
            "manifest directory shard of {} bytes exceeds encode limit {MAX_DIR_BYTES}",
            raw.len()
        )));
    }
    let packed = zstd::bulk::compress(raw, ZSTD_LEVEL)
        .map_err(|e| CoreError::Codec(format!("compress manifest directory: {e}")))?;
    let mut body = WireWriter::with_capacity(packed.len().saturating_add(8));
    body.write_u64(len_u64(
        raw.len(),
        "manifest directory uncompressed length",
    )?);
    body.write_raw(&packed);
    encode_frame(MAGIC_MANIFEST_DIR_V1, body.as_slice())
}

fn decompress_dir_frame(bytes: &[u8]) -> Result<Vec<u8>, CoreError> {
    CoreError::reject_newer(MAGIC_MANIFEST_DIR_V1, bytes)?;
    let body = decode_frame(MAGIC_MANIFEST_DIR_V1, bytes)?;
    let mut r = WireCursor::new(body);
    let raw_len = to_usize(r.read_u64()?, "manifest directory uncompressed length")?;
    if raw_len > MAX_DIR_BYTES {
        return Err(CoreError::Codec(format!(
            "manifest directory shard of {raw_len} bytes exceeds limit {MAX_DIR_BYTES}"
        )));
    }
    let packed = r.read_slice(r.remaining())?;
    zstd::bulk::decompress(packed, raw_len)
        .map_err(|e| CoreError::Codec(format!("decompress manifest directory: {e}")))
}
