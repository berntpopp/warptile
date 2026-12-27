//! Zarr v2 metadata JSON schemas, bounded Zstd chunk codec, and byte shuffle filter
//! helpers for [`crate::vcz`].

use std::fs::{self, File};
use std::io::Read;
use std::path::Path;

use serde::{Deserialize, Serialize};
use warptile_codec::filters::{byte_shuffle, byte_unshuffle};
use warptile_core::CoreError;

/// Maximum permitted metadata JSON file size (`.zgroup`, `.zattrs`, `.zarray`): `16 MiB`.
pub const VCZ_MAX_META_BYTES: u64 = 16 * 1024 * 1024;
/// Maximum permitted decompressed bytes for any single Zarr chunk: `64 MiB`.
pub const VCZ_MAX_CHUNK_BYTES: usize = 64 * 1024 * 1024;
/// Filter identifier recorded in `.zarray` when lossless byte-shuffling is enabled: the one of
/// `numcodecs`, whose bytes are the same, so that other programs can read the store.
pub const VCZ_FILTER_BYTE_SHUFFLE: &str = "shuffle";
/// Name of the same filter in older exports.
const OLD_FILTER_BYTE_SHUFFLE: &str = "warptile-byte-shuffle";
/// Zstd compressor identifier recorded in `.zarray`.
pub const VCZ_COMPRESSOR_ZSTD: &str = "zstd";
/// VCF Zarr schema version recorded in root `.zattrs`.
pub const VCZ_SCHEMA_VERSION: &str = "0.2";

#[derive(Debug, Clone, Serialize, Deserialize)]
pub(super) struct ZGroupMeta {
    pub(super) zarr_format: u8,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub(super) struct RootZAttrs {
    pub(super) vcf_zarr_version: String,
    pub(super) source: String,
    pub(super) contig_id: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub(super) struct ArrayZAttrs {
    #[serde(rename = "_ARRAY_DIMENSIONS")]
    pub(super) array_dimensions: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(super) warptile_bitround_keep_bits: Option<u8>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub(super) struct ZarrCompressor {
    pub(super) id: String,
    #[serde(default)]
    pub(super) level: Option<i32>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub(super) struct ZarrFilter {
    pub(super) id: String,
    #[serde(default)]
    pub(super) elementsize: Option<usize>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub(super) struct ZArrayMeta {
    pub(super) chunks: Vec<usize>,
    pub(super) compressor: Option<ZarrCompressor>,
    pub(super) dtype: String,
    pub(super) fill_value: serde_json::Value,
    pub(super) filters: Option<Vec<ZarrFilter>>,
    pub(super) order: String,
    pub(super) shape: Vec<usize>,
    pub(super) zarr_format: u8,
}

pub(super) fn write_json_file<T: Serialize>(path: &Path, val: &T) -> Result<(), CoreError> {
    let bytes = serde_json::to_vec_pretty(val)
        .map_err(|e| CoreError::Codec(format!("serialize {}: {e}", path.display())))?;
    fs::write(path, bytes).map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display())))
}

pub(super) fn read_bounded_bytes(path: &Path, max_bytes: u64) -> Result<Vec<u8>, CoreError> {
    let file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
    let limit = max_bytes.saturating_add(1);
    let mut buf = Vec::new();
    file.take(limit)
        .read_to_end(&mut buf)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    if u64::try_from(buf.len()).unwrap_or(u64::MAX) > max_bytes {
        return Err(CoreError::Codec(format!(
            "VCZ file {} exceeds max byte bound ({max_bytes} bytes)",
            path.display()
        )));
    }
    Ok(buf)
}

pub(super) fn read_json_file<T: for<'de> Deserialize<'de>>(path: &Path) -> Result<T, CoreError> {
    let bytes = read_bounded_bytes(path, VCZ_MAX_META_BYTES)?;
    serde_json::from_slice(&bytes)
        .map_err(|e| CoreError::Codec(format!("parse JSON {}: {e}", path.display())))
}

/// Applies optional byte-shuffle filter and Zstd-compresses a chunk buffer, writing it to `path`.
pub(super) fn write_chunk_file(
    path: &Path,
    raw: &[u8],
    shuffle_elem_size: Option<usize>,
    zstd_level: i32,
) -> Result<u64, CoreError> {
    let filtered;
    let payload = if let Some(elem_size) = shuffle_elem_size
        && elem_size > 1
    {
        filtered = byte_shuffle(raw, elem_size)?;
        filtered.as_slice()
    } else {
        raw
    };
    let compressed = zstd::bulk::compress(payload, zstd_level)
        .map_err(|e| CoreError::Codec(format!("VCZ zstd compress {}: {e}", path.display())))?;
    let written = u64::try_from(compressed.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "VCZ compressed chunk length",
    })?;
    fs::write(path, compressed)
        .map_err(|e| CoreError::Storage(format!("write chunk {}: {e}", path.display())))?;
    Ok(written)
}

/// Reads, decompresses (bounded to `expected_len <= VCZ_MAX_CHUNK_BYTES`), and unfilters one Zarr
/// v2 chunk file. Returns `Ok(None)` if the chunk file does not exist (sparse Zarr v2 fill chunk).
pub(super) fn read_chunk_file(
    path: &Path,
    meta: &ZArrayMeta,
    expected_len: usize,
) -> Result<Option<Vec<u8>>, CoreError> {
    if expected_len > VCZ_MAX_CHUNK_BYTES {
        return Err(CoreError::Codec(format!(
            "VCZ chunk {} expected size {expected_len} exceeds cap {VCZ_MAX_CHUNK_BYTES}",
            path.display()
        )));
    }
    let file = match File::open(path) {
        Ok(f) => f,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(CoreError::Storage(format!("open {}: {e}", path.display()))),
    };
    let compressed_cap = u64::try_from(VCZ_MAX_CHUNK_BYTES).unwrap_or(u64::MAX);
    let mut stored = Vec::new();
    file.take(compressed_cap.saturating_add(1))
        .read_to_end(&mut stored)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    if stored.len() > VCZ_MAX_CHUNK_BYTES {
        return Err(CoreError::Codec(format!(
            "VCZ stored chunk {} exceeds cap {VCZ_MAX_CHUNK_BYTES}",
            path.display()
        )));
    }

    let mut data = match &meta.compressor {
        None => stored,
        Some(comp) if comp.id == VCZ_COMPRESSOR_ZSTD => {
            decode_zstd_bounded(&stored, expected_len, path)?
        }
        Some(comp) => {
            return Err(CoreError::Codec(format!(
                "unsupported VCZ compressor '{}' in {}",
                comp.id,
                path.display()
            )));
        }
    };
    if data.len() != expected_len {
        return Err(CoreError::Codec(format!(
            "VCZ chunk {} length mismatch: got {}, expected {expected_len}",
            path.display(),
            data.len()
        )));
    }
    if let Some(filters) = &meta.filters {
        for flt in filters.iter().rev() {
            if [VCZ_FILTER_BYTE_SHUFFLE, OLD_FILTER_BYTE_SHUFFLE].contains(&flt.id.as_str()) {
                let elem_size = flt.elementsize.ok_or_else(|| {
                    CoreError::Codec(format!(
                        "VCZ filter '{}' missing elementsize in {}",
                        flt.id,
                        path.display()
                    ))
                })?;
                data = byte_unshuffle(&data, elem_size)?;
            } else {
                return Err(CoreError::Codec(format!(
                    "unsupported VCZ filter '{}' in {}",
                    flt.id,
                    path.display()
                )));
            }
        }
    }
    Ok(Some(data))
}

fn decode_zstd_bounded(
    stored: &[u8],
    expected_len: usize,
    path: &Path,
) -> Result<Vec<u8>, CoreError> {
    let mut decoder = zstd::stream::Decoder::new(stored)
        .map_err(|e| CoreError::Codec(format!("VCZ zstd init {}: {e}", path.display())))?;
    let limit = u64::try_from(expected_len.saturating_add(1)).unwrap_or(u64::MAX);
    let mut out = Vec::with_capacity(expected_len.min(1024 * 1024));
    decoder
        .by_ref()
        .take(limit)
        .read_to_end(&mut out)
        .map_err(|e| CoreError::Codec(format!("VCZ zstd decode {}: {e}", path.display())))?;
    if out.len() != expected_len {
        return Err(CoreError::Codec(format!(
            "VCZ zstd chunk {} decoded length {} != expected {expected_len}",
            path.display(),
            out.len()
        )));
    }
    Ok(out)
}

/// Parses a Zarr v2 fixed-width byte string dtype (`|S<N>`) and returns `N`.
pub(super) fn parse_fixed_string_dtype(dtype: &str, max_width: usize) -> Result<usize, CoreError> {
    let width_str = dtype
        .strip_prefix("|S")
        .or_else(|| dtype.strip_prefix('S'))
        .ok_or_else(|| {
            CoreError::Codec(format!("expected fixed-string dtype |S<N>, got {dtype}"))
        })?;
    let width: usize = width_str
        .parse()
        .map_err(|e| CoreError::Codec(format!("invalid string dtype '{dtype}': {e}")))?;
    if width == 0 || width > max_width {
        return Err(CoreError::Codec(format!(
            "VCZ string dtype width {width} out of bounds (1..={max_width})"
        )));
    }
    Ok(width)
}

/// Decodes a null-padded fixed-width UTF-8 byte slot (stripping trailing `\0` bytes).
pub(super) fn decode_fixed_utf8(slot: &[u8]) -> Result<String, CoreError> {
    let trimmed_len = slot.iter().rposition(|&b| b != 0).map_or(0, |i| i + 1);
    let slice = slot.get(..trimmed_len).unwrap_or(&[]);
    let text = std::str::from_utf8(slice)
        .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in VCZ string array: {e}")))?;
    Ok(text.to_owned())
}

/// Computes `expected_bytes = product(chunks) * itemsize` with checked overflow and OOM cap.
pub(super) fn checked_chunk_bytes(chunks: &[usize], itemsize: usize) -> Result<usize, CoreError> {
    let mut elems = 1_usize;
    for &dim in chunks {
        if dim == 0 {
            return Err(CoreError::Codec(
                "VCZ chunk dimension must be >= 1".to_owned(),
            ));
        }
        elems = elems.checked_mul(dim).ok_or(CoreError::IntegerOverflow {
            context: "VCZ chunk element count",
        })?;
    }
    let bytes = elems
        .checked_mul(itemsize)
        .ok_or(CoreError::IntegerOverflow {
            context: "VCZ chunk byte length",
        })?;
    if bytes > VCZ_MAX_CHUNK_BYTES {
        return Err(CoreError::Codec(format!(
            "VCZ chunk byte length {bytes} exceeds cap {VCZ_MAX_CHUNK_BYTES}"
        )));
    }
    Ok(bytes)
}

pub(super) fn build_zarray_meta(
    shape: Vec<usize>,
    chunks: Vec<usize>,
    dtype: String,
    fill_value: serde_json::Value,
    shuffle_elem_size: Option<usize>,
    zstd_level: i32,
) -> ZArrayMeta {
    let filters = shuffle_elem_size.filter(|&n| n > 1).map(|elementsize| {
        vec![ZarrFilter {
            id: VCZ_FILTER_BYTE_SHUFFLE.to_owned(),
            elementsize: Some(elementsize),
        }]
    });
    ZArrayMeta {
        chunks,
        compressor: Some(ZarrCompressor {
            id: VCZ_COMPRESSOR_ZSTD.to_owned(),
            level: Some(zstd_level),
        }),
        dtype,
        fill_value,
        filters,
        order: "C".to_owned(),
        shape,
        zarr_format: 2,
    }
}
