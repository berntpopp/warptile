//! Files that keep something beside the genotypes: a header, then one block per `64 kb` window.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{ErrorKind, Read as _};
use std::path::{Path, PathBuf};

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};

use crate::store_lock::atomic_write_bytes;
use crate::store_sites::{RawBlock, SiteFile, pack_blocks};

/// Longest header accepted, so that a corrupt length cannot demand unbounded memory.
const MAX_HEADER_BYTES: u32 = 1 << 30;

/// First bytes of the file and of its blocks.
#[derive(Clone, Copy)]
pub struct Magic {
    pub file: [u8; 8],
    pub blocks: [u8; 8],
}

/// Writes a file as a whole, replacing an older one, and returns its size.
///
/// # Errors
/// Returns encoding errors and [`CoreError::Storage`] on I/O errors.
pub fn write(
    path: &Path,
    magic: Magic,
    header: &[u8],
    blocks: &[RawBlock],
) -> Result<usize, CoreError> {
    let too_long = |_| CoreError::IntegerOverflow {
        context: "layer header length",
    };
    let mut out = WireWriter::new();
    out.write_raw(&magic.file);
    out.write_u32(u32::try_from(header.len()).map_err(too_long)?);
    let mut body = WireWriter::new();
    body.write_raw(header);
    out.write_u32(body.crc32());
    out.write_raw(header);
    out.write_raw(&pack_blocks(magic.blocks, blocks)?);
    atomic_write_bytes(path, out.as_slice())?;
    Ok(out.len())
}

/// Reads the header and the directory of the blocks; `None` if there is no such file.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and checksum or decoding errors.
pub fn open(path: &Path, magic: Magic) -> Result<Option<(Vec<u8>, SiteFile)>, CoreError> {
    let opened = open_any(path, &[magic])?;
    Ok(opened.map(|(_, header, blocks)| (header, blocks)))
}

/// Same as [`open`] for a file in any of several `versions`, of which the position is returned too.
///
/// # Errors
/// Same as [`open`].
pub fn open_any(
    path: &Path,
    versions: &[Magic],
) -> Result<Option<(usize, Vec<u8>, SiteFile)>, CoreError> {
    let io_err = |e| CoreError::Storage(format!("read {}: {e}", path.display()));
    let mut file = match File::open(path) {
        Ok(file) => file,
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(io_err(e)),
    };
    let mut read = |len: u32| {
        let mut bytes = Vec::new();
        file.by_ref()
            .take(len.into())
            .read_to_end(&mut bytes)
            .map_err(io_err)?;
        Ok::<_, CoreError>(bytes)
    };
    let start = read(16)?;
    let mut cur = WireCursor::new(&start);
    let found = cur.read_array::<8>()?;
    let Some((version, magic)) = versions
        .iter()
        .enumerate()
        .find(|(_, magic)| magic.file == found)
    else {
        return Err(unknown_format(path, versions, found));
    };
    let (len, crc) = (cur.read_u32()?, cur.read_u32()?);
    if len > MAX_HEADER_BYTES {
        return Err(CoreError::Codec("layer: header size".to_owned()));
    }
    let header = read(len)?;
    verify_crc32(&header, crc)?;
    let offset = 16_u64.saturating_add(len.into());
    let blocks = SiteFile::section(path, file, offset, magic.blocks)?
        .ok_or_else(|| CoreError::Codec(format!("{}: the blocks are missing", path.display())))?;
    Ok(Some((version, header, blocks)))
}

/// Replaces the header of a file by what `change` makes of it, unless that is `None`. The blocks
/// stay as they are.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors, checksum or decoding errors, and those of `change`.
pub fn change_header(
    path: &Path,
    change: impl FnOnce(&[u8]) -> Result<Option<Vec<u8>>, CoreError>,
) -> Result<(), CoreError> {
    let bytes =
        fs::read(path).map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    let mut cur = WireCursor::new(&bytes);
    let magic = cur.read_array::<8>()?;
    let (len, crc) = (cur.read_u32()?, cur.read_u32()?);
    let blocks = 16_usize.saturating_add(usize::try_from(len).unwrap_or(usize::MAX));
    let (Some(header), Some(blocks)) = (bytes.get(16..blocks), bytes.get(blocks..)) else {
        return Err(CoreError::Codec(format!("{} is cut off", path.display())));
    };
    verify_crc32(header, crc)?;
    let Some(header) = change(header)? else {
        return Ok(());
    };
    let too_long = |_| CoreError::IntegerOverflow {
        context: "layer header length",
    };
    let mut out = WireWriter::new();
    out.write_raw(&magic);
    out.write_u32(u32::try_from(header.len()).map_err(too_long)?);
    let mut body = WireWriter::new();
    body.write_raw(&header);
    out.write_u32(body.crc32());
    out.write_raw(&header);
    out.write_raw(blocks);
    atomic_write_bytes(path, out.as_slice())
}

fn unknown_format(path: &Path, versions: &[Magic], found: [u8; 8]) -> CoreError {
    let expected = versions.last().map_or([0; 8], |magic| magic.file);
    match CoreError::unknown_magic(expected, found) {
        newer @ CoreError::NewerFormat { .. } => {
            CoreError::Codec(format!("{}: {newer}", path.display()))
        }
        other => other,
    }
}

/// The files `<number>.<extension>` below `dir`, which may not exist, by number.
///
/// # Errors
/// Returns [`CoreError::Storage`] if the directory cannot be read.
pub fn numbered_in(dir: &Path, extension: &str) -> Result<BTreeMap<u64, PathBuf>, CoreError> {
    let names = names_in(dir, extension)?.into_iter();
    let numbered = names.filter_map(|name| {
        let path = dir.join(format!("{name}.{extension}"));
        Some((name.parse().ok()?, path))
    });
    Ok(numbered.collect())
}

/// Path of the file that keeps `name`, which a user chose, below `dir`. `what` says in messages what
/// is named.
///
/// # Errors
/// Returns [`CoreError::Codec`] for a name that is not made of letters, digits, `-`, `_` and `.`.
pub fn named_path(
    dir: &Path,
    name: &str,
    what: &str,
    extension: &str,
) -> Result<PathBuf, CoreError> {
    let allowed = |c: char| c.is_ascii_alphanumeric() || "-_.".contains(c);
    if name.is_empty() || name.starts_with('.') || !name.chars().all(allowed) {
        return Err(CoreError::Codec(format!(
            "{what} name {name:?}: use letters, digits, '-', '_' and '.'"
        )));
    }
    Ok(dir.join(format!("{name}.{extension}")))
}

/// Names of the files with `extension` below `dir`, which may not exist, sorted.
///
/// # Errors
/// Returns [`CoreError::Storage`] if the directory cannot be read.
pub fn names_in(dir: &Path, extension: &str) -> Result<Vec<String>, CoreError> {
    let io_err = |e| CoreError::Storage(format!("read_dir {}: {e}", dir.display()));
    let entries = match fs::read_dir(dir) {
        Ok(entries) => entries,
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(Vec::new()),
        Err(e) => return Err(io_err(e)),
    };
    let mut names = Vec::new();
    for entry in entries {
        let path = entry.map_err(io_err)?.path();
        if path.extension().is_some_and(|e| e == extension)
            && let Some(name) = path.file_stem().and_then(|s| s.to_str())
        {
            names.push(name.to_owned());
        }
    }
    names.sort_unstable();
    Ok(names)
}
