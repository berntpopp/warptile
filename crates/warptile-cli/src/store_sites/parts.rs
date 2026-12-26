//! Divides the site index into files, so that a change writes only those with changed sites.
//!
//! `alleles.wmeta` v4, integers little-endian (`MAGIC_ALLELES_WMETA_V4 = b"WMTA\x04\x00\x00\x00"`):
//! - `magic[8] | list_len(u32) | list_crc32(u32) | list`
//! - The list has one 38-byte entry per file, ascending by window: `contig(u16) |
//!   first_window_idx(u32) | site_count(u64) | file_len(u64) | content_hash[16]`. The hash is the
//!   beginning of the SHA-256 of the file.
//! - A file `alleles/c<contig>_w<first_window_idx>-<content_hash>.wmeta` has the v3 format, see
//!   [`super`].
//!
//! Which windows are in one file follows from the sites alone: those of 512 windows, from a multiple
//! of 512 on, halved for as long as their blocks have more than 4 MiB. The same sites therefore give
//! the same files.
//!
//! New files are written first, then the list, then files that it does not have are removed. A
//! reader that finds a file removed reads the list again.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{ErrorKind, Read as _};
use std::ops::Range;
use std::path::{Path, PathBuf};

use sha2::{Digest as _, Sha256};
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{ContigId, CoreError, WindowId, crash_point};

use super::packed::{PackedBlock, write_file};
use super::{MAGIC_ALLELES_WMETA_V3, SiteEntry, SiteFile, SitePart, storage_err, to_u32, to_usize};
use crate::store_lock::{atomic_write_bytes, sync_dir};

/// Magic of `alleles.wmeta` v4.
pub const MAGIC_ALLELES_WMETA_V4: [u8; 8] = *b"WMTA\x04\x00\x00\x00";
/// Directory of the files with the sites, next to the list.
pub const PARTS_DIR: &str = "alleles";
/// Windows of the largest file. A power of two.
const LARGEST_SPAN: u32 = 512;
/// Size of the blocks above which a file is divided.
const LARGEST_PART: u64 = 4 << 20;
const HASH_LEN: usize = 16;
/// Files that stay open. The others are opened when they are read.
const OPEN_FILES: usize = 256;
/// How often the list is read again because another command replaced its files.
const ATTEMPTS: u32 = 20;

/// New content of windows; `None` if one has no sites any more.
pub type Changes = BTreeMap<WindowId, Option<PackedBlock<'static>>>;

/// An entry of the list.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct PartRef {
    first: WindowId,
    sites: u64,
    len: u64,
    hash: [u8; HASH_LEN],
}

impl PartRef {
    fn of(first: WindowId, sites: u64, bytes: &[u8]) -> Self {
        let mut hash = [0; HASH_LEN];
        for (to, from) in hash.iter_mut().zip(Sha256::digest(bytes)) {
            *to = from;
        }
        Self {
            first,
            sites,
            len: u64::try_from(bytes.len()).unwrap_or(u64::MAX),
            hash,
        }
    }

    fn name(&self) -> String {
        let hash = u128::from_be_bytes(self.hash);
        let WindowId { contig, window_idx } = self.first;
        format!("c{:05}_w{window_idx:010}-{hash:032x}.wmeta", contig.0)
    }
}

fn encode_list(parts: &[PartRef]) -> Result<Vec<u8>, CoreError> {
    let mut list = WireWriter::new();
    for part in parts {
        list.write_u16(part.first.contig.0);
        list.write_u32(part.first.window_idx);
        list.write_u64(part.sites);
        list.write_u64(part.len);
        list.write_raw(&part.hash);
    }
    let mut out = WireWriter::new();
    out.write_raw(&MAGIC_ALLELES_WMETA_V4);
    out.write_u32(to_u32(list.len())?);
    out.write_u32(list.crc32());
    out.write_raw(list.as_slice());
    Ok(out.into_bytes())
}

/// The files of a list; `None` if `bytes` have another format.
fn decode_list(bytes: &[u8]) -> Result<Option<Vec<PartRef>>, CoreError> {
    if !bytes.starts_with(&MAGIC_ALLELES_WMETA_V4) {
        return Ok(None);
    }
    let mut cur = WireCursor::new(bytes);
    cur.expect_magic(MAGIC_ALLELES_WMETA_V4)?;
    let len = to_usize(cur.read_u32()?)?;
    let crc = cur.read_u32()?;
    let list = cur.read_slice(len)?;
    verify_crc32(list, crc)?;
    if !cur.is_eof() {
        return Err(damaged("has trailing bytes"));
    }
    let mut cur = WireCursor::new(list);
    let mut parts: Vec<PartRef> = Vec::new();
    while !cur.is_eof() {
        let part = PartRef {
            first: WindowId {
                contig: ContigId(cur.read_u16()?),
                window_idx: cur.read_u32()?,
            },
            sites: cur.read_u64()?,
            len: cur.read_u64()?,
            hash: cur.read_array()?,
        };
        if parts.last().is_some_and(|last| last.first >= part.first) {
            return Err(damaged("lists files in the wrong order"));
        }
        parts.push(part);
    }
    Ok(Some(parts))
}

fn damaged(what: &str) -> CoreError {
    CoreError::Codec(format!("alleles.wmeta {what}"))
}

/// Opens the site index at `path`; `None` if there is none or it has an older format.
pub(super) fn open(path: &Path) -> Result<Option<SiteFile>, CoreError> {
    let mut before = None;
    for _ in 0..ATTEMPTS {
        let mut file = match File::open(path) {
            Err(e) if e.kind() == ErrorKind::NotFound => return Ok(None),
            opened => opened.map_err(|e| storage_err(path, &e))?,
        };
        let mut magic = Vec::new();
        file.by_ref()
            .take(8)
            .read_to_end(&mut magic)
            .map_err(|e| storage_err(path, &e))?;
        if !magic.starts_with(&MAGIC_ALLELES_WMETA_V4) {
            return SiteFile::section(path, file, 0, MAGIC_ALLELES_WMETA_V3);
        }
        let mut list = magic;
        file.read_to_end(&mut list)
            .map_err(|e| storage_err(path, &e))?;
        let parts = decode_list(&list)?.unwrap_or_default();
        match open_parts(path, &parts)? {
            Ok(file) => return Ok(Some(file)),
            Err(missing) if before.as_ref() == Some(&list) => {
                return Err(CoreError::Storage(format!(
                    "{} is missing, which {} lists; copy the whole directory again",
                    missing.display(),
                    path.display()
                )));
            }
            // A command replaced the file in the meantime.
            Err(_) => before = Some(list),
        }
    }
    Err(changed_meanwhile())
}

fn changed_meanwhile() -> CoreError {
    CoreError::Storage(
        "another command changed the list of alleles in the meantime; repeat the command"
            .to_owned(),
    )
}

/// Opens the files of a list, or returns the first that is missing.
fn open_parts(list: &Path, parts: &[PartRef]) -> Result<Result<SiteFile, PathBuf>, CoreError> {
    let dir = list.with_file_name(PARTS_DIR);
    let mut out = SiteFile {
        entries: Vec::new(),
        parts: Vec::with_capacity(parts.len()),
    };
    for part in parts {
        let path = dir.join(part.name());
        let file = match File::open(&path) {
            Err(e) if e.kind() == ErrorKind::NotFound => return Ok(Err(path)),
            opened => opened.map_err(|e| storage_err(&path, &e))?,
        };
        let len = file.metadata().map_err(|e| storage_err(&path, &e))?.len();
        let read = SiteFile::section(&path, file, 0, MAGIC_ALLELES_WMETA_V3)?;
        let read = read.filter(|read| {
            let body = read.parts.first().map_or(0, |p| p.body + p.packed.end);
            let sites: usize = read.entries.iter().map(SiteEntry::count).sum();
            len == part.len
                && body == len
                && u64::try_from(sites).ok() == Some(part.sites)
                && read.entries.first().map(|e| e.window) == Some(part.first)
        });
        let read = read.ok_or_else(|| {
            CoreError::Codec(format!("{} is not the listed file", path.display()))
        })?;
        out.append(read, &path, part)?;
    }
    Ok(Ok(out))
}

impl SiteFile {
    /// Adds the windows of `other`, which must follow those of this one.
    fn append(&mut self, other: Self, path: &Path, listed: &PartRef) -> Result<(), CoreError> {
        let last = self.entries.last().map(|e| e.window);
        if last >= other.entries.first().map(|e| e.window) {
            return Err(damaged("lists files that overlap"));
        }
        let base = self.parts.last().map_or(0, |p| p.packed.end);
        let from = self.entries.len();
        for mut entry in other.entries {
            entry.packed =
                base.saturating_add(entry.packed.start)..base.saturating_add(entry.packed.end);
            self.entries.push(entry);
        }
        let is_kept = self.parts.len() < OPEN_FILES;
        for part in other.parts {
            self.parts.push(SitePart {
                file: part.file.filter(|_| is_kept),
                path: path.to_owned(),
                body: part.body,
                packed: base..base.saturating_add(part.packed.end),
                entries: from..self.entries.len(),
                listed: Some(listed.clone()),
            });
        }
        Ok(())
    }
}

impl SitePart {
    /// Opens a file that was not kept open.
    pub(super) fn reopen(&self) -> Result<File, CoreError> {
        File::open(&self.path).map_err(|e| match e.kind() {
            ErrorKind::NotFound => changed_meanwhile(),
            _ => storage_err(&self.path, &e),
        })
    }
}

/// Where the block of a window is.
enum Source<'a> {
    /// Position in [`SiteFile::entries`].
    Stored(usize),
    New(&'a PackedBlock<'static>),
}

struct Item<'a> {
    window: WindowId,
    bytes: u64,
    source: Source<'a>,
}

/// Replaces the windows of `changes` in the site index at `path`, of which `stored` are the current
/// blocks. Without `stored`, the changes are all there is.
///
/// # Errors
/// Returns read and write errors.
pub fn write(
    path: &Path,
    mut stored: Option<SiteFile>,
    changes: &Changes,
) -> Result<(), CoreError> {
    let dir = path.with_file_name(PARTS_DIR);
    let is_current = |file: &SiteFile| file.parts.iter().all(|part| part.listed.is_some());
    if !changes.is_empty() || !stored.as_ref().is_some_and(is_current) {
        let items = items_of(stored.as_ref(), changes);
        let mut list = Vec::new();
        for range in divide(&items) {
            let items = items.get(range).unwrap_or_default();
            list.push(write_part(&dir, stored.as_mut(), items)?);
        }
        let list = encode_list(&list)?;
        if fs::read(path).ok().as_ref() != Some(&list) {
            atomic_write_bytes(path, &list)?;
        }
    }
    drop(stored);
    remove_unlisted(path, &dir)
}

/// All windows after the change, ascending.
fn items_of<'a>(stored: Option<&SiteFile>, changes: &'a Changes) -> Vec<Item<'a>> {
    let entries = stored
        .iter()
        .flat_map(|file| file.entries.iter().enumerate());
    let mut items: Vec<Item<'a>> = entries
        .filter(|(_, entry)| !changes.contains_key(&entry.window))
        .map(|(at, entry)| Item {
            window: entry.window,
            bytes: entry.packed.end.saturating_sub(entry.packed.start),
            source: Source::Stored(at),
        })
        .collect();
    items.extend(changes.iter().filter_map(|(window, block)| {
        let block = block.as_ref()?;
        Some(Item {
            window: *window,
            bytes: u64::try_from(block.bytes.len()).unwrap_or(u64::MAX),
            source: Source::New(block),
        })
    }));
    items.sort_unstable_by_key(|item| item.window);
    items
}

/// The windows of each file, as described above.
fn divide(items: &[Item<'_>]) -> Vec<Range<usize>> {
    let first_of = |item: &Item<'_>| item.window.window_idx / LARGEST_SPAN * LARGEST_SPAN;
    let mut out = Vec::new();
    let mut from = 0_usize;
    for group in
        items.chunk_by(|a, b| a.window.contig == b.window.contig && first_of(a) == first_of(b))
    {
        let start = group.first().map_or(0, first_of);
        halve(group, from, start, LARGEST_SPAN, &mut out);
        from = from.saturating_add(group.len());
    }
    out
}

/// Divides the windows `items` between `start` and `start + span`, the first of which is number
/// `from`.
fn halve(items: &[Item<'_>], from: usize, start: u32, span: u32, out: &mut Vec<Range<usize>>) {
    if items.is_empty() {
        return;
    }
    let bytes: u64 = items.iter().map(|item| item.bytes).sum();
    if bytes <= LARGEST_PART || span == 1 {
        out.push(from..from.saturating_add(items.len()));
        return;
    }
    let half = span / 2;
    let middle = start.saturating_add(half);
    let at = items.partition_point(|item| item.window.window_idx < middle);
    let (low, high) = items.split_at(at);
    halve(low, from, start, half, out);
    halve(high, from.saturating_add(at), middle, half, out);
}

/// The file with `items`, which is written unless it is there already.
fn write_part(
    dir: &Path,
    mut stored: Option<&mut SiteFile>,
    items: &[Item<'_>],
) -> Result<PartRef, CoreError> {
    let first = items.first().map(|item| item.window);
    let first = first.ok_or_else(|| damaged("would list an empty file"))?;
    if let Some(known) = stored.as_ref().and_then(|file| unchanged(file, items)) {
        return Ok(known);
    }
    let mut blocks = Vec::with_capacity(items.len());
    let kept = items.iter().filter_map(|item| match item.source {
        Source::Stored(at) => stored.as_ref()?.entries.get(at).cloned(),
        Source::New(_) => None,
    });
    let kept: Vec<SiteEntry> = kept.collect();
    let bytes = stored.as_mut().map(|file| file.read(&kept)).transpose()?;
    let mut kept = kept.iter();
    for item in items {
        blocks.push(match item.source {
            Source::New(block) => block.borrowed(),
            Source::Stored(_) => {
                let entry = kept.next().zip(bytes.as_ref());
                let (entry, bytes) = entry.ok_or_else(|| damaged("lost a window"))?;
                bytes.packed(entry)?
            }
        });
    }
    let sites = blocks.iter().map(|b| u64::try_from(b.count).unwrap_or(0));
    let sites = sites.sum();
    let bytes = write_file(MAGIC_ALLELES_WMETA_V3, &blocks)?;
    let part = PartRef::of(first, sites, &bytes);
    let path = dir.join(part.name());
    if fs::read(&path).ok().as_ref() != Some(&bytes) {
        atomic_write_bytes(&path, &bytes)?;
    }
    Ok(part)
}

/// The stored file that has exactly the windows of `items`, if none of them changed.
fn unchanged(file: &SiteFile, items: &[Item<'_>]) -> Option<PartRef> {
    let place = |item: &Item<'_>| match item.source {
        Source::Stored(at) => Some(at),
        Source::New(_) => None,
    };
    let first = place(items.first()?)?;
    let last = place(items.last()?)?;
    let part = file.parts.partition_point(|part| part.entries.end <= first);
    let part = file.parts.get(part)?;
    // Stored windows ascend, so these are all of the file.
    let is_all = part.entries == (first..last.checked_add(1)?)
        && part.entries.len() == items.len()
        && items.iter().all(|item| place(item).is_some());
    part.listed.clone().filter(|_| is_all)
}

/// Removes the files that the list at `path` does not have.
fn remove_unlisted(path: &Path, dir: &Path) -> Result<(), CoreError> {
    let failed = |e: &std::io::Error| CoreError::Storage(format!("clean {}: {e}", dir.display()));
    let entries = match fs::read_dir(dir) {
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(()),
        entries => entries.map_err(|e| failed(&e))?,
    };
    let list = fs::read(path).map_err(|e| storage_err(path, &e))?;
    let listed: BTreeSet<String> = decode_list(&list)?
        .unwrap_or_default()
        .iter()
        .map(PartRef::name)
        .collect();
    let mut removed = false;
    for entry in entries {
        let entry = entry.map_err(|e| failed(&e))?;
        if entry
            .file_name()
            .to_str()
            .is_some_and(|n| listed.contains(n))
        {
            continue;
        }
        crash_point();
        fs::remove_file(entry.path()).map_err(|e| failed(&e))?;
        removed = true;
    }
    if removed { sync_dir(dir) } else { Ok(()) }
}
