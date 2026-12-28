//! Imputed dosages, as differences from the stored genotypes.
//!
//! They are optional and kept beside the genotypes in `dosages/<number>.wdos`. An import writes one
//! or more files, which count only once the last one is there. They belong to callsets, so that a
//! callset that replaces another never gets its dosages. The format is in
//! `docs/spec/wdos-layer-v1.md`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, MutexGuard, PoisonError};

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::{AlleleUid, CallsetId, CoreError, GlobalSubjectId, WindowId};
use warptile_io::{AlleleDosages, DosageField};

use self::codec::{Digest, Packed, Window, block, digest_of};
use crate::layer_file::{self, Magic};
use crate::store_lock::sync_dir;
use crate::store_sites::{RawBlock, SiteFile};

mod codec;

const MAGIC: Magic = Magic {
    file: *b"WDOS\x01\x00\x00\x00",
    blocks: *b"WDOB\x01\x00\x00\x00",
};
const EXTENSION: &str = "wdos";
/// Compressed bytes after which an import starts another file. They are in memory until then.
const MAX_FILE_BYTES: usize = 256 << 20;
/// Windows further back than this cannot get an allele any more. Alleles are counted behind the
/// position of their line if they share bases with `REF`.
const WINDOWS_BACK: u32 = 16;

/// A callset and its person, in the order of the columns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Person {
    pub subject: GlobalSubjectId,
    pub callset: CallsetId,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct Header {
    /// Version of the writer.
    warptile: String,
    /// `FORMAT` field that was read, which only the last file has.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    field: Option<String>,
    /// Number of the first file of the import.
    first: u64,
    /// Number of files of the import, which only the last one has.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    files: Option<u64>,
    /// Subject, callset and length of each run of columns in which both ascend by one.
    people: Vec<(u64, u64, u32)>,
}

impl Header {
    fn people(&self) -> impl Iterator<Item = Person> {
        let runs = self.people.iter();
        runs.flat_map(|(subject, callset, count)| {
            (0..u64::from(*count)).map(|n| Person {
                subject: GlobalSubjectId(subject.saturating_add(n)),
                callset: CallsetId(callset.saturating_add(n)),
            })
        })
    }
}

fn runs_of(people: impl Iterator<Item = Person>) -> Vec<(u64, u64, u32)> {
    let mut runs: Vec<(u64, u64, u32)> = Vec::new();
    for Person { subject, callset } in people {
        match runs.last_mut() {
            Some((s, c, count))
                if s.checked_add(u64::from(*count)) == Some(subject.0)
                    && c.checked_add(u64::from(*count)) == Some(callset.0)
                    && *count < u32::MAX =>
            {
                *count = count.saturating_add(1);
            }
            _ => runs.push((subject.0, callset.0, 1)),
        }
    }
    runs
}

struct Part {
    path: PathBuf,
    header: Header,
    people: usize,
    blocks: Mutex<SiteFile>,
}

impl Part {
    fn open(path: PathBuf) -> Result<Option<Self>, CoreError> {
        let Some((header, blocks)) = layer_file::open(&path, MAGIC)? else {
            return Ok(None);
        };
        let header: Header = serde_json::from_slice(&header)
            .map_err(|e| CoreError::Codec(format!("{}: {e}", path.display())))?;
        let people = header.people.iter().map(|(_, _, count)| u64::from(*count));
        let people = usize::try_from(people.sum::<u64>()).unwrap_or(usize::MAX);
        Ok(Some(Self {
            path,
            header,
            people,
            blocks: Mutex::new(blocks),
        }))
    }

    fn blocks(&self) -> MutexGuard<'_, SiteFile> {
        self.blocks.lock().unwrap_or_else(PoisonError::into_inner)
    }

    fn window(&self, window: WindowId) -> Result<Option<Window>, CoreError> {
        // Other threads can read while this one decodes.
        let read = self.blocks().window(window)?;
        let Some((bytes, entry)) = read else {
            return Ok(None);
        };
        let damaged = |e| CoreError::Codec(format!("{}: {e}", self.path.display()));
        let raw = bytes.unpack_raw(&entry).map_err(damaged)?;
        let read = Window::new(entry.count(), raw, self.people);
        read.map(Some).map_err(damaged)
    }

    /// Erases everyone whom `keep` rejects. Returns whether anyone is left.
    fn retain(&mut self, keep: impl Fn(Person) -> bool) -> Result<bool, CoreError> {
        let mut kept = Vec::new();
        let columns = self.header.people().map(|person| {
            keep(person).then(|| {
                kept.push(person);
                u32::try_from(kept.len().saturating_sub(1)).unwrap_or(u32::MAX)
            })
        });
        let columns: Vec<Option<u32>> = columns.collect();
        if kept.len() == columns.len() {
            return Ok(true);
        }
        if kept.is_empty() {
            remove(&self.path)?;
            return Ok(false);
        }
        self.header.people = runs_of(kept.iter().copied());
        let windows: Vec<WindowId> = self.blocks().entries().iter().map(|e| e.window).collect();
        let mut blocks: Vec<RawBlock> = Vec::with_capacity(windows.len());
        for window in windows {
            if let Some(read) = self.window(window)? {
                let alleles = read.rewrite(window, &columns, kept.len())?;
                if !alleles.is_empty() {
                    blocks.push(block(window, alleles)?);
                }
            }
        }
        write(&self.path, &self.header, &blocks)?;
        Ok(true)
    }
}

fn write(path: &Path, header: &Header, blocks: &[RawBlock]) -> Result<usize, CoreError> {
    let header = serde_json::to_vec(header)
        .map_err(|e| CoreError::Codec(format!("encode dosage header: {e}")))?;
    layer_file::write(path, MAGIC, &header, blocks)
}

fn remove(path: &Path) -> Result<(), CoreError> {
    fs::remove_file(path)
        .map_err(|e| CoreError::Storage(format!("remove {}: {e}", path.display())))?;
    if let Some(dir) = path.parent() {
        sync_dir(dir)?;
    }
    Ok(())
}

/// All dosages of a store.
pub struct Dosages {
    dir: PathBuf,
    /// Ascending by number.
    parts: Vec<Part>,
    /// Files of interrupted imports, which do not count.
    unfinished: Vec<PathBuf>,
    /// Number of the next file.
    next: u64,
}

impl Dosages {
    /// Opens the dosages below `dir`, which may not exist.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors and checksum or decoding errors.
    pub fn open(dir: &Path) -> Result<Self, CoreError> {
        let paths = layer_file::numbered_in(dir, EXTENSION)?;
        let next = paths.last_key_value();
        let next = next.map_or(1, |(number, _)| number.saturating_add(1));
        let mut imports: BTreeMap<u64, Vec<Part>> = BTreeMap::new();
        for path in paths.into_values() {
            if let Some(part) = Part::open(path)? {
                imports.entry(part.header.first).or_default().push(part);
            }
        }
        let (mut parts, mut unfinished) = (Vec::new(), Vec::new());
        for import in imports.into_values() {
            let found = u64::try_from(import.len()).ok();
            if import
                .iter()
                .any(|part| part.header.files.is_some() && part.header.files == found)
            {
                parts.extend(import);
            } else {
                unfinished.extend(import.into_iter().map(|part| part.path));
            }
        }
        Ok(Self {
            dir: dir.to_owned(),
            parts,
            unfinished,
            next,
        })
    }

    /// Everyone with dosages.
    pub fn people(&self) -> BTreeSet<Person> {
        self.parts.iter().flat_map(|p| p.header.people()).collect()
    }

    /// Everyone with their columns, which are counted through all files.
    pub fn columns(&self) -> impl Iterator<Item = (u32, Person)> {
        (0_u32..).zip(self.parts.iter().flat_map(|p| p.header.people()))
    }

    /// The `FORMAT` fields that were read.
    pub fn fields(&self) -> BTreeSet<String> {
        let fields = self.parts.iter().filter_map(|p| p.header.field.clone());
        fields.collect()
    }

    /// Whether any dosage differs from its genotype.
    pub fn has_differences(&self) -> bool {
        self.parts.iter().any(|p| !p.blocks().entries().is_empty())
    }

    /// Reads the dosages of a window.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors and checksum or decoding errors.
    pub fn window(&self, window: WindowId) -> Result<AlleleDifferences, CoreError> {
        let mut parts = Vec::new();
        let mut start = 0_u32;
        for part in &self.parts {
            if let Some(read) = part.window(window)? {
                parts.push((start, read));
            }
            let people = u32::try_from(part.people).unwrap_or(u32::MAX);
            start = start
                .checked_add(people)
                .ok_or(CoreError::IntegerOverflow {
                    context: "columns of all files with dosages",
                })?;
        }
        Ok(AlleleDifferences { parts })
    }

    /// Number of files and their bytes.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if a file cannot be read.
    pub fn size(&self) -> Result<(usize, u64), CoreError> {
        let mut bytes = 0_u64;
        for Part { path, .. } in &self.parts {
            let file = fs::metadata(path)
                .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
            bytes = bytes.saturating_add(file.len());
        }
        Ok((self.parts.len(), bytes))
    }

    /// Erases the dosages that `keep` rejects, and what interrupted imports left.
    ///
    /// # Errors
    /// Returns read, encoding and write errors.
    pub fn retain(&mut self, keep: impl Fn(Person) -> bool) -> Result<(), CoreError> {
        for path in std::mem::take(&mut self.unfinished) {
            remove(&path)?;
        }
        for mut part in std::mem::take(&mut self.parts) {
            if part.retain(&keep)? {
                self.parts.extend(Part::open(part.path)?);
            }
        }
        Ok(())
    }

    /// Erases the dosages of callsets, which are about to be written anew.
    ///
    /// # Errors
    /// Same as [`Self::retain`].
    pub fn forget(&mut self, callsets: &BTreeSet<CallsetId>) -> Result<(), CoreError> {
        self.retain(|person| !callsets.contains(&person.callset))
    }

    /// Starts to write the dosages of `people`, who have none.
    pub fn writer(&self, people: &[Person]) -> Writer {
        Writer {
            dir: self.dir.clone(),
            header: Header {
                warptile: env!("CARGO_PKG_VERSION").to_owned(),
                first: self.next,
                field: None,
                files: None,
                people: runs_of(people.iter().copied()),
            },
            people: people.len(),
            waiting: BTreeMap::new(),
            waiting_bytes: 0,
            max_file_bytes: MAX_FILE_BYTES,
            seen: BTreeMap::new(),
            written: Vec::new(),
            bytes: 0,
            differences: 0,
        }
    }
}

/// The dosages of a window in all files, with the number of the first column of each.
pub struct AlleleDifferences {
    parts: Vec<(u32, Window)>,
}

impl AlleleDifferences {
    /// Appends the column and the difference, in copies, of everyone who has one at
    /// `allele`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for damaged data.
    pub fn append(&self, allele: &AlleleUid, out: &mut Vec<(u32, f64)>) -> Result<(), CoreError> {
        for (start, window) in &self.parts {
            let found = window.differences(digest_of(allele))?.into_iter().flatten();
            out.extend(found.map(|(column, more)| (start.saturating_add(column), more)));
        }
        Ok(())
    }
}

/// Writes the files of one import. Unless it is finished, they are removed.
pub struct Writer {
    dir: PathBuf,
    header: Header,
    people: usize,
    waiting: BTreeMap<WindowId, Vec<Packed>>,
    waiting_bytes: usize,
    max_file_bytes: usize,
    /// Alleles of the last windows.
    seen: BTreeMap<WindowId, BTreeSet<Digest>>,
    written: Vec<PathBuf>,
    bytes: usize,
    /// Dosages that differ from the genotype.
    pub differences: u64,
}

impl Writer {
    /// Adds alleles in the order of a sorted file.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an allele that was added before, and encoding and write errors.
    pub fn add(&mut self, alleles: &[AlleleDosages]) -> Result<(), CoreError> {
        for allele in alleles {
            let window = allele.window;
            let recent = |w: &WindowId| {
                w.contig == window.contig
                    && w.window_idx.saturating_add(WINDOWS_BACK) >= window.window_idx
            };
            if !self.seen.contains_key(&window) {
                self.seen.retain(|w, _| recent(w));
            }
            let seen = self.seen.entry(window).or_default();
            if !seen.insert(*digest_of(&allele.allele)) {
                return Err(CoreError::Codec(format!(
                    "the file lists an allele at position {} more than once, and it is not clear \
                     which of the dosages counts; keep one of the lines (`bcftools norm -d exact`)",
                    u64::from(allele.pos).saturating_add(1)
                )));
            }
        }
        let packed = alleles.par_iter().filter(|a| !a.differences.is_empty());
        let packed = packed.map(|allele| Packed::new(allele, self.people));
        let packed: Vec<Packed> = packed.collect::<Result<_, _>>()?;
        for allele in alleles {
            let count = u64::try_from(allele.differences.len()).unwrap_or(u64::MAX);
            self.differences = self.differences.saturating_add(count);
        }
        for allele in packed {
            if self.waiting_bytes >= self.max_file_bytes {
                self.write_file()?;
            }
            self.waiting_bytes = self.waiting_bytes.saturating_add(allele.len());
            self.waiting.entry(allele.window).or_default().push(allele);
        }
        Ok(())
    }

    fn write_file(&mut self) -> Result<(), CoreError> {
        let blocks = std::mem::take(&mut self.waiting).into_iter();
        let blocks = blocks.map(|(window, alleles)| block(window, alleles));
        let blocks: Vec<RawBlock> = blocks.collect::<Result<_, _>>()?;
        self.waiting_bytes = 0;
        let written = u64::try_from(self.written.len()).unwrap_or(u64::MAX);
        let number = self.header.first.saturating_add(written);
        let path = self.dir.join(format!("{number}.{EXTENSION}"));
        self.written.push(path.clone());
        let bytes = write(&path, &self.header, &blocks)?;
        self.bytes = self.bytes.saturating_add(bytes);
        Ok(())
    }

    /// Writes the rest and makes the dosages, which were read from `field`, count. Returns the bytes
    /// of all files.
    ///
    /// # Errors
    /// Returns encoding and write errors.
    pub fn finish(mut self, field: DosageField) -> Result<usize, CoreError> {
        let files = self.written.len().saturating_add(1);
        self.header.files = u64::try_from(files).ok();
        self.header.field = Some(field.name().to_owned());
        self.write_file()?;
        self.written.clear();
        Ok(self.bytes)
    }
}

impl Drop for Writer {
    fn drop(&mut self) {
        if self.written.is_empty() {
            return;
        }
        for path in &self.written {
            // The next writer removes what is left.
            let _ = fs::remove_file(path);
        }
        let _ = sync_dir(&self.dir);
    }
}

#[cfg(test)]
#[path = "dosage_layer/tests.rs"]
mod tests;
