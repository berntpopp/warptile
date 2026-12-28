//! The samples of a store: names, karyotypes and attributes, in one file per stripe of subjects.
//!
//! `samples.json` is the directory of these files and is replaced as a whole, which makes a change
//! atomic. A file with samples never changes, because its name has the hash of its content: another
//! one takes its place, and the old one is deleted once the directory no longer has it. Releases
//! that expect all samples in `samples.json` stop at its first line and show it.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::ErrorKind;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_catalog::frame::sha256_hex;
use warptile_core::{CoreError, SexKaryotype, crash_point};

use crate::sample_columns::{Sample, SampleColumns};
use crate::sample_shard;
use crate::sample_values::PendingValues;
use crate::samples_json::decode_samples_json;
use crate::store_lock::{atomic_write_bytes, sync_dir};
use crate::tags::PREFIX;

/// Subjects with the same number after a shift by this share a file.
pub const SHARD_BITS: u32 = 16;
pub const DIRECTORY_FILE: &str = "samples.json";
pub const SHARDS_DIR: &str = "samples";
const FORMAT: u32 = 2;
/// First line of the directory. Older releases quote it when they refuse the file.
const NOTICE: &str = "written by a newer Warptile: the samples are in files of format 2, which this version cannot read";
/// Attempts at reading while other commands replace files.
const ATTEMPTS: u32 = 5;

/// Number of the file that has a subject, and the bits that tell it from the others there.
fn place_of(id: u64) -> (u64, u16) {
    let local = id & ((1 << SHARD_BITS) - 1);
    (id >> SHARD_BITS, u16::try_from(local).unwrap_or(u16::MAX))
}

/// The subject at such a place.
pub fn subject_of(shard: u64, local: u16) -> u64 {
    (shard << SHARD_BITS) | u64::from(local)
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
struct Directory {
    format: u32,
    shard_bits: u32,
    shards: Vec<StoredShard>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
struct StoredShard {
    shard: u64,
    file: String,
    samples: usize,
    /// First and last name in the order of their bytes.
    names: (String, String),
    /// The tags of the samples. Older releases leave them out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    tags: Option<BTreeSet<String>>,
}

#[derive(Debug, Clone, Default)]
struct Shard {
    /// What the directory says, unless the shard is new.
    stored: Option<StoredShard>,
    /// `None` until read.
    samples: Option<SampleColumns>,
    changed: bool,
}

/// All samples of a store, of which only those that a command needs are read.
///
/// Reading a sample of a file that was not loaded is an error of the program: the methods treat it as
/// unknown, and debug builds stop.
#[derive(Debug, Clone, Default)]
pub struct SampleTable {
    root: PathBuf,
    shards: BTreeMap<u64, Shard>,
    opened: bool,
    /// The store has the format of an older release, or no samples yet.
    replaces_older: bool,
    removed: BTreeSet<u64>,
    /// Why the files are not those of the store, if so.
    missing: Option<String>,
    /// Values that the files do not have yet, see [`crate::sample_values`].
    pending: Option<Arc<PendingValues>>,
}

impl SampleTable {
    /// Table under the metadata directory `root`, of which nothing is read yet.
    #[must_use]
    pub fn new(root: &Path) -> Self {
        Self {
            root: root.to_owned(),
            ..Self::default()
        }
    }

    /// Empty table that belongs to no store.
    pub fn without_store() -> Self {
        Self {
            opened: true,
            ..Self::default()
        }
    }

    /// Table with these subjects and names that belongs to no store.
    #[cfg(test)]
    pub fn of(samples: &[(u64, &str)]) -> Self {
        let mut out = Self::without_store();
        for (id, name) in samples {
            let set = out.set(*id, name, SexKaryotype::Unknown);
            assert!(set.is_ok());
        }
        out
    }

    /// Refuses to read anything, for the reason `missing`.
    pub fn set_missing(&mut self, missing: Option<String>) {
        self.missing = missing;
    }

    /// Adds `pending` to what is read from now on. The table is not going to be saved.
    pub fn add_when_read(&mut self, pending: PendingValues) {
        self.pending = Some(Arc::new(pending));
    }

    /// Reads which files there are.
    ///
    /// # Errors
    /// Returns read and decoding errors.
    pub fn open(&mut self) -> Result<(), CoreError> {
        if let Some(missing) = &self.missing {
            return Err(CoreError::Storage(missing.clone()));
        }
        if self.opened {
            return Ok(());
        }
        let path = self.root.join(DIRECTORY_FILE);
        let text = match fs::read_to_string(&path) {
            Ok(text) => text,
            Err(e) if e.kind() == ErrorKind::NotFound => "[]".to_owned(),
            Err(e) => return Err(CoreError::Storage(format!("read {}: {e}", path.display()))),
        };
        self.shards.clear();
        self.replaces_older = text.trim_start().starts_with('[');
        if self.replaces_older {
            for sample in decode_samples_json(&text)? {
                let (shard, local) = place_of(sample.subject_id);
                let samples = self.shard_mut(shard);
                samples.set(local, &sample.name, sample.karyotype)?;
                for (name, value) in &sample.attributes {
                    samples.set_attribute(local, name, Some(value))?;
                }
            }
        } else {
            for stored in read_directory(&text)?.shards {
                let shard = Shard {
                    stored: Some(stored.clone()),
                    ..Shard::default()
                };
                self.shards.insert(stored.shard, shard);
            }
        }
        self.opened = true;
        Ok(())
    }

    /// Reads all samples.
    ///
    /// # Errors
    /// Returns read and decoding errors.
    pub fn load_all(&mut self) -> Result<(), CoreError> {
        self.load_if(|_| true)
    }

    /// Reads the files that have, or would have, these subjects.
    ///
    /// # Errors
    /// Returns read and decoding errors.
    pub fn load_subjects(&mut self, ids: impl IntoIterator<Item = u64>) -> Result<(), CoreError> {
        let shards: BTreeSet<u64> = ids.into_iter().map(|id| id >> SHARD_BITS).collect();
        self.load_if(|stored| shards.contains(&stored.shard))
    }

    /// Reads the files that have all samples with one of these names.
    ///
    /// # Errors
    /// Returns read and decoding errors.
    pub fn load_names(&mut self, names: &BTreeSet<&str>) -> Result<(), CoreError> {
        self.load_if(|stored| {
            let (first, last) = (stored.names.0.as_str(), stored.names.1.as_str());
            names.range(first..=last).next().is_some()
        })
    }

    fn load_if(&mut self, wanted: impl Fn(&StoredShard) -> bool) -> Result<(), CoreError> {
        let mut attempt = 1;
        loop {
            self.open()?;
            match self.try_load(&wanted) {
                Err(CoreError::NotFound(_)) if attempt < ATTEMPTS && !self.is_changed() => {
                    // Another command replaced the file. What was read belongs to the state before.
                    let read = self.shards.iter().filter(|(_, s)| s.samples.is_some());
                    let read: BTreeSet<u64> = read.map(|(shard, _)| *shard).collect();
                    self.opened = false;
                    self.open()?;
                    match self.try_load(&|stored| read.contains(&stored.shard)) {
                        Ok(()) | Err(CoreError::NotFound(_)) => attempt += 1,
                        Err(e) => return Err(e),
                    }
                }
                result => return result,
            }
        }
    }

    fn try_load(&mut self, wanted: &impl Fn(&StoredShard) -> bool) -> Result<(), CoreError> {
        let dir = self.root.join(SHARDS_DIR);
        let pending = self.pending.as_deref();
        let missing = self.shards.values_mut().filter(|shard| {
            let stored = shard.stored.as_ref();
            shard.samples.is_none() && stored.is_some_and(wanted)
        });
        let missing: Vec<&mut Shard> = missing.collect();
        missing.into_par_iter().try_for_each(|shard| {
            let Some(stored) = &shard.stored else {
                return Ok(());
            };
            let path = dir.join(&stored.file);
            let bytes = fs::read(&path).map_err(|e| {
                let text = format!("read {}: {e}", path.display());
                if e.kind() == ErrorKind::NotFound {
                    CoreError::NotFound(text)
                } else {
                    CoreError::Storage(text)
                }
            })?;
            let mut samples = sample_shard::decode(stored.shard, &bytes)?;
            if let Some(pending) = pending {
                pending.for_each(|subject, name, value| match place_of(subject) {
                    (id, local) if id == stored.shard => samples.set_attribute(local, name, value),
                    _ => Ok(()),
                })?;
            }
            shard.samples = Some(samples);
            Ok(())
        })
    }

    fn is_changed(&self) -> bool {
        self.shards.values().any(|shard| shard.changed)
    }

    /// Samples of a file, which are going to change.
    fn shard_mut(&mut self, id: u64) -> &mut SampleColumns {
        let shard = self.shards.entry(id).or_default();
        debug_assert!(
            shard.samples.is_some() || shard.stored.is_none(),
            "the samples of file {id} were not loaded"
        );
        shard.changed = true;
        shard.samples.get_or_insert_default()
    }

    /// Number of samples. Needs no loaded files.
    #[must_use]
    pub fn len(&self) -> usize {
        let len = |shard: &Shard| match (&shard.samples, &shard.stored) {
            (Some(samples), _) => samples.len(),
            (None, Some(stored)) => stored.samples,
            (None, None) => 0,
        };
        self.shards.values().map(len).sum()
    }

    /// Whether the subject has an entry.
    #[must_use]
    pub fn contains(&self, id: u64) -> bool {
        self.get(id).is_some()
    }

    /// Entry of a subject.
    #[must_use]
    pub fn get(&self, id: u64) -> Option<Sample<'_>> {
        debug_assert!(self.opened, "the samples were not opened");
        let (shard, local) = place_of(id);
        let shard = self.shards.get(&shard)?;
        debug_assert!(shard.samples.is_some(), "sample {id} was not loaded");
        shard.samples.as_ref()?.get(local)
    }

    /// Adds a subject without attributes, or changes the name and karyotype of the one there is.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if the names of a file get too long.
    pub fn set(&mut self, id: u64, name: &str, karyotype: SexKaryotype) -> Result<(), CoreError> {
        self.removed.remove(&id);
        let (shard, local) = place_of(id);
        self.shard_mut(shard).set(local, name, karyotype)
    }

    /// Sets or removes an attribute of a subject, if it has an entry.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if the values of a file get too long.
    pub fn set_attribute(
        &mut self,
        id: u64,
        name: &str,
        value: Option<&str>,
    ) -> Result<(), CoreError> {
        let (shard, local) = place_of(id);
        if !self.shards.contains_key(&shard) {
            return Ok(());
        }
        self.shard_mut(shard).set_attribute(local, name, value)
    }

    /// Removes an attribute of all loaded entries.
    pub fn remove_attribute(&mut self, name: &str) {
        for shard in self.shards.values_mut() {
            let samples = shard.samples.as_mut();
            shard.changed |= samples.is_some_and(|s| s.attributes.remove(name).is_some());
        }
    }

    /// Removes the entry of a subject and tells whether there was one.
    pub fn remove(&mut self, id: u64) -> bool {
        self.removed.insert(id);
        let (shard, local) = place_of(id);
        self.contains(id) && self.shard_mut(shard).remove(local)
    }

    /// Subjects for which [`Self::was_removed`] holds.
    pub fn removed(&self) -> impl Iterator<Item = u64> {
        self.removed.iter().copied()
    }

    /// Whether [`Self::remove`] was called for the subject, whether it had an entry or not.
    #[must_use]
    pub fn was_removed(&self, id: u64) -> bool {
        self.removed.contains(&id)
    }

    /// The loaded entries by ascending subject.
    pub fn iter(&self) -> impl Iterator<Item = (u64, Sample<'_>)> + Clone {
        let loaded = self.shards.iter();
        let loaded = loaded.filter_map(|(id, shard)| Some((*id, shard.samples.as_ref()?)));
        loaded.flat_map(|(shard, samples)| {
            let samples = samples.iter();
            samples.map(move |(local, sample)| (subject_of(shard, local), sample))
        })
    }

    /// The loaded entries by ascending subject.
    pub fn values(&self) -> impl Iterator<Item = Sample<'_>> + Clone {
        self.iter().map(|(_, sample)| sample)
    }

    /// The subjects of the loaded entries, ascending.
    pub fn keys(&self) -> impl Iterator<Item = u64> + Clone {
        self.iter().map(|(id, _)| id)
    }

    fn column_names(&self) -> impl Iterator<Item = &str> {
        let loaded = self.shards.values().filter_map(|s| s.samples.as_ref());
        loaded.flat_map(SampleColumns::attribute_names)
    }

    /// Names of the attributes of the loaded entries, without the columns that are tags.
    #[must_use]
    pub fn attribute_names(&self) -> BTreeSet<&str> {
        let names = self.column_names();
        names.filter(|name| !name.starts_with(PREFIX)).collect()
    }

    /// The tags of the loaded entries, and those that the directory has for the others.
    #[must_use]
    pub fn tag_names(&self) -> BTreeSet<&str> {
        let names = self.column_names();
        let loaded = names.filter_map(|name| name.strip_prefix(PREFIX));
        let others = self.shards.values().filter(|s| s.samples.is_none());
        let others = others.filter_map(|s| s.stored.as_ref()?.tags.as_ref());
        loaded.chain(others.flatten().map(String::as_str)).collect()
    }

    /// Whether [`Self::tag_names`] has the tags of all entries, loaded or not.
    #[must_use]
    pub fn knows_all_tags(&self) -> bool {
        let is_known = |s: &Shard| {
            let in_directory = s.stored.as_ref().is_some_and(|s| s.tags.is_some());
            s.samples.is_some() || in_directory && self.pending.is_none()
        };
        self.opened && self.shards.values().all(is_known)
    }

    /// Gives an attribute of all loaded entries another name, which none of them has.
    pub fn rename_attribute(&mut self, old: &str, new: &str) {
        for shard in self.shards.values_mut() {
            let samples = shard.samples.as_mut();
            let Some((samples, column)) =
                samples.and_then(|s| s.attributes.remove(old).map(|column| (s, column)))
            else {
                continue;
            };
            samples.attributes.insert(new.to_owned(), column);
            shard.changed = true;
        }
    }

    /// Writes the changed files, then the directory, and deletes files that it does not have, also
    /// those that an interrupted command left behind. The caller must hold the write lock.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the samples were not opened, or on write failures.
    pub fn save(&mut self) -> Result<(), CoreError> {
        if !self.opened {
            return Err(CoreError::Storage("the samples were not read".to_owned()));
        }
        if self.is_changed() || self.replaces_older {
            let dir = self.root.join(SHARDS_DIR);
            self.shards.retain(|_, shard| {
                let left = shard.samples.as_ref().is_none_or(|s| !s.is_empty());
                left && (shard.samples.is_some() || shard.stored.is_some())
            });
            let changed: Vec<_> = self.shards.iter_mut().filter(|(_, s)| s.changed).collect();
            let encoded = changed.into_par_iter().filter_map(|(&id, shard)| {
                let bytes = sample_shard::encode(id, shard.samples.as_ref()?);
                Some((id, shard, bytes))
            });
            let encoded: Vec<_> = encoded.collect();
            for (id, shard, bytes) in encoded {
                let (bytes, Some(samples)) = (bytes?, &shard.samples) else {
                    continue;
                };
                let hash: String = sha256_hex(&bytes).chars().take(32).collect();
                let file = format!("s{id:010}-{hash}.wsmp");
                if shard.stored.as_ref().is_none_or(|s| s.file != file) {
                    atomic_write_bytes(&dir.join(&file), &bytes)?;
                }
                shard.stored = Some(describe(id, file, samples));
            }
            let text = write_directory(self.shards.values().filter_map(|s| s.stored.clone()))?;
            atomic_write_bytes(&self.root.join(DIRECTORY_FILE), text.as_bytes())?;
            for s in self.shards.values_mut() {
                s.changed = false;
            }
            self.replaces_older = false;
        }
        self.remove_leftovers()
    }

    fn remove_leftovers(&self) -> Result<(), CoreError> {
        let dir = self.root.join(SHARDS_DIR);
        let failed =
            |e: &std::io::Error| CoreError::Storage(format!("clean up {}: {e}", dir.display()));
        let entries = match fs::read_dir(&dir) {
            Err(e) if e.kind() == ErrorKind::NotFound => return Ok(()),
            entries => entries.map_err(|e| failed(&e))?,
        };
        let stored = self.shards.values().filter_map(|s| s.stored.as_ref());
        let stored: BTreeSet<&str> = stored.map(|s| s.file.as_str()).collect();
        let mut removed = false;
        for entry in entries {
            let entry = entry.map_err(|e| failed(&e))?;
            let name = entry.file_name();
            if !name.to_str().is_some_and(|name| stored.contains(name)) {
                crash_point();
                fs::remove_file(entry.path()).map_err(|e| failed(&e))?;
                removed = true;
            }
        }
        if removed { sync_dir(&dir) } else { Ok(()) }
    }
}

fn describe(shard: u64, file: String, samples: &SampleColumns) -> StoredShard {
    let names = || samples.iter().map(|(_, sample)| sample.name());
    let own = |name: Option<&str>| name.unwrap_or_default().to_owned();
    let tags = samples.attribute_names();
    let tags = tags.filter_map(|name| name.strip_prefix(PREFIX));
    StoredShard {
        shard,
        file,
        samples: samples.len(),
        names: (own(names().min()), own(names().max())),
        tags: Some(tags.map(str::to_owned).collect()),
    }
}

fn write_directory(shards: impl Iterator<Item = StoredShard>) -> Result<String, CoreError> {
    let directory = Directory {
        format: FORMAT,
        shard_bits: SHARD_BITS,
        shards: shards.collect(),
    };
    let json = |e: serde_json::Error| CoreError::Codec(format!("serialize samples.json: {e}"));
    let notice = serde_json::to_string(NOTICE).map_err(json)?;
    let directory = serde_json::to_string(&directory).map_err(json)?;
    Ok(format!("{notice}\n{directory}\n"))
}

fn read_directory(text: &str) -> Result<Directory, CoreError> {
    let directory = text.split_once('\n').map_or("", |(_, rest)| rest);
    let failed = |e: serde_json::Error| CoreError::Codec(format!("parse samples.json: {e}"));
    let directory: serde_json::Value = serde_json::from_str(directory).map_err(failed)?;
    let format = directory.get("format").and_then(serde_json::Value::as_u64);
    if format != Some(u64::from(FORMAT)) {
        return Err(CoreError::Codec(format!(
            "samples.json was written by a newer Warptile: format {}, but this version reads {FORMAT}",
            format.map_or_else(|| "unknown".to_owned(), |n| n.to_string())
        )));
    }
    let directory: Directory = serde_json::from_value(directory).map_err(failed)?;
    if directory.shard_bits != SHARD_BITS {
        return Err(CoreError::Codec(
            "samples.json: unknown division".to_owned(),
        ));
    }
    Ok(directory)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
#[path = "sample_table_tests.rs"]
mod tests;
