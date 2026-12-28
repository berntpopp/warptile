//! Tags and attributes that a command gives to persons: from tables, for all persons of an import, or
//! for chosen ones.
//!
//! Those of an import belong to its callsets, but are in other files. They are therefore written to
//! `pending_values.wmeta` first, with the callset of every person. The import adds them to the sample
//! table once its callsets are committed. After an interruption the next command that changes the
//! store does so for the callsets that were stored, and readers add them in memory until then.

use std::collections::BTreeSet;
use std::fs;
use std::io::ErrorKind;
use std::path::PathBuf;

use clap::Args;
use serde::{Deserialize, Serialize};
use serde_json::json;
use tracing::warn;
use warptile_catalog::WarptileEngine;
use warptile_catalog::frame::{decode_json_frame, encode_json_frame};
use warptile_core::{CallsetId, CoreError, GlobalSubjectId, SexKaryotype, crash_point};

use crate::ingest_plan::PlannedCallset;
use crate::sample_lookup::SampleLookup;
use crate::sample_table::SampleTable;
use crate::store_lock::{atomic_write_bytes, sync_dir};
use crate::store_meta::StoreMeta;
use crate::subject_table::{SubjectTable, TableKind, is_missing, read_text};
use crate::tags::{Kind, KnownNames, PREFIX, PRESENT, TAGS, column_of, refuse_new_tags};

pub const FILE: &str = "pending_values.wmeta";
const MAGIC: [u8; 8] = *b"WSPV\x01\x00\x00\x00";

/// Tags and attributes for the persons of an import.
#[derive(Debug, Args)]
pub struct ValueArgs {
    /// Gives all persons of the input these tags, such as the name of their cohort. A person can have
    /// many. Filters and `--samples` use a tag by its name; see `warptile samples --add-tag`.
    #[arg(long, value_delimiter = ',', value_name = "NAME")]
    pub tag: Vec<String>,
    /// Gives all persons of the input this value of a column of the sample table, such as `batch=7`.
    /// Can be repeated.
    #[arg(long, value_name = "COLUMN=VALUE")]
    pub set: Vec<String>,
    /// Table with values for the single persons, as for `warptile samples --input`: a header, then a
    /// row per person with the name of the sample first. The column `tags` has their tags, separated
    /// by commas, and replaces those that they had. Persons without a row are allowed.
    #[arg(long, value_name = "TABLE")]
    pub sample_info: Option<PathBuf>,
}

/// Column and value; `None` removes the one there is.
pub type Setting = (String, Option<String>);

/// Reads `COLUMN=VALUE` of `--set`.
///
/// # Errors
/// Returns [`CoreError::Codec`] for other text, or a column that the store cannot have.
pub fn parse_setting(text: &str, known: &mut KnownNames) -> Result<Setting, CoreError> {
    let bad = |why: &str| CoreError::Codec(format!("--set {text:?}: {why}"));
    let (name, value) = text
        .split_once('=')
        .ok_or_else(|| bad("expected COLUMN=VALUE"))?;
    let (name, value) = (name.trim(), value.trim());
    if value.contains(char::is_control) {
        return Err(bad(
            "the value has a line break, a tab or a similar character",
        ));
    }
    known.add(Kind::Attribute, name)?;
    let value = (!is_missing(value)).then(|| value.to_owned());
    Ok((name.to_owned(), value))
}

/// A table of attributes and tags whose names were checked.
pub struct ValueTable<'a> {
    table: SubjectTable<'a>,
    /// All tags that the store and the table have.
    tags: BTreeSet<String>,
}

impl<'a> ValueTable<'a> {
    /// Reads the rows of `subjects`, which are ascending.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for unknown samples, bad names and malformed tables.
    pub fn read(
        text: &'a str,
        subjects: &[GlobalSubjectId],
        samples: &SampleLookup<'_>,
        known: &mut KnownNames,
    ) -> Result<Self, CoreError> {
        let table = SubjectTable::read(text, subjects, samples, TableKind::Samples)?;
        for name in table.names.iter().filter(|name| *name != TAGS) {
            known.add(Kind::Attribute, name)?;
        }
        let lists = table.names.iter().zip(&table.cells);
        let lists = lists.filter(|(name, _)| *name == TAGS);
        let mut tags: BTreeSet<&str> = BTreeSet::new();
        for list in lists.flat_map(|(_, column)| column.iter().flatten()) {
            tags.extend(split_tags(list));
        }
        for tag in tags {
            known.add(Kind::Tag, tag)?;
        }
        Ok(Self {
            table,
            tags: known.tags().clone(),
        })
    }

    pub fn has_column(&self, name: &str) -> bool {
        self.table.names.iter().any(|own| own == name)
    }

    /// Number of persons with a row.
    pub fn len(&self) -> usize {
        self.table.matched_subjects
    }

    /// Passes the place of every person with a row, and each column with its value, to `set`.
    pub fn for_each(
        &self,
        mut set: impl FnMut(usize, &str, Option<&str>) -> Result<(), CoreError>,
    ) -> Result<(), CoreError> {
        let listed = || {
            let listed = self.table.listed.iter().enumerate();
            listed.filter(|(_, listed)| **listed).map(|(i, _)| i)
        };
        for (name, column) in self.table.names.iter().zip(&self.table.cells) {
            let cell = |i: usize| column.get(i).copied().flatten();
            if name != TAGS {
                for i in listed() {
                    set(i, name, cell(i))?;
                }
                continue;
            }
            for tag in &self.tags {
                let column = column_of(tag);
                for i in listed() {
                    let has = cell(i).is_some_and(|list| split_tags(list).any(|own| own == tag));
                    set(i, &column, has.then_some(PRESENT))?;
                }
            }
        }
        Ok(())
    }
}

fn split_tags(list: &str) -> impl Iterator<Item = &str> {
    list.split(',').map(str::trim).filter(|tag| !tag.is_empty())
}

/// What the options of an import say, before its persons are known.
pub struct ImportValues {
    /// For all persons.
    every: Vec<Setting>,
    /// Text of the table for single persons.
    table: Option<String>,
    known: KnownNames,
}

impl ImportValues {
    /// Reads the options and checks the names in them. `None` if there are no such options.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for bad names, and read errors.
    pub fn read(args: &ValueArgs, meta: &mut StoreMeta) -> Result<Option<Self>, CoreError> {
        if args.tag.is_empty() && args.set.is_empty() && args.sample_info.is_none() {
            return Ok(None);
        }
        meta.ensure_samples_loaded()?;
        let saved = meta.saved_groups().read()?;
        let mut known = KnownNames::of(meta, &saved);
        let mut every: Vec<Setting> = Vec::new();
        for tag in args.tag.iter().map(|tag| tag.trim()) {
            known.add(Kind::Tag, tag)?;
            every.push((column_of(tag), Some(PRESENT.to_owned())));
        }
        for text in &args.set {
            let setting = parse_setting(text, &mut known)?;
            if every.iter().any(|(name, _)| *name == setting.0) {
                let message = format!("--set {} is given twice", setting.0);
                return Err(CoreError::Codec(message));
            }
            every.push(setting);
        }
        refuse_new_tags(&meta.samples, &known)?;
        let read = |path: &PathBuf| read_text(path, TableKind::Samples);
        Ok(Some(Self {
            every,
            table: args.sample_info.as_ref().map(read).transpose()?,
            known,
        }))
    }

    /// The values for the persons of the import, each with the callset that brings them. All of
    /// `stored` is loaded.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for a table with other persons or bad names.
    pub fn plan(
        &self,
        stored: &SampleTable,
        planned: &[PlannedCallset],
    ) -> Result<PendingValues, CoreError> {
        let mut planned: Vec<&PlannedCallset> = planned.iter().collect();
        planned.sort_by_key(|p| p.subject);
        let mut out = PendingValues {
            persons: planned.iter().map(|p| (p.subject.0, p.callset.0)).collect(),
            every: self.every.clone(),
            ..PendingValues::default()
        };
        let Some(text) = &self.table else {
            return Ok(out);
        };
        let mut persons = SampleTable::without_store();
        for p in &planned {
            persons.set(p.subject.0, &p.sample, SexKaryotype::Unknown)?;
        }
        let subjects: Vec<GlobalSubjectId> = planned.iter().map(|p| p.subject).collect();
        let lookup = SampleLookup::of(&persons, &subjects);
        let mut known = self.known.clone();
        let table =
            ValueTable::read(text, &subjects, &lookup, &mut known).map_err(|e| in_option(&e))?;
        refuse_new_tags(stored, &known)?;
        if let Some((name, _)) = self.every.iter().find(|(name, _)| table.has_column(name)) {
            return Err(CoreError::Codec(format!(
                "--set {name}: --sample-info has this column too"
            )));
        }
        out.unlisted = subjects.len().saturating_sub(table.len());
        table.for_each(|i, name, value| {
            // The values are added before anything else changes them.
            let person = subjects.get(i).and_then(|s| stored.get(s.0));
            if person.and_then(|s| s.attribute(name)) == value {
                return Ok(());
            }
            if out.columns.last().is_none_or(|(last, _)| last != name) {
                out.columns.push((name.to_owned(), Vec::new()));
            }
            if let Some((_, cells)) = out.columns.last_mut() {
                cells.push((i, value.map(str::to_owned)));
            }
            Ok(())
        })?;
        Ok(out)
    }
}

/// Tells that an error is about `--sample-info`, whose samples must be those of the input.
fn in_option(error: &CoreError) -> CoreError {
    let text = match error {
        CoreError::Codec(text) => text.clone(),
        other => other.to_string(),
    };
    let text = text.replace("in this store", "in the input");
    CoreError::Codec(format!("--sample-info: {text}; nothing was ingested"))
}

/// Values that wait for the callsets with which they came.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct PendingValues {
    /// Subjects, ascending, and their callsets.
    persons: Vec<(u64, u64)>,
    /// Column, and place in `persons` and value of those that change.
    columns: Vec<(String, Vec<(usize, Option<String>)>)>,
    /// For all persons, in addition.
    every: Vec<Setting>,
    /// Persons without a row in the table, if there is one.
    unlisted: usize,
}

impl PendingValues {
    /// Writes the record durably. The callsets must not be committed yet, or be stored already.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on write errors.
    pub fn save(&self, meta: &StoreMeta) -> Result<(), CoreError> {
        atomic_write_bytes(&meta.pending_values(), &encode_json_frame(MAGIC, self)?)
    }

    /// The record that waits, with only the persons whose callset `engine` has.
    fn load(engine: &WarptileEngine, meta: &StoreMeta) -> Result<Option<Self>, CoreError> {
        let path = meta.pending_values();
        let mut out: Self = match fs::read(&path) {
            Ok(bytes) => decode_json_frame(MAGIC, &bytes)?,
            Err(e) if e.kind() == ErrorKind::NotFound => return Ok(None),
            Err(e) => {
                let message = format!("read {}: {e}", path.display());
                return Err(CoreError::Storage(message));
            }
        };
        let is_stored = |&(subject, callset): &(u64, u64)| {
            let callset = engine.callset(CallsetId(callset));
            callset.is_some_and(|c| c.subject.0 == subject)
        };
        let stored: Vec<bool> = out.persons.iter().map(is_stored).collect();
        engine.partitions().callsets.ensure_read()?;
        for (_, cells) in &mut out.columns {
            cells.retain(|(i, _)| stored.get(*i) == Some(&true));
        }
        for (person, _) in out.persons.iter_mut().zip(stored).filter(|(_, is)| !is) {
            // Keeps the places of the others.
            person.1 = u64::MAX;
        }
        Ok(Some(out))
    }

    /// Subjects whose callset is stored.
    fn stored(&self) -> impl Iterator<Item = u64> {
        let stored = self
            .persons
            .iter()
            .filter(|(_, callset)| *callset != u64::MAX);
        stored.map(|(subject, _)| *subject)
    }

    /// Passes subjects, columns and values to `set`.
    pub fn for_each(
        &self,
        mut set: impl FnMut(u64, &str, Option<&str>) -> Result<(), CoreError>,
    ) -> Result<(), CoreError> {
        for (name, cells) in &self.columns {
            for (i, value) in cells {
                if let Some((subject, _)) = self.persons.get(*i) {
                    set(*subject, name, value.as_deref())?;
                }
            }
        }
        for (name, value) in &self.every {
            for subject in self.stored() {
                set(subject, name, value.as_deref())?;
            }
        }
        Ok(())
    }

    fn describe(&self) -> serde_json::Value {
        let names: BTreeSet<&str> = {
            let columns = self.columns.iter().map(|(name, _)| name);
            let every = self.every.iter().map(|(name, _)| name);
            columns.chain(every).map(String::as_str).collect()
        };
        let tags = names.iter().filter_map(|name| name.strip_prefix(PREFIX));
        let columns = names.iter().filter(|name| !name.starts_with(PREFIX));
        json!({
            "samples": self.stored().count(),
            "tags": tags.collect::<Vec<_>>(),
            "columns": columns.collect::<Vec<_>>(),
            "samples_not_in_table": self.unlisted,
        })
    }
}

/// Whether the values of an interrupted import wait.
pub fn is_pending(meta_root: &std::path::Path) -> bool {
    meta_root.join(FILE).exists()
}

/// Adds the values that wait to the sample table, for the callsets that `engine` has committed, and
/// tells what they were. The caller holds the write lock. Safe to repeat after a crash.
///
/// # Errors
/// Returns read and write errors; the record then stays for the next writer.
pub fn settle(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<Option<serde_json::Value>, CoreError> {
    let Some(pending) = PendingValues::load(engine, meta)? else {
        return Ok(None);
    };
    meta.samples.load_subjects(pending.stored())?;
    pending.for_each(|subject, name, value| meta.samples.set_attribute(subject, name, value))?;
    meta.samples.save()?;
    crash_point();
    let path = meta.pending_values();
    fs::remove_file(&path)
        .map_err(|e| CoreError::Storage(format!("remove {}: {e}", path.display())))?;
    if let Some(dir) = path.parent() {
        sync_dir(dir)?;
    }
    Ok(Some(pending.describe()))
}

/// Same as [`settle`], after an import was interrupted.
///
/// # Errors
/// Same as [`settle`].
pub async fn settle_interrupted(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<(), CoreError> {
    warn!("an earlier import was interrupted; adding the tags and values of what it stored");
    // What opening replayed from the log must be in a snapshot before other files rely on it.
    engine.flush().await?;
    settle(engine, meta).map(|_| ())
}

/// Lets a reader see the values that wait for callsets which `engine` has.
///
/// # Errors
/// Returns read errors.
pub fn show_pending(engine: &WarptileEngine, meta: &mut StoreMeta) -> Result<(), CoreError> {
    if let Some(pending) = PendingValues::load(engine, meta)? {
        meta.samples.add_when_read(pending);
    }
    Ok(())
}
