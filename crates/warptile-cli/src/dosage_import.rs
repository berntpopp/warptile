//! Which dosages a store keeps: they are written with the callsets of `ingest` and `replace`, and
//! erased with them.

use std::collections::BTreeSet;
use std::fs;
use std::path::Path;
use std::sync::Arc;

use serde_json::{Value, json};
use tracing::warn;
use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{CallsetId, CoreError};
use warptile_io::{VcfIngestOptions, dosage_field, read_dosages};

use crate::dosage_layer::{Dosages, Person};
use crate::store_meta::StoreMeta;
use crate::store_prune::is_set_aside;

/// Checks that dosages can be read from `file` if they are `wanted`, before anything else is done,
/// and otherwise says so if it has some.
///
/// # Errors
/// Returns [`CoreError::Codec`] for a file without dosages, or one that can be read only once.
pub fn check(file: &Path, wanted: bool) -> Result<(), CoreError> {
    let is_regular = fs::metadata(file).is_ok_and(|m| m.is_file());
    if !is_regular {
        return if wanted {
            Err(CoreError::Codec(
                "--dosages reads the input twice, so that it has to be a regular file".to_owned(),
            ))
        } else {
            Ok(())
        };
    }
    if !wanted {
        // Any other problem of the file is reported when it is read.
        if let Ok(Some(field)) = dosage_field(file) {
            warn!(
                "{} has dosages (FORMAT/{}), of which only the genotypes are stored; add --dosages \
                 to use them in gwas and prs",
                file.display(),
                field.name()
            );
        }
        return Ok(());
    }
    match dosage_field(file)? {
        Some(_) => Ok(()),
        None => Err(CoreError::Codec(format!(
            "--dosages: the header of {} declares neither FORMAT/DS nor FORMAT/GP",
            file.display()
        ))),
    }
}

/// A file and whether its dosages are wanted, with the options with which it is read.
pub type FileWithDosages<'a> = Option<(&'a Path, &'a VcfIngestOptions)>;

/// Where the dosages of an import come from.
pub struct Source<'a> {
    pub file: &'a Path,
    pub options: &'a VcfIngestOptions,
    /// Whose each sample column is.
    pub people: Vec<Person>,
}

/// Prepares the dosages of the callsets `new`, before the engine commits them: whatever an import
/// that was interrupted left for them is erased, and those of `source` are written. Returns what to
/// report.
///
/// # Errors
/// Returns read and write errors, and [`CoreError::Codec`] for dosages that do not fit the
/// genotypes; no dosages are stored then.
pub fn prepare(
    meta: &mut StoreMeta,
    new: impl Iterator<Item = CallsetId>,
    source: Option<Source<'_>>,
) -> Result<Option<Value>, CoreError> {
    let mut dosages = Dosages::open(&meta.dosages_dir())?;
    let people = source.iter().flat_map(|s| &s.people);
    let written = new.chain(people.map(|p| p.callset)).collect();
    let Some(source) = source else {
        dosages.forget(&written)?;
        return Ok(None);
    };
    let options = VcfIngestOptions {
        // The remarks were counted when the genotypes were read.
        notes: Arc::default(),
        ..source.options.clone()
    };
    let mut writer = dosages.writer(&source.people);
    let (field, counts) = read_dosages(source.file, &options, &mut meta.contigs, |alleles| {
        writer.add(&alleles)
    })?;
    let differences = writer.differences;
    // Persons for whom the file was stored before keep their dosages until here.
    dosages.forget(&written)?;
    let bytes = writer.finish(field)?;
    if counts.without_genotype > 0 {
        warn!(
            "{} dosages belong to missing genotypes, which stay missing",
            counts.without_genotype
        );
    }
    if counts.only_dosages > 0 {
        warn!(
            "{} alleles have dosages, but no genotype has a copy; they are not analysed unless \
             another file has copies of them",
            counts.only_dosages
        );
    }
    if counts.lines_without > 0 {
        warn!(
            "{} lines have no FORMAT/{}; their whole copies are used",
            counts.lines_without,
            field.name()
        );
    }
    Ok(Some(json!({
        "field": field.name(),
        "alleles": counts.alleles,
        "alleles_without_copies": counts.only_dosages,
        "dosages_other_than_genotype": differences,
        "genotypes_without_dosage": counts.without_dosage,
        "dosages_without_genotype": counts.without_genotype,
        "lines_without_dosages": counts.lines_without,
        "bytes": bytes,
    })))
}

/// Adds what [`prepare`] returned to the `report` of an import.
pub fn state(mut report: Value, dosages: Option<Value>) -> Value {
    if let Some(dosages) = dosages {
        crate::cmd_analytics::set(&mut report, "dosages", dosages);
    }
    report
}

/// Erases the dosages of callsets that cannot become current any more, and of removed samples.
///
/// # Errors
/// Returns read and write errors.
pub fn erase(engine: &WarptileEngine, meta: &StoreMeta) -> Result<(), CoreError> {
    let mut dosages = Dosages::open(&meta.dosages_dir())?;
    let people = dosages.people();
    let has_callset = |person: Person| {
        let callset = engine.callset(person.callset);
        callset.is_some_and(|c| {
            let is_kept = is_set_aside(c.status, c.location.is_some());
            c.subject == person.subject && (c.status == CallsetStatus::Active || is_kept)
        })
    };
    let is_kept = |p: &Person| !meta.samples.was_removed(p.subject.0) && has_callset(*p);
    let kept: BTreeSet<Person> = people.into_iter().filter(is_kept).collect();
    // Callsets that could not be read look as if they were gone.
    engine.partitions().callsets.ensure_read()?;
    dosages.retain(|person| kept.contains(&person))
}

/// Summary for `warptile inspect`.
///
/// # Errors
/// Returns read errors.
pub fn describe(engine: &WarptileEngine, meta: &StoreMeta) -> Result<Value, CoreError> {
    let dosages = Dosages::open(&meta.dosages_dir())?;
    let people = dosages.people();
    let is_current = |p: &&Person| {
        engine
            .callset(p.callset)
            .is_some_and(|c| c.status == CallsetStatus::Active)
    };
    let subjects: BTreeSet<u64> = people
        .iter()
        .filter(is_current)
        .map(|p| p.subject.0)
        .collect();
    let (files, bytes) = dosages.size()?;
    Ok(json!({
        "samples_with_dosages": subjects.len(),
        "callsets_with_dosages": people.len(),
        "fields": dosages.fields(),
        "files": files,
        "bytes": bytes,
    }))
}
