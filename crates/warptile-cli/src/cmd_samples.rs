//! `warptile samples`: attributes of samples, such as case status, batch and capture kit.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::Write as _;

use serde_json::json;
use warptile_core::{CoreError, GlobalSubjectId, SexKaryotype};

use crate::args::StoreAccessArgs;
use crate::args_analytics::SamplesArgs;
use crate::output::OutputFile;
use crate::sample_lookup::SampleLookup;
use crate::shared_state::changing;
use crate::store_meta::StoreMeta;
use crate::store_open::{open_store_for_read, require_store};
use crate::subject_table::{SEX, SubjectTable, TableKind, read_text};

/// Columns of the output that `--input` cannot set.
const FIXED: [&str; 3] = ["sample", "subject_id", SEX];
/// Values of a column listed in the status.
const LISTED_VALUES: usize = 50;

/// Executes `warptile samples`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed tables, [`CoreError::NotFound`] on unknown columns to
/// remove, or read and write errors.
pub async fn run_samples(args: &SamplesArgs) -> Result<serde_json::Value, CoreError> {
    require_store(&args.access).await?;
    let changes = args.input.is_some() || !args.remove.is_empty();
    if changes {
        changing(&args.access, Box::pin(samples(args))).await
    } else {
        samples(args).await
    }
}

async fn samples(args: &SamplesArgs) -> Result<serde_json::Value, CoreError> {
    let changes = args.input.is_some() || !args.remove.is_empty();
    let (_engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_samples_loaded()?;
    for name in &args.remove {
        if !meta.samples.attribute_names().contains(name.as_str()) {
            return Err(CoreError::NotFound(format!(
                "column {name:?} in the sample table"
            )));
        }
        meta.samples.remove_attribute(name);
    }
    let mut updated = 0;
    if let Some(path) = &args.input {
        let text = read_text(path, TableKind::Samples)?;
        updated = add(&mut meta, &text)?;
    }
    if changes {
        meta.samples.save()?;
    }
    if let Some(path) = &args.out {
        let mut file = OutputFile::create(path)?;
        file.write_all(table(&meta).as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display())))?;
        file.commit()?;
    }
    Ok(json!({
        "samples": meta.samples.len(),
        "updated_samples": updated,
        "columns": columns(&meta),
    }))
}

/// Checks the name of a new column.
///
/// # Errors
/// Returns [`CoreError::Codec`] if it is empty, has a comma or is one of the fixed columns.
pub fn check_column(name: &str) -> Result<(), CoreError> {
    if name.is_empty()
        || name.contains([',', '\t', '\n'])
        || FIXED.iter().any(|f| f.eq_ignore_ascii_case(name))
    {
        return Err(CoreError::Codec(format!(
            "sample table: {name:?} cannot be the name of a column; sample, subject_id and sex are \
             set by `warptile ingest`"
        )));
    }
    Ok(())
}

/// Stores a value of one column for some samples.
///
/// # Errors
/// Returns those of [`check_column`], and read and write errors.
pub async fn save_column(
    access: &StoreAccessArgs,
    name: &str,
    values: &[(GlobalSubjectId, String)],
) -> Result<(), CoreError> {
    check_column(name)?;
    let work = async {
        let (_engine, mut meta, _keyring) = open_store_for_read(access).await?;
        meta.ensure_samples_loaded()?;
        for (subject, value) in values {
            meta.samples.set_attribute(subject.0, name, Some(value))?;
        }
        meta.samples.save()
    };
    changing(access, Box::pin(work)).await
}

/// Stores the values of a table and returns the number of its samples.
fn add(meta: &mut StoreMeta, text: &str) -> Result<usize, CoreError> {
    let subjects: Vec<GlobalSubjectId> = meta.samples.keys().map(GlobalSubjectId).collect();
    let table = SubjectTable::read(
        text,
        &subjects,
        &SampleLookup::new(meta, &subjects),
        TableKind::Samples,
    )?;
    for name in &table.names {
        check_column(name)?;
    }
    for (name, column) in table.names.iter().zip(&table.cells) {
        for ((subject, cell), listed) in subjects.iter().zip(column).zip(&table.listed) {
            if cell.is_none() && !listed {
                continue;
            }
            meta.samples.set_attribute(subject.0, name, *cell)?;
        }
    }
    Ok(table.matched_subjects)
}

/// Number of samples per value of each column, or the number of values and their range.
fn columns(meta: &StoreMeta) -> serde_json::Value {
    let mut out = serde_json::Map::new();
    for name in meta.samples.attribute_names() {
        let values = meta.samples.values().filter_map(|s| s.attribute(name));
        let numbers: Option<Vec<f64>> = values.clone().map(|v| v.parse().ok()).collect();
        let summary = if let Some(numbers) = numbers {
            json!({
                "samples": numbers.len(),
                "min": numbers.iter().copied().fold(f64::INFINITY, f64::min),
                "max": numbers.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            })
        } else {
            let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
            for value in values {
                let count = counts.entry(value).or_default();
                *count = count.saturating_add(1);
            }
            let samples: usize = counts.values().sum();
            let listed: BTreeMap<_, _> = counts.iter().take(LISTED_VALUES).collect();
            json!({ "samples": samples, "different": counts.len(), "values": listed })
        };
        out.insert(name.to_owned(), summary);
    }
    out.into()
}

fn table(meta: &StoreMeta) -> String {
    let names: Vec<&str> = meta.samples.attribute_names().into_iter().collect();
    let mut text = FIXED.join("\t");
    for name in &names {
        text.push('\t');
        text.push_str(name);
    }
    text.push('\n');
    for (subject, sample) in meta.samples.iter() {
        let sex = match sample.karyotype() {
            SexKaryotype::Unknown => "NA".to_owned(),
            known => format!("{known:?}"),
        };
        // Formatting into a `String` cannot fail.
        let _ = write!(text, "{}\t{}\t{sex}", sample.name(), subject);
        for name in &names {
            text.push('\t');
            text.push_str(sample.attribute(name).unwrap_or("NA"));
        }
        text.push('\n');
    }
    text
}
