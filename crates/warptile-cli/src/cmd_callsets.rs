//! `warptile callsets`: one row per callset, with the file it was read from.

use std::collections::BTreeMap;
use std::io::Write as _;

use serde_json::{Value, json};
use warptile_catalog::{CallsetDescriptor, CallsetStatus};
use warptile_core::{CallsetId, CoreError, GlobalSubjectId, PartitionKind};

use crate::args::technology_name;
use crate::args_catalog::CallsetsArgs;
use crate::cmd_compare::run_compare;
use crate::cmd_coverage::subjects_named;
use crate::cmd_versions::run_switch;
use crate::output::OutputFile;
use crate::sample_lookup::NUMERIC_ID_PREFIX;
use crate::sample_table::SampleTable;
use crate::store_meta::StoreMeta;
use crate::store_open::{open_store_for_people, open_store_for_read};
use crate::text_table::{aligned, cell};

/// Digits of a SHA-256 in the table for a person; the other forms have all.
const SHORT_HASH: usize = 12;
const COLUMNS: [&str; 11] = [
    "subject_id",
    "sample",
    "callset_id",
    "technology",
    "partition",
    "status",
    "replaces",
    "label",
    "file",
    "imported",
    "sha256",
];

/// Values in the order of [`COLUMNS`]; `None` is unknown or does not apply.
type Row = [Option<String>; 11];

/// Executes `warptile callsets`.
///
/// # Errors
/// Returns [`CoreError::NotFound`] on unknown samples, or read and write errors.
pub async fn run_callsets(args: &CallsetsArgs) -> Result<Value, CoreError> {
    if let Some(ids) = &args.compare {
        return Box::pin(run_compare(args, ids)).await;
    }
    if args.use_callset.is_some() || args.use_label.is_some() || args.set_aside.is_some() {
        return run_switch(args).await;
    }
    let listed = |status| args.all || matches!(status, CallsetStatus::Active | CallsetStatus::Kept);
    let rows = if args.sample.is_empty() {
        let (engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
        meta.ensure_samples_loaded()?;
        rows(engine.callsets().map(|(_, c)| c), &meta, listed)?
    } else {
        let (engine, mut meta, _keyring) = open_store_for_people(&args.access).await?;
        load_named(&mut meta.samples, &args.sample)?;
        let wanted = subjects_named(&meta, &args.sample)?;
        let ids = wanted.into_iter().flat_map(|subject| {
            let ids = engine.callsets_for_subject(GlobalSubjectId(subject));
            ids.into_iter()
        });
        let rows = rows(ids.filter_map(|id| engine.callset(id)), &meta, listed)?;
        engine.partitions().ensure_read()?;
        rows
    };
    if let Some(path) = &args.out {
        let mut file = OutputFile::create(path)?;
        file.write_all(tsv(&rows).as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display())))?;
        file.commit()?;
        return Ok(json!({ "callsets": rows.len() }));
    }
    if args.json {
        let rows = rows.iter().map(|row| {
            let cells = COLUMNS.iter().zip(row);
            let cells = cells.map(|(name, text)| ((*name).to_owned(), json!(text)));
            Value::Object(cells.collect())
        });
        return Ok(json!({ "callsets": rows.collect::<Vec<_>>() }));
    }
    Ok(table(&rows).into())
}

/// Loads the samples that are named or numbered in `list`.
fn load_named(samples: &mut SampleTable, list: &[String]) -> Result<(), CoreError> {
    samples.load_names(&list.iter().map(String::as_str).collect())?;
    let number = |token: &String| token.strip_prefix(NUMERIC_ID_PREFIX)?.parse().ok();
    samples.load_subjects(list.iter().filter_map(number))
}

/// Rows by subject, technology and callset. `callsets` has all of each person, whatever their status.
fn rows(
    callsets: impl Iterator<Item = CallsetDescriptor>,
    meta: &StoreMeta,
    listed: impl Fn(CallsetStatus) -> bool,
) -> Result<Vec<Row>, CoreError> {
    let mut replaces: BTreeMap<CallsetId, CallsetId> = BTreeMap::new();
    let mut rows = Vec::new();
    for callset in callsets {
        if let CallsetStatus::Replaced { by } = callset.status {
            replaces.insert(by, callset.callset_id);
        }
        if listed(callset.status) {
            rows.push(callset);
        }
    }
    rows.sort_by_key(|c| (c.subject, c.modality, c.callset_id));
    let mut ids: Vec<CallsetId> = rows.iter().map(|c| c.callset_id).collect();
    ids.sort_unstable();
    let imports = meta.import_log().of(&ids)?;
    let rows = rows.into_iter().map(|callset| {
        let id = callset.callset_id;
        let erased = callset.status == CallsetStatus::Shredded;
        // The record of a callset can outlive an erasure by an older release.
        let import = imports.get(&id).filter(|_| !erased);
        let sample = meta.samples.get(callset.subject.0).filter(|_| !erased);
        let partition = match callset.partition {
            PartitionKind::GermlineDiploid => "germline",
            PartitionKind::SomaticDisjoint => "somatic",
        };
        let status = match callset.status {
            CallsetStatus::Active => "active",
            CallsetStatus::Kept => "kept",
            CallsetStatus::Replaced { .. } => "replaced",
            CallsetStatus::Deleted => "deleted",
            CallsetStatus::Shredded => "erased",
        };
        [
            Some(callset.subject.0.to_string()),
            sample.map(|s| s.name().to_owned()),
            Some(id.0.to_string()),
            Some(technology_name(callset.modality)),
            Some(partition.to_owned()),
            Some(status.to_owned()),
            replaces.get(&id).map(|old| old.0.to_string()),
            import.and_then(|i| i.label.clone()),
            import.map(|i| i.file.clone()),
            import.map(|i| i.imported.clone()),
            import.and_then(|i| i.sha256.clone()),
        ]
    });
    Ok(rows.collect())
}

fn tsv(rows: &[Row]) -> String {
    let mut text = COLUMNS.join("\t");
    text.push('\n');
    for row in rows {
        let cells = row.iter();
        let cells = cells.map(|c| c.as_deref().map_or_else(|| "NA".to_owned(), cell));
        text.push_str(&cells.collect::<Vec<_>>().join("\t"));
        text.push('\n');
    }
    text
}

fn table(rows: &[Row]) -> String {
    if rows.is_empty() {
        return "no callsets; --all also lists replaced and deleted ones\n".to_owned();
    }
    let header = COLUMNS.map(|name| name.replace('_', " ").to_uppercase());
    let mut lines = vec![header.to_vec()];
    for row in rows {
        let cells = COLUMNS.iter().zip(row).map(|(name, text)| match text {
            Some(text) if *name == "sha256" => text.chars().take(SHORT_HASH).collect(),
            // The day is enough here.
            Some(text) if *name == "imported" => text.chars().take(10).collect(),
            Some(text) => cell(text),
            None => "-".to_owned(),
        });
        lines.push(cells.collect());
    }
    aligned(&lines, &[0, 2, 6])
}
