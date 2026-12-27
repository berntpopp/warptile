//! `warptile callsets`: one row per callset, with the file it was read from.

use std::collections::BTreeMap;
use std::io::Write as _;

use serde_json::{Value, json};
use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{CallsetId, CoreError, PartitionKind};

use crate::args::technology_name;
use crate::args_catalog::CallsetsArgs;
use crate::cmd_compare::run_compare;
use crate::cmd_coverage::subjects_named;
use crate::cmd_versions::run_switch;
use crate::import_log::ImportRecord;
use crate::output::OutputFile;
use crate::store_meta::StoreMeta;
use crate::store_open::open_store_for_read;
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
    let (engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_samples_loaded()?;
    let wanted = subjects_named(&meta, &args.sample)?;
    let imports = meta.import_log().by_callset()?;
    let rows = rows(&engine, &meta, &imports, |callset| {
        let desc = engine.callset(callset);
        desc.is_some_and(|c| {
            (args.all || matches!(c.status, CallsetStatus::Active | CallsetStatus::Kept))
                && (wanted.is_empty() || wanted.contains(&c.subject.0))
        })
    });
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

/// Rows by subject, technology and callset.
fn rows(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    imports: &BTreeMap<CallsetId, ImportRecord>,
    wanted: impl Fn(CallsetId) -> bool,
) -> Vec<Row> {
    let mut replaces: BTreeMap<CallsetId, CallsetId> = BTreeMap::new();
    for (id, callset) in engine.callsets() {
        if let CallsetStatus::Replaced { by } = callset.status {
            replaces.insert(by, id);
        }
    }
    let mut callsets: Vec<_> = engine.callsets().filter(|(id, _)| wanted(*id)).collect();
    callsets.sort_by_key(|(id, c)| (c.subject, c.modality, *id));
    let rows = callsets.into_iter().map(|(id, callset)| {
        let erased = callset.status == CallsetStatus::Shredded;
        // The record of a callset can outlive an erasure by an older release.
        let import = imports.get(&id).filter(|_| !erased);
        let sample = meta.samples.get(&callset.subject.0).filter(|_| !erased);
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
            sample.map(|s| s.sample_name.clone()),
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
    rows.collect()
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
