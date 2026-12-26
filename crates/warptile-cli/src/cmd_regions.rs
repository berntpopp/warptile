//! `warptile regions`: named sets of regions from `BED` files.

use std::fmt::Write as _;

use serde_json::{Value, json};
use warptile_core::CoreError;

use crate::args_catalog::RegionsArgs;
use crate::region_set::{RegionSet, check_name, remove_sets, set_names};
use crate::shared_read::before_reading;
use crate::shared_state::changing;
use crate::store_meta::StoreMeta;
use crate::store_open::require_store;
use crate::text_table::{aligned, cell, grouped};

/// Unknown contigs named in the table.
const LISTED_CONTIGS: usize = 5;

/// Executes `warptile regions`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed input, [`CoreError::NotFound`] on unknown names to
/// remove, or read and write errors. Nothing is changed if an input file cannot be read.
pub async fn run_regions(args: &RegionsArgs) -> Result<Value, CoreError> {
    require_store(&args.access).await?;
    let changes = !args.add.is_empty() || !args.remove.is_empty();
    if changes {
        changing(&args.access, Box::pin(regions(args))).await
    } else {
        regions(args).await
    }
}

async fn regions(args: &RegionsArgs) -> Result<Value, CoreError> {
    before_reading(&args.access).await?;
    let state_root = args.access.local_state_root()?;
    let meta = StoreMeta::load_minimal(&state_root)?;
    let dir = meta.regions_dir();
    for (i, new) in args.add.iter().enumerate() {
        if args.add.iter().take(i).any(|other| other.name == new.name) {
            let what = format!("--add: {:?} is named more than once", new.name);
            return Err(CoreError::Codec(what));
        }
        check_name(&new.name)?;
    }
    let new = args.add.iter();
    let new = new.map(|file| Ok((&file.name, RegionSet::read_bed(&file.path, &meta.contigs)?)));
    let new: Vec<(&String, RegionSet)> = new.collect::<Result<_, CoreError>>()?;
    remove_sets(&dir, &args.remove)?;
    for (name, set) in &new {
        set.save(&dir, name)?;
    }
    let mut sets = Vec::new();
    for name in set_names(&dir)? {
        // Removed in between by another command.
        if let Some(set) = RegionSet::open(&dir, &name)? {
            sets.push((name, set));
        }
    }
    Ok(if args.json {
        as_json(&meta, &sets)
    } else {
        table(&sets).into()
    })
}

fn as_json(meta: &StoreMeta, sets: &[(String, RegionSet)]) -> Value {
    let sets = sets.iter().map(|(name, set)| {
        let contigs = set.contigs().map(|c| meta.contigs.name_or_fallback(c));
        json!({
            "name": name,
            "file": set.origin.file,
            "sha256": set.origin.sha256,
            "intervals": set.intervals(),
            "bases": set.bases(),
            "contigs": contigs.collect::<Vec<_>>(),
            "unknown_contigs": set.origin.unknown_contigs,
        })
    });
    json!({ "regions": sets.collect::<Vec<_>>() })
}

fn table(sets: &[(String, RegionSet)]) -> String {
    if sets.is_empty() {
        return "no region sets; `warptile regions --add NAME=FILE` adds one\n".to_owned();
    }
    let header = ["NAME", "INTERVALS", "BASES", "CONTIGS", "FILE", "SHA-256"];
    let mut rows = vec![header.map(str::to_owned).to_vec()];
    let count = |n: usize| grouped(u64::try_from(n).unwrap_or(u64::MAX));
    for (name, set) in sets {
        rows.push(vec![
            name.clone(),
            count(set.intervals()),
            grouped(set.bases()),
            count(set.contigs().count()),
            cell(&set.origin.file),
            set.origin.sha256.clone(),
        ]);
    }
    let mut text = aligned(&rows, &[1, 2, 3]);
    for (name, set) in sets {
        let unknown = &set.origin.unknown_contigs;
        if unknown.is_empty() {
            continue;
        }
        let listed = unknown.iter().take(LISTED_CONTIGS);
        let listed: Vec<String> = listed
            .map(|(c, n)| format!("{} ({})", cell(c), grouped(*n)))
            .collect();
        let more = match unknown.len().saturating_sub(LISTED_CONTIGS) {
            0 => String::new(),
            n => format!(" and {n} more"),
        };
        // Formatting into a `String` cannot fail.
        let _ = writeln!(
            text,
            "{name}: left out intervals on contigs that the store does not know: {}{more}",
            listed.join(", "),
        );
    }
    text
}
