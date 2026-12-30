//! `warptile coverage`: the depth of sequencing of samples and the target regions of capture kits.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{Read as _, Seek as _, SeekFrom, Write as _};
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use serde_json::{Value, json};
use tracing::warn;
use warptile_analytics::DepthFilter;
use warptile_catalog::WarptileEngine;
use warptile_core::wire::WireCursor;
use warptile_core::{CoreError, GlobalSubjectId};

use crate::args_analytics::CoverageArgs;
use crate::bigwig::{BigWig, is_bigwig};
use crate::chromosome_depth::Chromosomes;
use crate::cmd_annotate::sha256_of;
use crate::coverage_input::{read_depth, read_targets};
use crate::coverage_layer::{Coverage, MAX_LEVELS, TRACKS_PER_FILE, TrackInfo};
use crate::output::OutputFile;
use crate::run_record::name_of;
use crate::sample_lookup::SampleLookup;
use crate::shared_state::changing;
use crate::store_meta::StoreMeta;
use crate::store_open::{open_store_for_read, require_store};
use crate::subject_table::{TableKind, read_text};

/// Samples quoted in a message.
const LISTED: usize = 5;

/// Executes `warptile coverage`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed input, [`CoreError::NotFound`] on unknown samples, or
/// read and write errors.
pub async fn run_coverage(args: &CoverageArgs) -> Result<Value, CoreError> {
    require_store(&args.access).await?;
    let changes = args.input.is_some() || args.list.is_some() || !args.remove.is_empty();
    if changes {
        changing(&args.access, Box::pin(coverage(args))).await
    } else {
        coverage(args).await
    }
}

async fn coverage(args: &CoverageArgs) -> Result<Value, CoreError> {
    let (engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_samples_loaded()?;
    let mut coverage = Coverage::open(&meta.coverage_dir())?;
    let removed = subjects_named(&meta, &args.remove)?;
    if !removed.is_empty() {
        coverage.retain(|subject| !removed.contains(&subject.0))?;
    }
    let files = files(args, &meta)?;
    let updated: usize = files.iter().map(|(_, s)| s.len()).sum();
    let bytes = add(args, (&engine, &meta), &mut coverage, files)?;
    if let Some(path) = &args.out {
        let mut file = OutputFile::create(path)?;
        file.write_all(table(&meta, &coverage).as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display())))?;
        file.commit()?;
    }
    let mut status = describe(&coverage);
    crate::cmd_analytics::set(&mut status, "samples", json!(meta.samples.len()));
    crate::cmd_analytics::set(&mut status, "updated_samples", json!(updated));
    crate::cmd_analytics::set(&mut status, "bytes", json!(bytes));
    Ok(status)
}

/// Subjects with these names, which can also be `id:<number>`.
///
/// # Errors
/// Returns [`CoreError::NotFound`] for an unknown name and [`CoreError::Codec`] for a shared one.
pub fn subjects_named(meta: &StoreMeta, names: &[String]) -> Result<BTreeSet<u64>, CoreError> {
    let lookup = SampleLookup::new(meta, &[]);
    let find = |name: &String| {
        let found = lookup.resolve(name).map_err(CoreError::Codec)?;
        let found = found.ok_or_else(|| CoreError::NotFound(format!("sample {name:?}")))?;
        Ok(found.0)
    };
    names.iter().map(find).collect()
}

/// Input files and the subjects each is about.
fn files(
    args: &CoverageArgs,
    meta: &StoreMeta,
) -> Result<Vec<(PathBuf, BTreeSet<u64>)>, CoreError> {
    let mut files: BTreeMap<PathBuf, BTreeSet<u64>> = BTreeMap::new();
    if let Some(input) = &args.input {
        files.insert(input.clone(), subjects_named(meta, &args.sample)?);
    }
    if let Some(list) = &args.list {
        let text = read_text(list, TableKind::Samples)?;
        let mut seen = BTreeSet::new();
        for (number, line) in (1_usize..).zip(text.lines()) {
            let failed =
                |e: &str| CoreError::Codec(format!("{} line {number}: {e}", list.display()));
            if line.trim().is_empty() || line.starts_with('#') {
                continue;
            }
            let (name, file) = line
                .split_once('\t')
                .filter(|(_, file)| !file.contains('\t'))
                .ok_or_else(|| failed("a sample and a file, separated by a tab, are needed"))?;
            let subject = subjects_named(meta, &[name.to_owned()]);
            let subject = subject.map_err(|e| failed(&e.to_string()))?;
            if !seen.is_disjoint(&subject) {
                return Err(failed("the sample is listed more than once"));
            }
            seen.extend(&subject);
            files.entry(file.trim().into()).or_default().extend(subject);
        }
    }
    Ok(files.into_iter().collect())
}

/// Reads and stores the files. Returns the bytes written.
fn add(
    args: &CoverageArgs,
    (engine, meta): (&WarptileEngine, &StoreMeta),
    coverage: &mut Coverage,
    files: Vec<(PathBuf, BTreeSet<u64>)>,
) -> Result<usize, CoreError> {
    let levels: BTreeSet<u32> = args.levels.iter().copied().collect();
    let levels: Vec<u32> = levels.into_iter().collect();
    if levels.is_empty() || levels.len() > MAX_LEVELS || levels.first() == Some(&0) {
        return Err(CoreError::Codec(format!(
            "--levels takes 1 to {MAX_LEVELS} depths above 0"
        )));
    }
    let contigs = &meta.contigs;
    let chromosomes = Chromosomes::new(engine, contigs);
    let read = |(path, subjects): (PathBuf, BTreeSet<u64>)| {
        let (track, sha256) = rayon::join(
            || {
                if args.targets {
                    read_targets(&path, contigs, &levels)
                } else {
                    read_depth(&path, contigs, &levels, &chromosomes)
                }
            },
            || sha256_of(&path),
        );
        let track = track?;
        if track.windows.is_empty() {
            let sample_label = format_sample_label(meta, &subjects);
            let bw_summary = bigwig_summary_note(&path);
            return Err(CoreError::Codec(format!(
                "{} ({sample_label}): no base reaches a depth of {}; {} intervals are on contigs \
                 that the store does not know{bw_summary}",
                path.display(),
                levels.first().unwrap_or(&0),
                track.unknown_contig
            )));
        }
        let info = TrackInfo {
            file: name_of(&path),
            sha256: sha256?,
            targets: args.targets,
            bases: track.bases.clone(),
            depths: track.depths,
            subjects,
        };
        Ok((info, track))
    };
    // Reads everything once before the first change if it fits one file of the layer.
    let mut bytes = 0_usize;
    let mut files = files.into_iter().peekable();
    while files.peek().is_some() {
        let batch: Vec<_> = files.by_ref().take(TRACKS_PER_FILE).collect();
        let tracks = batch.into_par_iter().map(&read);
        let tracks = tracks.collect::<Result<Vec<_>, _>>()?;
        bytes = bytes.saturating_add(coverage.add(&levels, tracks)?);
    }
    Ok(bytes)
}

/// Summary for the status of commands.
pub fn describe(coverage: &Coverage) -> Value {
    let subjects = coverage.subjects();
    let mut levels: BTreeMap<u32, usize> = BTreeMap::new();
    for level in subjects.values().flat_map(|c| c.levels) {
        let count = levels.entry(*level).or_default();
        *count = count.saturating_add(1);
    }
    json!({
        "samples_with_coverage": subjects.len(),
        "samples_by_level": levels,
        "samples_with_target_regions": subjects.values().filter(|c| c.track.targets).count(),
    })
}

/// Bases with at least each depth, in the form of `warptile samples --input`.
fn table(meta: &StoreMeta, coverage: &Coverage) -> String {
    let subjects = coverage.subjects();
    let levels: BTreeSet<u32> = subjects.values().flat_map(|c| c.levels).copied().collect();
    let mut text = String::from("sample");
    // Formatting into a `String` cannot fail.
    for level in &levels {
        let _ = write!(text, "\tbases_{level}x");
    }
    text.push('\n');
    for (subject, sample) in meta.samples.iter() {
        text.push_str(sample.name());
        let own = subjects.get(&GlobalSubjectId(subject));
        for level in &levels {
            let index = own.and_then(|c| c.levels.iter().position(|l| l == level));
            let bases = index.and_then(|i| own?.track.bases.get(i));
            match bases {
                Some(bases) => _ = write!(text, "\t{bases}"),
                None => text.push_str("\tNA"),
            }
        }
        text.push('\n');
    }
    text
}

/// Filter that treats genotypes with less than `min_depth` reads as missing. Every subject in
/// `needed` must have coverage; others without count as missing everywhere.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if coverage or the level is missing, or read errors.
pub fn depth_filter(
    meta: &StoreMeta,
    min_depth: u32,
    needed: impl Iterator<Item = GlobalSubjectId>,
) -> Result<DepthFilter, CoreError> {
    let coverage = Coverage::open(&meta.coverage_dir())?;
    let known = coverage.subjects();
    let without: Vec<GlobalSubjectId> = needed.filter(|s| !known.contains_key(s)).collect();
    if !without.is_empty() {
        let names = without.iter().take(LISTED).map(|s| {
            let entry = meta.samples.get(s.0);
            entry.map_or_else(|| format!("id:{}", s.0), |e| e.name().to_owned())
        });
        let names: Vec<String> = names.collect();
        let more = if without.len() > LISTED { ", ..." } else { "" };
        return Err(CoreError::NotFound(format!(
            "--min-depth: {} subjects with a trait have no coverage in the store ({}{more}). Add it \
             with `warptile coverage` or remove their trait values",
            without.len(),
            names.join(", ")
        )));
    }
    if known.values().any(|c| c.track.targets) && known.values().any(|c| !c.track.targets) {
        warn!(
            "some samples have measured depth and others only target regions, which count as covered \
             everywhere: their genotypes are not filtered alike"
        );
    }
    drop(known);
    coverage.filter(min_depth)
}

fn format_sample_label(meta: &StoreMeta, subjects: &BTreeSet<u64>) -> String {
    let names: Vec<String> = subjects
        .iter()
        .take(LISTED)
        .map(|&id| {
            meta.samples
                .get(id)
                .map_or_else(|| format!("id:{id}"), |e| e.name().to_owned())
        })
        .collect();
    let more = if subjects.len() > LISTED { ", ..." } else { "" };
    if names.len() == 1 {
        format!(
            "sample {:?}{more}",
            names.first().map_or("", String::as_str)
        )
    } else {
        format!("samples {}{more}", names.join(", "))
    }
}

fn bigwig_summary_note(path: &Path) -> String {
    if !is_bigwig(path).unwrap_or(false) {
        return String::new();
    }
    match read_bigwig_summary(path) {
        Some((min, max, mean)) => {
            format!(" (bigWig summary: min={min:.4}, max={max:.4}, mean={mean:.4})")
        }
        None => String::new(),
    }
}

#[allow(clippy::cast_precision_loss)]
fn read_bigwig_summary(path: &Path) -> Option<(f64, f64, f64)> {
    let mut file = File::open(path).ok()?;
    let mut header = [0_u8; 64];
    file.read_exact(&mut header).ok()?;
    let mut cur = WireCursor::new(&header);
    // Skip magic+version+zoom(8), chromTree(8), fullData(8), fullIndex(8), fieldCounts(4), autoSql(8).
    let _ = cur.read_slice(44).ok()?;
    let total_summary_offset = cur.read_u64().ok()?;
    if total_summary_offset != 0 && file.seek(SeekFrom::Start(total_summary_offset)).is_ok() {
        let mut buf = [0_u8; 40];
        if file.read_exact(&mut buf).is_ok() {
            let mut scur = WireCursor::new(&buf);
            let bases = scur.read_u64().ok()?;
            let min_val = f64::from_bits(scur.read_u64().ok()?);
            let max_val = f64::from_bits(scur.read_u64().ok()?);
            let sum_data = f64::from_bits(scur.read_u64().ok()?);
            let mean = if bases > 0 {
                sum_data / (bases as f64)
            } else {
                0.0
            };
            return Some((min_val, max_val, mean));
        }
    }
    // Fallback when totalSummaryOffset is 0: scan blocks via BigWig.
    let mut bw = BigWig::open(path).ok()?;
    let contigs = bw.contigs().ok()?;
    let mut min_val = f64::INFINITY;
    let mut max_val = f64::NEG_INFINITY;
    let mut sum = 0.0_f64;
    let mut total_bases = 0_u64;
    for (_, blocks) in contigs {
        for block in blocks {
            for ((start, end), val) in bw.read(&block).ok()? {
                let len = u64::from(end.saturating_sub(start));
                if len == 0 {
                    continue;
                }
                let v = f64::from(val);
                min_val = min_val.min(v);
                max_val = max_val.max(v);
                sum += v * (len as f64);
                total_bases = total_bases.saturating_add(len);
            }
        }
    }
    if total_bases == 0 {
        Some((0.0, 0.0, 0.0))
    } else {
        Some((min_val, max_val, sum / (total_bases as f64)))
    }
}
