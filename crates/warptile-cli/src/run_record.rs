//! `--run-record`: what a command did, as a Process Run Crate (`RO-Crate` 1.1, profile 0.5).
//!
//! It names the version, all options including defaults, and the input and output files with size and
//! SHA-256. Directories, the location of the store and key files are not recorded, because records
//! are made to be shared.

use std::any::TypeId;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, MutexGuard, PoisonError};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

use clap::ArgMatches;
use serde_json::{Map, Value, json};
use warptile_core::CoreError;

use crate::args_catalog::NamedFile;
use crate::cmd_annotate::sha256_of;
use crate::output::{OutputFile, is_stdout};

const PROFILE: &str = "https://w3id.org/ro/wfrun/process/0.5";
const HOMEPAGE: &str = "https://github.com/berntpopp/warptile";
/// Options that say where something is and not what is done.
const LOCATIONS: [&str; 5] = [
    "store",
    "local_state_dir",
    "keyring",
    "verbose",
    "run_record",
];
/// Options that name what is written.
const OUTPUTS: [&str; 14] = [
    "out",
    "output",
    "unrelated",
    "pairs",
    "genes",
    "counts",
    "totals",
    "loadings",
    "save_loco",
    "site_out",
    "trio_out",
    "export_matrix",
    "export_summary",
    "backup_manifest",
];
/// Parts of a status that hold paths.
const PATH_KEYS: [&str; 17] = [
    "out",
    "output",
    "output_prefix",
    "index",
    "store",
    "local_state_dir",
    "backup_manifest",
    "input",
    "path",
    "refresh_with",
    "loadings",
    "sumstats",
    "covariance",
    "site_out",
    "trio_out",
    "export_matrix",
    "save_loco",
];
/// Files of a `pgen` export, which is given as a prefix.
const PGEN: [&str; 3] = ["pgen", "pvar", "psam"];
/// Files of `gene-test --export-summary`, which is given as a prefix.
const SUMMARY_EXPORT: [&str; 2] = ["sumstats.tsv", "cov.tsv"];

/// Groups and `--samples` that the command used, if a record is wanted. A process runs one command.
static USED: Mutex<Option<BTreeMap<&'static str, Map<String, Value>>>> = Mutex::new(None);

/// Whether the command writes a record.
pub fn is_wanted() -> bool {
    persons_used().is_some()
}

fn persons_used() -> MutexGuard<'static, Option<BTreeMap<&'static str, Map<String, Value>>>> {
    USED.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Notes for the record who the persons of `name` are, which is a part of `section`.
pub fn note(section: &'static str, name: &str, what: Value) {
    if let Some(used) = persons_used().as_mut() {
        used.entry(section)
            .or_default()
            .insert(name.to_owned(), what);
    }
}

/// `@FILE` without the directory, or the text itself.
pub fn without_directory(text: &str) -> String {
    let file = text.strip_prefix('@').map(|path| name_of(Path::new(path)));
    file.map_or_else(|| text.to_owned(), |name| format!("@{name}"))
}

/// A run whose record is written at its end.
pub struct RunRecord {
    path: PathBuf,
    command: String,
    started: SystemTime,
    options: Vec<(String, String)>,
    inputs: Vec<Value>,
    outputs: Vec<(String, PathBuf)>,
}

/// Name of a file without its directory.
pub fn name_of(path: &Path) -> String {
    let name = path.file_name().unwrap_or(path.as_os_str());
    name.to_string_lossy().into_owned()
}

/// Describes a file; `None` for what is not a file.
fn describe(path: &Path) -> Result<Option<Value>, CoreError> {
    let Ok(meta) = fs::metadata(path) else {
        return Ok(None);
    };
    let name = name_of(path);
    if meta.is_dir() {
        return Ok(Some(
            json!({ "@id": format!("{name}/"), "@type": "Dataset", "name": name }),
        ));
    }
    if !meta.is_file() {
        return Ok(None);
    }
    Ok(Some(json!({
        "@id": name,
        "@type": "File",
        "name": name,
        "contentSize": meta.len().to_string(),
        "sha256": sha256_of(path)?,
    })))
}

impl RunRecord {
    /// Notes the options and input files of a command. `definition` is that of the whole program.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if an input file cannot be read.
    pub fn start(
        path: PathBuf,
        definition: &clap::Command,
        matches: &ArgMatches,
    ) -> Result<Self, CoreError> {
        let mut out = Self {
            path,
            command: String::new(),
            started: SystemTime::now(),
            options: Vec::new(),
            inputs: Vec::new(),
            outputs: Vec::new(),
        };
        *persons_used() = Some(BTreeMap::new());
        let Some((name, matches)) = matches.subcommand() else {
            return Ok(out);
        };
        name.clone_into(&mut out.command);
        let arguments = definition.find_subcommand(name).into_iter();
        for argument in arguments.flat_map(clap::Command::get_arguments) {
            let id = argument.get_id().as_str();
            // An option that the program shares between commands is not always defined here.
            let Ok(Some(values)) = matches.try_get_raw(id) else {
                continue;
            };
            if LOCATIONS.contains(&id) {
                continue;
            }
            let kind = argument.get_value_parser().type_id();
            let is_path = kind == TypeId::of::<PathBuf>();
            let mut shown = Vec::new();
            for value in values {
                if !is_path {
                    let mut text = value.to_string_lossy().into_owned();
                    if kind == TypeId::of::<NamedFile>()
                        && let Ok(file) = NamedFile::parse(&text)
                    {
                        text = format!("{}={}", file.name, name_of(&file.path));
                        out.inputs.extend(describe(&file.path)?);
                    }
                    if id == "samples" {
                        if let Some(file) = text.strip_prefix('@') {
                            out.inputs.extend(describe(Path::new(file))?);
                        }
                        text = without_directory(&text);
                    } else if id == "genes" {
                        let mut redacted = Vec::new();
                        for part in text.split(',') {
                            let trimmed = part.trim();
                            if let Some(file) = trimmed.strip_prefix('@') {
                                let p = Path::new(file);
                                out.inputs.extend(describe(p)?);
                                redacted.push(format!("@{}", name_of(p)));
                            } else {
                                redacted.push(part.to_owned());
                            }
                        }
                        text = redacted.join(",");
                    } else if id == "gene_priors" {
                        let p = Path::new(text.trim());
                        if p.is_file() {
                            out.inputs.extend(describe(p)?);
                            text = name_of(p);
                        }
                    }
                    shown.push(text);
                    continue;
                }
                let path = PathBuf::from(value);
                shown.push(name_of(&path));
                if OUTPUTS.contains(&id) {
                    out.outputs.push((id.to_owned(), path));
                } else {
                    out.inputs.extend(describe(&path)?);
                }
            }
            let option = argument.get_long().unwrap_or(id);
            out.options.push((format!("--{option}"), shown.join(",")));
        }
        Ok(out)
    }

    /// The output files. A prefix stands for multi-file outputs (PLINK 2 or `--export-summary`).
    fn describe_outputs(&self) -> Result<Vec<Value>, CoreError> {
        let mut outputs = Vec::new();
        for (option_id, path) in self.outputs.iter().filter(|(_, p)| !is_stdout(p)) {
            let found = describe(path)?;
            if found.is_none() {
                let extensions: &[&str] = if option_id == "export_summary" {
                    &SUMMARY_EXPORT
                } else {
                    &PGEN
                };
                for extension in extensions {
                    let mut file = path.clone().into_os_string();
                    file.push(format!(".{extension}"));
                    outputs.extend(describe(Path::new(&file))?);
                }
            }
            outputs.extend(found);
        }
        Ok(outputs)
    }

    /// Writes the record of a run that succeeded with `status`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if an output file cannot be read or the record not written.
    pub fn finish(self, status: &Value) -> Result<(), CoreError> {
        let outputs = self.describe_outputs()?;
        let mut used = BTreeSet::new();
        let mut files = Vec::new();
        let mut add = |list: Vec<Value>| {
            let mut links = Vec::new();
            for mut file in list {
                make_unique(&mut file, &mut used);
                links.push(json!({ "@id": file.get("@id") }));
                files.push(file);
            }
            links
        };
        let (mut objects, mut results) = (add(self.inputs), add(outputs));
        let parts: Vec<Value> = objects.iter().chain(&results).cloned().collect();
        for (option, value) in &self.options {
            let id = format!("#{}", option.trim_start_matches('-'));
            objects.push(json!({ "@id": id }));
            files.push(json!({
                "@id": id, "@type": "PropertyValue", "name": option, "value": value,
            }));
        }
        results.push(json!({ "@id": "#status" }));
        files.push(json!({
            "@id": "#status", "@type": "PropertyValue", "name": "status",
            "value": without_paths(status).to_string(),
        }));
        if let Some(used) = persons_used().as_ref().filter(|used| !used.is_empty()) {
            results.push(json!({ "@id": "#persons" }));
            files.push(json!({
                "@id": "#persons", "@type": "PropertyValue", "name": "persons",
                "value": json!(used).to_string(),
            }));
        }
        let version = env!("CARGO_PKG_VERSION");
        let ended = SystemTime::now();
        let mut graph = vec![
            json!({
                "@id": "ro-crate-metadata.json",
                "@type": "CreativeWork",
                "conformsTo": { "@id": "https://w3id.org/ro/crate/1.1" },
                "about": { "@id": "./" },
            }),
            json!({
                "@id": "./",
                "@type": "Dataset",
                "name": format!("Run of warptile {}", self.command),
                "description": format!(
                    "Options, input and output files of a run of `warptile {}`", self.command
                ),
                "datePublished": timestamp(ended),
                "license": "No license has been stated for these files.",
                "conformsTo": { "@id": PROFILE },
                "hasPart": parts,
                "mentions": { "@id": "#run" },
            }),
            json!({
                "@id": PROFILE, "@type": "CreativeWork", "name": "Process Run Crate",
                "version": "0.5",
            }),
            json!({
                "@id": HOMEPAGE,
                "@type": "SoftwareApplication",
                "name": "Warptile",
                "url": HOMEPAGE,
                "softwareVersion": version,
            }),
            json!({
                "@id": "#run",
                "@type": "CreateAction",
                "name": format!("warptile {}", self.command),
                "description": format!("Run of `warptile {}` {version}", self.command),
                "instrument": { "@id": HOMEPAGE },
                "startTime": timestamp(self.started),
                "endTime": timestamp(ended),
                "actionStatus": "http://schema.org/CompletedActionStatus",
                "object": objects,
                "result": results,
            }),
        ];
        graph.append(&mut files);
        let context = json!([
            "https://w3id.org/ro/crate/1.1/context",
            "https://w3id.org/ro/terms/workflow-run/context",
        ]);
        let record = json!({ "@context": context, "@graph": graph });
        let write = || {
            let mut file = OutputFile::create(&self.path)?;
            writeln!(file, "{record:#}")
                .map_err(|e| CoreError::Storage(format!("write {}: {e}", self.path.display())))?;
            file.commit()
        };
        write()
    }
}

/// Files of the same name from different directories get a number.
fn make_unique(file: &mut Value, used: &mut BTreeSet<String>) {
    let Some(id) = file.get_mut("@id") else {
        return;
    };
    let name = id.as_str().unwrap_or_default().to_owned();
    let mut unique = name.clone();
    let mut number = 1_u32;
    while !used.insert(unique.clone()) {
        number = number.saturating_add(1);
        unique = format!("{number}/{name}");
    }
    *id = json!(unique);
}

fn without_paths(status: &Value) -> Value {
    let map = match status {
        Value::Object(map) => map,
        Value::Array(list) => return list.iter().map(without_paths).collect(),
        _ => return status.clone(),
    };
    let kept = map.iter().filter(|(k, _)| !PATH_KEYS.contains(&k.as_str()));
    let kept: Map<String, Value> = kept.map(|(k, v)| (k.clone(), without_paths(v))).collect();
    kept.into()
}

/// Time in the form `2026-01-31T23:59:59+00:00`.
pub fn timestamp(time: SystemTime) -> String {
    let since = time.duration_since(UNIX_EPOCH).unwrap_or(Duration::ZERO);
    let seconds = since.as_secs();
    let (days, rest) = (seconds / 86_400, seconds % 86_400);
    // Days are counted from 1 March of the year 0, so that a leap day is the last of its year.
    // Hinnant, <https://howardhinnant.github.io/date_algorithms.html>
    let days = days.saturating_add(719_468);
    let (era, day) = (days / 146_097, days % 146_097);
    let year = (day - day / 1_460 + day / 36_524 - day / 146_096) / 365;
    let day = day - (365 * year + year / 4 - year / 100);
    let month = (5 * day + 2) / 153;
    let day = day - (153 * month + 2) / 5 + 1;
    let month = if month < 10 { month + 3 } else { month - 9 };
    let year = year + era * 400 + u64::from(month <= 2);
    let (hour, minute, second) = (rest / 3_600, rest / 60 % 60, rest % 60);
    format!("{year:04}-{month:02}-{day:02}T{hour:02}:{minute:02}:{second:02}+00:00")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn timestamps_equal_known_dates() {
        for (seconds, expected) in [
            (0, "1970-01-01T00:00:00+00:00"),
            (951_782_399, "2000-02-28T23:59:59+00:00"),
            (951_782_400, "2000-02-29T00:00:00+00:00"),
            (1_735_689_599, "2024-12-31T23:59:59+00:00"),
            (4_107_542_400, "2100-03-01T00:00:00+00:00"),
        ] {
            let time = UNIX_EPOCH + Duration::from_secs(seconds);
            assert_eq!(timestamp(time), expected);
        }
    }

    #[test]
    fn paths_are_left_out() {
        let status = json!({
            "out": "/home/x/a",
            "index": "/home/x/a.vcf.gz.tbi",
            "local_state_dir": "/home/x/state",
            "backup_manifest": "/home/x/backup.json",
            "loadings": "/home/x/loadings.tsv",
            "output_prefix": "/home/x/out",
            "site_out": "/home/x/sites.tsv",
            "trio_out": "/home/x/trios.tsv",
            "export_summary": {
                "sumstats": "/home/x/c.sumstats.tsv",
                "covariance": "/home/x/c.cov.tsv",
                "blocks": 3
            },
            "n": 1,
            "a": { "store": "/y", "b": 2 }
        });
        assert_eq!(
            without_paths(&status),
            json!({ "export_summary": { "blocks": 3 }, "n": 1, "a": { "b": 2 } })
        );
        let status = json!([{ "file": "a", "path": "/home/x/a" }]);
        assert_eq!(without_paths(&status), json!([{ "file": "a" }]));
    }
}
