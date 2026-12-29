//! Where an annotation layer came from, and how to import it again.
//!
//! A layer has to be imported again after alleles were added to the store, or if an older version of
//! Warptile wrote it with less than this one uses. What this takes is in the header of the layer:
//! `origin` has the files with their digests and the transcript filter, and the columns have the names
//! of the fields.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf, absolute};

use serde::Deserialize;
use serde_json::{Value, json};
use tracing::warn;
use warptile_core::CoreError;

use crate::annotation_layer::LayerHeader;
use crate::annotation_rules::NumberRule;

/// What an import reads.
#[derive(Debug, Clone, Default)]
pub struct ImportPlan {
    pub inputs: Vec<PathBuf>,
    pub fields: Vec<String>,
    /// Which number counts, per numeric field.
    pub rules: Vec<NumberRule>,
    pub text_fields: Vec<String>,
    pub transcripts_with: Option<String>,
    /// SHA-256 that the inputs must have; empty if any will do.
    pub digests: Vec<String>,
}

/// An imported file.
#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
struct SourceFile {
    /// Name without directory.
    #[serde(default)]
    file: Option<String>,
    sha256: String,
    /// Absolute path; older versions did not record it.
    #[serde(default)]
    path: Option<PathBuf>,
}

impl SourceFile {
    fn name(&self) -> &str {
        self.file.as_deref().unwrap_or("a file without a name")
    }
}

/// Entry of an imported file in `origin`.
pub fn file_entry(path: &Path, sha256: &str, format: &str) -> Value {
    json!({
        "file": path.file_name().map(|n| n.to_string_lossy()),
        "path": absolute(path).ok().map(|p| p.to_string_lossy().into_owned()),
        "sha256": sha256,
        "format": format,
    })
}

fn files(header: &LayerHeader) -> Vec<SourceFile> {
    let files = header.origin.get("files").cloned();
    files
        .and_then(|files| serde_json::from_value(files).ok())
        .unwrap_or_default()
}

/// Number of alleles that the store has got since the import, if that is known.
pub fn added_since(header: &LayerHeader, alleles_in_store: u64) -> Option<u64> {
    let then = header.origin.get("alleles_in_store")?.as_u64()?;
    Some(alleles_in_store.saturating_sub(then))
}

/// Text as one word of a POSIX shell.
fn quoted(text: &str) -> String {
    let is_plain = |c: char| c.is_ascii_alphanumeric() || "/._-+=:,@%".contains(c);
    if !text.is_empty() && text.chars().all(is_plain) {
        text.to_owned()
    } else {
        format!("'{}'", text.replace('\'', r"'\''"))
    }
}

/// The options that name the store with the annotations in `dir`.
fn store_options(dir: &Path) -> String {
    // `<state>/warptile_meta/annotations`, where a local store is its own state directory.
    let state = dir.parent().and_then(Path::parent).unwrap_or(dir);
    let state_text = quoted(&state.to_string_lossy());
    if state.join("catalog").is_dir() {
        format!("--store {state_text}")
    } else {
        format!("--store STORE --local-state-dir {state_text}")
    }
}

/// The command that annotates the store again if a program did so, and not files.
fn program_command(dir: &Path, name: &str, header: &LayerHeader) -> Option<String> {
    let vep = header.origin.get("vep")?;
    // Neither is kept in a shared store.
    let program = vep.get("program").and_then(Value::as_str);
    let arguments = vep.get("arguments").and_then(Value::as_array);
    let arguments: Option<Vec<String>> =
        arguments.map(|all| all.iter().filter_map(Value::as_str).map(quoted).collect());
    let has_merged = header.origin.get("merged").is_some();
    let full = if has_merged { " --full-refresh" } else { "" };
    Some(format!(
        "warptile annotate {} --name {}{} --vep {}{full} -- {}",
        store_options(dir),
        quoted(name),
        field_options(header, has_merged),
        program.map_or_else(|| "PROGRAM".to_owned(), quoted),
        arguments.map_or_else(|| "OPTIONS".to_owned(), |all| all.join(" ")),
    ))
}

/// The command that imports the layer `name` below `dir` again. A file that is not where it was has to
/// be named; then the command has the directory `DIR` in the place of its own.
pub fn refresh_command(dir: &Path, name: &str, header: &LayerHeader) -> String {
    if let Some(command) = program_command(dir, name, header) {
        return command;
    }
    let store = store_options(dir);
    let files = files(header);
    if header.origin.get("merged").is_some() {
        let mut out = format!("warptile annotate {store} --name {} --input", quoted(name));
        for file in &files {
            let path = file.path.as_ref().filter(|p| p.exists());
            let path = path.map(|p| p.to_string_lossy().into_owned());
            let path = path.unwrap_or_else(|| format!("DIR/{}", file.name()));
            out.push(' ');
            out.push_str(&quoted(&path));
        }
        out.push_str(&field_options(header, true));
        return out;
    }
    let mut out = format!(
        "warptile annotate {store} --name {} --refresh",
        quoted(name)
    );
    let found = |f: &SourceFile| f.path.as_ref().is_some_and(|p| p.exists());
    if !files.iter().all(found) || files.is_empty() {
        out.push_str(" --input");
        for file in &files {
            let path = file.path.as_ref().filter(|p| p.exists());
            let path = path.map(|p| p.to_string_lossy().into_owned());
            let path = path.unwrap_or_else(|| format!("DIR/{}", file.name()));
            out.push(' ');
            out.push_str(&quoted(&path));
        }
    }
    out
}

/// The rules of the variant-level numeric fields; those of their names if the layer is older than rules.
fn rules(header: &LayerHeader) -> Vec<NumberRule> {
    let fields = header.variant_fields().iter().enumerate();
    let rule = |(i, name): (usize, &String)| {
        if header.ignores_rules {
            NumberRule::of_name(name)
        } else {
            header.rule(i)
        }
    };
    fields.map(rule).collect()
}

/// What is wrong with a layer of an older version, and the command that renews it.
pub fn outdated(dir: &Path, name: &str, header: &LayerHeader) -> Option<String> {
    let mut problems = Vec::new();
    if header.has_united_numbers {
        problems.push(
            "its numbers are the largest over all genes of an allele, not those of each gene"
                .to_owned(),
        );
    }
    if header.ignores_rules {
        let largest = |name: &&String| NumberRule::of_name(name) != NumberRule::Largest;
        let fields: Vec<&str> = header
            .variant_fields()
            .iter()
            .filter(largest)
            .map(String::as_str)
            .collect();
        problems.push(format!(
            "where transcripts disagree it has the largest {}, though low values count",
            fields.join(", ")
        ));
    }
    (!problems.is_empty()).then(|| {
        let merge_note = if header.origin.get("merged").is_some() {
            format!(
                ", then re-apply `warptile annotate --name {} --merge ...`",
                quoted(name)
            )
        } else {
            String::new()
        };
        format!(
            "annotation {name:?} was imported by an older version: {}. Import it again with `{}`{merge_note}",
            problems.join("; "),
            refresh_command(dir, name, header)
        )
    })
}

/// Logs [`outdated`].
pub fn warn_if_outdated(dir: &Path, name: &str, header: &LayerHeader) {
    if let Some(text) = outdated(dir, name, header) {
        warn!("{text}");
    }
}

/// What to read to import the layer again: the recorded files, or `given` instead, which must be the
/// same.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if a file is missing, and [`CoreError::Codec`] if it is another one.
pub fn plan_refresh(
    dir: &Path,
    name: &str,
    header: &LayerHeader,
    given: &[PathBuf],
    digest_of: impl Fn(&Path) -> Result<String, CoreError>,
) -> Result<ImportPlan, CoreError> {
    // A store must not decide which program runs.
    if let Some(command) = program_command(dir, name, header) {
        return Err(CoreError::Codec(format!(
            "annotation {name:?} was made by a program and not from files. Run it again with `{command}`"
        )));
    }
    if header.origin.get("merged").is_some() {
        return Err(CoreError::Codec(format!(
            "annotation {name:?} contains variant columns attached via `annotate --merge`; \
             re-import the base annotation with `--input` and re-apply `--merge` instead of `--refresh`"
        )));
    }
    let files = files(header);
    if files.is_empty() {
        return Err(CoreError::Codec(format!(
            "annotation {name:?} does not say which file it was imported from; import it with \
             `--name {name} --input FILE` and the options of that time"
        )));
    }
    let given: Vec<(&PathBuf, String)> = given
        .iter()
        .map(|path| Ok((path, digest_of(path)?)))
        .collect::<Result<_, CoreError>>()?;
    let mut inputs = Vec::new();
    for file in &files {
        let same = given.iter().find(|(_, digest)| *digest == file.sha256);
        inputs.push(match (same, &file.path) {
            (Some((path, _)), _) => (*path).clone(),
            (None, Some(path)) if path.exists() => {
                if digest_of(path)? != file.sha256 {
                    return Err(changed(path, name, header));
                }
                path.clone()
            }
            (None, path) => {
                let place = path.as_ref().map_or_else(
                    || "an older version did not record where it is".to_owned(),
                    |path| format!("it is no longer at {}", path.display()),
                );
                return Err(match given.first() {
                    Some((other, _)) => changed(other, name, header),
                    None => CoreError::NotFound(format!(
                        "annotation {name:?} was imported from {} (SHA-256 {}), and {place}. Name \
                         it: `{}`",
                        file.name(),
                        file.sha256,
                        refresh_command(dir, name, header)
                    )),
                });
            }
        });
    }
    if let Some((other, _)) = given.iter().find(|(path, _)| !inputs.contains(path)) {
        return Err(changed(other, name, header));
    }
    let text = |key: &str| header.origin.get(key)?.as_str().map(str::to_owned);
    Ok(ImportPlan {
        inputs,
        fields: header.variant_fields().to_vec(),
        rules: rules(header),
        text_fields: header
            .variant_text_fields()
            .iter()
            .map(|f| f.name.clone())
            .collect(),
        transcripts_with: text("transcripts_with"),
        digests: files.into_iter().map(|file| file.sha256).collect(),
    })
}

/// Collects numeric and text field names newly introduced by `annotate --merge` (preserving
/// pre-existing base fields that a merge only partially patched).
fn merged_field_sets(header: &LayerHeader) -> (BTreeSet<&str>, BTreeSet<&str>) {
    let mut nums = BTreeSet::new();
    let mut txts = BTreeSet::new();
    if let Some(entries) = header.origin.get("merged").and_then(Value::as_array) {
        for entry in entries {
            let num_arr = entry
                .get("added_fields")
                .or_else(|| entry.get("fields"))
                .and_then(Value::as_array);
            if let Some(arr) = num_arr {
                nums.extend(arr.iter().filter_map(Value::as_str));
            }
            let txt_arr = entry
                .get("added_text_fields")
                .or_else(|| entry.get("text_fields"))
                .and_then(Value::as_array);
            if let Some(arr) = txt_arr {
                txts.extend(arr.iter().filter_map(Value::as_str));
            }
        }
    }
    (nums, txts)
}

/// The options for the variant-level fields of a layer, each after a space.
fn field_options(header: &LayerHeader, exclude_merged: bool) -> String {
    let (merged_nums, merged_txts) = if exclude_merged {
        merged_field_sets(header)
    } else {
        (BTreeSet::new(), BTreeSet::new())
    };
    let mut options = String::new();
    let texts: Vec<&str> = header
        .variant_text_fields()
        .iter()
        .map(|f| f.name.as_str())
        .filter(|name| !merged_txts.contains(name))
        .collect();
    let rules = rules(header).into_iter();
    let numbers = header
        .variant_fields()
        .iter()
        .zip(rules)
        .filter(|(name, _)| !merged_nums.contains(name.as_str()))
        .map(|(name, rule)| {
            if NumberRule::split(name) == (name.as_str(), rule) {
                name.clone()
            } else {
                format!("{name}:{}", rule.name())
            }
        });
    let numbers: Vec<String> = numbers.collect();
    let numbers = numbers.iter().map(String::as_str).collect();
    let transcripts = header.origin.get("transcripts_with");
    let transcripts: Vec<&str> = transcripts.and_then(Value::as_str).into_iter().collect();
    for (option, values) in [
        ("--fields", numbers),
        ("--text-fields", texts),
        ("--transcripts-with", transcripts),
    ] {
        if !values.is_empty() {
            options.push(' ');
            options.push_str(option);
            options.push(' ');
            options.push_str(&quoted(&values.join(",")));
        }
    }
    options
}

/// The error for a file that was not imported, with the options that import it instead.
fn changed(path: &Path, name: &str, header: &LayerHeader) -> CoreError {
    let files = files(header).into_iter();
    let files: Vec<String> = files
        .map(|f| format!("{} (SHA-256 {})", f.name(), f.sha256))
        .collect();
    let options = format!(
        "--name {} --input {}{}",
        quoted(name),
        quoted(&path.to_string_lossy()),
        field_options(header, header.origin.get("merged").is_some())
    );
    CoreError::Codec(format!(
        "{} is not what annotation {name:?} was imported from: {}. To import it all the same, leave \
         out --refresh: `annotate {options}`",
        path.display(),
        files.join(", ")
    ))
}

#[cfg(test)]
#[path = "annotation_source_tests.rs"]
mod tests;
