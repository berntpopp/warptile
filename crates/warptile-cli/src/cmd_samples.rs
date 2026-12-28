//! `warptile samples`: tags, saved groups and attributes of samples, such as case status, batch and
//! capture kit.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::Write as _;

use serde_json::{Value, json};
use warptile_catalog::WarptileEngine;
use warptile_core::{CoreError, GlobalSubjectId, SexKaryotype};

use crate::args::StoreAccessArgs;
use crate::args_samples::SamplesArgs;
use crate::cmd_analytics::set;
use crate::filter::{nearest, parse_definition};
use crate::output::OutputFile;
use crate::sample_lookup::SampleLookup;
use crate::sample_values::{Setting, ValueTable, parse_setting};
use crate::saved_groups::{SavedGroup, refuse_broken};
use crate::selection::{Groups, Members, attribute_names};
use crate::shared_state::changing;
use crate::store_meta::StoreMeta;
use crate::store_open::{finish_pending_erasure, open_store_for_read, require_store};
use crate::subject_table::{TableKind, read_text};
use crate::tags::{
    FIXED, Kind, KnownNames, PREFIX, PRESENT, TAGS, column_of, count_tags, refuse_names_of_samples,
    refuse_new_tags, tags_of,
};

/// Values of a column listed in the status.
const LISTED_VALUES: usize = 50;

/// Executes `warptile samples`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed tables and names that cannot be used,
/// [`CoreError::NotFound`] on unknown columns, tags and groups to remove, or read and write errors.
pub async fn run_samples(args: &SamplesArgs) -> Result<Value, CoreError> {
    require_store(&args.access).await?;
    let changes = args.input.is_some()
        || !args.remove.is_empty()
        || !args.samples.is_empty()
        || args.rename_tag.is_some()
        || !args.save_group.is_empty()
        || !args.remove_group.is_empty();
    if changes && !args.dry_run {
        let work = async {
            finish_pending_erasure(&args.access).await?;
            samples(args, true).await
        };
        changing(&args.access, Box::pin(work)).await
    } else {
        samples(args, false).await
    }
}

async fn samples(args: &SamplesArgs, keep_changes: bool) -> Result<Value, CoreError> {
    let (engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_samples_loaded()?;
    let saved = meta.saved_groups().read()?;
    let (usable, chosen) = with_everybody(&engine, &meta, &saved, |groups| {
        Ok((groups.saved(), groups.chosen(&args.samples)?))
    })?;

    let mut change = Change {
        meta: &mut meta,
        groups: saved.clone(),
        changed: Vec::new(),
    };
    change.remove_columns(&args.remove)?;
    if let Some(text) = &args.rename_tag {
        change.rename_tag(text)?;
    }
    let mut updated = 0;
    if let Some(path) = &args.input {
        updated = change.add_table(&read_text(path, TableKind::Samples)?)?;
    }
    change.change_persons(args, &chosen)?;
    change.remove_groups(&args.remove_group)?;
    for text in &args.save_group {
        change.save_group(text, args.force)?;
    }
    let Change {
        groups,
        mut changed,
        ..
    } = change;
    changed.sort_unstable();
    changed.dedup();
    let after = with_everybody(&engine, &meta, &groups, |groups| Ok(groups.saved()))?;
    for (name, problem) in &after {
        let is_new = !saved
            .iter()
            .any(|old| old.name == *name && groups.contains(old));
        if let Some(problem) = problem.as_ref().filter(|_| is_new) {
            return Err(CoreError::Codec(format!("--save-group {name}: {problem}")));
        }
    }
    if !args.force {
        refuse_broken(&usable, &after)?;
    }
    if keep_changes {
        // A group is of no use without what it names, but not the other way round.
        meta.samples.save()?;
        if groups != saved {
            meta.saved_groups().write(groups.clone())?;
        }
    }
    if let Some(path) = &args.out {
        let mut file = OutputFile::create(path)?;
        file.write_all(table(&meta).as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", path.display())))?;
        file.commit()?;
    }
    let groups = with_everybody(&engine, &meta, &groups, |evaluated| {
        let described = groups.iter().map(|group| {
            let mut out = json!({ "where": group.condition });
            let (key, value) = match evaluated.named(&group.name) {
                Ok(members) => ("samples", json!(members.len())),
                Err(problem) => ("error", json!(problem)),
            };
            set(&mut out, key, value);
            (group.name.clone(), out)
        });
        Ok(described.collect::<serde_json::Map<_, _>>())
    })?;
    let mut status = json!({
        "samples": meta.samples.len(),
        "updated_samples": updated,
        "changed_samples": changed.len(),
        "columns": columns(&meta),
        "tags": count_tags(&meta.samples),
        "groups": groups,
    });
    if !args.samples.is_empty() {
        set(&mut status, "chosen_samples", json!(chosen.len()));
    }
    if args.dry_run {
        set(&mut status, "dry_run", json!(true));
    }
    Ok(status)
}
/// Passes `work` the groups of a store that has the groups `saved`, among all persons of the sample
/// table.
fn with_everybody<T>(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    saved: &[SavedGroup],
    work: impl FnOnce(&Groups<'_>) -> Result<T, CoreError>,
) -> Result<T, CoreError> {
    let everybody: Members = meta.samples.keys().map(GlobalSubjectId).collect();
    let attributes = attribute_names(meta);
    work(&Groups::with_saved(
        engine,
        meta,
        &everybody,
        &attributes,
        saved,
    )?)
}

/// Checks the name of a new column.
///
/// # Errors
/// Returns [`CoreError::Codec`] for a name that a column cannot have, and read errors.
pub fn check_column(meta: &StoreMeta, name: &str) -> Result<(), CoreError> {
    let saved = meta.saved_groups().read()?;
    KnownNames::of(meta, &saved).add(Kind::Attribute, name)
}

/// Stores the values of one column for some samples.
///
/// # Errors
/// Returns those of [`check_column`], [`CoreError::Codec`] if a saved group could not be evaluated any
/// more, and read and write errors.
pub async fn save_column(
    access: &StoreAccessArgs,
    name: &str,
    values: &[(GlobalSubjectId, String)],
) -> Result<(), CoreError> {
    let work = async {
        finish_pending_erasure(access).await?;
        let (engine, mut meta, _keyring) = open_store_for_read(access).await?;
        meta.ensure_samples_loaded()?;
        check_column(&meta, name)?;
        let saved = meta.saved_groups().read()?;
        let usable = with_everybody(&engine, &meta, &saved, |groups| Ok(groups.saved()))?;
        for (subject, value) in values {
            meta.samples.set_attribute(subject.0, name, Some(value))?;
        }
        let after = with_everybody(&engine, &meta, &saved, |groups| Ok(groups.saved()))?;
        refuse_broken(&usable, &after)?;
        meta.samples.save()
    };
    changing(access, Box::pin(work)).await
}

/// The sample table and the saved groups while a command changes them.
struct Change<'a> {
    meta: &'a mut StoreMeta,
    groups: Vec<SavedGroup>,
    /// Persons with another value than before, in any order and repeated.
    changed: Vec<u64>,
}

impl Change<'_> {
    fn known(&self) -> KnownNames {
        KnownNames::of(self.meta, &self.groups)
    }

    /// Sets or removes a value.
    fn set(
        &mut self,
        subject: GlobalSubjectId,
        name: &str,
        value: Option<&str>,
    ) -> Result<(), CoreError> {
        let samples = &mut self.meta.samples;
        if samples.get(subject.0).and_then(|s| s.attribute(name)) != value {
            samples.set_attribute(subject.0, name, value)?;
            self.changed.push(subject.0);
        }
        Ok(())
    }

    /// Notes that everyone with a value of this column changes.
    fn touch(&mut self, column: &str) {
        let with = self.meta.samples.iter();
        let with = with.filter(|(_, sample)| sample.attribute(column).is_some());
        self.changed.extend(with.map(|(subject, _)| subject));
    }

    fn remove_columns(&mut self, names: &[String]) -> Result<(), CoreError> {
        for name in names {
            if !self.meta.samples.attribute_names().contains(name.as_str()) {
                let is_tag = self.meta.samples.tag_names().contains(name.as_str());
                let help = if is_tag {
                    "; it is a tag, see --remove-tag"
                } else {
                    ""
                };
                return Err(CoreError::NotFound(format!(
                    "column {name:?} in the sample table{help}"
                )));
            }
            self.touch(name);
            self.meta.samples.remove_attribute(name);
        }
        Ok(())
    }

    fn rename_tag(&mut self, text: &str) -> Result<(), CoreError> {
        let names = text.split_once('=');
        let (old, new) = names
            .map(|(old, new)| (old.trim(), new.trim()))
            .ok_or_else(|| CoreError::Codec(format!("--rename-tag {text:?}: expected OLD=NEW")))?;
        self.require_tag(old)?;
        if self.meta.samples.tag_names().contains(new) {
            return Err(CoreError::Codec(format!(
                "--rename-tag: there is a tag {new} already; to unite them, use --add-tag {new} \
                 --samples {old} and then --remove-tag {old} --samples everyone"
            )));
        }
        self.known().add(Kind::Tag, new)?;
        refuse_names_of_samples(&self.meta.samples, [new])?;
        let (old, new) = (column_of(old), column_of(new));
        self.touch(&old);
        self.meta.samples.rename_attribute(&old, &new);
        Ok(())
    }

    fn require_tag(&self, tag: &str) -> Result<(), CoreError> {
        let tags = self.meta.samples.tag_names();
        if tags.contains(tag) {
            return Ok(());
        }
        let near = nearest(tag, tags);
        let help = near.map_or_else(String::new, |near| format!("; did you mean {near:?}?"));
        Err(CoreError::NotFound(format!("tag {tag:?}{help}")))
    }

    /// Stores the values of a table and returns the number of its samples.
    fn add_table(&mut self, text: &str) -> Result<usize, CoreError> {
        let mut known = self.known();
        let subjects: Members = self.meta.samples.keys().map(GlobalSubjectId).collect();
        let lookup = SampleLookup::new(self.meta, &subjects);
        let table = ValueTable::read(text, &subjects, &lookup, &mut known)?;
        refuse_new_tags(&self.meta.samples, &known)?;
        table.for_each(|i, name, value| match subjects.get(i) {
            Some(subject) => self.set(*subject, name, value),
            None => Ok(()),
        })?;
        Ok(table.len())
    }

    /// Does what the options say about the persons of `--samples`.
    fn change_persons(&mut self, args: &SamplesArgs, chosen: &Members) -> Result<(), CoreError> {
        let mut known = self.known();
        let mut settings: Vec<Setting> = Vec::new();
        for tag in args.add_tag.iter().map(|tag| tag.trim()) {
            known.add(Kind::Tag, tag)?;
            settings.push((column_of(tag), Some(PRESENT.to_owned())));
        }
        refuse_new_tags(&self.meta.samples, &known)?;
        for tag in args.remove_tag.iter().map(|tag| tag.trim()) {
            self.require_tag(tag)?;
            settings.push((column_of(tag), None));
        }
        for text in &args.set {
            settings.push(parse_setting(text, &mut known)?);
        }
        for (i, (name, value)) in settings.iter().enumerate() {
            if settings.iter().take(i).any(|(other, _)| other == name) {
                let name = name.strip_prefix(PREFIX).unwrap_or(name);
                let message = format!("the options change {name} twice");
                return Err(CoreError::Codec(message));
            }
            for subject in chosen {
                self.set(*subject, name, value.as_deref())?;
            }
        }
        Ok(())
    }

    fn remove_groups(&mut self, names: &[String]) -> Result<(), CoreError> {
        for name in names {
            let before = self.groups.len();
            self.groups.retain(|group| group.name != *name);
            if self.groups.len() == before {
                return Err(CoreError::NotFound(format!("saved group {name:?}")));
            }
        }
        Ok(())
    }

    fn save_group(&mut self, text: &str, force: bool) -> Result<(), CoreError> {
        let (name, condition) = parse_definition(text)?;
        self.known().add(Kind::SavedGroup, &name)?;
        refuse_names_of_samples(&self.meta.samples, [name.as_str()])?;
        let group = SavedGroup { name, condition };
        let known = self
            .groups
            .iter_mut()
            .find(|known| known.name == group.name);
        match known {
            Some(known) if *known != group && !force => Err(CoreError::Codec(format!(
                "the group {} is saved already, as {:?}; give --force to replace it",
                known.name, known.condition
            ))),
            Some(known) => {
                *known = group;
                Ok(())
            }
            None => {
                self.groups.push(group);
                Ok(())
            }
        }
    }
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
    let tags = meta.samples.tag_names();
    for name in names
        .iter()
        .copied()
        .chain((!tags.is_empty()).then_some(TAGS))
    {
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
        if !tags.is_empty() {
            let own = tags_of(sample, &tags);
            text.push('\t');
            text.push_str(&if own.is_empty() {
                "NA".to_owned()
            } else {
                own.join(",")
            });
        }
        text.push('\n');
    }
    text
}
