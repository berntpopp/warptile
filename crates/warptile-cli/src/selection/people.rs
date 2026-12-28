//! The people of an association test, as `--samples` chooses them and expressions ask about them.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::json;
use warptile_catalog::WarptileEngine;
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};

use super::attribute_names;
use super::groups::{Groups, Members, read_list};
use crate::filter::{Group, Outcomes, SampleFilter, SampleNames as _, nearest};
use crate::run_record;
use crate::sample_columns::Sample;
use crate::store_meta::StoreMeta;

/// The people that a test uses, for the groups `tested`, `tested_cases` and `tested_controls`.
pub struct Tested {
    /// Those with a value of any trait and of all covariates.
    pub everyone: Members,
    /// Controls and cases, if there is one case-control trait.
    pub by_status: Option<[Members; 2]>,
    /// Reads below which the test has no genotype.
    pub min_depth: Option<u32>,
    /// The only technology that the test uses.
    pub technology: Option<ModalitySlot>,
}

/// Result of `--samples`.
pub struct Chosen {
    /// Truth for each person.
    pub truths: Vec<Outcomes>,
    /// People for whom an attribute is missing that leaves the condition unknown, by attribute.
    pub missing: BTreeMap<String, u64>,
}

/// Evaluates a condition on the sample table and `groups`, which are those of `--group`.
///
/// # Errors
/// Returns [`CoreError::Codec`] with the place of a mistake, or if it holds for nobody.
pub fn choose(
    condition: &str,
    groups: &[String],
    engine: &WarptileEngine,
    meta: &StoreMeta,
    subjects: &[GlobalSubjectId],
) -> Result<Chosen, CoreError> {
    let live = engine.live_subjects(None)?;
    let groups = Groups::new(engine, meta, &live, &attribute_names(meta), groups, None)?;
    let filter = match groups.who(condition, &|_| None)? {
        Who::Where(filter) => filter,
        Who::Listed(persons) => {
            let members = union(&persons);
            let truth = |s| Outcomes::of(members.binary_search(s).is_ok());
            return somebody(
                condition,
                Chosen {
                    truths: subjects.iter().map(truth).collect(),
                    missing: BTreeMap::new(),
                },
            );
        }
    };
    let mut out = Chosen {
        truths: Vec::with_capacity(subjects.len()),
        missing: BTreeMap::new(),
    };
    for subject in subjects {
        let truth = groups.truth(&filter, *subject);
        if truth == Outcomes::UNKNOWN {
            let mut missing = BTreeSet::new();
            groups.missing(&filter, *subject, &mut missing);
            for name in missing {
                *out.missing.entry(name.to_owned()).or_default() += 1;
            }
        }
        out.truths.push(truth);
    }
    somebody(condition, out)
}

fn somebody(text: &str, chosen: Chosen) -> Result<Chosen, CoreError> {
    let count = chosen.truths.iter().filter(|truth| truth.is_true()).count();
    if count == 0 {
        return Err(holds_for_nobody(text));
    }
    note_chosen(text, count);
    Ok(chosen)
}

fn holds_for_nobody(text: &str) -> CoreError {
    CoreError::Codec(format!("--samples {text:?} holds for nobody"))
}

fn note_chosen(text: &str, count: usize) {
    run_record::note(
        "samples",
        &run_record::without_directory(text),
        json!(count),
    );
}

/// Entry of a list.
pub enum Entry {
    Sample(GlobalSubjectId),
    Group(Members),
}

impl Entry {
    fn persons(&self) -> &[GlobalSubjectId] {
        match self {
            Self::Sample(subject) => std::slice::from_ref(subject),
            Self::Group(members) => members,
        }
    }
}

/// Whom the text of `--samples` names.
pub enum Who {
    Listed(Vec<Entry>),
    /// Those for whom a condition holds.
    Where(SampleFilter),
}

/// All persons of a list, ascending.
fn union(entries: &[Entry]) -> Members {
    let persons = entries.iter().flat_map(Entry::persons);
    let mut out: Members = persons.copied().collect();
    out.sort_unstable();
    out.dedup();
    out
}

impl Groups<'_> {
    /// Tells a list from an expression: the text is a list if it is `@FILE`, or if each part between
    /// its commas is the name of a sample or of a group. So a sample is found by its name whatever
    /// that looks like. Everything else is an expression.
    ///
    /// `output_name` finds samples by names that only the caller knows.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for unknown and ambiguous names and malformed expressions.
    pub fn who(
        &self,
        text: &str,
        output_name: &dyn Fn(&str) -> Option<GlobalSubjectId>,
    ) -> Result<Who, CoreError> {
        let bad = |problem: String| CoreError::Codec(format!("--samples: {problem}"));
        let sample = |name: &str| match self.sample(name) {
            Ok(subject) => Ok(Some(subject)),
            Err(problem) => match output_name(name) {
                Some(subject) => Ok(Some(subject)),
                None if self.lookup.resolve(name).is_err() => Err(bad(format!(
                    "no active sample named only {name:?}: {problem}"
                ))),
                None => Ok(None),
            },
        };
        if let Some(path) = text.strip_prefix('@') {
            let list =
                read_list(path).map_err(|e| CoreError::Storage(format!("--samples: {e}")))?;
            let names = list.trim_start_matches('\u{feff}').lines().map(str::trim);
            let persons = names.filter(|name| !name.is_empty()).map(|name| {
                let subject = sample(name)?;
                let unknown = || bad(format!("{path} names {name:?}, which is no sample"));
                subject.map(Entry::Sample).ok_or_else(unknown)
            });
            return persons.collect::<Result<_, _>>().map(Who::Listed);
        }
        let mut persons = Vec::new();
        let mut unknown = None;
        for name in text.split(',').map(str::trim) {
            let is_own = Group::fixed(name).is_some() || self.is_given(name);
            let is_stored = self.is_stored(name);
            let found = if is_own { None } else { sample(name)? };
            match found {
                Some(subject) if is_stored => {
                    return Err(bad(format!(
                        "{name:?} is a sample and also a tag or saved group; write id:{} for the \
                         sample or ({name}) for the group",
                        subject.0
                    )));
                }
                Some(subject) => persons.push(Entry::Sample(subject)),
                None if is_own || is_stored => {
                    persons.push(Entry::Group(self.named(name).map_err(bad)?));
                }
                None => unknown = unknown.or(Some(name)),
            }
        }
        match unknown {
            None => Ok(Who::Listed(persons)),
            Some(name) if is_list(text) => Err(bad(self.unknown_name(name))),
            Some(_) => self.filter("--samples", text).map(Who::Where),
        }
    }

    fn unknown_name(&self, name: &str) -> String {
        if self.attributes.iter().any(|own| own == name) {
            return format!("{name} is a column; compare it, such as {name} == VALUE");
        }
        let samples = self.all();
        let known = self.names().iter().chain(&samples).map(String::as_str);
        let fixed = Group::FIXED.iter().map(|(name, _)| *name);
        let help = match nearest(name, known.chain(fixed)) {
            Some(near) => format!("; did you mean {near:?}?"),
            None => String::new(),
        };
        format!("no active sample named {name:?}, and no tag or group{help}")
    }

    /// The persons of all `texts`, ascending. There is at least one.
    ///
    /// # Errors
    /// Same as [`Self::who`], and [`CoreError::Codec`] for an expression that holds for nobody.
    pub fn chosen(&self, texts: &[String]) -> Result<Members, CoreError> {
        let mut all = Vec::new();
        for text in texts {
            let persons = match self.who(text, &|_| None)? {
                Who::Listed(persons) => union(&persons),
                Who::Where(filter) => self.for_whom(&filter),
            };
            if persons.is_empty() {
                return Err(holds_for_nobody(text));
            }
            note_chosen(text, persons.len());
            all.push(Entry::Group(persons));
        }
        Ok(union(&all))
    }

    /// The live samples for whom a condition holds.
    pub fn for_whom(&self, filter: &SampleFilter) -> Members {
        let live = self.live.iter().copied();
        live.filter(|s| self.truth(filter, *s).is_true()).collect()
    }

    /// The samples of an export by the names that they have in its output, see
    /// [`crate::cohort_names`]: those of a list in its order.
    ///
    /// # Errors
    /// Same as [`Self::chosen`], and [`CoreError::Codec`] for a sample that is listed twice.
    pub fn in_order(&self, texts: &[String]) -> Result<Members, CoreError> {
        let output_name = |name: &str| {
            let (before, id) = name.rsplit_once(".S").or_else(|| name.split_once('S'))?;
            let subject = GlobalSubjectId(id.parse().ok()?);
            let own = self.meta.samples.get(subject.0).map(Sample::name);
            let is_live = self.live.binary_search(&subject).is_ok();
            (is_live && own.unwrap_or_default() == before).then_some(subject)
        };
        let mut seen = BTreeSet::new();
        let mut out = Vec::new();
        for text in texts {
            let before = out.len();
            let persons = match self.who(text, &output_name)? {
                Who::Listed(persons) => persons,
                Who::Where(filter) => vec![Entry::Group(self.for_whom(&filter))],
            };
            for entry in persons {
                for subject in entry.persons().iter().copied() {
                    if seen.insert(subject) {
                        out.push(subject);
                    } else if matches!(entry, Entry::Sample(_)) {
                        let name = self.meta.samples.get(subject.0).map_or("", Sample::name);
                        let message = format!("--samples: {name:?} is listed twice");
                        return Err(CoreError::Codec(message));
                    }
                }
            }
            if out.is_empty() {
                return Err(holds_for_nobody(text));
            }
            note_chosen(text, out.len().saturating_sub(before));
        }
        Ok(out)
    }
}

/// Whether a text looks like names with commas between them, so that an error should be about these.
fn is_list(text: &str) -> bool {
    let is_joint = |word: &str| matches!(word, "and" | "or" | "not" | "in");
    !text.contains(['(', ')', '=', '<', '>', '!', '"', '\''])
        && !text.trim().is_empty()
        && !text.split_whitespace().any(is_joint)
}

/// Why people are not tested. Each counts for the first reason only.
#[derive(Default)]
pub struct LeftOut {
    not_in_keep: u64,
    not_in_samples: u64,
    unknown_in_samples: u64,
    without_covariate: u64,
    without_trait: u64,
    tested: u64,
}

impl LeftOut {
    pub fn add(
        &mut self,
        is_kept: bool,
        chosen: Option<Outcomes>,
        has_covariates: bool,
        has_trait: bool,
    ) {
        let counter = match chosen {
            _ if !is_kept => &mut self.not_in_keep,
            Some(Outcomes::UNKNOWN) => &mut self.unknown_in_samples,
            Some(truth) if !truth.is_true() => &mut self.not_in_samples,
            _ if !has_trait => &mut self.without_trait,
            _ if !has_covariates => &mut self.without_covariate,
            _ => &mut self.tested,
        };
        *counter += 1;
    }

    /// For the status of a command.
    pub fn describe(&self, missing: &BTreeMap<String, u64>) -> serde_json::Value {
        json!({
            "tested": self.tested,
            "not_in_keep": self.not_in_keep,
            "not_in_samples": self.not_in_samples,
            "unknown_in_samples": self.unknown_in_samples,
            "missing_attributes": missing,
            "without_trait": self.without_trait,
            "without_covariate": self.without_covariate,
        })
    }
}
