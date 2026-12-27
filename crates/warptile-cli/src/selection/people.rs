//! The people of an association test, as `--samples` chooses them and expressions ask about them.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::json;
use warptile_catalog::WarptileEngine;
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};

use super::attribute_names;
use super::groups::{Groups, Members};
use crate::filter::Outcomes;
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
    let filter = groups.filter("--samples", condition)?;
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
    if !out.truths.iter().any(|truth| truth.is_true()) {
        let message = format!("--samples {condition:?} holds for nobody");
        return Err(CoreError::Codec(message));
    }
    Ok(out)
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
