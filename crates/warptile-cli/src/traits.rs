//! Reads the traits and covariates of an association analysis.

use serde_json::json;
use tracing::warn;
use warptile_analytics::{
    DepthFilter, GwasCovariates, RelatedPair, RelativesReport, TraitKind, untestable_traits,
};
use warptile_catalog::WarptileEngine;
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};

use crate::args_analytics::TraitArgs;
use crate::cmd_analytics::set;
use crate::cmd_coverage::depth_filter;
use crate::relatives_input::{read_keep, read_pairs};
use crate::sample_lookup::SampleLookup;
use crate::selection::{Chosen, LeftOut, Tested, choose};
use crate::store_meta::StoreMeta;
use crate::subject_table::{Covariate, SubjectTable, TableKind, is_missing, read_text};

#[path = "traits_math.rs"]
mod math;
pub use self::math::normal_quantile;
use self::math::{excess_kurtosis, to_normal_ranks};

/// Excess kurtosis above which a trait gets a warning, that of the Laplace distribution.
const HEAVY_TAILS: f64 = 3.0;

/// Traits and covariates of an association analysis, in the order of the live subjects.
pub struct Traits {
    pub kind: TraitKind,
    /// Names of the traits.
    pub names: Vec<String>,
    /// Values per trait and subject; 1 for cases and 0 for controls.
    pub columns: Vec<Vec<Option<f64>>>,
    /// Covariates.
    pub covariates: Option<GwasCovariates>,
    /// Pairs of relatives, if they are to be accounted for.
    pub related: Option<Vec<RelatedPair>>,
    /// The subjects.
    subjects: Vec<GlobalSubjectId>,
    /// Whether a subject has all covariates and at least one trait.
    is_tested: Vec<bool>,
    report: Vec<(&'static str, serde_json::Value)>,
}

impl Traits {
    /// Adds how the models account for relatives, one per trait, to the status.
    pub fn report_relatives(&mut self, reports: &[RelativesReport]) {
        if reports.iter().any(|r| r.backend == "pcg") {
            warn!(
                "large kinship clan(s) fell back to matrix-free Jacobi-PCG + SLQ backend \
                 (see `relatives[*].backend` and `pcg_slq_probes` in status output)"
            );
        }
        let pairs = self.related.as_ref().map(Vec::len);
        self.report.push(("related_pairs", json!(pairs)));
        self.report.push(("relatives", json!(reports)));
    }

    /// Reads the files that `args` names. `groups` are those of `--group`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on unreadable or malformed files.
    #[allow(dead_code)]
    pub fn load(
        args: &TraitArgs,
        groups: &[String],
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
        modality: Option<ModalitySlot>,
    ) -> Result<Self, CoreError> {
        Self::load_with_event(args, groups, None, engine, meta, modality)
    }

    /// Like [`Self::load`], optionally skipping traits whose `--categorical` covariates have
    /// one-sided case/control levels instead of aborting (`#84.4` `--skip-failed-traits`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on unreadable/malformed files or if
    /// all traits fail validation.
    pub fn load_with_skip(
        args: &TraitArgs,
        groups: &[String],
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
        modality: Option<ModalitySlot>,
        skip_failed: bool,
    ) -> Result<(Self, Vec<(String, String)>), CoreError> {
        Self::load_inner(args, groups, None, engine, meta, modality, skip_failed)
    }

    /// Like [`Self::load`], also decoding `case`/`control` strings in `survival_event_col` when
    /// running `SPACox` survival GWAS (`#35 A-H5`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on unreadable or malformed files.
    pub fn load_with_event(
        args: &TraitArgs,
        groups: &[String],
        survival_event_col: Option<&str>,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
        modality: Option<ModalitySlot>,
    ) -> Result<Self, CoreError> {
        Self::load_inner(
            args,
            groups,
            survival_event_col,
            engine,
            meta,
            modality,
            false,
        )
        .map(|(traits, _)| traits)
    }

    #[allow(clippy::too_many_lines)]
    fn load_inner(
        args: &TraitArgs,
        groups: &[String],
        survival_event_col: Option<&str>,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
        modality: Option<ModalitySlot>,
        skip_failed: bool,
    ) -> Result<(Self, Vec<(String, String)>), CoreError> {
        let live_subjects = engine.live_subjects(modality)?;
        meta.ensure_samples_loaded()?;
        let meta = &*meta;
        let lookup = SampleLookup::new(meta, &live_subjects);
        let kind = TableKind::Phenotypes;
        let text = args.phenotypes.as_deref().map(|p| read_text(p, kind));
        let text = text.transpose()?;
        let mut table = match &text {
            Some(text) => SubjectTable::read(text, &live_subjects, &lookup, kind)?,
            None => SubjectTable::stored(&args.traits, &live_subjects, meta)?,
        };
        if args.case_control {
            for column in &mut table.cells {
                code_words(column);
            }
        } else if let Some(ev_name) = survival_event_col {
            for (name, column) in table.names.iter().zip(&mut table.cells) {
                if name == ev_name {
                    code_words(column);
                }
            }
        }
        let related = args.related.as_deref();
        let related = related.map(|path| read_pairs(path, &lookup, &live_subjects));
        let mut names = table.names.clone();
        let mut columns = table.numbers()?;
        let chosen_people = People::choose(args, groups, engine, meta, &lookup, &live_subjects)?;
        chosen_people.keep_only(&mut columns);
        prepare(args, &names, &mut columns)?;
        let (kind_of_trait, model) = if args.case_control {
            (TraitKind::CaseControl, "logistic")
        } else {
            (TraitKind::Quantitative, "linear")
        };
        let mut report = vec![
            ("model", json!(model)),
            ("rank_normalized", json!(args.rank_normalize)),
            ("subjects", json!(live_subjects.len())),
            ("matched_subjects", json!(table.matched_subjects)),
            ("phenotyped_without_genotypes", json!(table.others)),
        ];
        let chosen = args.covar_names.as_deref();
        let kind = TableKind::Covariates(chosen);
        let text = args.covariates.as_deref().map(|p| read_text(p, kind));
        let text = text.transpose()?;
        let table = match (&text, chosen) {
            (Some(text), _) => Some(SubjectTable::read(text, &live_subjects, &lookup, kind)?),
            (None, Some(chosen)) => Some(SubjectTable::stored(chosen, &live_subjects, meta)?),
            (None, None) if args.categorical.is_empty() => None,
            (None, None) => {
                let what = "--categorical needs --covariates or --covar-names";
                return Err(CoreError::Codec(what.to_owned()));
            }
        };
        let mut skipped: Vec<(String, String)> = Vec::new();
        let mut has_all = vec![true; live_subjects.len()];
        let covariates = match table {
            Some(table) => {
                let found = table.covariates(&args.categorical)?;
                if found.is_empty() {
                    return Err(CoreError::Codec("covariates: no values".to_owned()));
                }
                let subjects = 0..live_subjects.len();
                let has = |c: &Covariate, s: usize| matches!(c.values.get(s), Some(Some(_)));
                has_all = subjects.map(|s| found.iter().all(|c| has(c, s))).collect();
                if args.case_control {
                    skipped = refuse_one_sided(
                        &table,
                        &found,
                        &has_all,
                        &mut names,
                        &mut columns,
                        skip_failed,
                    )?;
                }
                let complete = has_all.iter().filter(|c| **c).count();
                let (names, columns): (Vec<_>, Vec<_>) =
                    found.into_iter().map(|c| (c.name, c.values)).unzip();
                report.push(("covariates", json!(names)));
                report.push(("subjects_with_all_covariates", json!(complete)));
                Some(GwasCovariates { names, columns })
            }
            None => None,
        };
        if !args.case_control && survival_event_col.is_none() {
            // The models report errors.
            for nth in untestable_traits(&columns, covariates.as_ref()).unwrap_or_default() {
                let name = names.get(nth).map_or("?", String::as_str);
                warn!(
                    "no test of trait {name:?} has a result: it is constant, or covariates explain it"
                );
            }
        }
        let has_trait = |nth: usize| columns.iter().any(|c| matches!(c.get(nth), Some(Some(_))));
        let has_trait: Vec<bool> = (0..live_subjects.len()).map(has_trait).collect();
        report.extend(chosen_people.describe(&has_all, &has_trait));
        let both = has_all.iter().zip(&has_trait);
        let is_tested = both.map(|(covariates, a_trait)| *covariates && *a_trait);
        let is_tested = is_tested.collect();
        Ok((
            Self {
                kind: kind_of_trait,
                names,
                columns,
                covariates,
                related: related.transpose()?,
                subjects: live_subjects,
                is_tested,
                report,
            },
            skipped,
        ))
    }

    /// Makes the dosages of some alleles covariates. Subjects without a genotype are left out.
    pub fn condition_on(&mut self, alleles: &[String], dosages: Vec<Vec<Option<f64>>>) {
        let mut complete = 0_usize;
        for (nth, is_tested) in self.is_tested.iter_mut().enumerate() {
            let has_all = dosages.iter().all(|d| matches!(d.get(nth), Some(Some(_))));
            complete = complete.saturating_add(usize::from(has_all));
            *is_tested &= has_all;
        }
        self.report.push(("condition", json!(alleles)));
        let complete = json!(complete);
        self.report.push(("subjects_with_condition", complete));
        let covariates = self.covariates.get_or_insert_default();
        covariates.names.extend(alleles.iter().cloned());
        covariates.columns.extend(dosages);
    }

    /// The people of the test, for expressions about them.
    pub fn tested(&self, args: &TraitArgs, technology: Option<ModalitySlot>) -> Tested {
        let people = self.subjects.iter().zip(&self.is_tested);
        let people = people.enumerate().filter(|(_, (_, is_tested))| **is_tested);
        let people: Vec<(usize, GlobalSubjectId)> = people.map(|(i, (s, _))| (i, *s)).collect();
        let by_status = match self.columns.as_slice() {
            [status] if args.case_control => {
                let with = |wanted: f64| {
                    let is_wanted = |i: usize| {
                        let status = status.get(i).copied().flatten();
                        status.is_some_and(|status| status.to_bits() == wanted.to_bits())
                    };
                    let people = people.iter().filter(|(i, _)| is_wanted(*i));
                    people.map(|(_, subject)| *subject).collect()
                };
                Some([with(0.0), with(1.0)])
            }
            _ => None,
        };
        Tested {
            everyone: people.into_iter().map(|(_, subject)| subject).collect(),
            by_status,
            min_depth: args.min_depth,
            technology,
        }
    }

    /// The filter for `--min-depth`, if there is one.
    ///
    /// # Errors
    /// Same as [`depth_filter`].
    pub fn depth_filter(
        &mut self,
        args: &TraitArgs,
        engine: &WarptileEngine,
        meta: &StoreMeta,
        modality: Option<ModalitySlot>,
    ) -> Result<Option<DepthFilter>, CoreError> {
        let Some(min_depth) = args.min_depth else {
            return Ok(None);
        };
        self.report.push(("min_depth", json!(min_depth)));
        let has_trait = |i: usize| {
            self.columns
                .iter()
                .any(|c| matches!(c.get(i), Some(Some(_))))
        };
        let subjects = engine.live_subjects(modality)?;
        let needed = subjects.iter().enumerate();
        let needed = needed.filter(|(i, _)| has_trait(*i)).map(|(_, s)| *s);
        depth_filter(meta, min_depth, needed).map(Some)
    }

    /// Notes the covariates that were left out of each trait.
    pub fn report_constant(&mut self, constant: &[Vec<String>]) {
        if self.covariates.is_none() {
            return;
        }
        let constant: serde_json::Map<String, serde_json::Value> = self
            .names
            .iter()
            .zip(constant)
            .filter(|(_, names)| !names.is_empty())
            .map(|(name, names)| (name.clone(), json!(names)))
            .collect();
        self.report
            .push(("constant_covariates_ignored", json!(constant)));
    }

    /// Recomputes `is_tested` after traits are pruned by `--skip-failed-traits` (`#84.4`).
    pub fn recompute_tested(&mut self) {
        let has_all = |s: usize| {
            self.covariates.as_ref().is_none_or(|c| {
                c.columns
                    .iter()
                    .all(|col| matches!(col.get(s), Some(Some(_))))
            })
        };
        self.is_tested = (0..self.subjects.len())
            .map(|s| {
                has_all(s)
                    && self
                        .columns
                        .iter()
                        .any(|col| matches!(col.get(s), Some(Some(_))))
            })
            .collect();
    }

    /// Adds what was read to the status of a command.
    pub fn describe(&self, result: &mut serde_json::Value) {
        set(result, "traits", json!(self.names));
        for (key, value) in &self.report {
            set(result, key, value.clone());
        }
    }
}

/// Whom `--keep` and `--samples` choose, in the order of the live subjects.
struct People {
    kept: Option<Vec<bool>>,
    by_expression: Option<Chosen>,
}

impl People {
    fn choose(
        args: &TraitArgs,
        groups: &[String],
        engine: &WarptileEngine,
        meta: &StoreMeta,
        lookup: &SampleLookup<'_>,
        subjects: &[GlobalSubjectId],
    ) -> Result<Self, CoreError> {
        let kept = args.keep.as_deref();
        let kept = kept.map(|path| read_keep(path, lookup, subjects));
        let by_expression = args.samples.as_deref();
        let by_expression = by_expression.map(|text| choose(text, groups, engine, meta, subjects));
        Ok(Self {
            kept: kept.transpose()?,
            by_expression: by_expression.transpose()?,
        })
    }

    /// Removes the values of the other subjects.
    fn keep_only(&self, columns: &mut [Vec<Option<f64>>]) {
        if let Some(kept) = &self.kept {
            keep_only(&kept.iter().copied(), columns);
        }
        if let Some(chosen) = &self.by_expression {
            keep_only(&chosen.truths.iter().map(|t| t.is_true()), columns);
        }
    }

    /// How many subjects are left out and why, for a status, if there is an expression.
    fn describe(
        &self,
        has_covariates: &[bool],
        has_trait: &[bool],
    ) -> Option<(&'static str, serde_json::Value)> {
        let chosen = self.by_expression.as_ref()?;
        let mut left_out = LeftOut::default();
        let has = has_covariates.iter().zip(has_trait);
        for (nth, (has_covariates, has_trait)) in has.enumerate() {
            let kept = self.kept.as_ref().and_then(|kept| kept.get(nth).copied());
            let truth = chosen.truths.get(nth).copied();
            left_out.add(kept.unwrap_or(true), truth, *has_covariates, *has_trait);
        }
        Some(("people", left_out.describe(&chosen.missing)))
    }
}

/// Codes cases and controls as 1 and 0, and normalises or checks quantitative traits.
fn prepare(
    args: &TraitArgs,
    names: &[String],
    columns: &mut [Vec<Option<f64>>],
) -> Result<(), CoreError> {
    if args.case_control {
        for (name, column) in names.iter().zip(&mut *columns) {
            code_as_zero_and_one(name, column)?;
        }
    } else if args.rank_normalize {
        for column in columns {
            to_normal_ranks(column);
        }
    } else {
        let heavy = names
            .iter()
            .zip(&*columns)
            .filter(|(_, c)| excess_kurtosis(c) > HEAVY_TAILS);
        let heavy: Vec<&str> = heavy.map(|(name, _)| name.as_str()).collect();
        if !heavy.is_empty() {
            warn!(
                "extreme values in {}: small p-values of rare alleles will be too small. \
                 Consider --rank-normalize",
                heavy.join(", ")
            );
        }
    }
    Ok(())
}

/// Refuses (or skips when `skip_failed` is true) traits where a categorical covariate has a level
/// with only cases or only controls.
fn refuse_one_sided(
    table: &SubjectTable<'_>,
    covariates: &[Covariate],
    complete: &[bool],
    names: &mut Vec<String>,
    columns: &mut Vec<Vec<Option<f64>>>,
    skip_failed: bool,
) -> Result<Vec<(String, String)>, CoreError> {
    let mut skipped: Vec<(String, String)> = Vec::new();
    let mut keep_names = Vec::with_capacity(names.len());
    let mut keep_cols = Vec::with_capacity(columns.len());
    for (name, column) in names.drain(..).zip(columns.drain(..)) {
        let used: Vec<Option<f64>> = column
            .iter()
            .zip(complete)
            .map(|(v, c)| v.filter(|_| *c))
            .collect();
        let found = table.one_sided(covariates, &used);
        if !found.is_empty() {
            let reason = format!(
                "trait {name:?} cannot be adjusted for {}: no comparison is possible within such a \
                 group. Leave its subjects out by setting their trait to NA, or drop the covariate, \
                 knowing that its effect is then part of the result",
                found.join(", ")
            );
            if skip_failed {
                warn!("skipping failed trait {name:?}: {reason}");
                skipped.push((name, reason));
                continue;
            }
            return Err(CoreError::Codec(reason));
        }
        keep_names.push(name);
        keep_cols.push(column);
    }
    if keep_names.is_empty() {
        let detail = skipped
            .iter()
            .map(|(n, r)| format!("{n}: {r}"))
            .collect::<Vec<_>>()
            .join("; ");
        return Err(CoreError::Codec(format!(
            "all traits failed covariate separation validation: {detail}"
        )));
    }
    *names = keep_names;
    *columns = keep_cols;
    Ok(skipped)
}

fn keep_only(kept: &(impl Iterator<Item = bool> + Clone), columns: &mut [Vec<Option<f64>>]) {
    for column in columns {
        for (value, _) in column
            .iter_mut()
            .zip(kept.clone())
            .filter(|(_, kept)| !kept)
        {
            *value = None;
        }
    }
}

/// Replaces `case` and `control` by 1 and 0.
fn code_words(column: &mut [Option<&str>]) {
    for cell in column.iter_mut().flatten() {
        if cell.eq_ignore_ascii_case("case") {
            *cell = "1";
        } else if cell.eq_ignore_ascii_case("control") {
            *cell = "0";
        }
    }
}

/// Whether each subject is a case, from the values of the attribute `name`, which are coded as for
/// `gwas --case-control`.
///
/// # Errors
/// Returns [`CoreError::Codec`] for other values.
pub fn case_status(
    name: &str,
    mut values: Vec<Option<&str>>,
) -> Result<Vec<Option<bool>>, CoreError> {
    code_words(&mut values);
    let refused = |value: &dyn std::fmt::Display| {
        CoreError::Codec(format!(
            "attribute {name:?} has the value {value}; cases and controls are coded as 1 and 0, 2 \
             and 1, or case and control"
        ))
    };
    let number = |value: Option<&str>| match value.filter(|v| !is_missing(v)) {
        Some(text) => text.parse().map(Some).map_err(|_| refused(&text)),
        None => Ok(None),
    };
    let numbers = values.into_iter().map(number);
    let mut numbers = numbers.collect::<Result<Vec<Option<f64>>, _>>()?;
    code_as_zero_and_one(name, &mut numbers)?;
    let status = |value: f64| match value {
        0.0 => Ok(false),
        1.0 => Ok(true),
        other => Err(refused(&other)),
    };
    let coded = numbers.into_iter().map(|v| v.map(status).transpose());
    coded.collect()
}

/// Converts a numeric event indicator column (`0/1` or PLINK `1/2`, after `case`/`control` word
/// decoding) into `Option<bool>` (`false` = censored, `true` = event), rejecting invalid codings.
///
/// # Errors
/// Returns [`CoreError::Codec`] if values mix `0` and `2` or contain values outside `{0, 1}` / `{1, 2}`.
pub fn code_event_column(name: &str, raw: &[Option<f64>]) -> Result<Vec<Option<bool>>, CoreError> {
    let mut numbers = raw.to_vec();
    code_as_zero_and_one(name, &mut numbers)?;
    numbers
        .into_iter()
        .map(|opt| match opt {
            None => Ok(None),
            Some(v) if v.to_bits() == 0.0_f64.to_bits() => Ok(Some(false)),
            Some(v) if v.to_bits() == 1.0_f64.to_bits() => Ok(Some(true)),
            Some(other) => Err(CoreError::Codec(format!(
                "survival event column {name:?} has value {other}; expected 0/1, 1/2, or case/control"
            ))),
        })
        .collect()
}

/// Turns PLINK's coding, 1 for controls and 2 for cases, into 0 and 1.
fn code_as_zero_and_one(name: &str, column: &mut [Option<f64>]) -> Result<(), CoreError> {
    let has = |code: f64| {
        column
            .iter()
            .flatten()
            .any(|v| v.to_bits() == code.to_bits())
    };
    let (zero, two) = (has(0.0), has(2.0));
    if zero && two {
        return Err(CoreError::Codec(format!(
            "trait {name:?} has the values 0 and 2: code cases as 1 and controls as 0, or as 2 and \
             1, and missing values as NA"
        )));
    }
    if two {
        for value in column.iter_mut().flatten() {
            *value -= 1.0;
        }
    }
    Ok(())
}
