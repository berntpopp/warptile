//! Reads the traits and covariates of an association analysis.

use serde_json::json;
use tracing::warn;
use warptile_analytics::{DepthFilter, GwasCovariates, RelatedPair, RelativesReport, TraitKind};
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
    pub fn load(
        args: &TraitArgs,
        groups: &[String],
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
        modality: Option<ModalitySlot>,
    ) -> Result<Self, CoreError> {
        Self::load_with_event(args, groups, None, engine, meta, modality)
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
        let names = table.names.clone();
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
                    refuse_one_sided(&table, &found, &has_all, &names, &columns)?;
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
        let has_trait = |nth: usize| columns.iter().any(|c| matches!(c.get(nth), Some(Some(_))));
        let has_trait: Vec<bool> = (0..live_subjects.len()).map(has_trait).collect();
        report.extend(chosen_people.describe(&has_all, &has_trait));
        let both = has_all.iter().zip(&has_trait);
        let is_tested = both.map(|(covariates, a_trait)| *covariates && *a_trait);
        let is_tested = is_tested.collect();
        Ok(Self {
            kind: kind_of_trait,
            names,
            columns,
            covariates,
            related: related.transpose()?,
            subjects: live_subjects,
            is_tested,
            report,
        })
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

/// Refuses categories in which a trait has only cases or only controls.
fn refuse_one_sided(
    table: &SubjectTable<'_>,
    covariates: &[Covariate],
    complete: &[bool],
    names: &[String],
    columns: &[Vec<Option<f64>>],
) -> Result<(), CoreError> {
    for (name, column) in names.iter().zip(columns) {
        let used = column.iter().zip(complete);
        let used: Vec<Option<f64>> = used.map(|(v, c)| v.filter(|_| *c)).collect();
        let found = table.one_sided(covariates, &used);
        if !found.is_empty() {
            return Err(CoreError::Codec(format!(
                "trait {name:?} cannot be adjusted for {}: no comparison is possible within such a \
                 group. Leave its subjects out by setting their trait to NA, or drop the covariate, \
                 knowing that its effect is then part of the result",
                found.join(", ")
            )));
        }
    }
    Ok(())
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

fn count(n: usize) -> f64 {
    f64::from(u32::try_from(n).unwrap_or(u32::MAX))
}

/// Fourth moment beyond that of a normal distribution.
fn excess_kurtosis(column: &[Option<f64>]) -> f64 {
    let n = count(column.iter().flatten().count());
    let mean = column.iter().flatten().sum::<f64>() / n;
    let moment = |k| {
        column
            .iter()
            .flatten()
            .map(|v| (v - mean).powi(k))
            .sum::<f64>()
            / n
    };
    let variance = moment(2);
    if variance > 0.0 {
        moment(4) / (variance * variance) - 3.0
    } else {
        0.0
    }
}

/// Replaces each value by the normal quantile of its rank `r` among `n`, `(r - 3/8) / (n + 1/4)`;
/// equal values get the mean of their ranks.
fn to_normal_ranks(column: &mut [Option<f64>]) {
    let mut order: Vec<(f64, usize)> = Vec::with_capacity(column.len());
    order.extend(
        column
            .iter()
            .enumerate()
            .filter_map(|(i, v)| Some(((*v)?, i))),
    );
    order.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let n = count(order.len());
    let mut below = 0_usize;
    for equal in order.chunk_by(|a, b| a.0 >= b.0) {
        let rank = count(below) + f64::midpoint(count(equal.len()), 1.0);
        let value = normal_quantile((rank - 0.375) / (n + 0.25));
        for (_, i) in equal {
            if let Some(cell) = column.get_mut(*i) {
                *cell = Some(value);
            }
        }
        below = below.saturating_add(equal.len());
    }
}

/// Quantile of the standard normal distribution for `0 < p < 1`, by Acklam's rational
/// approximation (relative error below 1.2e-9).
pub fn normal_quantile(p: f64) -> f64 {
    let horner = |c: &[f64], x: f64| c.iter().fold(0.0_f64, |sum, c| sum.mul_add(x, *c));
    let tail = |p: f64| {
        let q = (-2.0 * p.ln()).sqrt();
        let above = [
            -7.784_894_002_430_293e-3,
            -3.223_964_580_411_365e-1,
            -2.400_758_277_161_838,
            -2.549_732_539_343_734,
            4.374_664_141_464_968,
            2.938_163_982_698_783,
        ];
        let below = [
            7.784_695_709_041_462e-3,
            3.224_671_290_700_398e-1,
            2.445_134_137_142_996,
            3.754_408_661_907_416,
            1.0,
        ];
        horner(&above, q) / horner(&below, q)
    };
    if p < 0.02425 {
        return tail(p);
    }
    if p > 1.0 - 0.02425 {
        return -tail(1.0 - p);
    }
    let q = p - 0.5;
    let above = [
        -3.969_683_028_665_376e1,
        2.209_460_984_245_205e2,
        -2.759_285_104_469_687e2,
        1.383_577_518_672_69e2,
        -3.066_479_806_614_716e1,
        2.506_628_277_459_239,
    ];
    let below = [
        -5.447_609_879_822_406e1,
        1.615_858_368_580_409e2,
        -1.556_989_798_598_866e2,
        6.680_131_188_771_972e1,
        -1.328_068_155_288_572e1,
        1.0,
    ];
    q * horner(&above, q * q) / horner(&below, q * q)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;

    #[test]
    fn quantiles_match_tables() {
        // Values of R's `qnorm`.
        for (p, z) in [
            (1e-10, -6.361_340_902_404),
            (0.001, -3.090_232_306_168),
            (0.024_25, -1.972_961_057),
            (0.025, -1.959_963_984_540),
            (0.3, -0.524_400_512_708),
            (0.5, 0.0),
            (0.975, 1.959_963_984_540),
            (0.999, 3.090_232_306_168),
        ] {
            let got = normal_quantile(p);
            assert!((got - z).abs() < 1e-8, "{p}: {got} {z}");
        }
    }

    #[test]
    fn ranks_keep_ties_and_missing_values() {
        let mut column = vec![Some(5.0), None, Some(1e9), Some(-3.0), Some(5.0)];
        to_normal_ranks(&mut column);
        assert_eq!(column[1], None);
        assert_eq!(column[0], column[4]);
        assert!(column[0].unwrap().abs() < 1e-12);
        // (4 - 0.375) / 4.25
        assert!((column[2].unwrap() - normal_quantile(3.625 / 4.25)).abs() < 1e-12);
        assert!((column[2].unwrap() + column[3].unwrap()).abs() < 1e-9);
    }

    #[test]
    fn heavy_tails_are_seen() {
        let mut column: Vec<Option<f64>> = (1..100).map(|i| Some(f64::from(i))).collect();
        assert!(excess_kurtosis(&column) < 0.0);
        column.push(Some(10_000.0));
        assert!(excess_kurtosis(&column) > HEAVY_TAILS);
        assert!(excess_kurtosis(&[Some(1.0), None]) <= 0.0);
        assert!(excess_kurtosis(&[]) <= 0.0);
    }
}
