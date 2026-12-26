//! Tables with one row per sample: traits, covariates and sample attributes.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

use warptile_core::{CoreError, GlobalSubjectId, SexKaryotype};

use crate::store_meta::StoreMeta;

/// Rows quoted in a message about unmatched input.
const LISTED_ROWS: usize = 20;
/// Prefix that marks a numeric subject identifier, as opposed to a sample name.
const NUMERIC_ID_PREFIX: &str = "id:";
/// Values of a category above which it is probably a list of names.
const MAX_LEVELS: usize = 50;
/// Column of the karyotype given at ingest: 1 for `XY` and 2 for `XX`, as in PLINK files.
pub const SEX: &str = "sex";

/// Text columns aligned to a list of subjects; `None` is a missing value.
#[derive(Debug)]
pub struct SubjectTable<'a> {
    label: &'static str,
    /// The file, to find the line of a cell. Empty for the sample table of the store.
    text: &'a str,
    pub names: Vec<String>,
    pub cells: Vec<Vec<Option<&'a str>>>,
    /// Whether a subject has a row.
    pub listed: Vec<bool>,
    /// Rows that name one of the subjects.
    pub matched_subjects: usize,
    /// Rows that name another sample of the store.
    pub others: usize,
}

/// Which input a table is, for messages and the names of columns without a header.
#[derive(Clone, Copy)]
pub enum TableKind<'a> {
    Phenotypes,
    /// Covariates, optionally limited to some columns.
    Covariates(Option<&'a [String]>),
    /// Attributes of samples, which need a header.
    Samples,
}

impl TableKind<'_> {
    const fn label(&self) -> &'static str {
        match self {
            Self::Phenotypes => "phenotypes TSV",
            Self::Covariates(_) => "covariates TSV",
            Self::Samples => "sample table",
        }
    }

    const fn singular(&self) -> &'static str {
        match self {
            Self::Phenotypes => "phenotype",
            Self::Covariates(_) => "covariate",
            Self::Samples => "attribute",
        }
    }

    fn default_name(&self, column: usize) -> Option<String> {
        match self {
            Self::Phenotypes => Some(format!("PHENO_{column}")),
            Self::Covariates(_) => Some(format!("COVAR_{column}")),
            Self::Samples => None,
        }
    }

    /// Positions of the columns to read.
    fn choose(&self, header: &[String]) -> Result<Vec<usize>, String> {
        let wanted = match self {
            Self::Phenotypes => return Ok((0..header.len()).collect()),
            Self::Covariates(selected) => selected.unwrap_or(header),
            Self::Samples => header,
        };
        let what = self.singular();
        let mut seen = HashSet::new();
        let position = |name: &String| {
            let mut matches = header.iter().enumerate().filter(|(_, h)| *h == name);
            match (matches.next(), matches.next()) {
                (Some((i, _)), None) if seen.insert(i) => Ok(i),
                (Some(_), _) => Err(format!("{what} {name:?} occurs more than once")),
                (None, _) => Err(format!(
                    "no {what} column {name:?}; the table has {}",
                    header.join(", ")
                )),
            }
        };
        wanted.iter().map(position).collect()
    }
}

impl<'a> SubjectTable<'a> {
    /// Reads `text`: one row per sample, the sample first and then one column per value.
    ///
    /// Samples are looked up by name; `id:<number>` selects a subject by its numeric identifier.
    /// `NA`, `nan`, `.` and empty cells are missing values, as is a subject without a row.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on a bad row, on a repeated sample, on columns that the header
    /// lacks or repeats, and (listing them) on samples the store does not know.
    pub fn read(
        text: &'a str,
        subjects: &[GlobalSubjectId],
        meta: &StoreMeta,
        kind: TableKind<'_>,
    ) -> Result<Self, CoreError> {
        Self::parse(text, subjects, &SampleLookup::new(meta, subjects), kind)
    }

    fn parse(
        text: &'a str,
        subjects: &[GlobalSubjectId],
        samples: &SampleLookup<'_>,
        kind: TableKind<'_>,
    ) -> Result<Self, CoreError> {
        let positions: HashMap<GlobalSubjectId, usize> =
            subjects.iter().enumerate().map(|(i, &s)| (s, i)).collect();
        let label = kind.label();
        let mut out = Self {
            label,
            text,
            names: Vec::new(),
            cells: Vec::new(),
            listed: vec![false; subjects.len()],
            matched_subjects: 0,
            others: 0,
        };
        let mut width = 0_usize;
        let mut chosen: Vec<usize> = Vec::new();
        let mut seen: HashSet<GlobalSubjectId> = HashSet::new();
        let mut unknown: Vec<String> = Vec::new();
        for (i, raw_line) in text.lines().enumerate() {
            let line_no = i.saturating_add(1);
            let bad = |what: String| CoreError::Codec(format!("{label} line {line_no}: {what}"));
            let line = raw_line.trim_end_matches('\r');
            let first_row = width == 0;
            let plink_header = first_row && line.starts_with("#IID\t");
            if line.trim().is_empty() || (line.starts_with('#') && !plink_header) {
                continue;
            }
            let mut cols = line.split('\t').map(str::trim);
            let sample = cols.next().unwrap_or_default();
            let values: Vec<&str> = cols.collect();
            if values.is_empty() {
                return Err(bad("expected at least 2 tab-separated columns".to_owned()));
            }
            if first_row {
                let mut names = (0..values.len()).map(|c| kind.default_name(c));
                let default: Option<Vec<String>> = names.by_ref().collect();
                let text = |v: &&str| !is_missing(v) && v.parse::<f64>().is_err();
                let unnamed = default.filter(|_| !plink_header && !values.iter().any(text));
                let is_header = unnamed.is_none();
                let header =
                    unnamed.unwrap_or_else(|| values.iter().map(|v| (*v).to_owned()).collect());
                width = values.len();
                chosen = kind.choose(&header).map_err(bad)?;
                let names = chosen.iter().filter_map(|&c| header.get(c).cloned());
                out.names = names.collect();
                out.cells = vec![vec![None; subjects.len()]; chosen.len()];
                if is_header {
                    continue;
                }
            }
            if values.len() != width {
                return Err(bad(format!(
                    "expected {width} {} columns, found {}",
                    kind.singular(),
                    values.len()
                )));
            }
            let Some(subject) = samples.resolve(sample).map_err(bad)? else {
                unknown.push(format!("{sample:?} (line {line_no})"));
                continue;
            };
            if !seen.insert(subject) {
                return Err(bad(format!("sample {sample:?} occurs more than once")));
            }
            let Some(&idx) = positions.get(&subject) else {
                out.others = out.others.saturating_add(1);
                continue;
            };
            if let Some(listed) = out.listed.get_mut(idx) {
                *listed = true;
            }
            out.matched_subjects = out.matched_subjects.saturating_add(1);
            for (column, &c) in out.cells.iter_mut().zip(&chosen) {
                if let (Some(slot), Some(&value)) = (column.get_mut(idx), values.get(c)) {
                    *slot = (!is_missing(value)).then_some(value);
                }
            }
        }
        if !unknown.is_empty() {
            return Err(unknown_samples(label, &unknown));
        }
        Ok(out)
    }

    /// Columns of the sample table of the store, see `warptile samples`.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] on attributes that no sample has.
    pub fn stored(
        names: &[String],
        subjects: &[GlobalSubjectId],
        meta: &'a StoreMeta,
    ) -> Result<Self, CoreError> {
        let mut cells = Vec::with_capacity(names.len());
        for (i, name) in names.iter().enumerate() {
            if names.iter().take(i).any(|n| n == name) {
                let what = format!("sample table: {name:?} is named more than once");
                return Err(CoreError::Codec(what));
            }
            let cell = |s: &GlobalSubjectId| meta.samples.get(&s.0)?.attribute(name);
            let column: Vec<Option<&str>> = subjects.iter().map(cell).collect();
            if column.iter().all(Option::is_none) {
                let known = meta.attribute_names();
                let known: Vec<&str> = known.into_iter().chain([SEX]).collect();
                return Err(CoreError::NotFound(format!(
                    "attribute {name:?} of any sample; the sample table has {}. Add columns with \
                     `warptile samples --input`",
                    known.join(", ")
                )));
            }
            cells.push(column);
        }
        let has_any = |i: usize| cells.iter().any(|c| matches!(c.get(i), Some(Some(_))));
        let listed: Vec<bool> = (0..subjects.len()).map(has_any).collect();
        Ok(Self {
            label: "sample table",
            text: "",
            names: names.to_vec(),
            matched_subjects: listed.iter().filter(|l| **l).count(),
            listed,
            cells,
            others: 0,
        })
    }

    fn bad_cell(&self, name: &str, cell: &str, what: &str) -> CoreError {
        let start = self.text.as_ptr().addr();
        let offset = cell.as_ptr().addr().checked_sub(start);
        let before = offset.and_then(|o| self.text.as_bytes().get(..o));
        let line = before.map_or_else(String::new, |before| {
            let lines = before.split(|b| *b == b'\n').count();
            format!(" line {lines}")
        });
        CoreError::Codec(format!("{}{line}: {name} is {what}: {cell:?}", self.label))
    }

    /// The columns as numbers.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on other values.
    pub fn numbers(&self) -> Result<Vec<Vec<Option<f64>>>, CoreError> {
        let columns = self.names.iter().zip(&self.cells);
        columns.map(|(n, c)| self.numeric(n, c)).collect()
    }

    fn numeric(&self, name: &str, column: &[Option<&str>]) -> Result<Vec<Option<f64>>, CoreError> {
        let number = |cell: &&str| match cell.parse::<f64>() {
            Ok(v) if v.is_finite() => Ok(v),
            Ok(_) => Err(self.bad_cell(name, cell, "not finite")),
            Err(_) => Err(self.bad_cell(name, cell, "not a number")),
        };
        column
            .iter()
            .map(|c| c.as_ref().map(number).transpose())
            .collect()
    }

    /// Covariates: columns of numbers as they are, and for a column without numbers, or named in
    /// `categorical`, an indicator for each value but the most frequent one.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on columns that mix numbers and text, which is more likely an
    /// error than a category, on more than 50 values, and on unknown names in `categorical`.
    pub fn covariates(&self, categorical: &[String]) -> Result<Vec<Covariate>, CoreError> {
        if let Some(name) = categorical.iter().find(|n| !self.names.contains(n)) {
            return Err(CoreError::Codec(format!(
                "--categorical {name}: not one of the covariates {}",
                self.names.join(", ")
            )));
        }
        let mut out = Vec::new();
        for (name, column) in self.names.iter().zip(&self.cells) {
            let is_number = |c: &&str| c.parse::<f64>().is_ok();
            let text =
                column.iter().flatten().next().is_some() && !column.iter().flatten().any(is_number);
            if !text && !categorical.contains(name) {
                out.push(Covariate {
                    name: name.clone(),
                    level: None,
                    values: self.numeric(name, column)?,
                });
                continue;
            }
            let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
            for cell in column.iter().flatten() {
                let count = counts.entry(cell).or_default();
                *count = count.saturating_add(1);
            }
            if counts.len() > MAX_LEVELS {
                return Err(CoreError::Codec(format!(
                    "{}: {name} has {} different values, too many for a category",
                    self.label,
                    counts.len()
                )));
            }
            // The first of the most frequent ones.
            let most = counts.values().copied().max();
            let base = counts
                .iter()
                .find(|(_, n)| Some(**n) == most)
                .map(|(l, _)| *l);
            let levels = counts.keys().filter(|l| Some(**l) != base);
            out.extend(levels.map(|level| {
                let is_level = |c: &&str| f64::from(u8::from(c == level));
                Covariate {
                    name: format!("{name}={level}"),
                    level: Some((name.clone(), (*level).to_owned())),
                    values: column.iter().map(|c| c.as_ref().map(is_level)).collect(),
                }
            }));
        }
        Ok(out)
    }

    /// Values of categories that only cases or only controls have, given the traits as 0 and 1.
    /// Nothing can be learnt from their subjects, and the regression has no solution with them.
    pub fn one_sided(&self, covariates: &[Covariate], cases: &[Option<f64>]) -> Vec<String> {
        let mut out = Vec::new();
        for (name, column) in self.names.iter().zip(&self.cells) {
            let of_column = |c: &&Covariate| c.level.as_ref().is_some_and(|l| l.0 == *name);
            if !covariates.iter().any(|c| of_column(&c)) {
                continue;
            }
            let mut counts: BTreeMap<&str, [usize; 2]> = BTreeMap::new();
            for (cell, case) in column.iter().zip(cases) {
                if let (Some(cell), Some(case)) = (cell, case) {
                    let [controls, cases] = counts.entry(cell).or_default();
                    let group = if *case > 0.5 { cases } else { controls };
                    *group = group.saturating_add(1);
                }
            }
            out.extend(counts.iter().filter_map(|(level, n)| match n {
                [0, n] => Some(format!("{name}={level} (cases: {n}, controls: 0)")),
                [n, 0] => Some(format!("{name}={level} (cases: 0, controls: {n})")),
                _ => None,
            }));
        }
        out
    }
}

/// A covariate of the regression.
#[derive(Debug, Clone, PartialEq)]
pub struct Covariate {
    pub name: String,
    /// Column and value that an indicator stands for.
    level: Option<(String, String)>,
    pub values: Vec<Option<f64>>,
}

/// Text of a karyotype in the column [`SEX`].
#[must_use]
pub const fn sex_code(karyotype: SexKaryotype) -> Option<&'static str> {
    match karyotype {
        SexKaryotype::XY => Some("1"),
        SexKaryotype::XX => Some("2"),
        SexKaryotype::XO | SexKaryotype::XXY | SexKaryotype::XYY | SexKaryotype::Unknown => None,
    }
}

/// Reads a table file for [`SubjectTable::read`].
///
/// # Errors
/// Returns [`CoreError::Storage`] on an unreadable file.
pub fn read_text(path: &Path, kind: TableKind<'_>) -> Result<String, CoreError> {
    let label = kind.label();
    std::fs::read_to_string(path)
        .map_err(|e| CoreError::Storage(format!("read {label} {}: {e}", path.display())))
}

/// Error that lists the first rows whose sample the store does not know.
fn unknown_samples(label: &str, unknown: &[String]) -> CoreError {
    let listed = unknown
        .iter()
        .take(LISTED_ROWS)
        .map(String::as_str)
        .collect::<Vec<_>>()
        .join(", ");
    let more = match unknown.len().saturating_sub(LISTED_ROWS) {
        0 => String::new(),
        n => format!(" and {n} more"),
    };
    CoreError::Codec(format!(
        "{label}: {} rows match no sample name in this store: {listed}{more}. To select \
             a subject by number, write {NUMERIC_ID_PREFIX}<number>",
        unknown.len()
    ))
}

pub(crate) fn is_missing(cell: &str) -> bool {
    matches!(cell, "" | ".") || cell.eq_ignore_ascii_case("na") || cell.eq_ignore_ascii_case("nan")
}

/// Finds subjects by sample name.
pub struct SampleLookup<'a> {
    /// `None` marks a name shared by several subjects.
    by_name: HashMap<&'a str, Option<GlobalSubjectId>>,
    ids: HashSet<GlobalSubjectId>,
}

impl<'a> SampleLookup<'a> {
    pub fn new(meta: &'a StoreMeta, live_subjects: &[GlobalSubjectId]) -> Self {
        let mut out = Self {
            by_name: HashMap::with_capacity(meta.samples.len()),
            ids: live_subjects.iter().copied().collect(),
        };
        for entry in meta.samples.values() {
            let subject = GlobalSubjectId(entry.subject_id);
            out.ids.insert(subject);
            out.by_name
                .entry(entry.sample_name.as_str())
                .and_modify(|s| *s = None)
                .or_insert(Some(subject));
        }
        out
    }

    /// Subject for a sample name or `id:<number>`; `None` when the store has no such subject.
    ///
    /// # Errors
    /// Returns a message for a name that several subjects share.
    pub fn resolve(&self, token: &str) -> Result<Option<GlobalSubjectId>, String> {
        if let Some(hit) = self.by_name.get(token) {
            return hit.map(Some).ok_or_else(|| {
                format!("sample name {token:?} is shared by several subjects; use id:<number>")
            });
        }
        let numeric = token
            .strip_prefix(NUMERIC_ID_PREFIX)
            .and_then(|n| n.parse::<u64>().ok())
            .map(GlobalSubjectId);
        Ok(numeric.filter(|id| self.ids.contains(id)))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// Subjects 1 and 2 are named "2" and "BOB"; subject 3 has no name; "TWIN" is ambiguous.
    fn lookup() -> SampleLookup<'static> {
        SampleLookup {
            by_name: HashMap::from([
                ("2", Some(GlobalSubjectId(1))),
                ("BOB", Some(GlobalSubjectId(2))),
                ("TWIN", None),
            ]),
            ids: [1, 2, 3, 9].map(GlobalSubjectId).into(),
        }
    }

    const LIVE: [GlobalSubjectId; 3] = [GlobalSubjectId(1), GlobalSubjectId(2), GlobalSubjectId(3)];

    fn parse<'a>(text: &'a str, kind: TableKind<'_>) -> Result<SubjectTable<'a>, CoreError> {
        SubjectTable::parse(text, &LIVE, &lookup(), kind)
    }

    #[test]
    fn sample_names_win_over_numeric_ids_and_missing_values_stay_missing() {
        let text = "#IID\tY1\tY2\n2\t1.5\tNA\nid:3\t.\t-9\nid:9\t1\t1\n";
        let got = parse(text, TableKind::Phenotypes).unwrap();
        assert_eq!(got.names, ["Y1", "Y2"]);
        assert_eq!(
            got.numbers().unwrap(),
            vec![vec![Some(1.5), None, None], vec![None, None, Some(-9.0)]]
        );
        assert_eq!((got.matched_subjects, got.others), (2, 1));
    }

    #[test]
    fn a_missing_value_in_the_first_row_is_not_a_header() {
        let got = parse("BOB\tNA\n2\t3\n", TableKind::Phenotypes).unwrap();
        assert_eq!(got.numbers().unwrap(), vec![vec![Some(3.0), None, None]]);
    }

    #[test]
    fn unknown_ambiguous_and_repeated_samples_are_errors() {
        let err = |text: &str| parse(text, TableKind::Phenotypes).unwrap_err().to_string();
        let unknown = err("ID\tY\n1\t1\nBOB\t2\nid:44\t3\n");
        assert!(unknown.contains("2 rows") && unknown.contains("\"1\" (line 2)"));
        assert!(unknown.contains("\"id:44\" (line 4)"));
        assert!(err("TWIN\t1\n").contains("several subjects"));
        assert!(err("BOB\t1\nid:2\t1\n").contains("more than once"));
    }

    #[test]
    fn covariate_columns_are_chosen_by_name() {
        let text = "ID\tAGE\tSITE\tPC1\nBOB\t40\tlab-a\t0.5\nid:3\tNA\tlab-b\t-1\n";
        let names = ["PC1".to_owned(), "AGE".to_owned()];
        let got = parse(text, TableKind::Covariates(Some(&names))).unwrap();
        assert_eq!(got.names, names);
        assert_eq!(
            got.numbers().unwrap(),
            vec![
                vec![None, Some(0.5), Some(-1.0)],
                vec![None, Some(40.0), None]
            ]
        );

        let err = |text: &str, names: Option<&[String]>| {
            let got = parse(text, TableKind::Covariates(names));
            got.unwrap_err().to_string()
        };
        let missing = err(text, Some(&["BMI".to_owned()]));
        assert!(missing.contains("\"BMI\"") && missing.contains("AGE, SITE, PC1"));
        let twice = ["AGE".to_owned(), "AGE".to_owned()];
        assert!(err(text, Some(&twice)).contains("more than once"));
        assert!(err("ID\tA\tA\nBOB\t1\t2\n", None).contains("more than once"));
    }

    fn categories(text: &str, categorical: &[&str]) -> Result<Vec<Covariate>, CoreError> {
        let names: Vec<String> = categorical.iter().map(|n| (*n).to_owned()).collect();
        parse(text, TableKind::Covariates(None))?.covariates(&names)
    }

    #[test]
    fn text_becomes_indicators_against_the_most_frequent_value() {
        let text = "ID\tKIT\tAGE\n2\tidt\t40\nBOB\tagilent\t50\nid:3\tidt\tNA\n";
        let got = categories(text, &[]).unwrap();
        let names: Vec<&str> = got.iter().map(|c| c.name.as_str()).collect();
        assert_eq!(names, ["KIT=agilent", "AGE"]);
        assert_eq!(got[0].values, [Some(0.0), Some(1.0), Some(0.0)]);
        assert_eq!(got[1].values, [Some(40.0), Some(50.0), None]);
        // Numbers are a category only on request, and a missing value stays missing.
        let got = categories(text, &["AGE"]).unwrap();
        assert_eq!(got[1].name, "AGE=50");
        assert_eq!(got[1].values, [Some(0.0), Some(1.0), None]);
        assert!(categories(text, &["BMI"]).is_err());
    }

    #[test]
    fn a_typing_error_in_a_number_is_no_category() {
        let text = "ID\tAGE\n2\t40\nBOB\t5O\n";
        let message = categories(text, &[]).unwrap_err().to_string();
        assert!(
            message.contains("line 3: AGE is not a number: \"5O\""),
            "{message}"
        );
        let message = categories("ID\tAGE\n2\tinf\n", &[])
            .unwrap_err()
            .to_string();
        assert!(message.contains("line 2: AGE is not finite"), "{message}");
    }

    #[test]
    fn categories_of_only_cases_are_found() {
        let text = "ID\tKIT\n2\tidt\nBOB\tagilent\nid:3\tidt\n";
        let table = parse(text, TableKind::Covariates(None)).unwrap();
        let covariates = table.covariates(&[]).unwrap();
        let found = table.one_sided(&covariates, &[Some(0.0), Some(1.0), Some(1.0)]);
        assert_eq!(found, ["KIT=agilent (cases: 1, controls: 0)"]);
        let found = table.one_sided(&covariates, &[Some(0.0), None, Some(1.0)]);
        assert_eq!(found, [] as [String; 0]);
    }
}
