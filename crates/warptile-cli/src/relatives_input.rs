//! Reads lists of samples and tables of related pairs.

use std::collections::HashMap;
use std::path::Path;

use tracing::warn;
use warptile_analytics::RelatedPair;
use warptile_core::{CoreError, GlobalSubjectId};

use crate::sample_lookup::SampleLookup;

fn read(path: &Path) -> Result<String, CoreError> {
    std::fs::read_to_string(path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))
}

/// Whether each of `subjects` is named in the first column of a file.
///
/// # Errors
/// Returns read errors, and [`CoreError::Codec`] if a name is not in the store.
pub fn read_keep(
    path: &Path,
    lookup: &SampleLookup<'_>,
    subjects: &[GlobalSubjectId],
) -> Result<Vec<bool>, CoreError> {
    let text = read(path)?;
    let mut out = vec![false; subjects.len()];
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let Some(name) = line
            .split('\t')
            .next()
            .map(str::trim)
            .filter(|n| !n.is_empty())
        else {
            continue;
        };
        let bad = |what: String| CoreError::Codec(format!("{}: {what}", path.display()));
        let subject = lookup.resolve(name).map_err(bad)?;
        let subject = subject.ok_or_else(|| bad(format!("no sample {name:?} in the store")))?;
        let position = subjects.binary_search(&subject).ok();
        if let Some(kept) = position.and_then(|i| out.get_mut(i)) {
            *kept = true;
        }
    }
    Ok(out)
}

/// Related pairs of `subjects`, as indices, from a table with a header that names the columns of both
/// samples and the kinship.
///
/// # Errors
/// Returns read errors, and [`CoreError::Codec`] on a table without these columns or with other values
/// than numbers.
pub fn read_pairs(
    path: &Path,
    lookup: &SampleLookup<'_>,
    subjects: &[GlobalSubjectId],
) -> Result<Vec<RelatedPair>, CoreError> {
    let text = read(path)?;
    let bad = |what: String| CoreError::Codec(format!("{}: {what}", path.display()));
    let mut lines = text.lines().zip(1_u32..);
    let header = lines.next().map_or("", |(line, _)| line);
    let columns: Vec<&str> = header
        .trim_start_matches('#')
        .split_ascii_whitespace()
        .collect();
    let column = |names: [&str; 2]| {
        let matches = |c: &&str| names.iter().any(|n| c.eq_ignore_ascii_case(n));
        let found = columns.iter().position(matches);
        found.ok_or_else(|| {
            bad(format!(
                "no column {:?} in the header. Expected is a table of `warptile relatedness` or of \
                 `plink2 --make-king-table`",
                names.first().copied().unwrap_or_default()
            ))
        })
    };
    let (first, second) = (column(["IID1", "ID1"])?, column(["IID2", "ID2"])?);
    let kinship = column(["KINSHIP", "PHI"])?;
    let mut known: HashMap<&str, Option<u32>> = HashMap::new();
    let mut out = Vec::new();
    let mut unknown = 0_usize;
    for (line, number) in lines.filter(|(line, _)| !line.trim().is_empty()) {
        let fields: Vec<&str> = line.split_ascii_whitespace().collect();
        let field = |i: usize| {
            let field = fields.get(i).copied();
            field.ok_or_else(|| bad(format!("line {number} has too few columns")))
        };
        let mut position = |name| -> Result<Option<u32>, CoreError> {
            if let Some(found) = known.get(name) {
                return Ok(*found);
            }
            let subject = lookup.resolve(name).map_err(&bad)?;
            unknown = unknown.saturating_add(usize::from(subject.is_none()));
            let found = subject.and_then(|s| subjects.binary_search(&s).ok());
            let found = found.and_then(|i| u32::try_from(i).ok());
            known.insert(name, found);
            Ok(found)
        };
        let pair = (position(field(first)?)?, position(field(second)?)?);
        let text = field(kinship)?;
        let value: f64 = text
            .parse()
            .map_err(|_| bad(format!("line {number}: {text:?} is no kinship")))?;
        if let (Some(a), Some(b)) = pair
            && value > 0.0
        {
            out.push((a, b, value));
        }
    }
    if unknown > 0 {
        warn!("{}: {unknown} samples are not in the store", path.display());
    }
    Ok(out)
}
