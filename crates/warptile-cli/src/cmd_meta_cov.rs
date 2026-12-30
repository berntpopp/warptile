//! Streaming `.cov.tsv` regional LD covariance parser for `warptile meta-gene` (`#84.1`, `#84.3`).

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use warptile_analytics::{CovEntry, GeneSummary};
use warptile_core::CoreError;

use super::GroupKey;

/// Normalizes `GENE_ID` for cross-cohort grouping: trims whitespace, maps empty/`.` to `.`, and
/// strips numeric Ensembl version suffixes (e.g. `ENSG00000000002.14` -> `ENSG00000000002`).
pub(super) fn normalize_gene_id(raw: &str) -> String {
    let s = raw.trim();
    if s.is_empty() || s == "." {
        return ".".to_owned();
    }
    if s.starts_with("ENS")
        && let Some((base, ver)) = s.rsplit_once('.')
        && !base.is_empty()
        && !ver.is_empty()
        && ver.bytes().all(|b| b.is_ascii_digit())
    {
        return base.to_owned();
    }
    s.to_owned()
}

/// Parses one non-empty, non-comment `.cov.tsv` line into `(GroupKey, CovEntry)`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed column count or non-numeric `COV`.
pub(super) fn parse_cov_line(
    cov_path: &Path,
    line_no: usize,
    trimmed: &str,
) -> Result<(GroupKey, CovEntry), CoreError> {
    let cells: Vec<&str> = trimmed.split('\t').collect();
    let [gene, gid, mask, trait_name, var1, var2, cov_s] = cells.as_slice() else {
        return Err(CoreError::Codec(format!(
            "{}:{line_no}: expected 7 columns in covariance TSV",
            cov_path.display()
        )));
    };
    let cov: f64 = cov_s.parse().map_err(|_| {
        CoreError::Codec(format!(
            "{}:{line_no}: invalid COV value",
            cov_path.display()
        ))
    })?;
    let key = (
        (*gene).to_owned(),
        normalize_gene_id(gid),
        (*mask).to_owned(),
        (*trait_name).to_owned(),
    );
    Ok((
        key,
        CovEntry {
            var1: (*var1).to_owned(),
            var2: (*var2).to_owned(),
            cov,
        },
    ))
}

/// Inserts a parsed covariance entry into `groups`, rejecting unmatched `(gene, gene_id, mask, trait)`.
///
/// # Errors
/// Returns [`CoreError::Codec`] if `key` has no matching summary block.
pub(super) fn attach_cov_entry(
    cov_path: &Path,
    line_no: usize,
    key: &GroupKey,
    entry: CovEntry,
    groups: &mut BTreeMap<GroupKey, GeneSummary>,
) -> Result<(), CoreError> {
    let Some(summary) = groups.get_mut(key) else {
        return Err(CoreError::Codec(format!(
            "{}:{line_no}: covariance row for ({}, {}, {}, {}) has no matching summary block",
            cov_path.display(),
            key.0,
            key.1,
            key.2,
            key.3,
        )));
    };
    summary.covariance.push(entry);
    Ok(())
}

/// Streams a cohort's sparse `.cov.tsv` line-by-line via [`BufReader`] and attaches entries into
/// `groups` without loading the full file into memory (`#84.3`).
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors or [`CoreError::Codec`] on malformed/unmatched rows.
pub(super) fn read_covariance_file(
    cov_path: &Path,
    groups: &mut BTreeMap<GroupKey, GeneSummary>,
) -> Result<(), CoreError> {
    let file = File::open(cov_path)
        .map_err(|e| CoreError::Storage(format!("{}: {e}", cov_path.display())))?;
    let mut reader = BufReader::with_capacity(64 * 1024, file);
    let mut line = String::new();
    // Skip header line.
    let header_bytes = reader
        .read_line(&mut line)
        .map_err(|e| CoreError::Storage(format!("{}: {e}", cov_path.display())))?;
    if header_bytes == 0 {
        return Ok(());
    }
    let mut line_no = 1_usize;
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| CoreError::Storage(format!("{}: {e}", cov_path.display())))?;
        if n == 0 {
            break;
        }
        line_no = line_no.saturating_add(1);
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let (key, entry) = parse_cov_line(cov_path, line_no, trimmed)?;
        attach_cov_entry(cov_path, line_no, &key, entry, groups)?;
    }
    Ok(())
}
