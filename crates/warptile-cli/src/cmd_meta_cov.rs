//! Parallel chunked `.cov.tsv` regional LD covariance parser for `warptile meta-gene`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

use rayon::prelude::*;
use warptile_analytics::{CovEntry, GeneSummary};
use warptile_core::CoreError;

use super::GroupKey;

/// Target byte chunk size (`4 MiB`) for parallel `.cov.tsv` parsing across `rayon` threads.
const COV_CHUNK_BYTES: usize = 4 << 20;

fn split_cov_chunks(body: &str, start_line: usize) -> Vec<(usize, &str)> {
    let bytes = body.as_bytes();
    let mut chunks = Vec::new();
    let mut pos = 0_usize;
    let mut line_no = start_line;
    while pos < bytes.len() {
        let target = pos.saturating_add(COV_CHUNK_BYTES).min(bytes.len());
        let end = if target >= bytes.len() {
            bytes.len()
        } else {
            bytes
                .get(target..)
                .unwrap_or_default()
                .iter()
                .position(|&b| b == b'\n')
                .map_or(bytes.len(), |off| {
                    target.saturating_add(off).saturating_add(1)
                })
        };
        let slice = body.get(pos..end).unwrap_or_default();
        let line_count = slice.bytes().filter(|&b| b == b'\n').count();
        chunks.push((line_no, slice));
        line_no = line_no.saturating_add(line_count);
        pos = end;
    }
    chunks
}

/// Parses a cohort's sparse `.cov.tsv` in parallel `4 MiB` line-aligned chunks and merges entries
/// into `groups` in deterministic file order.
pub(super) fn read_covariance_file(
    cov_path: &Path,
    groups: &mut BTreeMap<GroupKey, GeneSummary>,
) -> Result<(), CoreError> {
    let cov_text = fs::read_to_string(cov_path)
        .map_err(|e| CoreError::Storage(format!("{}: {e}", cov_path.display())))?;
    let trimmed_bom = cov_text.trim_start_matches('\u{feff}');
    let Some(header_end) = trimmed_bom.as_bytes().iter().position(|&b| b == b'\n') else {
        return Ok(());
    };
    let body = trimmed_bom
        .get(header_end.saturating_add(1)..)
        .unwrap_or_default();
    if body.is_empty() {
        return Ok(());
    }
    let known_keys: BTreeSet<GroupKey> = groups.keys().cloned().collect();
    let chunks = split_cov_chunks(body, 2);
    let parsed_chunks: Vec<BTreeMap<GroupKey, Vec<CovEntry>>> = chunks
        .par_iter()
        .map(|&(start_line, chunk)| parse_cov_chunk(cov_path, &known_keys, start_line, chunk))
        .collect::<Result<_, CoreError>>()?;
    for chunk_map in parsed_chunks {
        for (key, entries) in chunk_map {
            if let Some(summary) = groups.get_mut(&key) {
                summary.covariance.extend(entries);
            }
        }
    }
    Ok(())
}

fn parse_cov_chunk(
    cov_path: &Path,
    known_keys: &BTreeSet<GroupKey>,
    start_line: usize,
    chunk: &str,
) -> Result<BTreeMap<GroupKey, Vec<CovEntry>>, CoreError> {
    let mut local: BTreeMap<GroupKey, Vec<CovEntry>> = BTreeMap::new();
    for (idx, line) in chunk.lines().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let line_no = start_line.saturating_add(idx);
        let cells: Vec<&str> = trimmed.split('\t').collect();
        let [gene, _gid, mask, trait_name, var1, var2, cov_s] = cells.as_slice() else {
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
            (*mask).to_owned(),
            (*trait_name).to_owned(),
        );
        if !known_keys.contains(&key) {
            return Err(CoreError::Codec(format!(
                "{}:{line_no}: covariance row for ({gene}, {mask}, {trait_name}) has no matching summary block",
                cov_path.display()
            )));
        }
        local.entry(key).or_default().push(CovEntry {
            var1: (*var1).to_owned(),
            var2: (*var2).to_owned(),
            cov,
        });
    }
    Ok(local)
}
