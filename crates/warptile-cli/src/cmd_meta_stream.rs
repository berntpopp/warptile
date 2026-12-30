//! Bounded-memory hash-partitioned streaming execution for `warptile meta-gene` (`#84.3`).
//!
//! When total cohort summary + covariance input size exceeds the in-memory threshold, rows are
//! partitioned by deterministic FNV-1a hash of `(gene, gene_id, trait_name)` into `B` temporary
//! bucket files (`2 <= B <= 64`). Because all masks and all cohorts for a `(gene, gene_id, trait)`
//! land in the same bucket—and each cohort's sumstats precede its covariance lines—each bucket is
//! loaded, scored in parallel via Rayon, written (including `MASK = ALL` omnibus rows), and freed
//! before moving to the next bucket, keeping peak RSS bounded independent of total trait × gene
//! count.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write as _};
use std::path::{Path, PathBuf};

use tracing::warn;
use warptile_analytics::{GeneSummary, MetaGeneOptions, TraitKind};
use warptile_core::CoreError;

use super::cov::{attach_cov_entry, parse_cov_line};
use super::io::{
    CohortTraitMap, SumstatsCols, attach_qc_dropped, parse_cohort_trait_line,
    parse_qc_dropped_line, parse_sumstats_row,
};
use super::{GroupKey, meta_output_header, score_group_batch, write_meta_batch};
use crate::output::OutputFile;

/// Target raw input bytes per streaming bucket (`32 MiB`).
const TARGET_BUCKET_BYTES: u64 = 32 << 20;
/// Maximum open bucket spool files (keeps FD count and write-buffer RAM tiny).
const MAX_STREAM_BUCKETS: usize = 64;

/// Deterministic 64-bit FNV-1a bucket assignment for `(gene, gene_id, trait_name)`.
fn bucket_of(gene: &str, gene_id: &str, trait_name: &str, buckets: usize) -> usize {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for part in [
        gene.as_bytes(),
        b"\0",
        gene_id.as_bytes(),
        b"\0",
        trait_name.as_bytes(),
    ] {
        for &b in part {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0100_0000_01b3);
        }
    }
    let denom = u64::try_from(buckets.max(1)).unwrap_or(1);
    usize::try_from(h % denom).unwrap_or(0)
}

/// Runs `meta-gene` in bounded-RSS streaming mode across `num_buckets` hash-partitioned temp files.
///
/// Returns `(gene_masks_tested, effective_options)`.
#[allow(clippy::too_many_lines)]
pub(super) fn run_streaming_buckets(
    pairs: &[(PathBuf, Option<PathBuf>)],
    total_bytes: u64,
    options: MetaGeneOptions,
    want_staar_o: bool,
    out_path: &Path,
) -> Result<(usize, MetaGeneOptions), CoreError> {
    let n_buckets = usize::try_from((total_bytes / TARGET_BUCKET_BYTES).clamp(2, 64))
        .unwrap_or(MAX_STREAM_BUCKETS)
        .min(MAX_STREAM_BUCKETS);
    let tmp_dir = tempfile::tempdir()
        .map_err(|e| CoreError::Storage(format!("create meta-gene spool dir: {e}")))?;
    let mut bucket_paths: Vec<PathBuf> = Vec::with_capacity(n_buckets);
    let mut writers: Vec<BufWriter<File>> = Vec::with_capacity(n_buckets);
    for b in 0..n_buckets {
        let p = tmp_dir.path().join(format!("bucket_{b:02}.tsv"));
        let f = File::create(&p)
            .map_err(|e| CoreError::Storage(format!("create {}: {e}", p.display())))?;
        bucket_paths.push(p);
        writers.push(BufWriter::with_capacity(32 * 1024, f));
    }

    let mut cohort_cols: Vec<SumstatsCols> = Vec::with_capacity(pairs.len());
    let mut cohort_traits: Vec<CohortTraitMap> = Vec::with_capacity(pairs.len());
    let mut has_annotations = false;

    // Pass 1: stream every cohort's sumstats + cov line-by-line into hash buckets (O(1) RAM).
    for (c_idx, (sum_path, cov_path)) in pairs.iter().enumerate() {
        let file = File::open(sum_path)
            .map_err(|e| CoreError::Storage(format!("{}: {e}", sum_path.display())))?;
        let mut reader = BufReader::with_capacity(64 * 1024, file);
        let mut line = String::new();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| CoreError::Storage(format!("{}: {e}", sum_path.display())))?;
        if n == 0 {
            return Err(CoreError::Codec(format!(
                "{}: empty summary file",
                sum_path.display()
            )));
        }
        let header = line
            .trim_start_matches('\u{feff}')
            .trim_end_matches(['\r', '\n']);
        let cols = SumstatsCols::parse(header, sum_path)?;
        if !cols.anno_cols.is_empty() {
            has_annotations = true;
        }
        let mut trait_meta = CohortTraitMap::new();
        let mut line_no = 1_usize;
        loop {
            line.clear();
            let bytes = reader
                .read_line(&mut line)
                .map_err(|e| CoreError::Storage(format!("{}: {e}", sum_path.display())))?;
            if bytes == 0 {
                break;
            }
            line_no = line_no.saturating_add(1);
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if let Some(rest) = trimmed.strip_prefix("#COHORT_TRAIT\t") {
                parse_cohort_trait_line(rest, sum_path, line_no, &mut trait_meta)?;
                continue;
            }
            if let Some(rest) = trimmed.strip_prefix("#QC_DROPPED\t") {
                if let Some((key, _)) = parse_qc_dropped_line(rest) {
                    let b = bucket_of(&key.0, &key.1, &key.3, n_buckets);
                    if let Some(w) = writers.get_mut(b) {
                        writeln!(w, "{c_idx}\tQ\t{line_no}\t{rest}")
                            .map_err(|e| CoreError::Storage(format!("write spool: {e}")))?;
                    }
                }
                continue;
            }
            if trimmed.starts_with('#') {
                continue;
            }
            let cells: Vec<&str> = trimmed.split('\t').collect();
            let gene = cells.get(cols.gene).copied().ok_or_else(|| {
                CoreError::Codec(format!("{}:{line_no}: too few columns", sum_path.display()))
            })?;
            let gid = cols
                .gene_id
                .and_then(|i| cells.get(i).copied())
                .unwrap_or(".");
            let tname = cols
                .trait_name
                .and_then(|i| cells.get(i).copied())
                .unwrap_or("trait");
            let b = bucket_of(gene, gid, tname, n_buckets);
            if let Some(w) = writers.get_mut(b) {
                writeln!(w, "{c_idx}\tS\t{line_no}\t{trimmed}")
                    .map_err(|e| CoreError::Storage(format!("write spool: {e}")))?;
            }
        }
        cohort_cols.push(cols);
        cohort_traits.push(trait_meta);

        if let Some(cp) = cov_path {
            let cf =
                File::open(cp).map_err(|e| CoreError::Storage(format!("{}: {e}", cp.display())))?;
            let mut creader = BufReader::with_capacity(64 * 1024, cf);
            line.clear();
            let hn = creader
                .read_line(&mut line)
                .map_err(|e| CoreError::Storage(format!("{}: {e}", cp.display())))?;
            if hn > 0 {
                let mut cov_line_no = 1_usize;
                loop {
                    line.clear();
                    let bytes = creader
                        .read_line(&mut line)
                        .map_err(|e| CoreError::Storage(format!("{}: {e}", cp.display())))?;
                    if bytes == 0 {
                        break;
                    }
                    cov_line_no = cov_line_no.saturating_add(1);
                    let trimmed = line.trim();
                    if trimmed.is_empty() || trimmed.starts_with('#') {
                        continue;
                    }
                    let cells: Vec<&str> = trimmed.split('\t').collect();
                    let (Some(&gene), Some(&gid), Some(&tname)) =
                        (cells.first(), cells.get(1), cells.get(3))
                    else {
                        return Err(CoreError::Codec(format!(
                            "{}:{cov_line_no}: expected 7 columns in covariance TSV",
                            cp.display()
                        )));
                    };
                    let b = bucket_of(gene, gid, tname, n_buckets);
                    if let Some(w) = writers.get_mut(b) {
                        writeln!(w, "{c_idx}\tC\t{cov_line_no}\t{trimmed}")
                            .map_err(|e| CoreError::Storage(format!("write spool: {e}")))?;
                    }
                }
            }
        }
    }
    for mut w in writers {
        w.flush()
            .map_err(|e| CoreError::Storage(format!("flush spool: {e}")))?;
    }

    let mut opts = options;
    if want_staar_o && has_annotations {
        opts.staar_o = true;
    }

    let mut out_file = OutputFile::create(out_path)?;
    out_file
        .write_all(meta_output_header(opts.staar_o).as_bytes())
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;

    let mut warned_cohorts = vec![false; pairs.len()];
    let mut total_tested = 0_usize;

    // Pass 2: load one bucket at a time, score in parallel, write rows + MASK=ALL, and drop.
    for b_path in &bucket_paths {
        let mut cohort_groups: Vec<BTreeMap<GroupKey, GeneSummary>> =
            (0..pairs.len()).map(|_| BTreeMap::new()).collect();
        let mut cohort_qc: Vec<BTreeMap<GroupKey, Vec<String>>> =
            (0..pairs.len()).map(|_| BTreeMap::new()).collect();
        let mut attached_qc = vec![false; pairs.len()];

        let bf = File::open(b_path)
            .map_err(|e| CoreError::Storage(format!("open {}: {e}", b_path.display())))?;
        let mut reader = BufReader::with_capacity(64 * 1024, bf);
        let mut line = String::new();
        loop {
            line.clear();
            let n = reader
                .read_line(&mut line)
                .map_err(|e| CoreError::Storage(format!("read {}: {e}", b_path.display())))?;
            if n == 0 {
                break;
            }
            let raw = line.trim_end_matches(['\r', '\n']);
            let mut parts = raw.splitn(4, '\t');
            let (Some(c_s), Some(tag), Some(ln_s), Some(payload)) =
                (parts.next(), parts.next(), parts.next(), parts.next())
            else {
                continue;
            };
            let (Ok(c_idx), Ok(line_no)) = (c_s.parse::<usize>(), ln_s.parse::<usize>()) else {
                continue;
            };
            let (Some((sum_path, cov_path)), Some(cols), Some(groups)) = (
                pairs.get(c_idx),
                cohort_cols.get(c_idx),
                cohort_groups.get_mut(c_idx),
            ) else {
                continue;
            };
            match tag {
                "S" => parse_sumstats_row(payload, line_no, sum_path, cols, groups)?,
                "Q" => {
                    if let Some((key, vid)) = parse_qc_dropped_line(payload)
                        && let Some(qc_map) = cohort_qc.get_mut(c_idx)
                    {
                        qc_map.entry(key).or_default().push(vid);
                    }
                }
                "C" => {
                    if let Some(done) = attached_qc.get_mut(c_idx)
                        && !*done
                    {
                        *done = true;
                        if let (Some(qc_map), Some(tmeta)) =
                            (cohort_qc.get_mut(c_idx), cohort_traits.get(c_idx))
                        {
                            attach_qc_dropped(std::mem::take(qc_map), tmeta, groups);
                        }
                    }
                    let cp = cov_path.as_deref().unwrap_or(sum_path.as_path());
                    let (key, entry) = parse_cov_line(cp, line_no, payload)?;
                    attach_cov_entry(cp, line_no, &key, entry, groups)?;
                }
                _ => {}
            }
        }
        for c_idx in 0..pairs.len() {
            if let (Some(done), Some(qc_map), Some(tmeta), Some(groups)) = (
                attached_qc.get_mut(c_idx),
                cohort_qc.get_mut(c_idx),
                cohort_traits.get(c_idx),
                cohort_groups.get_mut(c_idx),
            ) && !*done
            {
                *done = true;
                attach_qc_dropped(std::mem::take(qc_map), tmeta, groups);
            }
        }

        let mut by_group: BTreeMap<GroupKey, Vec<(usize, GeneSummary)>> = BTreeMap::new();
        for (c_idx, groups) in cohort_groups.into_iter().enumerate() {
            let sum_path = pairs.get(c_idx).map(|(p, _)| p.as_path());
            for (key, s) in groups {
                if let Some(warned) = warned_cohorts.get_mut(c_idx)
                    && !*warned
                    && s.trait_kind == TraitKind::CaseControl
                    && s.cohort_n > 0
                    && s.cohort_cases.min(s.cohort_controls).saturating_mul(10) <= s.cohort_n
                    && s.variants.iter().all(|v| v.excess_4 == 0.0)
                {
                    if let Some(p) = sum_path {
                        warn!(
                            "{}: severely imbalanced binary summary lacks EXCESS_4 kurtosis terms; \
                             SKAT/SKAT-O tails may be anti-conservative",
                            p.display()
                        );
                    }
                    *warned = true;
                }
                by_group.entry(key).or_default().push((c_idx, s));
            }
        }

        let results = score_group_batch(by_group, &cohort_traits, &opts)?;
        total_tested = total_tested.saturating_add(results.len());
        write_meta_batch(&mut out_file, out_path, &results, opts.staar_o)?;
        let _ = fs::remove_file(b_path);
    }

    out_file.commit()?;
    Ok((total_tested, opts))
}
