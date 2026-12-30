//! `warptile meta-gene`: federated rare-variant meta-analysis (Burden, SKAT, SKAT-O, ACAT-V, and
//! multi-annotation STAAR-O) from sparse cohort summary statistics and regional LD covariance
//! matrices (`BRaVa` / `MetaSTAARlite` / `SAIGE` compatible).

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use rayon::prelude::*;
use serde_json::json;
use tracing::warn;
use warptile_analytics::{
    GeneSummary, MetaGeneMode, MetaGeneOptions, MetaGeneResult, TraitKind, cauchy_combination,
    meta_analyze_gene_checked,
};
use warptile_core::CoreError;

use crate::args_analytics::{MetaGeneArgs, MetaGeneModeArg};
use crate::cmd_analytics::finish;
use crate::output::OutputFile;

#[path = "cmd_meta_cov.rs"]
mod cov;
#[path = "cmd_meta_io.rs"]
mod io;
#[path = "cmd_meta_stream.rs"]
mod stream;
pub use self::io::format_summary_block;
use self::io::{CohortTraitMap, read_cohort_summary, select_trait_meta};

/// Companion file suffixes written by `warptile gene-test --export-summary <PREFIX>`.
pub const SUMSTATS_SUFFIX: &str = ".sumstats.tsv";
pub const COV_SUFFIX: &str = ".cov.tsv";

/// Total input size threshold (`32 MiB`) above which `meta-gene` switches automatically to
/// bounded-RSS hash-partitioned streaming (`#84.3`).
const STREAM_PARTITION_BYTES: u64 = 32 << 20;

/// Header of the exported variant score table (`BRaVa` / `MetaSTAARlite` compatible).
pub const SUMSTATS_HEADER: &str = "GENE\tGENE_ID\tMASK\tTRAIT\tTRAIT_TYPE\tCOHORT_N\tCOHORT_AN\t\
    CHROM\tPOS\tREF\tALT\tVARIANT_ID\tN\tN_CASES\tN_CONTROLS\tAC\tAN\tAF\tSCORE\tVAR\tEXCESS_4\t\
    SE\tP\tDISPERSION\tIS_CONTROL";

/// Header of the exported sparse upper-triangular regional score covariance table.
pub const COV_HEADER: &str = "GENE\tGENE_ID\tMASK\tTRAIT\tVAR1\tVAR2\tCOV\n";

/// Composite grouping key `(gene, gene_id, mask, trait)` (`#84.1`).
type GroupKey = (String, String, String, String);

/// Executes `warptile meta-gene`.
///
/// # Errors
/// Returns [`CoreError::Storage`] on unreadable files or [`CoreError::Codec`] on malformed inputs,
/// missing covariance files (without `--assume-independent`), mixed trait types, or duplicate
/// variants/covariance entries.
pub fn run_meta_gene(args: &MetaGeneArgs) -> Result<serde_json::Value, CoreError> {
    run_meta_gene_with_threshold(args, STREAM_PARTITION_BYTES)
}

/// Internal entry point allowing tests to exercise the bounded-RSS streaming path on small inputs.
pub(crate) fn run_meta_gene_with_threshold(
    args: &MetaGeneArgs,
    stream_threshold_bytes: u64,
) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let options = parse_meta_options(args)?;
    let pairs = resolve_inputs(&args.input, &args.cov, args.assume_independent)?;
    if pairs.is_empty() {
        return Err(CoreError::Codec(
            "meta-gene requires at least one --input summary prefix or TSV".to_owned(),
        ));
    }

    let total_bytes: u64 = pairs
        .iter()
        .map(|(s, c)| {
            let sb = std::fs::metadata(s).map_or(0, |m| m.len());
            let cb = c
                .as_ref()
                .map_or(0, |p| std::fs::metadata(p).map_or(0, |m| m.len()));
            sb.saturating_add(cb)
        })
        .sum();

    let (tested_count, opts) = if total_bytes > stream_threshold_bytes {
        stream::run_streaming_buckets(&pairs, total_bytes, options, args.staar_o, &args.out)?
    } else {
        let parsed: Vec<(usize, Vec<GeneSummary>, CohortTraitMap)> = pairs
            .par_iter()
            .enumerate()
            .map(|(c_idx, (sum_path, cov_path))| {
                let (summaries, trait_meta) = read_cohort_summary(sum_path, cov_path.as_deref())?;
                Ok((c_idx, summaries, trait_meta))
            })
            .collect::<Result<_, CoreError>>()?;

        let mut by_group: BTreeMap<GroupKey, Vec<(usize, GeneSummary)>> = BTreeMap::new();
        let mut cohort_traits: Vec<CohortTraitMap> = Vec::with_capacity(pairs.len());
        let mut has_annotations = false;
        let mut warned_uncalibrated_binary = false;
        for (c_idx, summaries, trait_meta) in parsed {
            let sum_path = pairs.get(c_idx).map(|(p, _)| p.as_path());
            cohort_traits.push(trait_meta);
            for s in summaries {
                if s.variants.iter().any(|v| !v.annotations.is_empty()) {
                    has_annotations = true;
                }
                if !warned_uncalibrated_binary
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
                    warned_uncalibrated_binary = true;
                }
                let key = (
                    s.gene.clone(),
                    s.gene_id.clone(),
                    s.mask.clone(),
                    s.trait_name.clone(),
                );
                by_group.entry(key).or_default().push((c_idx, s));
            }
        }

        let mut opts = options;
        if args.staar_o && has_annotations {
            opts.staar_o = true;
        }
        let results = score_group_batch(by_group, &cohort_traits, &opts)?;
        let count = results.len();
        write_meta_output(&args.out, &results, opts.staar_o)?;
        (count, opts)
    };

    let status = json!({
        "cohorts": pairs.len(),
        "gene_masks_tested": tested_count,
        "options": opts,
        "out": args.out.display().to_string(),
    });
    Ok(finish(status, started, (0, 0)))
}

fn score_group_batch(
    mut by_group: BTreeMap<GroupKey, Vec<(usize, GeneSummary)>>,
    cohort_traits: &[CohortTraitMap],
    opts: &MetaGeneOptions,
) -> Result<Vec<MetaGeneResult>, CoreError> {
    // Merge legacy missing-GENE_ID (`.`) cohorts into a unique real GENE_ID for the same
    // `(gene, mask, trait)` when unambiguous, preventing cohort splitting and N/AN inflation.
    let mut real_ids: BTreeMap<(String, String, String), std::collections::BTreeSet<String>> =
        BTreeMap::new();
    for (gene, gene_id, mask, trait_name) in by_group.keys() {
        if gene_id != "." {
            real_ids
                .entry((gene.clone(), mask.clone(), trait_name.clone()))
                .or_default()
                .insert(gene_id.clone());
        }
    }
    let merge_targets: Vec<(GroupKey, GroupKey)> = real_ids
        .into_iter()
        .filter_map(|((g, m, t), ids)| {
            if ids.len() == 1
                && let Some(only_id) = ids.into_iter().next()
            {
                let src = (g.clone(), ".".to_owned(), m.clone(), t.clone());
                if by_group.contains_key(&src) {
                    return Some((src, (g, only_id, m, t)));
                }
            }
            None
        })
        .collect();
    for (src, dst) in merge_targets {
        if let Some(mut legacy_entries) = by_group.remove(&src) {
            for (_, s) in &mut legacy_entries {
                s.gene_id.clone_from(&dst.1);
            }
            by_group.entry(dst).or_default().extend(legacy_entries);
        }
    }

    // Track every cohort already present for `(gene, mask, trait)` under ANY `gene_id` so we never
    // pad a cohort as monomorphic into a sibling `gene_id` block (which would inflate N/AN).
    let mut seen_by_gmt: BTreeMap<(String, String, String), std::collections::BTreeSet<usize>> =
        BTreeMap::new();
    for ((gene, _, mask, trait_name), cohort_entries) in &by_group {
        let set = seen_by_gmt
            .entry((gene.clone(), mask.clone(), trait_name.clone()))
            .or_default();
        for &(idx, _) in cohort_entries {
            set.insert(idx);
        }
    }

    let entries: Vec<(GroupKey, Vec<(usize, GeneSummary)>)> = by_group.into_iter().collect();
    let results = entries
        .into_par_iter()
        .map(|((gene, gene_id, mask, trait_name), cohort_entries)| {
            let mut present: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
            let mut all_blocks: Vec<GeneSummary> = Vec::with_capacity(cohort_entries.len());
            let mut is_control = false;
            for (idx, s) in cohort_entries {
                present.insert(idx);
                is_control |= s.is_control;
                all_blocks.push(s);
            }
            let any_gid_present =
                seen_by_gmt.get(&(gene.clone(), mask.clone(), trait_name.clone()));
            let gene_chrom: Option<String> = all_blocks
                .iter()
                .find_map(|s| s.variants.first().map(|v| v.chrom.clone()));
            // Include 0-variant cohorts ONLY when their `#COHORT_TRAIT` contig scope covers this
            // gene's chromosome AND that cohort is not already present under another `GENE_ID`.
            for (c_idx, tmap) in cohort_traits.iter().enumerate() {
                if !present.contains(&c_idx)
                    && !any_gid_present.is_some_and(|s| s.contains(&c_idx))
                    && let Some(metas) = tmap.get(&trait_name)
                    && let Some(meta) = select_trait_meta(metas, gene_chrom.as_deref())
                {
                    all_blocks.push(GeneSummary {
                        gene: gene.clone(),
                        gene_id: gene_id.clone(),
                        mask: mask.clone(),
                        is_control,
                        trait_name: trait_name.clone(),
                        trait_kind: meta.trait_kind,
                        cohort_n: meta.cohort_n,
                        cohort_cases: meta.cohort_cases,
                        cohort_controls: meta.cohort_controls,
                        cohort_an: meta.cohort_an,
                        dispersion: 1.0,
                        annotation_names: Vec::new(),
                        annotation_scales: Vec::new(),
                        qc_dropped_variants: Vec::new(),
                        variants: Vec::new(),
                        covariance: Vec::new(),
                    });
                }
            }
            let refs: Vec<&GeneSummary> = all_blocks.iter().collect();
            Ok(meta_analyze_gene_checked(&refs, opts)?.filter(|res| res.alleles > 0))
        })
        .collect::<Result<Vec<Option<MetaGeneResult>>, CoreError>>()?
        .into_iter()
        .flatten()
        .collect();
    Ok(results)
}

const fn meta_output_header(staar_o: bool) -> &'static str {
    if staar_o {
        "CHROM\tSTART\tEND\tGENE\tGENE_ID\tMASK\tTRAIT\tCOHORTS\tN\tN_CASES\tN_CONTROLS\t\
         ALLELES\tCOLLAPSED\tBETA\tSE\tP_BURDEN\tP_SKAT\tP_ACATV\tP_SKATO\tP\tP_STAAR_O\n"
    } else {
        "CHROM\tSTART\tEND\tGENE\tGENE_ID\tMASK\tTRAIT\tCOHORTS\tN\tN_CASES\tN_CONTROLS\t\
         ALLELES\tCOLLAPSED\tBETA\tSE\tP_BURDEN\tP_SKAT\tP_ACATV\tP_SKATO\tP\n"
    }
}

fn write_meta_output(
    out_path: &Path,
    results: &[MetaGeneResult],
    staar_o: bool,
) -> Result<(), CoreError> {
    let mut file = OutputFile::create(out_path)?;
    file.write_all(meta_output_header(staar_o).as_bytes())
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
    write_meta_batch(&mut file, out_path, results, staar_o)?;
    file.commit()
}

fn write_meta_batch(
    file: &mut OutputFile,
    out_path: &Path,
    results: &[MetaGeneResult],
    staar_o: bool,
) -> Result<(), CoreError> {
    let mut write = |text: &str| {
        file.write_all(text.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))
    };
    let mut by_gene_trait: BTreeMap<(String, String, String), Vec<&MetaGeneResult>> =
        BTreeMap::new();
    for res in results {
        write(&format_meta_row(res, staar_o))?;
        // Exclude negative-control masks (`IS_CONTROL=1`) from `MASK = ALL` omnibus (`#84.2`).
        if !res.is_control {
            by_gene_trait
                .entry((
                    res.gene.clone(),
                    res.gene_id.clone(),
                    res.trait_name.clone(),
                ))
                .or_default()
                .push(res);
        }
    }
    for group in by_gene_trait.values().filter(|g| g.len() > 1) {
        if let Some(first) = group.first() {
            let p_all = cauchy_combination(group.iter().filter_map(|r| r.p).map(|p| (p, 1.0)));
            let skato_all =
                cauchy_combination(group.iter().filter_map(|r| r.p_skato).map(|p| (p, 1.0)));
            if p_all.is_some() {
                let mut line = format!(
                    "{}\t{}\t{}\t{}\t{}\tALL\t{}\t{}\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA",
                    first.chrom,
                    first.start_1based,
                    first.end_1based,
                    first.gene,
                    first.gene_id,
                    first.trait_name,
                    first.cohorts,
                );
                push_opt(&mut line, skato_all, true);
                push_opt(&mut line, p_all, true);
                if staar_o {
                    let staar_all = cauchy_combination(
                        group
                            .iter()
                            .filter_map(|r| r.staar.and_then(|s| s.p_staar_o))
                            .map(|p| (p, 1.0)),
                    );
                    push_opt(&mut line, staar_all, true);
                }
                line.push('\n');
                write(&line)?;
            }
        }
    }
    Ok(())
}

fn format_meta_row(r: &MetaGeneResult, staar_o: bool) -> String {
    let mut line = format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        r.chrom,
        r.start_1based,
        r.end_1based,
        r.gene,
        r.gene_id,
        r.mask,
        r.trait_name,
        r.cohorts,
        r.n_total,
        r.n_cases,
        r.n_controls,
        r.alleles,
        r.collapsed,
    );
    push_opt(&mut line, r.beta, false);
    push_opt(&mut line, r.se, false);
    push_opt(&mut line, r.p_burden, true);
    push_opt(&mut line, r.p_skat, true);
    push_opt(&mut line, r.p_acatv, true);
    push_opt(&mut line, r.p_skato, true);
    push_opt(&mut line, r.p, true);
    if staar_o {
        push_opt(&mut line, r.staar.and_then(|s| s.p_staar_o), true);
    }
    line.push('\n');
    line
}

fn push_opt(out: &mut String, val: Option<f64>, scientific: bool) {
    let _ = match val {
        Some(v) if scientific => write!(out, "\t{v:.6e}"),
        Some(v) => write!(out, "\t{v:.6}"),
        None => write!(out, "\tNA"),
    };
}

fn parse_meta_options(args: &MetaGeneArgs) -> Result<MetaGeneOptions, CoreError> {
    let &[a, b] = args.weights.as_slice() else {
        return Err(CoreError::Codec("--weights takes two numbers".to_owned()));
    };
    if !(a.is_finite() && a > 0.0 && b.is_finite() && b > 0.0) {
        return Err(CoreError::Codec("--weights must be positive".to_owned()));
    }
    if !(args.max_af.is_finite() && args.max_af > 0.0 && args.max_af <= 0.5) {
        return Err(CoreError::Codec(
            "--max-af must be above 0 and at most 0.5".to_owned(),
        ));
    }
    let mode = match args.mode {
        MetaGeneModeArg::Variant => MetaGeneMode::Variant,
        MetaGeneModeArg::GeneBurden => MetaGeneMode::GeneBurden,
    };
    Ok(MetaGeneOptions {
        collapse_copies: args.collapse_copies,
        max_af: args.max_af,
        weights: [a, b],
        skat_o: true,
        staar_o: args.staar_o,
        mode,
    })
}

/// Resolves `--input` prefixes or `.tsv` paths and companion `.cov.tsv` files into `(sumstats, cov)`
/// pairs, requiring `.cov.tsv` unless `assume_independent` is explicitly enabled (`#35 B-H4`).
fn resolve_inputs(
    inputs: &[PathBuf],
    covs: &[PathBuf],
    assume_independent: bool,
) -> Result<Vec<(PathBuf, Option<PathBuf>)>, CoreError> {
    if !covs.is_empty() && covs.len() != inputs.len() {
        return Err(CoreError::Codec(format!(
            "--cov count ({}) must match --input count ({})",
            covs.len(),
            inputs.len()
        )));
    }
    let mut out = Vec::with_capacity(inputs.len());
    for (idx, path) in inputs.iter().enumerate() {
        let sum_candidate = PathBuf::from(format!("{}{SUMSTATS_SUFFIX}", path.display()));
        let (sum_path, auto_cov) = if sum_candidate.is_file() {
            let cov_candidate = PathBuf::from(format!("{}{COV_SUFFIX}", path.display()));
            (
                sum_candidate,
                cov_candidate.is_file().then_some(cov_candidate),
            )
        } else if path.is_file() {
            let s = path.display().to_string();
            let sibling = s
                .strip_suffix(SUMSTATS_SUFFIX)
                .map(|prefix| PathBuf::from(format!("{prefix}{COV_SUFFIX}")))
                .filter(|p| p.is_file());
            (path.clone(), sibling)
        } else {
            return Err(CoreError::Storage(format!(
                "summary file not found: {} (or {})",
                path.display(),
                sum_candidate.display()
            )));
        };
        let cov_path = covs.get(idx).cloned().or(auto_cov);
        if cov_path.is_none() && !assume_independent {
            return Err(CoreError::NotFound(format!(
                "missing regional LD covariance file (.cov.tsv) for {} \
                 (pass --cov or --assume-independent to run without off-diagonal LD)",
                sum_path.display()
            )));
        }
        out.push((sum_path, cov_path));
    }
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod streaming_parity_tests {
    use super::*;

    #[test]
    fn streaming_buckets_match_in_memory_meta_gene_exactly() {
        let dir = tempfile::tempdir().unwrap();
        let c1_sum = dir.path().join("c1.sumstats.tsv");
        let c1_cov = dir.path().join("c1.cov.tsv");
        let c2_sum = dir.path().join("c2.sumstats.tsv");
        let c2_cov = dir.path().join("c2.cov.tsv");
        let header = format!("{SUMSTATS_HEADER}\n");
        let rows1 = format!(
            "{header}\
             #COHORT_TRAIT\tT1\tquantitative\t500\t500\t0\t1000\tchr1\n\
             #COHORT_TRAIT\tT2\tquantitative\t500\t500\t0\t1000\tchr1\n\
             GENED\tENSG1\tM1\tT1\tquantitative\t500\t1000\tchr1\t100\tA\tG\tchr1:100:A:G\t500\t500\t0\t4\t1000\t0.004\t3.0\t4.0\t0.0\t0.5\t0.13\t1.0\t0\n\
             GENED\tENSG1\tM2\tT1\tquantitative\t500\t1000\tchr1\t120\tC\tT\tchr1:120:C:T\t500\t500\t0\t5\t1000\t0.005\t2.0\t3.0\t0.0\t0.58\t0.25\t1.0\t0\n\
             GENED\tENSG1\tCTRL\tT1\tquantitative\t500\t1000\tchr1\t140\tG\tA\tchr1:140:G:A\t500\t500\t0\t6\t1000\t0.006\t0.5\t2.0\t0.0\t0.7\t0.72\t1.0\t1\n\
             GENED\tENSG2\tM1\tT1\tquantitative\t500\t1000\tchr1\t100\tA\tG\tchr1:100:A:G\t500\t500\t0\t3\t1000\t0.003\t-2.5\t3.5\t0.0\t0.53\t0.18\t1.0\t0\n\
             G2\tENSG3\tM1\tT2\tquantitative\t500\t1000\tchr1\t500\tT\tC\tchr1:500:T:C\t500\t500\t0\t4\t1000\t0.004\t4.0\t5.0\t0.0\t0.45\t0.07\t1.0\t0\n"
        );
        let rows2 = format!(
            "{header}\
             #COHORT_TRAIT\tT1\tquantitative\t400\t400\t0\t800\tchr1\n\
             #COHORT_TRAIT\tT2\tquantitative\t400\t400\t0\t800\tchr1\n\
             GENED\tENSG1\tM1\tT1\tquantitative\t400\t800\tchr1\t100\tA\tG\tchr1:100:A:G\t400\t400\t0\t3\t800\t0.00375\t2.5\t3.2\t0.0\t0.56\t0.16\t1.0\t0\n\
             GENED\tENSG1\tM2\tT1\tquantitative\t400\t800\tchr1\t120\tC\tT\tchr1:120:C:T\t400\t400\t0\t4\t800\t0.005\t1.8\t2.6\t0.0\t0.62\t0.26\t1.0\t0\n\
             GENED\tENSG2\tM1\tT1\tquantitative\t400\t800\tchr1\t100\tA\tG\tchr1:100:A:G\t400\t400\t0\t2\t800\t0.0025\t-1.5\t2.5\t0.0\t0.63\t0.34\t1.0\t0\n"
        );
        std::fs::write(&c1_sum, rows1).unwrap();
        std::fs::write(&c1_cov, COV_HEADER).unwrap();
        std::fs::write(&c2_sum, rows2).unwrap();
        std::fs::write(&c2_cov, COV_HEADER).unwrap();

        let out_mem = dir.path().join("mem.tsv");
        let out_stream = dir.path().join("stream.tsv");
        let mk_args = |out: PathBuf| MetaGeneArgs {
            input: vec![dir.path().join("c1"), dir.path().join("c2")],
            cov: Vec::new(),
            assume_independent: false,
            out,
            max_af: 0.05,
            weights: vec![1.0, 25.0],
            collapse_copies: 1,
            staar_o: false,
            mode: MetaGeneModeArg::Variant,
        };
        run_meta_gene_with_threshold(&mk_args(out_mem.clone()), u64::MAX).unwrap();
        run_meta_gene_with_threshold(&mk_args(out_stream.clone()), 1).unwrap();

        let mut mem_lines: Vec<String> = std::fs::read_to_string(&out_mem)
            .unwrap()
            .lines()
            .map(str::to_owned)
            .collect();
        let mut stream_lines: Vec<String> = std::fs::read_to_string(&out_stream)
            .unwrap()
            .lines()
            .map(str::to_owned)
            .collect();
        assert_eq!(mem_lines.remove(0), stream_lines.remove(0));
        mem_lines.sort();
        stream_lines.sort();
        assert_eq!(mem_lines, stream_lines);
    }
}
