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
    GeneSummary, MetaGeneOptions, MetaGeneResult, TraitKind, cauchy_combination,
    meta_analyze_gene_checked,
};
use warptile_core::CoreError;

use crate::args_analytics::MetaGeneArgs;
use crate::cmd_analytics::finish;
use crate::output::OutputFile;

#[path = "cmd_meta_cov.rs"]
mod cov;
#[path = "cmd_meta_io.rs"]
mod io;
pub use self::io::format_summary_block;
use self::io::{CohortTraitMap, read_cohort_summary, select_trait_meta};

/// Companion file suffixes written by `warptile gene-test --export-summary <PREFIX>`.
pub const SUMSTATS_SUFFIX: &str = ".sumstats.tsv";
pub const COV_SUFFIX: &str = ".cov.tsv";

/// Header of the exported variant score table (`BRaVa` / `MetaSTAARlite` compatible).
pub const SUMSTATS_HEADER: &str = "GENE\tGENE_ID\tMASK\tTRAIT\tTRAIT_TYPE\tCOHORT_N\tCOHORT_AN\t\
    CHROM\tPOS\tREF\tALT\tVARIANT_ID\tN\tN_CASES\tN_CONTROLS\tAC\tAN\tAF\tSCORE\tVAR\tEXCESS_4\t\
    SE\tP\tDISPERSION";

/// Header of the exported sparse upper-triangular regional score covariance table.
pub const COV_HEADER: &str = "GENE\tGENE_ID\tMASK\tTRAIT\tVAR1\tVAR2\tCOV\n";

/// Composite grouping key `(gene, mask, trait)`.
type GroupKey = (String, String, String);

/// Executes `warptile meta-gene`.
///
/// # Errors
/// Returns [`CoreError::Storage`] on unreadable files or [`CoreError::Codec`] on malformed inputs,
/// missing covariance files (without `--assume-independent`), mixed trait types, or duplicate
/// variants/covariance entries.
#[allow(clippy::too_many_lines)]
pub fn run_meta_gene(args: &MetaGeneArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let options = parse_meta_options(args)?;
    let pairs = resolve_inputs(&args.input, &args.cov, args.assume_independent)?;
    if pairs.is_empty() {
        return Err(CoreError::Codec(
            "meta-gene requires at least one --input summary prefix or TSV".to_owned(),
        ));
    }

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
            let key = (s.gene.clone(), s.mask.clone(), s.trait_name.clone());
            by_group.entry(key).or_default().push((c_idx, s));
        }
    }

    let mut opts = options;
    if args.staar_o && has_annotations {
        opts.staar_o = true;
    }

    let group_list: Vec<(&GroupKey, &Vec<(usize, GeneSummary)>)> = by_group.iter().collect();
    let results: Vec<MetaGeneResult> = group_list
        .par_iter()
        .map(|((gene, mask, trait_name), entries)| {
            let mut all_blocks: Vec<GeneSummary> = entries.iter().map(|(_, s)| s.clone()).collect();
            let present: std::collections::BTreeSet<usize> =
                entries.iter().map(|&(idx, _)| idx).collect();
            let gene_id = all_blocks
                .first()
                .map_or_else(|| ".".to_owned(), |s| s.gene_id.clone());
            let gene_chrom: Option<String> = all_blocks
                .iter()
                .find_map(|s| s.variants.first().map(|v| v.chrom.clone()));
            // Include 0-variant cohorts ONLY when their `#COHORT_TRAIT` contig scope covers this
            // gene's chromosome (preventing N/AN inflation across per-chromosome inputs, `#65 H5`).
            for (c_idx, tmap) in cohort_traits.iter().enumerate() {
                if !present.contains(&c_idx)
                    && let Some(metas) = tmap.get(trait_name)
                    && let Some(meta) = select_trait_meta(metas, gene_chrom.as_deref())
                {
                    all_blocks.push(GeneSummary {
                        gene: gene.clone(),
                        gene_id: gene_id.clone(),
                        mask: mask.clone(),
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
            Ok(meta_analyze_gene_checked(&refs, &opts)?.filter(|res| res.alleles > 0))
        })
        .collect::<Result<Vec<Option<MetaGeneResult>>, CoreError>>()?
        .into_iter()
        .flatten()
        .collect();

    write_meta_output(&args.out, &results, opts.staar_o)?;
    let status = json!({
        "cohorts": pairs.len(),
        "gene_masks_tested": results.len(),
        "options": opts,
        "out": args.out.display().to_string(),
    });
    Ok(finish(status, started, (0, 0)))
}

fn write_meta_output(
    out_path: &Path,
    results: &[MetaGeneResult],
    staar_o: bool,
) -> Result<(), CoreError> {
    let mut file = OutputFile::create(out_path)?;
    let mut write = |text: &str| {
        file.write_all(text.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))
    };
    let header = if staar_o {
        "CHROM\tSTART\tEND\tGENE\tGENE_ID\tMASK\tTRAIT\tCOHORTS\tN\tN_CASES\tN_CONTROLS\t\
         ALLELES\tCOLLAPSED\tBETA\tSE\tP_BURDEN\tP_SKAT\tP_ACATV\tP_SKATO\tP\tP_STAAR_O\n"
    } else {
        "CHROM\tSTART\tEND\tGENE\tGENE_ID\tMASK\tTRAIT\tCOHORTS\tN\tN_CASES\tN_CONTROLS\t\
         ALLELES\tCOLLAPSED\tBETA\tSE\tP_BURDEN\tP_SKAT\tP_ACATV\tP_SKATO\tP\n"
    };
    write(header)?;

    let mut by_gene_trait: BTreeMap<(String, String), Vec<&MetaGeneResult>> = BTreeMap::new();
    for res in results {
        write(&format_meta_row(res, staar_o))?;
        by_gene_trait
            .entry((res.gene.clone(), res.trait_name.clone()))
            .or_default()
            .push(res);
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
    file.commit()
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
    Ok(MetaGeneOptions {
        collapse_copies: args.collapse_copies,
        max_af: args.max_af,
        weights: [a, b],
        skat_o: true,
        staar_o: args.staar_o,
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
