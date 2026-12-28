//! `warptile meta-gene`: federated rare-variant meta-analysis (Burden, SKAT, SKAT-O, ACAT-V, and
//! multi-annotation STAAR-O) from sparse cohort summary statistics and regional LD covariance
//! matrices (`BRaVa` / `MetaSTAARlite` compatible).

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use serde_json::json;
use warptile_catalog::{
    CovEntry, GeneSummary, MetaGeneOptions, MetaGeneResult, VariantSummary, cauchy_combination,
    meta_analyze_gene,
};
use warptile_core::CoreError;

use crate::args_analytics::MetaGeneArgs;
use crate::cmd_analytics::finish;
use crate::output::OutputFile;

/// Companion file suffixes written by `warptile gene-test --export-summary <PREFIX>`.
pub const SUMSTATS_SUFFIX: &str = ".sumstats.tsv";
pub const COV_SUFFIX: &str = ".cov.tsv";

/// Header of the exported variant score table (`BRaVa` / `MetaSTAARlite` compatible).
pub const SUMSTATS_HEADER: &str = "GENE\tGENE_ID\tMASK\tTRAIT\tCHROM\tPOS\tREF\tALT\tVARIANT_ID\t\
    N\tN_CASES\tN_CONTROLS\tAC\tAN\tAF\tSCORE\tVAR\tSE\tP\tDISPERSION";

/// Header of the exported sparse upper-triangular regional score covariance table.
pub const COV_HEADER: &str = "GENE\tGENE_ID\tMASK\tTRAIT\tVAR1\tVAR2\tCOV\n";

/// Composite grouping key `(gene, mask, trait)`.
type GroupKey = (String, String, String);

/// Executes `warptile meta-gene`.
///
/// # Errors
/// Returns [`CoreError::Storage`] on unreadable files or [`CoreError::Codec`] on malformed inputs.
pub fn run_meta_gene(args: &MetaGeneArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let options = parse_meta_options(args)?;
    let pairs = resolve_inputs(&args.input, &args.cov)?;
    if pairs.is_empty() {
        return Err(CoreError::Codec(
            "meta-gene requires at least one --input summary prefix or TSV".to_owned(),
        ));
    }

    let mut by_group: BTreeMap<GroupKey, Vec<GeneSummary>> = BTreeMap::new();
    let mut has_annotations = false;
    for (sum_path, cov_path) in &pairs {
        let summaries = read_cohort_summary(sum_path, cov_path.as_deref())?;
        for s in summaries {
            if s.variants.iter().any(|v| !v.annotations.is_empty()) {
                has_annotations = true;
            }
            let key = (s.gene.clone(), s.mask.clone(), s.trait_name.clone());
            by_group.entry(key).or_default().push(s);
        }
    }

    let mut opts = options;
    if args.staar_o && has_annotations {
        opts.staar_o = true;
    }

    let mut results: Vec<MetaGeneResult> = Vec::with_capacity(by_group.len());
    for summaries in by_group.values() {
        let refs: Vec<&GeneSummary> = summaries.iter().collect();
        if let Some(res) = meta_analyze_gene(&refs, &opts)
            && res.alleles > 0
        {
            results.push(res);
        }
    }

    let mut file = OutputFile::create(&args.out)?;
    let mut write = |text: &str| {
        file.write_all(text.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", args.out.display())))
    };
    let header = if opts.staar_o {
        "CHROM\tSTART\tEND\tGENE\tGENE_ID\tMASK\tTRAIT\tCOHORTS\tN\tN_CASES\tN_CONTROLS\t\
         ALLELES\tCOLLAPSED\tBETA\tSE\tP_BURDEN\tP_SKAT\tP_ACATV\tP_SKATO\tP\tP_STAAR_O\n"
    } else {
        "CHROM\tSTART\tEND\tGENE\tGENE_ID\tMASK\tTRAIT\tCOHORTS\tN\tN_CASES\tN_CONTROLS\t\
         ALLELES\tCOLLAPSED\tBETA\tSE\tP_BURDEN\tP_SKAT\tP_ACATV\tP_SKATO\tP\n"
    };
    write(header)?;

    let mut by_gene_trait: BTreeMap<(String, String), Vec<&MetaGeneResult>> = BTreeMap::new();
    for res in &results {
        write(&format_meta_row(res, opts.staar_o))?;
        by_gene_trait
            .entry((res.gene.clone(), res.trait_name.clone()))
            .or_default()
            .push(res);
    }
    // Emit combined ALL row when a gene has multiple masks for the same trait.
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
                if opts.staar_o {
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
    file.commit()?;

    let status = json!({
        "cohorts": pairs.len(),
        "gene_masks_tested": results.len(),
        "options": opts,
        "out": args.out.display().to_string(),
    });
    Ok(finish(status, started, (0, 0)))
}

/// Formats one [`GeneSummary`] into `(sumstats_lines, cov_lines)` for `--export-summary`.
pub fn format_summary_block(summary: &GeneSummary, n_anno_cols: usize) -> (String, String) {
    let mut sum_text = String::new();
    for v in &summary.variants {
        let af = if v.an > 0 {
            #[allow(clippy::cast_precision_loss)]
            {
                v.ac as f64 / v.an as f64
            }
        } else {
            0.0
        };
        let se = if v.variance > 0.0 {
            v.variance.sqrt().recip()
        } else {
            f64::NAN
        };
        let z2 = if v.variance > 0.0 {
            v.score * v.score / v.variance
        } else {
            0.0
        };
        let p = chi_sq_1_tail_approx(z2);
        let _ = write!(
            sum_text,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{af:.8e}\t{:.12e}\t{:.12e}\t{se:.8e}\t{p:.6e}\t{:.12e}",
            summary.gene,
            summary.gene_id,
            summary.mask,
            summary.trait_name,
            v.chrom,
            v.pos_1based,
            v.ref_allele,
            v.alt_allele,
            v.variant_id,
            v.n,
            v.n_cases,
            v.n_controls,
            v.ac,
            v.an,
            v.score,
            v.variance,
            summary.dispersion,
        );
        for idx in 0..n_anno_cols {
            match v.annotations.get(idx).copied().flatten() {
                Some(val) => {
                    let _ = write!(sum_text, "\t{val:.6}");
                }
                None => sum_text.push_str("\tNA"),
            }
        }
        sum_text.push('\n');
    }
    let mut cov_text = String::new();
    for c in &summary.covariance {
        let _ = writeln!(
            cov_text,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.12e}",
            summary.gene, summary.gene_id, summary.mask, summary.trait_name, c.var1, c.var2, c.cov,
        );
    }
    (sum_text, cov_text)
}

fn chi_sq_1_tail_approx(x: f64) -> f64 {
    if !x.is_finite() || x <= 0.0 {
        return 1.0;
    }
    let z = (0.5 * x).sqrt();
    let front = (-z * z).exp() / std::f64::consts::PI.sqrt();
    if z < 2.0 {
        let (mut term, mut sum, mut odd) = (z, z, 1.0);
        while term > 1e-16 * sum {
            odd += 2.0;
            term *= 2.0 * z * z / odd;
            sum += term;
        }
        (-2.0 * front).mul_add(sum, 1.0).clamp(0.0, 1.0)
    } else {
        let tail = (1..=80_u32)
            .rev()
            .fold(z, |acc, k| z + 0.5 * f64::from(k) / acc);
        (front / tail).clamp(0.0, 1.0)
    }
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

/// Resolves `--input` prefixes or `.tsv` paths and optional `--cov` files into `(sumstats, cov)` pairs.
fn resolve_inputs(
    inputs: &[PathBuf],
    covs: &[PathBuf],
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
        out.push((sum_path, cov_path));
    }
    Ok(out)
}

/// Column indices parsed from a summary-statistics TSV header.
struct SumstatsCols {
    gene: usize,
    gene_id: Option<usize>,
    mask: Option<usize>,
    trait_name: Option<usize>,
    chrom: usize,
    pos: usize,
    ref_allele: usize,
    alt_allele: usize,
    vid: Option<usize>,
    n: Option<usize>,
    cases: Option<usize>,
    ctrls: Option<usize>,
    ac: usize,
    col_an: Option<usize>,
    score: usize,
    var: usize,
    disp: Option<usize>,
    anno_cols: Vec<usize>,
}

impl SumstatsCols {
    fn parse(header_line: &str, sum_path: &Path) -> Result<Self, CoreError> {
        let cols: Vec<&str> = header_line.split('\t').map(str::trim).collect();
        let find_col = |aliases: &[&str]| -> Option<usize> {
            cols.iter()
                .position(|c| aliases.iter().any(|a| c.eq_ignore_ascii_case(a)))
        };
        let req = |aliases: &[&str], label: &str| -> Result<usize, CoreError> {
            find_col(aliases).ok_or_else(|| {
                CoreError::Codec(format!(
                    "{}: missing required column {label}",
                    sum_path.display()
                ))
            })
        };
        Ok(Self {
            gene: req(&["GENE", "GROUP", "SET"], "GENE")?,
            gene_id: find_col(&["GENE_ID"]),
            mask: find_col(&["MASK", "ANNO", "CATEGORY"]),
            trait_name: find_col(&["TRAIT", "PHENO"]),
            chrom: req(&["CHROM", "CHR"], "CHROM")?,
            pos: req(&["POS", "BP", "POS_1BASED"], "POS")?,
            ref_allele: req(&["REF", "NEA", "ALLELE1", "A1"], "REF")?,
            alt_allele: req(&["ALT", "EA", "ALLELE2", "A2"], "ALT")?,
            vid: find_col(&["VARIANT_ID", "MARKERID", "SNP"]),
            n: find_col(&["N", "N_TOTAL"]),
            cases: find_col(&["N_CASES", "CASES"]),
            ctrls: find_col(&["N_CONTROLS", "CONTROLS"]),
            ac: req(&["AC", "MAC"], "AC")?,
            col_an: find_col(&["AN"]),
            score: req(&["SCORE", "STAT", "U"], "SCORE")?,
            var: req(&["VAR", "SCORE_VAR", "V"], "VAR")?,
            disp: find_col(&["DISPERSION", "SIGMA2"]),
            anno_cols: cols
                .iter()
                .enumerate()
                .filter_map(|(i, name)| name.starts_with("ANNO_").then_some(i))
                .collect(),
        })
    }
}

/// Reads one cohort's `sumstats.tsv` (supporting Warptile, `BRaVa`, and `MetaSTAARlite` column
/// aliases) and optional sparse `cov.tsv`.
fn read_cohort_summary(
    sum_path: &Path,
    cov_path: Option<&Path>,
) -> Result<Vec<GeneSummary>, CoreError> {
    let text = fs::read_to_string(sum_path)
        .map_err(|e| CoreError::Storage(format!("{}: {e}", sum_path.display())))?;
    let mut lines = text.trim_start_matches('\u{feff}').lines();
    let header_line = lines
        .next()
        .ok_or_else(|| CoreError::Codec(format!("{}: empty summary file", sum_path.display())))?;
    let cols = SumstatsCols::parse(header_line, sum_path)?;
    let mut groups: BTreeMap<GroupKey, GeneSummary> = BTreeMap::new();
    for (line_idx, line) in lines.enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        parse_sumstats_row(
            trimmed,
            line_idx.saturating_add(2),
            sum_path,
            &cols,
            &mut groups,
        )?;
    }
    if let Some(cov_path) = cov_path {
        read_covariance_file(cov_path, &mut groups)?;
    }
    Ok(groups.into_values().collect())
}

fn parse_sumstats_row(
    trimmed: &str,
    line_no: usize,
    sum_path: &Path,
    c: &SumstatsCols,
    groups: &mut BTreeMap<GroupKey, GeneSummary>,
) -> Result<(), CoreError> {
    let cells: Vec<&str> = trimmed.split('\t').collect();
    let cell = |idx: usize| -> Result<&str, CoreError> {
        cells.get(idx).copied().ok_or_else(|| {
            CoreError::Codec(format!("{}:{line_no}: too few columns", sum_path.display()))
        })
    };
    let gene = cell(c.gene)?.to_owned();
    let gene_id = c
        .gene_id
        .and_then(|i| cells.get(i).copied())
        .unwrap_or(".")
        .to_owned();
    let mask = c
        .mask
        .and_then(|i| cells.get(i).copied())
        .unwrap_or("all")
        .to_owned();
    let trait_name = c
        .trait_name
        .and_then(|i| cells.get(i).copied())
        .unwrap_or("trait")
        .to_owned();
    let chrom = cell(c.chrom)?.to_owned();
    let pos_1based: u32 = cell(c.pos)?
        .parse()
        .map_err(|_| CoreError::Codec(format!("{}:{line_no}: invalid POS", sum_path.display())))?;
    let ref_allele = cell(c.ref_allele)?.to_owned();
    let alt_allele = cell(c.alt_allele)?.to_owned();
    let variant_id = c
        .vid
        .and_then(|i| cells.get(i).copied())
        .filter(|s| !s.is_empty() && *s != ".")
        .map_or_else(
            || format!("{chrom}:{pos_1based}:{ref_allele}:{alt_allele}"),
            str::to_owned,
        );
    let n: u64 =
        c.n.and_then(|i| cells.get(i).and_then(|s| s.parse().ok()))
            .unwrap_or(0);
    let n_cases: u64 = c
        .cases
        .and_then(|i| cells.get(i).and_then(|s| s.parse().ok()))
        .unwrap_or(n);
    let n_controls: u64 = c
        .ctrls
        .and_then(|i| cells.get(i).and_then(|s| s.parse().ok()))
        .unwrap_or(0);
    let ac: u64 = cell(c.ac)?
        .parse()
        .map_err(|_| CoreError::Codec(format!("{}:{line_no}: invalid AC", sum_path.display())))?;
    let an: u64 = c
        .col_an
        .and_then(|i| cells.get(i).and_then(|s| s.parse().ok()))
        .unwrap_or_else(|| n.saturating_mul(2));
    let score: f64 = cell(c.score)?.parse().map_err(|_| {
        CoreError::Codec(format!("{}:{line_no}: invalid SCORE", sum_path.display()))
    })?;
    let variance: f64 = cell(c.var)?
        .parse()
        .map_err(|_| CoreError::Codec(format!("{}:{line_no}: invalid VAR", sum_path.display())))?;
    let dispersion: f64 = c
        .disp
        .and_then(|i| cells.get(i).and_then(|s| s.parse().ok()))
        .unwrap_or(1.0);
    let annotations: Vec<Option<f64>> = c
        .anno_cols
        .iter()
        .map(|&i| {
            cells
                .get(i)
                .and_then(|s| s.parse::<f64>().ok())
                .filter(|v| v.is_finite())
        })
        .collect();
    let key = (gene.clone(), mask.clone(), trait_name.clone());
    let entry = groups.entry(key).or_insert_with(|| GeneSummary {
        gene,
        gene_id,
        mask,
        trait_name,
        dispersion,
        variants: Vec::new(),
        covariance: Vec::new(),
    });
    entry.variants.push(VariantSummary {
        variant_id,
        chrom,
        pos_1based,
        ref_allele,
        alt_allele,
        n,
        n_cases,
        n_controls,
        ac,
        an,
        score,
        variance,
        annotations,
    });
    Ok(())
}

fn read_covariance_file(
    cov_path: &Path,
    groups: &mut BTreeMap<GroupKey, GeneSummary>,
) -> Result<(), CoreError> {
    let cov_text = fs::read_to_string(cov_path)
        .map_err(|e| CoreError::Storage(format!("{}: {e}", cov_path.display())))?;
    let mut cov_lines = cov_text.trim_start_matches('\u{feff}').lines();
    let _header = cov_lines.next();
    for (line_idx, line) in cov_lines.enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cells: Vec<&str> = trimmed.split('\t').collect();
        let [gene, _gid, mask, trait_name, var1, var2, cov_s] = cells.as_slice() else {
            return Err(CoreError::Codec(format!(
                "{}:{}: expected 7 columns in covariance TSV",
                cov_path.display(),
                line_idx.saturating_add(2)
            )));
        };
        let cov: f64 = cov_s.parse().map_err(|_| {
            CoreError::Codec(format!(
                "{}:{}: invalid COV value",
                cov_path.display(),
                line_idx.saturating_add(2)
            ))
        })?;
        let key = (
            (*gene).to_owned(),
            (*mask).to_owned(),
            (*trait_name).to_owned(),
        );
        if let Some(summary) = groups.get_mut(&key) {
            summary.covariance.push(CovEntry {
                var1: (*var1).to_owned(),
                var2: (*var2).to_owned(),
                cov,
            });
        }
    }
    Ok(())
}
