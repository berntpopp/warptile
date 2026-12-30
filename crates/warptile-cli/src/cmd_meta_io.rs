//! Summary-statistic & sparse LD covariance TSV parsing and formatting for `warptile meta-gene`
//! and `warptile gene-test --export-summary`.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use warptile_analytics::{AnnotationScale, GeneSummary, TraitKind, VariantSummary};
use warptile_core::CoreError;

use super::GroupKey;
use super::cov::{normalize_gene_id, read_covariance_file};
use crate::filter::plain_chrom;

/// Cohort-level trait sample/allele count parsed from `#COHORT_TRAIT` comment headers (`#51 B-H3 & #65 H5`).
#[derive(Debug, Clone)]
pub(super) struct CohortTraitMeta {
    pub(super) trait_kind: TraitKind,
    pub(super) cohort_n: u64,
    pub(super) cohort_cases: u64,
    pub(super) cohort_controls: u64,
    pub(super) cohort_an: u64,
    /// Normalized plain contig names covered by this input (`None` = wildcard `*`).
    pub(super) contigs: Option<BTreeSet<String>>,
}

/// Per-trait list of contig-scoped cohort metadata headers.
pub(super) type CohortTraitMap = BTreeMap<String, Vec<CohortTraitMeta>>;

/// Selects the matching [`CohortTraitMeta`] for `chrom`, preferring an explicit contig match over
/// a `*` wildcard and returning `None` when the input's contig scope does not cover `chrom` (`#65 H5`).
pub(super) fn select_trait_meta<'a>(
    entries: &'a [CohortTraitMeta],
    chrom: Option<&str>,
) -> Option<&'a CohortTraitMeta> {
    if let Some(ch) = chrom {
        let key = plain_chrom(ch);
        if let Some(exact) = entries
            .iter()
            .find(|m| m.contigs.as_ref().is_some_and(|set| set.contains(key)))
        {
            return Some(exact);
        }
    }
    entries.iter().find(|m| m.contigs.is_none())
}

/// Formats one [`GeneSummary`] into `(sumstats_lines, cov_lines)` for `--export-summary`.
pub fn format_summary_block(summary: &GeneSummary, n_anno_cols: usize) -> (String, String) {
    let trait_type = match summary.trait_kind {
        TraitKind::Quantitative => "quantitative",
        TraitKind::CaseControl => "case_control",
    };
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
        let is_ctrl = u8::from(summary.is_control);
        let _ = write!(
            sum_text,
            "{}\t{}\t{}\t{}\t{trait_type}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t\
             {af:.8e}\t{:.12e}\t{:.12e}\t{:.12e}\t{se:.8e}\t{p:.6e}\t{:.12e}\t{is_ctrl}",
            summary.gene,
            summary.gene_id,
            summary.mask,
            summary.trait_name,
            summary.cohort_n,
            summary.cohort_an,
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
            v.excess_4,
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
    for vid in &summary.qc_dropped_variants {
        let _ = writeln!(
            sum_text,
            "#QC_DROPPED\t{}\t{}\t{}\t{}\t{vid}",
            summary.gene, summary.gene_id, summary.mask, summary.trait_name
        );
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

/// Column indices parsed from a summary-statistics TSV header (`#35 Part B M11`).
pub(super) struct SumstatsCols {
    pub(super) gene: usize,
    pub(super) gene_id: Option<usize>,
    pub(super) mask: Option<usize>,
    pub(super) is_control: Option<usize>,
    pub(super) trait_name: Option<usize>,
    pub(super) trait_type: Option<usize>,
    pub(super) cohort_n: Option<usize>,
    pub(super) cohort_an: Option<usize>,
    pub(super) chrom: usize,
    pub(super) pos: usize,
    pub(super) ref_allele: usize,
    pub(super) alt_allele: usize,
    pub(super) vid: Option<usize>,
    pub(super) n: Option<usize>,
    pub(super) cases: Option<usize>,
    pub(super) ctrls: Option<usize>,
    pub(super) ac: usize,
    pub(super) col_an: Option<usize>,
    pub(super) score: usize,
    pub(super) var: usize,
    pub(super) excess_4: Option<usize>,
    pub(super) disp: Option<usize>,
    pub(super) anno_cols: Vec<(usize, String, Option<AnnotationScale>)>,
}

impl SumstatsCols {
    pub(super) fn parse(header_line: &str, sum_path: &Path) -> Result<Self, CoreError> {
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
        // Explicit unambiguous column names (`#35 B-H3 & Part B M11`): drop A1/A2/ALLELE1/ALLELE2/STAT.
        Ok(Self {
            gene: req(&["GENE", "GROUP", "SET"], "GENE")?,
            gene_id: find_col(&["GENE_ID"]),
            mask: find_col(&["MASK", "ANNO", "CATEGORY"]),
            is_control: find_col(&["IS_CONTROL"]),
            trait_name: find_col(&["TRAIT", "PHENO"]),
            trait_type: find_col(&["TRAIT_TYPE"]),
            cohort_n: find_col(&["COHORT_N"]),
            cohort_an: find_col(&["COHORT_AN"]),
            chrom: req(&["CHROM", "CHR"], "CHROM")?,
            pos: req(&["POS", "BP", "POS_1BASED"], "POS")?,
            ref_allele: req(&["REF", "NEA"], "REF")?,
            alt_allele: req(&["ALT", "EA"], "ALT")?,
            vid: find_col(&["VARIANT_ID", "MARKERID", "SNP"]),
            n: find_col(&["N", "N_TOTAL"]),
            cases: find_col(&["N_CASES", "CASES"]),
            ctrls: find_col(&["N_CONTROLS", "CONTROLS"]),
            ac: req(&["AC", "MAC", "AC_Allele2"], "AC")?,
            col_an: find_col(&["AN"]),
            score: req(&["SCORE", "Tstat", "U"], "SCORE")?,
            var: req(&["VAR", "SCORE_VAR", "varT", "V"], "VAR")?,
            excess_4: find_col(&["EXCESS_4"]),
            disp: find_col(&["DISPERSION", "SIGMA2"]),
            anno_cols: cols
                .iter()
                .enumerate()
                .filter_map(|(i, name)| {
                    let suffix = name.strip_prefix("ANNO_")?;
                    if let Some(base) = suffix.strip_suffix(":prob") {
                        Some((i, base.to_owned(), Some(AnnotationScale::Prob)))
                    } else if let Some(base) = suffix.strip_suffix(":phred") {
                        Some((i, base.to_owned(), Some(AnnotationScale::Phred)))
                    } else {
                        Some((i, suffix.to_owned(), None))
                    }
                })
                .collect(),
        })
    }
}

pub(super) fn parse_cohort_trait_line(
    rest: &str,
    sum_path: &Path,
    line_no: usize,
    trait_meta: &mut CohortTraitMap,
) -> Result<(), CoreError> {
    let cells: Vec<&str> = rest.split('\t').collect();
    let Some(&[tname, kind_s, n_s, cases_s, ctrls_s, an_s]) = cells.get(..6) else {
        return Ok(());
    };
    let trait_kind = parse_trait_kind(kind_s, sum_path, line_no)?;
    let parse_u64 = |s: &str, lbl: &str| {
        s.parse::<u64>().map_err(|_| {
            CoreError::Codec(format!("{}:{line_no}: invalid {lbl}", sum_path.display()))
        })
    };
    let contigs = cells.get(6).copied().and_then(|raw| {
        let s = raw.trim();
        (!s.is_empty() && s != "*").then(|| {
            s.split(',')
                .map(str::trim)
                .filter(|c| !c.is_empty())
                .map(|c| plain_chrom(c).to_owned())
                .collect::<BTreeSet<String>>()
        })
    });
    trait_meta
        .entry(tname.to_owned())
        .or_default()
        .push(CohortTraitMeta {
            trait_kind,
            cohort_n: parse_u64(n_s, "COHORT_N")?,
            cohort_cases: parse_u64(cases_s, "COHORT_CASES")?,
            cohort_controls: parse_u64(ctrls_s, "COHORT_CONTROLS")?,
            cohort_an: parse_u64(an_s, "COHORT_AN")?,
            contigs,
        });
    Ok(())
}

/// Parses `#QC_DROPPED` (both 5-field with `GENE_ID` and legacy 4-field without `GENE_ID`).
pub(super) fn parse_qc_dropped_line(rest: &str) -> Option<(GroupKey, String)> {
    let cells: Vec<&str> = rest.split('\t').collect();
    match cells.as_slice() {
        [g, gid, m, t, vid] => Some((
            (
                (*g).to_owned(),
                normalize_gene_id(gid),
                (*m).to_owned(),
                (*t).to_owned(),
            ),
            (*vid).to_owned(),
        )),
        [g, m, t, vid] => Some((
            (
                (*g).to_owned(),
                ".".to_owned(),
                (*m).to_owned(),
                (*t).to_owned(),
            ),
            (*vid).to_owned(),
        )),
        _ => None,
    }
}

/// Attaches `#QC_DROPPED` entries to existing or newly synthesized `GeneSummary` blocks, falling
/// back to `(gene, mask, trait)` matching when a legacy 4-field line has `gene_id == "."`.
pub(super) fn attach_qc_dropped(
    qc_dropped: BTreeMap<GroupKey, Vec<String>>,
    trait_meta: &CohortTraitMap,
    groups: &mut BTreeMap<GroupKey, GeneSummary>,
) {
    for (key, vids) in qc_dropped {
        if let Some(summary) = groups.get_mut(&key) {
            summary.qc_dropped_variants.extend(vids);
            continue;
        }
        if key.1 == "." {
            let mut matched = false;
            for (k, summary) in groups.iter_mut() {
                if k.0 == key.0 && k.2 == key.2 && k.3 == key.3 {
                    summary.qc_dropped_variants.extend(vids.iter().cloned());
                    matched = true;
                }
            }
            if matched {
                continue;
            }
        }
        if let Some(metas) = trait_meta.get(&key.3)
            && let Some(meta) =
                select_trait_meta(metas, vids.first().and_then(|vid| vid.split(':').next()))
        {
            groups.insert(
                key.clone(),
                GeneSummary {
                    gene: key.0,
                    gene_id: key.1,
                    mask: key.2,
                    is_control: false,
                    trait_name: key.3,
                    trait_kind: meta.trait_kind,
                    cohort_n: meta.cohort_n,
                    cohort_cases: meta.cohort_cases,
                    cohort_controls: meta.cohort_controls,
                    cohort_an: meta.cohort_an,
                    dispersion: 1.0,
                    annotation_names: Vec::new(),
                    annotation_scales: Vec::new(),
                    qc_dropped_variants: vids,
                    variants: Vec::new(),
                    covariance: Vec::new(),
                },
            );
        }
    }
}

/// Streams one cohort's `sumstats.tsv` (supporting Warptile, `BRaVa`, `SAIGE`, and `MetaSTAARlite`
/// column aliases) and companion sparse `cov.tsv` via [`BufReader`] (`#84.3`).
pub(super) fn read_cohort_summary(
    sum_path: &Path,
    cov_path: Option<&Path>,
) -> Result<(Vec<GeneSummary>, CohortTraitMap), CoreError> {
    let file = File::open(sum_path)
        .map_err(|e| CoreError::Storage(format!("{}: {e}", sum_path.display())))?;
    let mut reader = BufReader::with_capacity(64 * 1024, file);
    let mut line = String::new();
    let header_bytes = reader
        .read_line(&mut line)
        .map_err(|e| CoreError::Storage(format!("{}: {e}", sum_path.display())))?;
    if header_bytes == 0 {
        return Err(CoreError::Codec(format!(
            "{}: empty summary file",
            sum_path.display()
        )));
    }
    let header_line = line
        .trim_start_matches('\u{feff}')
        .trim_end_matches(['\r', '\n']);
    let cols = SumstatsCols::parse(header_line, sum_path)?;
    let mut groups: BTreeMap<GroupKey, GeneSummary> = BTreeMap::new();
    let mut trait_meta: CohortTraitMap = BTreeMap::new();
    let mut qc_dropped: BTreeMap<GroupKey, Vec<String>> = BTreeMap::new();
    let mut line_no = 1_usize;
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| CoreError::Storage(format!("{}: {e}", sum_path.display())))?;
        if n == 0 {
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
            if let Some((key, vid)) = parse_qc_dropped_line(rest) {
                qc_dropped.entry(key).or_default().push(vid);
            }
            continue;
        }
        if trimmed.starts_with('#') {
            continue;
        }
        parse_sumstats_row(trimmed, line_no, sum_path, &cols, &mut groups)?;
    }
    attach_qc_dropped(qc_dropped, &trait_meta, &mut groups);
    if let Some(cov_path) = cov_path {
        read_covariance_file(cov_path, &mut groups)?;
    }
    Ok((groups.into_values().collect(), trait_meta))
}

fn parse_trait_kind(raw: &str, path: &Path, line_no: usize) -> Result<TraitKind, CoreError> {
    if raw.eq_ignore_ascii_case("case_control") || raw.eq_ignore_ascii_case("binary") {
        Ok(TraitKind::CaseControl)
    } else if raw.eq_ignore_ascii_case("quantitative") || raw.eq_ignore_ascii_case("continuous") {
        Ok(TraitKind::Quantitative)
    } else {
        Err(CoreError::Codec(format!(
            "{}:{line_no}: unknown TRAIT_TYPE {raw:?}",
            path.display()
        )))
    }
}

fn opt_u64(
    col: Option<usize>,
    cells: &[&str],
    default: u64,
    label: &str,
    path: &Path,
    line_no: usize,
) -> Result<u64, CoreError> {
    let Some(raw) = col.and_then(|i| cells.get(i).copied()) else {
        return Ok(default);
    };
    let s = raw.trim();
    if s.is_empty() || s.eq_ignore_ascii_case("NA") || s == "." {
        return Ok(default);
    }
    s.parse::<u64>().map_err(|_| {
        CoreError::Codec(format!(
            "{}:{line_no}: invalid {label} {s:?}",
            path.display()
        ))
    })
}

fn opt_f64(
    col: Option<usize>,
    cells: &[&str],
    default: f64,
    label: &str,
    path: &Path,
    line_no: usize,
) -> Result<f64, CoreError> {
    let Some(raw) = col.and_then(|i| cells.get(i).copied()) else {
        return Ok(default);
    };
    let s = raw.trim();
    if s.is_empty() || s.eq_ignore_ascii_case("NA") || s == "." {
        return Ok(default);
    }
    let val = s.parse::<f64>().map_err(|_| {
        CoreError::Codec(format!(
            "{}:{line_no}: invalid {label} {s:?}",
            path.display()
        ))
    })?;
    if !val.is_finite() {
        return Err(CoreError::Codec(format!(
            "{}:{line_no}: non-finite {label} {s:?}",
            path.display()
        )));
    }
    Ok(val)
}

#[allow(clippy::too_many_lines)]
pub(super) fn parse_sumstats_row(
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
    let gene_id = normalize_gene_id(c.gene_id.and_then(|i| cells.get(i).copied()).unwrap_or("."));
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
    let n = opt_u64(c.n, &cells, 0, "N", sum_path, line_no)?;
    let n_cases = opt_u64(c.cases, &cells, n, "N_CASES", sum_path, line_no)?;
    let n_controls = opt_u64(c.ctrls, &cells, 0, "N_CONTROLS", sum_path, line_no)?;
    let cohort_n = opt_u64(c.cohort_n, &cells, n, "COHORT_N", sum_path, line_no)?;
    let total_an = opt_u64(
        c.cohort_an,
        &cells,
        cohort_n.saturating_mul(2),
        "COHORT_AN",
        sum_path,
        line_no,
    )?;
    let trait_kind = match c.trait_type.and_then(|i| cells.get(i).copied()) {
        Some(raw) => parse_trait_kind(raw, sum_path, line_no)?,
        None => {
            if n_controls > 0 {
                TraitKind::CaseControl
            } else {
                TraitKind::Quantitative
            }
        }
    };
    let ac: u64 = cell(c.ac)?
        .parse()
        .map_err(|_| CoreError::Codec(format!("{}:{line_no}: invalid AC", sum_path.display())))?;
    let an = opt_u64(
        c.col_an,
        &cells,
        n.saturating_mul(2),
        "AN",
        sum_path,
        line_no,
    )?;
    let score: f64 = cell(c.score)?.parse().map_err(|_| {
        CoreError::Codec(format!("{}:{line_no}: invalid SCORE", sum_path.display()))
    })?;
    let variance: f64 = cell(c.var)?
        .parse()
        .map_err(|_| CoreError::Codec(format!("{}:{line_no}: invalid VAR", sum_path.display())))?;
    let excess_4 = opt_f64(c.excess_4, &cells, 0.0, "EXCESS_4", sum_path, line_no)?;
    let dispersion = opt_f64(c.disp, &cells, 1.0, "DISPERSION", sum_path, line_no)?;
    let annotations: Vec<Option<f64>> = c
        .anno_cols
        .iter()
        .map(|(i, _, _)| {
            cells
                .get(*i)
                .and_then(|s| s.parse::<f64>().ok())
                .filter(|v| v.is_finite())
        })
        .collect();
    let anno_names: Vec<String> = c.anno_cols.iter().map(|(_, n, _)| n.clone()).collect();
    let anno_scales: Vec<Option<AnnotationScale>> =
        c.anno_cols.iter().map(|(_, _, sc)| *sc).collect();
    let is_control = c
        .is_control
        .and_then(|i| cells.get(i).copied())
        .is_some_and(|raw| {
            let s = raw.trim();
            s == "1" || s.eq_ignore_ascii_case("true") || s.eq_ignore_ascii_case("yes")
        });
    let key = (
        gene.clone(),
        gene_id.clone(),
        mask.clone(),
        trait_name.clone(),
    );
    let entry = groups.entry(key).or_insert_with(|| GeneSummary {
        gene,
        gene_id,
        mask,
        is_control,
        trait_name,
        trait_kind,
        cohort_n,
        cohort_cases: n_cases,
        cohort_controls: n_controls,
        cohort_an: total_an,
        dispersion,
        annotation_names: anno_names,
        annotation_scales: anno_scales,
        qc_dropped_variants: Vec::new(),
        variants: Vec::new(),
        covariance: Vec::new(),
    });
    entry.is_control |= is_control;
    if entry.trait_kind != trait_kind {
        return Err(CoreError::Codec(format!(
            "{}:{line_no}: inconsistent TRAIT_TYPE within gene block",
            sum_path.display()
        )));
    }
    entry.cohort_n = entry.cohort_n.max(cohort_n);
    entry.cohort_an = entry.cohort_an.max(total_an);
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
        excess_4,
        annotations,
    });
    Ok(())
}
