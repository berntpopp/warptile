//! Gene-prior weighted Benjamini-Hochberg (`wBH`, Genovese et al. *Biometrika* 2006) FDR
//! adjustment and `--genes @FILE` expansion for `warptile gene-test`.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write as _;
use std::io::Read as _;
use std::path::Path;

use serde_json::{Value, json};
use tracing::warn;
use warptile_core::CoreError;
use warptile_io::open_text;

use crate::annotation_gene_table::strip_ensembl_version;
use crate::annotation_layer::AnnotationLayer;
use crate::args_gene_priors::GenePriorsArgs;

/// Maximum decompressed bytes read from a `--genes @FILE` list (32 MiB).
const MAX_GENE_LIST_BYTES: u64 = 32 << 20;
/// Maximum decompressed bytes read from an external `--gene-priors <FILE>` table (128 MiB).
const MAX_PRIOR_FILE_BYTES: u64 = 128 << 20;

/// Expands any `@<PATH>` tokens in `--genes` (plain or gzip via [`open_text`]), supporting
/// one gene per line or comma/whitespace-separated tokens, ignoring blank lines and `#` comments,
/// and preserving order while deduplicating.
///
/// # Errors
/// Returns [`CoreError::Storage`] if a referenced file cannot be opened/read, or
/// [`CoreError::Codec`] if a path is empty, exceeds the size cap, or yields zero genes.
pub fn expand_genes_arg(raw: &[String]) -> Result<Vec<String>, CoreError> {
    if raw.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    let mut seen: BTreeSet<String> = BTreeSet::new();
    for token in raw {
        let trimmed = token.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(path_str) = trimmed.strip_prefix('@') {
            if path_str.is_empty() {
                return Err(CoreError::Codec(
                    "--genes: expected a file path after '@'".to_owned(),
                ));
            }
            let text = read_bounded_text(Path::new(path_str), MAX_GENE_LIST_BYTES, "--genes")?;
            let before = out.len();
            let mut file_found = 0_usize;
            for line in text.trim_start_matches('\u{feff}').lines() {
                let active = line.split('#').next().unwrap_or("");
                for item in active
                    .split(|c: char| c == ',' || c.is_whitespace())
                    .filter(|s| !s.is_empty())
                {
                    file_found = file_found.saturating_add(1);
                    if seen.insert(item.to_owned()) {
                        out.push(item.to_owned());
                    }
                }
            }
            if file_found == 0 && out.len() == before {
                return Err(CoreError::Codec(format!(
                    "--genes @{path_str}: file contains no genes"
                )));
            }
        } else if seen.insert(trimmed.to_owned()) {
            out.push(trimmed.to_owned());
        }
    }
    Ok(out)
}

/// Loaded gene-level prior scores and Genovese et al. (2006) weighting parameters.
#[derive(Debug, Clone)]
pub struct GenePriors {
    /// Source description (field name or file path) for status reporting.
    pub source: String,
    pub power: f64,
    pub floor: f64,
    /// Exact gene symbol / gene ID -> finite prior score.
    scores: HashMap<String, f64>,
    /// Version-stripped Ensembl ID -> finite prior score (fallback).
    base_id_scores: HashMap<String, f64>,
}

impl GenePriors {
    /// Looks up the prior score for a gene by symbol or stable identifier.
    #[must_use]
    pub fn score_of(&self, symbol: &str, id: &str) -> Option<f64> {
        if !symbol.is_empty()
            && let Some(&s) = self.scores.get(symbol)
        {
            return Some(s);
        }
        if !id.is_empty() && id != "." {
            if let Some(&s) = self.scores.get(id) {
                return Some(s);
            }
            if let Some(base) = strip_ensembl_version(id) {
                if let Some(&s) = self.scores.get(base) {
                    return Some(s);
                }
                if let Some(&s) = self.base_id_scores.get(base) {
                    return Some(s);
                }
            }
            if let Some(&s) = self.base_id_scores.get(id) {
                return Some(s);
            }
        }
        None
    }

    /// JSON metadata summary for `warptile gene-test` status output.
    #[must_use]
    pub fn describe(&self) -> Value {
        json!({
            "source": self.source,
            "power": self.power,
            "floor": self.floor,
            "genes_with_prior": self.scores.len(),
        })
    }

    fn insert_score(&mut self, key: &str, score: f64) {
        if key.is_empty() || !score.is_finite() {
            return;
        }
        self.scores.insert(key.to_owned(), score);
        if let Some(base) = strip_ensembl_version(key) {
            self.base_id_scores.insert(base.to_owned(), score);
        }
    }
}

/// Validates `--prior-floor` / `--prior-power` and loads `--gene-priors` (if requested) from
/// either an annotation layer gene-level numeric field or an external TSV/whitespace file.
///
/// # Errors
/// Returns [`CoreError::Codec`] on invalid parameters or malformed file, [`CoreError::NotFound`]
/// if neither a matching gene-level numeric field nor file exists, and [`CoreError::Storage`] on
/// I/O errors.
pub fn load_priors(
    args: &GenePriorsArgs,
    annotations_dir: &Path,
    annotation_name: &str,
) -> Result<Option<GenePriors>, CoreError> {
    let Some(spec) = args.gene_priors.as_deref() else {
        return Ok(None);
    };
    if !args.prior_floor.is_finite() || args.prior_floor < 0.0 {
        return Err(CoreError::Codec(format!(
            "--prior-floor must be finite and >= 0 (got {})",
            args.prior_floor
        )));
    }
    if !args.prior_power.is_finite() || args.prior_power < 0.0 {
        return Err(CoreError::Codec(format!(
            "--prior-power must be finite and >= 0 (got {})",
            args.prior_power
        )));
    }
    let trimmed = spec.trim();
    if trimmed.is_empty() {
        return Err(CoreError::Codec("--gene-priors cannot be empty".to_owned()));
    }

    let looks_like_path = trimmed.contains('/') || trimmed.contains(std::path::MAIN_SEPARATOR);
    if !looks_like_path
        && let Some(layer) = AnnotationLayer::open(annotations_dir, annotation_name)?
        && let Some(col) = layer.header.gene_fields.find_number(trimmed)
    {
        let mut priors = GenePriors {
            source: format!("annotation:{annotation_name}.{trimmed}"),
            power: args.prior_power,
            floor: args.prior_floor,
            scores: HashMap::new(),
            base_id_scores: HashMap::new(),
        };
        for (gene, &val) in layer.header.genes.iter().zip(&col.values) {
            let val = f64::from(val);
            if val.is_finite() {
                priors.insert_score(&gene.symbol, val);
                priors.insert_score(&gene.id, val);
            }
        }
        return Ok(Some(priors));
    }

    let path = Path::new(trimmed);
    if path.is_file() || looks_like_path {
        let priors = load_priors_from_file(path, args.prior_power, args.prior_floor)?;
        return Ok(Some(priors));
    }

    let available = AnnotationLayer::open(annotations_dir, annotation_name)?
        .map(|l| {
            l.header
                .gene_fields
                .numbers
                .iter()
                .map(|c| c.name.as_str())
                .collect::<Vec<_>>()
                .join(", ")
        })
        .unwrap_or_default();
    let avail_msg = if available.is_empty() {
        "none".to_owned()
    } else {
        available
    };
    Err(CoreError::NotFound(format!(
        "--gene-priors {trimmed:?}: not a gene-level numeric field on annotation \
         {annotation_name:?} (available gene numeric fields: {avail_msg}) and no file found at \
         {trimmed:?}"
    )))
}

fn load_priors_from_file(path: &Path, power: f64, floor: f64) -> Result<GenePriors, CoreError> {
    let text = read_bounded_text(path, MAX_PRIOR_FILE_BYTES, "--gene-priors")?;
    let mut priors = GenePriors {
        source: path.display().to_string(),
        power,
        floor,
        scores: HashMap::new(),
        base_id_scores: HashMap::new(),
    };
    let mut seen_data = false;
    let mut rows_read = 0_usize;
    for (idx, raw_line) in text.trim_start_matches('\u{feff}').lines().enumerate() {
        let line_no = idx.saturating_add(1);
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = if line.contains('\t') {
            line.split('\t').map(str::trim).collect()
        } else {
            line.split_whitespace().collect()
        };
        let (Some(&gene), Some(&score_str)) = (cols.first(), cols.get(1)) else {
            return Err(CoreError::Codec(format!(
                "{} line {line_no}: expected at least 2 columns (GENE SCORE)",
                path.display()
            )));
        };
        let is_missing = score_str.is_empty()
            || score_str == "."
            || score_str == "-"
            || score_str.eq_ignore_ascii_case("NA")
            || score_str.eq_ignore_ascii_case("NaN");
        if is_missing {
            seen_data = true;
            rows_read = rows_read.saturating_add(1);
            continue;
        }
        match score_str.parse::<f64>() {
            Ok(score) if score.is_finite() => {
                priors.insert_score(gene, score);
                seen_data = true;
                rows_read = rows_read.saturating_add(1);
            }
            _ if !seen_data => {
                // Skip optional header row such as `GENE\tSCORE` or `SYMBOL\tNGS`.
                seen_data = true;
            }
            _ => {
                return Err(CoreError::Codec(format!(
                    "{} line {line_no}: invalid numeric prior score {score_str:?}",
                    path.display()
                )));
            }
        }
    }
    if rows_read == 0 {
        return Err(CoreError::Codec(format!(
            "--gene-priors {}: file contains no gene scores",
            path.display()
        )));
    }
    Ok(priors)
}

fn read_bounded_text(path: &Path, limit: u64, flag: &str) -> Result<String, CoreError> {
    let reader = open_text(path)?;
    let mut bytes = Vec::new();
    reader
        .take(limit.saturating_add(1))
        .read_to_end(&mut bytes)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    if u64::try_from(bytes.len()).unwrap_or(u64::MAX) > limit {
        return Err(CoreError::Codec(format!(
            "{flag} {}: file exceeds maximum allowed size ({limit} bytes)",
            path.display()
        )));
    }
    String::from_utf8(bytes)
        .map_err(|e| CoreError::Codec(format!("{flag} {}: invalid UTF-8 ({e})", path.display())))
}

/// One buffered `gene-test` output row awaiting group-wise `PRIOR_W`, `Q_BH`, and `Q_WBH`.
#[derive(Debug, Clone)]
pub struct BufferedGeneRow {
    /// Complete TSV row without the trailing newline.
    pub line: String,
    /// `(TRAIT, MASK, MAX_AF)` multiple-testing group key.
    pub group: (String, String, String),
    pub gene_symbol: String,
    pub gene_id: String,
    /// Raw test p-value `P` (`None` or outside `[0, 1]` yields `NA`).
    pub p_value: Option<f64>,
}

/// Exact Genovese et al. (*Biometrika* 2006) normalized prior weights, unweighted BH `q`, and
/// weighted BH `q` for one `(TRAIT, MASK, MAX_AF)` group of $m$ finite p-values in `[0, 1]`.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupFdr {
    pub weights: Vec<f64>,
    pub q_bh: Vec<f64>,
    pub q_wbh: Vec<f64>,
}

/// Computes normalized weights (`mean(w) == 1.0`), unweighted `Q_BH`, and Genovese et al. (2006)
/// weighted `Q_WBH` for a slice of `(p_value, optional_prior_score)` pairs with `p in [0, 1]`.
///
/// # Errors
/// Returns [`CoreError::Codec`] if a raw weight overflows to non-finite.
pub fn compute_group_fdr(
    items: &[(f64, Option<f64>)],
    power: f64,
    floor: f64,
    group_label: &str,
) -> Result<GroupFdr, CoreError> {
    let m = items.len();
    if m == 0 {
        return Ok(GroupFdr {
            weights: Vec::new(),
            q_bh: Vec::new(),
            q_wbh: Vec::new(),
        });
    }
    let mut raw_w = Vec::with_capacity(m);
    let mut raw_sum = 0.0_f64;
    for &(_, score) in items {
        let w = match score {
            Some(s) if s.is_finite() => floor + s.max(0.0).powf(power),
            _ => floor,
        };
        if !w.is_finite() || w < 0.0 {
            return Err(CoreError::Codec(format!(
                "gene prior weight overflowed for group {group_label} (floor={floor}, power={power})"
            )));
        }
        raw_sum += w;
        raw_w.push(w);
    }

    #[allow(clippy::cast_precision_loss)]
    let m_f64 = m as f64;
    let weights: Vec<f64> = if raw_sum == 0.0 || !raw_sum.is_finite() {
        warn!(
            "gene-priors: sum of raw weights is 0 for group {group_label}; falling back to uniform weights w=1.0"
        );
        vec![1.0_f64; m]
    } else {
        let scale = m_f64 / raw_sum;
        raw_w.into_iter().map(|w| w * scale).collect()
    };

    let p_vals: Vec<f64> = items.iter().map(|&(p, _)| p).collect();
    let unweighted_q = bh_step_up(&p_vals);

    let weighted_u: Vec<f64> = p_vals
        .iter()
        .zip(&weights)
        .map(|(&p, &w)| if w > 0.0 { p / w } else { f64::INFINITY })
        .collect();
    let weighted_q = bh_step_up(&weighted_u);

    Ok(GroupFdr {
        weights,
        q_bh: unweighted_q,
        q_wbh: weighted_q,
    })
}

/// Benjamini-Hochberg step-up adjusted p-values: `q_(i) = min_{j >= i} min(1, m * u_(j) / j)`.
fn bh_step_up(values: &[f64]) -> Vec<f64> {
    let m = values.len();
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| {
        let va = values.get(a).copied().unwrap_or(f64::INFINITY);
        let vb = values.get(b).copied().unwrap_or(f64::INFINITY);
        va.total_cmp(&vb).then_with(|| a.cmp(&b))
    });
    #[allow(clippy::cast_precision_loss)]
    let m_f64 = m as f64;
    let mut q = vec![1.0_f64; m];
    let mut running_min = 1.0_f64;
    for (rank_0, &orig_idx) in order.iter().enumerate().rev() {
        #[allow(clippy::cast_precision_loss)]
        let rank_1 = (rank_0.saturating_add(1)) as f64;
        let u = values.get(orig_idx).copied().unwrap_or(f64::INFINITY);
        let raw_q = if u.is_finite() {
            (m_f64 * u / rank_1).clamp(0.0, 1.0)
        } else {
            1.0
        };
        running_min = running_min.min(raw_q);
        if let Some(slot) = q.get_mut(orig_idx) {
            *slot = running_min;
        }
    }
    q
}

/// Computes group-wise `PRIOR_W`, `Q_BH`, and `Q_WBH` across `rows` and writes each row in
/// original order with the three appended columns.
///
/// # Errors
/// Propagates weight overflow or write errors.
pub fn write_rows_with_fdr(
    write: &mut impl FnMut(&str) -> Result<(), CoreError>,
    rows: &[BufferedGeneRow],
    priors: &GenePriors,
) -> Result<(), CoreError> {
    let mut groups: BTreeMap<&(String, String, String), Vec<usize>> = BTreeMap::new();
    for (idx, row) in rows.iter().enumerate() {
        if let Some(p) = row.p_value
            && p.is_finite()
            && (0.0..=1.0).contains(&p)
        {
            groups.entry(&row.group).or_default().push(idx);
        }
    }

    let mut adjusted: Vec<Option<(f64, f64, f64)>> = vec![None; rows.len()];
    for (group_key, row_indices) in groups {
        let items: Vec<(f64, Option<f64>)> = row_indices
            .iter()
            .filter_map(|&idx| {
                let row = rows.get(idx)?;
                let p = row.p_value?;
                let score = priors.score_of(&row.gene_symbol, &row.gene_id);
                Some((p, score))
            })
            .collect();
        let label = format!("{}/{}/{}", group_key.0, group_key.1, group_key.2);
        let fdr = compute_group_fdr(&items, priors.power, priors.floor, &label)?;
        for (((&row_idx, &w), &q_bh), &q_wbh) in row_indices
            .iter()
            .zip(&fdr.weights)
            .zip(&fdr.q_bh)
            .zip(&fdr.q_wbh)
        {
            if let Some(slot) = adjusted.get_mut(row_idx) {
                *slot = Some((w, q_bh, q_wbh));
            }
        }
    }

    let mut buf = String::new();
    for (row, fdr) in rows.iter().zip(&adjusted) {
        buf.clear();
        buf.push_str(&row.line);
        match fdr {
            Some((w, bh, wbh)) => {
                let _ = writeln!(buf, "\t{w:.6}\t{bh:.6e}\t{wbh:.6e}");
            }
            None => buf.push_str("\tNA\tNA\tNA\n"),
        }
        write(&buf)?;
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn wbh_matches_exact_bh_when_weights_are_uniform() {
        let p = [1e-5, 0.002, 0.015, 0.04, 0.25, 0.8];
        let items: Vec<(f64, Option<f64>)> = p.iter().map(|&v| (v, Some(0.5))).collect();
        let fdr = compute_group_fdr(&items, 3.0, 0.05, "t/m/0.01").unwrap();
        let mean_w = fdr.weights.iter().sum::<f64>() / 6.0;
        assert!((mean_w - 1.0).abs() < 1e-12);
        for i in 0..p.len() {
            assert!((fdr.weights[i] - 1.0).abs() < 1e-12);
            assert!((fdr.q_bh[i] - fdr.q_wbh[i]).abs() < 1e-15);
            assert!((0.0..=1.0).contains(&fdr.q_bh[i]));
        }
        // Verify exact hand-calculated BH values: m = 6
        assert!((fdr.q_bh[0] - 6e-5).abs() < 1e-12);
        assert!((fdr.q_bh[1] - 0.006).abs() < 1e-12);
        assert!((fdr.q_bh[2] - 0.03).abs() < 1e-12);
        assert!((fdr.q_bh[3] - 0.06).abs() < 1e-12);
        assert!((fdr.q_bh[4] - 0.30).abs() < 1e-12);
        assert!((fdr.q_bh[5] - 0.80).abs() < 1e-12);
    }

    #[test]
    fn wbh_upweights_high_prior_and_handles_zero_weight() {
        // Gene 0: high prior 0.98; Gene 1: low prior 0.1; Gene 2: missing prior; Gene 3: negative.
        let items = [
            (1e-4, Some(0.98)),
            (1e-4, Some(0.10)),
            (0.05, None),
            (0.50, Some(-2.0)),
        ];
        let fdr = compute_group_fdr(&items, 3.0, 0.05, "t/m/0.01").unwrap();
        let mean_w = fdr.weights.iter().sum::<f64>() / 4.0;
        assert!((mean_w - 1.0).abs() < 1e-12);
        assert!(fdr.weights[0] > 2.5);
        assert!((fdr.weights[2] - fdr.weights[3]).abs() < 1e-12);
        assert!(fdr.q_wbh[0] < fdr.q_bh[0]);
        assert!(fdr.q_wbh[1] > fdr.q_bh[1]);

        // Zero floor with one zero-prior gene: u = +inf => q_wbh == 1.0 even for p == 0.0.
        let zero_case = [(0.0, Some(0.0)), (0.01, Some(1.0))];
        let zfdr = compute_group_fdr(&zero_case, 3.0, 0.0, "zero").unwrap();
        assert_eq!(zfdr.weights[0], 0.0);
        assert!((zfdr.weights[1] - 2.0).abs() < 1e-12);
        assert_eq!(zfdr.q_wbh[0], 1.0);
        assert!((zfdr.q_wbh[1] - 0.01).abs() < 1e-12);

        // All raw weights == 0 falls back cleanly to uniform w = 1.0.
        let all_zero = [(0.02, None), (0.04, Some(0.0))];
        let afdr = compute_group_fdr(&all_zero, 3.0, 0.0, "allzero").unwrap();
        assert_eq!(afdr.weights, vec![1.0, 1.0]);
        assert_eq!(afdr.q_wbh, afdr.q_bh);
    }

    #[test]
    fn expand_genes_arg_handles_plain_gz_comments_and_mixed() {
        let dir = tempfile::tempdir().unwrap();
        let plain = dir.path().join("panel.txt");
        std::fs::write(
            &plain,
            "# comment\n\nPKD1\nCOL4A3, COL4A4 # trailing\nPKD1\n",
        )
        .unwrap();
        let gz = dir.path().join("extra.txt.gz");
        {
            use std::io::Write as _;
            let f = std::fs::File::create(&gz).unwrap();
            let mut enc = flate2::write::GzEncoder::new(f, flate2::Compression::default());
            enc.write_all(b"GENEG\tUMOD\n").unwrap();
            enc.finish().unwrap();
        }
        let raw = vec![
            "BRCA1".to_owned(),
            format!("@{}", plain.display()),
            format!("@{}", gz.display()),
        ];
        let expanded = expand_genes_arg(&raw).unwrap();
        assert_eq!(
            expanded,
            vec!["BRCA1", "PKD1", "COL4A3", "COL4A4", "GENEG", "UMOD"]
        );

        let empty = dir.path().join("empty.txt");
        std::fs::write(&empty, "# only comments\n\n").unwrap();
        assert!(expand_genes_arg(&[format!("@{}", empty.display())]).is_err());
        assert!(expand_genes_arg(&["@".to_owned()]).is_err());
        assert!(expand_genes_arg(&["@/nonexistent/path/genes.txt".to_owned()]).is_err());
    }
}
