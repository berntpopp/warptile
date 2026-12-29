//! Gene-prior weighted Benjamini-Hochberg (`wBH`, Genovese et al. *Biometrika* 2006) FDR
//! adjustment and `--genes @FILE` expansion for `warptile gene-test`.

#[path = "gene_priors_spool.rs"]
mod spool;

use std::collections::{BTreeSet, HashMap};
use std::io::Read as _;
use std::path::Path;

use serde_json::{Value, json};
use tracing::warn;
use warptile_core::CoreError;
use warptile_io::open_text;

pub use self::spool::{GeneRowSpool, spool_tempfile_in};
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
    if out.is_empty() {
        return Err(CoreError::Codec(
            "--genes was provided but contained no gene names".to_owned(),
        ));
    }
    Ok(out)
}

/// Loaded gene-level prior scores and Genovese et al. (2006) weighting parameters.
#[derive(Debug, Clone)]
pub struct GenePriors {
    /// Redacted source description (annotation field or file basename) for status reporting.
    pub source: String,
    pub power: f64,
    pub floor: f64,
    /// Number of unique genes with a finite prior score.
    unique_genes: usize,
    /// Direct `GeneId`-indexed scores when loaded from an annotation layer gene-level field.
    by_gene_id: Option<Vec<f32>>,
    /// Exact gene identifier or symbol -> finite prior score (external file / fallback).
    scores: HashMap<String, f64>,
    /// Version-stripped Ensembl ID -> finite prior score (fallback).
    base_id_scores: HashMap<String, f64>,
}

impl GenePriors {
    /// Looks up the prior score for a gene: direct `GeneId` when sourced from an annotation
    /// layer, otherwise exact stable `id` -> version-stripped `id` -> `symbol`.
    #[must_use]
    pub fn score_of(&self, gene_id: Option<u32>, symbol: &str, id: &str) -> Option<f64> {
        if let (Some(col), Some(gid)) = (&self.by_gene_id, gene_id) {
            let val = usize::try_from(gid)
                .ok()
                .and_then(|i| col.get(i).copied())
                .map(f64::from);
            return val.filter(|v| v.is_finite());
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
        if !symbol.is_empty()
            && let Some(&s) = self.scores.get(symbol)
        {
            return Some(s);
        }
        None
    }

    /// JSON metadata summary for `warptile gene-test` status output.
    #[must_use]
    pub fn describe(&self) -> Value {
        json!({
            "source": self.source,
            "fdr_p_column": "P",
            "power": self.power,
            "floor": self.floor,
            "genes_with_prior": self.unique_genes,
        })
    }

    fn insert_score(&mut self, key: &str, score: f64) -> bool {
        if key.is_empty() || !score.is_finite() {
            return false;
        }
        let inserted = self.scores.insert(key.to_owned(), score).is_none();
        if let Some(base) = strip_ensembl_version(key) {
            self.base_id_scores.insert(base.to_owned(), score);
        }
        inserted
    }

    fn insert_checked_score(
        &mut self,
        key: &str,
        score: f64,
        path: &Path,
        line_no: usize,
    ) -> Result<bool, CoreError> {
        if key.is_empty() || !score.is_finite() {
            return Ok(false);
        }
        let conflict = |prev: f64| {
            (prev - score).abs() > 1e-12
                && (prev - score).abs() > 1e-9 * prev.abs().max(score.abs())
        };
        if let Some(&prev) = self.scores.get(key) {
            if conflict(prev) {
                return Err(CoreError::Codec(format!(
                    "{} line {line_no}: conflicting duplicate prior score for gene {key:?} \
                     ({prev} vs {score})",
                    path.display()
                )));
            }
            return Ok(false);
        }
        let mut already_counted = false;
        if let Some(base) = strip_ensembl_version(key) {
            for prev in self
                .base_id_scores
                .get(base)
                .into_iter()
                .chain(self.scores.get(base))
            {
                if conflict(*prev) {
                    return Err(CoreError::Codec(format!(
                        "{} line {line_no}: conflicting duplicate prior score for gene {key:?} \
                         ({prev} vs {score})",
                        path.display()
                    )));
                }
                already_counted = true;
            }
            self.base_id_scores.insert(base.to_owned(), score);
        } else if let Some(&prev) = self.base_id_scores.get(key) {
            if conflict(prev) {
                return Err(CoreError::Codec(format!(
                    "{} line {line_no}: conflicting duplicate prior score for gene {key:?} \
                     ({prev} vs {score})",
                    path.display()
                )));
            }
            already_counted = true;
        }
        self.scores.insert(key.to_owned(), score);
        Ok(!already_counted)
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
        let mut unique_genes = 0_usize;
        let mut priors = GenePriors {
            source: format!("annotation:{annotation_name}.{trimmed}"),
            power: args.prior_power,
            floor: args.prior_floor,
            unique_genes: 0,
            by_gene_id: Some(col.values.clone()),
            scores: HashMap::new(),
            base_id_scores: HashMap::new(),
        };
        for (gene, &val) in layer.header.genes.iter().zip(&col.values) {
            let v = f64::from(val);
            if v.is_finite() {
                unique_genes = unique_genes.saturating_add(1);
                priors.insert_score(&gene.id, v);
                priors.insert_score(&gene.symbol, v);
            }
        }
        priors.unique_genes = unique_genes;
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
    let basename = path.file_name().map_or_else(
        || path.display().to_string(),
        |n| n.to_string_lossy().into_owned(),
    );
    let mut priors = GenePriors {
        source: basename,
        power,
        floor,
        unique_genes: 0,
        by_gene_id: None,
        scores: HashMap::new(),
        base_id_scores: HashMap::new(),
    };
    let mut seen_first = false;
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
            seen_first = true;
            rows_read = rows_read.saturating_add(1);
            continue;
        }
        match score_str.parse::<f64>() {
            Ok(score) if score.is_finite() => {
                if priors.insert_checked_score(gene, score, path, line_no)? {
                    priors.unique_genes = priors.unique_genes.saturating_add(1);
                }
                seen_first = true;
                rows_read = rows_read.saturating_add(1);
            }
            _ if !seen_first && score_str.bytes().any(|b| b.is_ascii_alphabetic()) => {
                // Skip optional alphabetic header row such as `GENE\tSCORE` or `SYMBOL\tNGS`.
                seen_first = true;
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

/// One rendered `gene-test` row emitted before disk spooling.
#[derive(Debug, Clone)]
pub struct BufferedGeneRow {
    /// Complete TSV row without trailing newline.
    pub line: String,
    /// `(TRAIT, MASK, MAX_AF)` multiple-testing group key.
    pub group: (String, String, String),
    /// Direct `GeneId` in [`crate::annotation_layer::LayerHeader::genes`] when sourced from layer.
    pub gene_id_index: Option<u32>,
    pub gene_symbol: String,
    pub gene_id: String,
    /// Raw `P` column value (`None` or outside `[0, 1]` yields `NA`).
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
/// Returns [`CoreError::Codec`] if a raw weight or sum of raw weights overflows to non-finite.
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
    let weights: Vec<f64> = if power == 0.0 {
        // `--prior-power 0` is the uniform-weight ablation control (`PRIOR_W == 1.0`, `Q_WBH == Q_BH`, `#78`).
        vec![1.0_f64; m]
    } else {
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
            if !raw_sum.is_finite() {
                return Err(CoreError::Codec(format!(
                    "gene prior weight sum overflowed for group {group_label} (floor={floor}, power={power})"
                )));
            }
            raw_w.push(w);
        }
        #[allow(clippy::cast_precision_loss)]
        let m_f64 = m as f64;
        if raw_sum == 0.0 {
            warn!(
                "gene-priors: sum of raw weights is 0 for group {group_label}; falling back to uniform weights w=1.0"
            );
            vec![1.0_f64; m]
        } else {
            let scale = m_f64 / raw_sum;
            raw_w.into_iter().map(|w| w * scale).collect()
        }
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

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn wbh_matches_exact_bh_and_handles_edge_cases() {
        let p = [1e-5, 0.002, 0.015, 0.04, 0.25, 0.8];
        let items: Vec<(f64, Option<f64>)> = p.iter().map(|&v| (v, Some(0.5))).collect();
        let fdr = compute_group_fdr(&items, 3.0, 0.05, "t/m/0.01").unwrap();
        assert!((fdr.weights.iter().sum::<f64>() / 6.0 - 1.0).abs() < 1e-12);
        for i in 0..p.len() {
            assert!((fdr.q_bh[i] - fdr.q_wbh[i]).abs() < 1e-15);
        }
        let zero_case = [(0.0, Some(0.0)), (0.01, Some(1.0))];
        let zfdr = compute_group_fdr(&zero_case, 3.0, 0.0, "zero").unwrap();
        assert_eq!((zfdr.weights[0], zfdr.q_wbh[0]), (0.0, 1.0));
        // `--prior-power 0` assigns uniform weights `1.0` to all genes regardless of score presence (`#78`).
        let mixed = [
            (1e-4, Some(0.0)),
            (0.003, Some(10.0)),
            (0.02, None),
            (0.4, Some(0.5)),
            (0.9, None),
        ];
        let p0 = compute_group_fdr(&mixed, 0.0, 0.05, "p0").unwrap();
        assert_eq!(p0.weights, vec![1.0; mixed.len()]);
        assert_eq!(p0.q_wbh, p0.q_bh);
        // Overflowing weight sum returns error instead of silently falling back (L5).
        assert!(
            compute_group_fdr(&[(0.01, Some(1e200)), (0.02, Some(1e200))], 3.0, 0.0, "ov").is_err()
        );
    }

    #[test]
    fn prior_lookup_prefers_gene_id_over_duplicate_symbol() {
        let mut p = GenePriors {
            source: "test".to_owned(),
            power: 3.0,
            floor: 0.05,
            unique_genes: 2,
            by_gene_id: None,
            scores: HashMap::new(),
            base_id_scores: HashMap::new(),
        };
        p.insert_score("DUP", 0.1);
        p.insert_score("ENSG00000000001", 0.9);
        assert_eq!(p.score_of(None, "DUP", "ENSG00000000001.5"), Some(0.9));
        assert_eq!(p.score_of(None, "DUP", "ENSG00000000002"), Some(0.1));
        // Layer direct GeneId indexing respects NaN without leaking sibling symbol's score.
        p.by_gene_id = Some(vec![0.95, f32::NAN]);
        assert_eq!(
            p.score_of(Some(0), "DUP", "ENSG1"),
            Some(f64::from(0.95_f32))
        );
        assert_eq!(p.score_of(Some(1), "DUP", "ENSG2"), None);
    }

    #[test]
    fn expand_genes_arg_and_file_header_validation() {
        let dir = tempfile::tempdir().unwrap();
        let plain = dir.path().join("panel.txt");
        std::fs::write(&plain, "# comment\n\nPKD1\nCOL4A3, COL4A4 # trailing\n").unwrap();
        let expanded =
            expand_genes_arg(&["BRCA1".to_owned(), format!("@{}", plain.display())]).unwrap();
        assert_eq!(expanded, vec!["BRCA1", "PKD1", "COL4A3", "COL4A4"]);
        // Empty `--genes ""` fails cleanly (M9).
        assert!(expand_genes_arg(&[String::new()]).is_err());
        // Malformed non-alphabetic line 1 fails instead of being silently skipped (L3).
        let bad_priors = dir.path().join("bad_priors.tsv");
        std::fs::write(&bad_priors, "PKD1\t1.2.3\nCOL4A4\t0.9\n").unwrap();
        assert!(load_priors_from_file(&bad_priors, 3.0, 0.05).is_err());
        // Conflicting duplicate gene or versioned Ensembl IDs fail cleanly (N5).
        let dup_sym = dir.path().join("dup_sym.tsv");
        std::fs::write(&dup_sym, "GENE\tSCORE\nPKD1\t0.9\nPKD1\t0.2\n").unwrap();
        assert!(load_priors_from_file(&dup_sym, 3.0, 0.05).is_err());
        let dup_ensg = dir.path().join("dup_ensg.tsv");
        std::fs::write(
            &dup_ensg,
            "GENE\tSCORE\nENSG00000008710.1\t0.9\nENSG00000008710.2\t0.2\n",
        )
        .unwrap();
        assert!(load_priors_from_file(&dup_ensg, 3.0, 0.05).is_err());
        // Identical duplicate + NA duplicate succeed without double-counting.
        let dup_ok = dir.path().join("dup_ok.tsv");
        std::fs::write(
            &dup_ok,
            "GENE\tSCORE\nENSG00000008710.1\t0.9\nENSG00000008710.2\t0.9\nENSG00000008710.1\tNA\n",
        )
        .unwrap();
        let loaded = load_priors_from_file(&dup_ok, 3.0, 0.05).unwrap();
        assert_eq!(loaded.unique_genes, 1);
    }
}
