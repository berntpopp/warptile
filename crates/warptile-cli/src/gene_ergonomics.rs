//! `warptile gene-test` and `warptile gwas` ergonomic helpers (`#76`):
//! - `--include-bed` / `--exclude-bed` safe desugaring into `in_bed(@...)` filter expressions
//! - `--control-mask` and `--exclude-from-gene-p` validation and single-pass `MASK = ALL` exclusion
//! - Closing collapse diagnostics (`collapse_copies`, `multi_allele_rows`, `fully_collapsed_rows`)
//!   and actionable `tracing::warn!` when `>= 50%` of multi-allele rows fully collapse.

#[path = "gene_ergonomics_table.rs"]
mod table;

use std::collections::BTreeSet;
use std::fs::{File, metadata};
use std::path::Path;

use serde_json::json;
use warptile_analytics::GeneTestOptions;
use warptile_core::CoreError;

pub use self::table::{ExcludedTableConfig, run_table_excluding_masks};
use crate::args_analytics::GeneTestArgs;
use crate::args_filter::FilterArgs;
use crate::args_gene_ergonomics::BedFilterArgs;
use crate::cmd_analytics::set;
use crate::filter::validate_expression_syntax;
use crate::gene_masks::{check_mask_name, split_mask_spec};
use crate::selection::ORIGIN;

const DEFAULT_EFFECT_MASKS: [&str; 2] = ["high=HIGH", "high_moderate=HIGH,MODERATE"];

/// Validated `--control-mask` and `--exclude-from-gene-p` state prepared before allele selection.
#[derive(Debug, Default)]
pub struct PreparedGeneErgonomics {
    control_mask_names: BTreeSet<String>,
    exclude_from_gene_p: Vec<String>,
}

impl PreparedGeneErgonomics {
    /// Resolves and validates the final set of mask names excluded from `MASK = ALL`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `--exclude-from-gene-p` names an invalid or unknown mask.
    pub fn resolve_excluded(&self, masks: &[String]) -> Result<BTreeSet<String>, CoreError> {
        let mut excluded = self.control_mask_names.clone();
        for raw in &self.exclude_from_gene_p {
            let name = raw.trim();
            check_mask_name(name)?;
            if !masks.iter().any(|m| m == name) {
                return Err(CoreError::Codec(format!(
                    "--exclude-from-gene-p: unknown mask {name:?} (available masks: {})",
                    masks.join(", ")
                )));
            }
            excluded.insert(name.to_owned());
        }
        Ok(excluded)
    }
}

/// Validates and desugars `--control-mask`, `--include-bed`, and `--exclude-bed` on `GeneTestArgs`.
///
/// Functional defaults (`high`, `high_moderate`, or `where` when `--where` was supplied) are
/// resolved BEFORE appending `--control-mask` specs or desugaring BED filters into `--where`, so
/// adding a negative-control mask or BED filter never silently drops the default functional masks.
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed/duplicate mask names, malformed `--where`, or
/// unquotable BED paths, and [`CoreError::Storage`] on missing or unreadable BED files.
pub fn prepare_gene_test_args(
    args: &mut GeneTestArgs,
) -> Result<PreparedGeneErgonomics, CoreError> {
    let user_has_where = args.filter.expression.is_some();
    let no_explicit_functional_masks = args.masks.is_empty()
        && args.masks_where.is_empty()
        && args.mask_bed.is_empty()
        && args.set_list.is_none();

    // Preserve functional defaults BEFORE appending `--control-mask` or desugaring BED filters.
    if no_explicit_functional_masks {
        if !args.ergonomics.control_masks.is_empty() {
            if user_has_where {
                args.masks_where.push("where=pos >= 0".to_owned());
            } else {
                args.masks
                    .extend(DEFAULT_EFFECT_MASKS.iter().map(|s| (*s).to_owned()));
            }
        } else if !args.ergonomics.beds.is_empty() && !user_has_where {
            if args.regions.is_some() {
                args.masks_where.push("all=pos >= 0".to_owned());
            } else {
                args.masks
                    .extend(DEFAULT_EFFECT_MASKS.iter().map(|s| (*s).to_owned()));
            }
        }
    }

    let mut seen_names: BTreeSet<String> = BTreeSet::new();
    for spec in &args.masks {
        let (name, _) = split_mask_spec(spec)?;
        if !seen_names.insert(name.to_owned()) {
            return Err(CoreError::Codec(format!(
                "duplicate mask name {name:?}: masks must have different names"
            )));
        }
    }
    let mut control_mask_names: BTreeSet<String> = BTreeSet::new();
    for spec in &args.ergonomics.control_masks {
        let (name, _) = split_mask_spec(spec)?;
        if !seen_names.insert(name.to_owned()) {
            return Err(CoreError::Codec(format!(
                "duplicate mask name {name:?} across --mask and --control-mask: masks must have \
                 different names"
            )));
        }
        control_mask_names.insert(name.to_owned());
    }
    if !args.ergonomics.control_masks.is_empty() {
        args.masks
            .extend(args.ergonomics.control_masks.iter().cloned());
    }
    args.filter.expression =
        compose_bed_where(args.filter.expression.as_deref(), &args.ergonomics.beds)?;
    Ok(PreparedGeneErgonomics {
        control_mask_names,
        exclude_from_gene_p: args.ergonomics.exclude_from_gene_p.clone(),
    })
}

/// Logs a warning when `--export-summary` is combined with excluded/control masks, which are
/// omitted from exported summary files so they cannot leak into `warptile meta-gene` `MASK = ALL`.
pub fn warn_excluded_summary_export(excluded: &BTreeSet<String>) {
    if excluded.is_empty() {
        return;
    }
    let list: Vec<&str> = excluded.iter().map(String::as_str).collect();
    tracing::warn!(
        excluded_masks = ?list,
        "omitting excluded/control mask(s) [{}] from `--export-summary` so they cannot leak into \
         `warptile meta-gene` `MASK = ALL` omnibus combinations",
        list.join(", "),
    );
}

/// Returns a [`FilterArgs`] clone whose `expression` composes any `--include-bed` / `--exclude-bed`
/// filters via `and` with the user's `--where` expression.
///
/// # Errors
/// Returns [`CoreError::Storage`] on missing/unreadable BED files or [`CoreError::Codec`] on
/// malformed `--where` syntax or unquotable paths.
pub fn filter_with_beds(
    filter: &FilterArgs,
    beds: &BedFilterArgs,
) -> Result<FilterArgs, CoreError> {
    Ok(FilterArgs {
        expression: compose_bed_where(filter.expression.as_deref(), beds)?,
        group: filter.group.clone(),
        define: filter.define.clone(),
        definitions: filter.definitions.clone(),
    })
}

/// Composes optional `--where` text with repeatable `--include-bed` (OR) and `--exclude-bed`
/// (AND NOT) clauses, pre-validating `--where` syntax and safely quoting BED paths to prevent
/// filter syntax injection or parenthesis-bypass attacks.
///
/// # Errors
/// Returns [`CoreError::Storage`] if a BED path does not exist or cannot be opened as a file, or
/// [`CoreError::Codec`] if `--where` is syntactically invalid or a path is non-UTF-8 / unquotable.
pub fn compose_bed_where(
    existing: Option<&str>,
    beds: &BedFilterArgs,
) -> Result<Option<String>, CoreError> {
    if beds.is_empty() {
        return Ok(existing.map(str::to_owned));
    }
    let mut clauses: Vec<String> = Vec::new();
    if let Some(expr) = existing {
        // Pre-validate user `--where` standalone so malformed `a) or (b` cannot escape grouping
        // parentheses and bypass the composed BED filter.
        validate_expression_syntax(ORIGIN, expr)?;
        if expr.contains('#') {
            clauses.push(format!("({expr}\n)"));
        } else {
            clauses.push(format!("({expr})"));
        }
    }
    if !beds.include_bed.is_empty() {
        let terms: Vec<String> = beds
            .include_bed
            .iter()
            .map(|p| {
                validate_bed_path(p)?;
                Ok(format!("in_bed({})", format_bed_token(p)?))
            })
            .collect::<Result<_, CoreError>>()?;
        clauses.push(join_clause(terms, " or "));
    }
    if !beds.exclude_bed.is_empty() {
        let terms: Vec<String> = beds
            .exclude_bed
            .iter()
            .map(|p| {
                validate_bed_path(p)?;
                Ok(format!("not in_bed({})", format_bed_token(p)?))
            })
            .collect::<Result<_, CoreError>>()?;
        clauses.push(join_clause(terms, " and "));
    }
    Ok(Some(clauses.join(" and ")))
}

fn join_clause(mut terms: Vec<String>, sep: &str) -> String {
    if terms.len() == 1 {
        terms.pop().unwrap_or_default()
    } else {
        format!("({})", terms.join(sep))
    }
}

fn validate_bed_path(path: &Path) -> Result<(), CoreError> {
    let meta = metadata(path)
        .map_err(|e| CoreError::Storage(format!("BED file {}: {e}", path.display())))?;
    if meta.is_dir() {
        return Err(CoreError::Storage(format!(
            "BED file {} is a directory",
            path.display()
        )));
    }
    File::open(path)
        .map_err(|e| CoreError::Storage(format!("BED file {}: {e}", path.display())))?;
    Ok(())
}

/// Quotes a BED path for the filter lexer's `@"..."` / `@'...'` file token without allowing any
/// filter syntax injection from spaces, parentheses, `#`, commas, or unbalanced quotes.
fn format_bed_token(path: &Path) -> Result<String, CoreError> {
    let Some(text) = path.to_str() else {
        return Err(CoreError::Codec(format!(
            "BED path {} is not valid UTF-8",
            path.display()
        )));
    };
    if text.is_empty() {
        return Err(CoreError::Codec("BED path cannot be empty".to_owned()));
    }
    if !text.contains('"') {
        Ok(format!("@\"{text}\""))
    } else if !text.contains('\'') {
        Ok(format!("@'{text}'"))
    } else {
        Err(CoreError::Codec(format!(
            "BED path {} contains both single and double quotes, which cannot be quoted in a \
             filter expression",
            path.display()
        )))
    }
}

/// Tracks multi-allele and fully-collapsed gene-mask rows across a `warptile gene-test` run.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CollapseDiagnostics {
    /// Tested gene-mask rows (excluding `MASK = ALL`) with `ALLELES >= 2`.
    pub multi_allele_rows: u64,
    /// Tested gene-mask rows with `ALLELES >= 2 && ALLELES == COLLAPSED`.
    pub fully_collapsed_rows: u64,
    /// Tests of an allele or a set without a result because Firth's test found no maximum.
    pub failed_fits: u64,
    saw_header: bool,
}

impl CollapseDiagnostics {
    /// Tallies emitted TSV rows from a written chunk (skipping only the TSV header and `MASK = ALL`).
    pub fn observe_tsv_chunk(&mut self, chunk: &str) {
        for line in chunk.lines() {
            if !self.saw_header && line.starts_with("CHROM\t") {
                self.saw_header = true;
                continue;
            }
            let mut cols = line.split('\t');
            let Some(mask) = cols.nth(5) else {
                continue;
            };
            if mask == "ALL" {
                continue;
            }
            let (Some(a_str), Some(c_str)) = (cols.nth(2), cols.next()) else {
                continue;
            };
            if let (Ok(alleles), Ok(collapsed)) = (a_str.parse::<u64>(), c_str.parse::<u64>())
                && alleles >= 2
            {
                self.multi_allele_rows = self.multi_allele_rows.saturating_add(1);
                if alleles == collapsed {
                    self.fully_collapsed_rows = self.fully_collapsed_rows.saturating_add(1);
                }
            }
        }
    }

    /// Writes `collapse_copies`, `multi_allele_rows`, and `fully_collapsed_rows` to the closing
    /// JSON status and logs an actionable warning when SKAT/SKAT-O/ACAT-V is active and at least
    /// half of all multi-allele rows collapsed into a single super-marker.
    pub fn finish(
        &self,
        status: &mut serde_json::Value,
        options: GeneTestOptions,
        excluded: &BTreeSet<String>,
    ) {
        set(status, "collapse_copies", json!(options.collapse_copies));
        set(status, "multi_allele_rows", json!(self.multi_allele_rows));
        set(
            status,
            "fully_collapsed_rows",
            json!(self.fully_collapsed_rows),
        );
        set(status, "failed_firth_fits", json!(self.failed_fits));
        if self.failed_fits > 0 {
            tracing::warn!(
                "Firth's test found no maximum in {} tests of an allele or a set. SKAT, SKAT-O, ACAT-V \
                 and STAAR-O leave out such alleles, although ALLELES counts them. Covariates with \
                 extreme values can cause this",
                self.failed_fits
            );
        }
        if !excluded.is_empty() {
            let names: Vec<&str> = excluded.iter().map(String::as_str).collect();
            set(status, "excluded_from_gene_p", json!(names));
        }
        if !options.recessive_compound_het
            && self.multi_allele_rows > 0
            && self.fully_collapsed_rows.saturating_mul(2) >= self.multi_allele_rows
        {
            let pct = self.fully_collapsed_rows.saturating_mul(100) / self.multi_allele_rows;
            let suggestion = if options.collapse_copies <= 1 {
                "`--collapse-copies 0` (disable collapsing)"
            } else {
                "`--collapse-copies 1` (singletons only) or `--collapse-copies 0` (disable collapsing)"
            };
            tracing::warn!(
                collapse_copies = options.collapse_copies,
                multi_allele_rows = self.multi_allele_rows,
                fully_collapsed_rows = self.fully_collapsed_rows,
                "{}/{} ({pct}%) multi-allele gene-mask rows had all alleles collapsed into one \
                 super-marker (collapse_copies={}); SKAT/SKAT-O/ACAT-V degenerate to Burden on \
                 those rows. Consider lowering to {suggestion}.",
                self.fully_collapsed_rows,
                self.multi_allele_rows,
                options.collapse_copies,
            );
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use std::path::PathBuf;

    #[test]
    fn compose_bed_where_handles_quotes_spaces_comments_and_rejects_paren_bypass() {
        let dir = tempfile::tempdir().unwrap();
        let a = dir.path().join("target (1) #a, 'ok'.bed");
        let b = dir.path().join("target \"quoted\".bed");
        let x = dir.path().join("segdup mask.bed");
        for p in [&a, &b, &x] {
            std::fs::write(p, "chr1\t0\t100\n").unwrap();
        }
        let beds = BedFilterArgs {
            include_bed: vec![a.clone(), b.clone()],
            exclude_bed: vec![x.clone()],
        };
        let expr = compose_bed_where(Some("af < 0.01 or ac == 1"), &beds)
            .unwrap()
            .unwrap();
        assert_eq!(
            expr,
            format!(
                "(af < 0.01 or ac == 1) and (in_bed(@\"{}\") or in_bed(@'{}')) and not in_bed(@\"{}\")",
                a.display(),
                b.display(),
                x.display()
            )
        );
        let with_comment = compose_bed_where(Some("af < 0.01 # keep rare"), &beds)
            .unwrap()
            .unwrap();
        assert!(with_comment.starts_with("(af < 0.01 # keep rare\n) and "));
        // Unbalanced-paren injection `af < 0.01) or (af >= 0` MUST be rejected before wrapping!
        let bypass = compose_bed_where(Some("af < 0.01) or (af >= 0"), &beds);
        assert!(bypass.is_err(), "paren bypass must fail syntax pre-check");
    }

    #[test]
    fn format_bed_token_rejects_both_quote_types() {
        let err = format_bed_token(&PathBuf::from("bad'and\"quotes.bed")).unwrap_err();
        assert!(err.to_string().contains("both single and double quotes"));
    }

    #[test]
    fn diagnostics_counts_rows_including_mask_named_mask() {
        let mut diag = CollapseDiagnostics::default();
        diag.observe_tsv_chunk(
            "CHROM\tSTART\tEND\tGENE\tGENE_ID\tMASK\tMAX_AF\tTRAIT\tALLELES\tCOLLAPSED\tLOW_CALL_RATE\n\
             chr1\t10\t20\tG1\t.\tM1\t0.01\tY\t1\t1\t0\n\
             chr1\t10\t20\tG2\t.\tMASK\t0.01\tY\t5\t5\t0\n\
             chr1\t10\t20\tG3\t.\tM1\t0.01\tY\t5\t2\t0\n\
             chr1\t10\t20\tG2\t.\tALL\tNA\tY\tNA\tNA\tNA\n",
        );
        assert_eq!(diag.multi_allele_rows, 2);
        assert_eq!(diag.fully_collapsed_rows, 1);
    }
}
