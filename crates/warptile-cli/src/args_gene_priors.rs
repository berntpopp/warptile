//! CLI arguments for gene-prior weighted FDR (`warptile gene-test --gene-priors`).

use clap::Args;

/// Gene-prior weighted multiple testing options (Genovese et al., *Biometrika* 2006 `wBH`),
/// flattened onto [`crate::args_analytics::GeneTestArgs`].
#[derive(Debug, Clone, Args)]
pub struct GenePriorsArgs {
    /// Gene-level prior score source for weighted Benjamini-Hochberg (`wBH`) FDR: either a
    /// gene-level numeric field on the annotation layer (e.g. `ngs`) or a TSV/whitespace file
    /// (`GENE\tSCORE`, plain or gzipped). Adjusts the `P` column grouped per `(TRAIT, MASK, MAX_AF)`
    /// (including `ALL` rows) and emits `PRIOR_W`, `Q_BH`, and `Q_WBH` columns.
    #[arg(long, value_name = "FIELD|FILE")]
    pub gene_priors: Option<String>,
    /// Exponent applied to `max(score, 0)` in `w_raw = floor + max(score, 0)^power`.
    #[arg(long, default_value_t = 3.0, requires = "gene_priors")]
    pub prior_power: f64,
    /// Baseline weight floor added to every gene (and assigned to genes missing a prior).
    #[arg(long, default_value_t = 0.05, requires = "gene_priors")]
    pub prior_floor: f64,
}
