//! CLI flag definitions for `warptile gene-test` and `warptile gwas` ergonomics (`#76`):
//! `--collapse-copies`, `--control-mask`, `--exclude-from-gene-p`, `--include-bed`, and
//! `--exclude-bed`.

use std::path::PathBuf;

use clap::Args;

/// Default `collapse_copies` threshold for `warptile gene-test`: collapses singletons (`MAC == 1`)
/// only, preserving `MAC >= 2` bidirectional signals in clinical WES cohorts while maintaining
/// numerical stability on singletons (`#76`).
pub const DEFAULT_GENE_TEST_COLLAPSE_COPIES: u32 = 1;

/// Convenience `--include-bed` / `--exclude-bed` 0-based BED interval filters (`#76`).
///
/// Desugars cleanly into the `in_bed(@...)` filter pipeline and composes with `--where`, `--mask`,
/// `--rare-in`, and `--genes` (unlike `gene-test --regions`).
#[derive(Debug, Clone, Default, Args)]
pub struct BedFilterArgs {
    /// Keep only alleles overlapping at least one interval in these 0-based BED file(s).
    ///
    /// Repeatable: multiple files are combined with OR, and composed with `--where` via AND.
    /// Works alongside `--mask`, `--rare-in`, and `--genes` (unlike `--regions`).
    #[arg(long = "include-bed", value_name = "BED")]
    pub include_bed: Vec<PathBuf>,
    /// Exclude alleles overlapping any interval in these 0-based BED file(s).
    ///
    /// Repeatable: multiple files are combined with AND NOT, and composed with `--where` via AND.
    /// Use this to mask GIAB low-mappability / segmental-duplication regions (such as `PKD1`
    /// exons 1-33) without conflicting with `--mask`, `--rare-in`, or `--genes`. For VEP
    /// annotations, combine with `warptile annotate --transcripts-with CANONICAL` to prevent
    /// non-canonical transcripts (such as `cds_end_NF`) from promoting intronic indels to
    /// `LOF=HC`.
    #[arg(long = "exclude-bed", value_name = "BED")]
    pub exclude_bed: Vec<PathBuf>,
}

impl BedFilterArgs {
    /// Returns `true` when neither `--include-bed` nor `--exclude-bed` was supplied.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.include_bed.is_empty() && self.exclude_bed.is_empty()
    }
}

/// Ergonomic options for `warptile gene-test` (`#76`): ultra-rare collapsing threshold,
/// negative-control calibration masks excluded from `MASK = ALL`, and BED interval filters.
#[derive(Debug, Clone, Args)]
pub struct GeneTestErgonomicsArgs {
    /// Alleles with `MAC <= N` are collapsed into one super-marker for SKAT, SKAT-O, and ACAT-V.
    ///
    /// `0` disables collapsing entirely. Default `1` collapses singletons (`MAC == 1`) only,
    /// preserving bidirectional `MAC >= 2` signals on clinical WES cohorts (whereas `10`
    /// reproduces legacy biobank collapsing and can degenerate multi-allele SKAT-O to Burden).
    /// For skewed or heavy-tailed quantitative traits, pass `--rank-normalize` (un-normalized
    /// skewed traits inflate rare-variant tests, most strongly `P_ACATV` and `P`; raising
    /// `--collapse-copies` reduces but does not remove this inflation).
    #[arg(
        long = "collapse-copies",
        value_name = "N",
        default_value_t = DEFAULT_GENE_TEST_COLLAPSE_COPIES
    )]
    pub collapse_copies: u32,
    /// Negative-control / calibration mask written as `NAME=TERM[,TERM...]` (e.g.
    /// `N=synonymous_variant`), tested in the same single pass as `--mask` while strictly excluded
    /// from `MASK = ALL` omnibus `--gene-p` combinations. Can be repeated.
    #[arg(
        long = "control-mask",
        value_name = "NAME=TERMS",
        conflicts_with_all = ["regions", "set_list"]
    )]
    pub control_masks: Vec<String>,
    /// Comma-separated or repeatable mask names to test normally while strictly excluding from
    /// `MASK = ALL` omnibus `--gene-p` combinations (e.g. `--exclude-from-gene-p N,SYN`).
    #[arg(
        long = "exclude-from-gene-p",
        value_name = "NAMES",
        value_delimiter = ','
    )]
    pub exclude_from_gene_p: Vec<String>,
    /// Export `--control-mask` / `--exclude-from-gene-p` masks in `--export-summary` output,
    /// flagged with `IS_CONTROL=1` so `warptile meta-gene` runs calibration tests on them while
    /// still excluding them from `MASK = ALL` omnibus combinations (`#84.2`).
    #[arg(long = "export-control-masks")]
    pub export_control_masks: bool,
    /// Skip traits whose null model fails upfront validation (e.g. covariate separation or zero
    /// cases/controls) with a warning naming the trait and offending covariate, allowing remaining
    /// valid traits in a multi-trait batch to complete (`#84.4`).
    #[arg(long = "skip-failed-traits")]
    pub skip_failed_traits: bool,
    /// Convenience `--include-bed` and `--exclude-bed` 0-based BED interval filters.
    #[command(flatten)]
    pub beds: BedFilterArgs,
}

impl Default for GeneTestErgonomicsArgs {
    fn default() -> Self {
        Self {
            collapse_copies: DEFAULT_GENE_TEST_COLLAPSE_COPIES,
            control_masks: Vec::new(),
            exclude_from_gene_p: Vec::new(),
            export_control_masks: false,
            skip_failed_traits: false,
            beds: BedFilterArgs::default(),
        }
    }
}
