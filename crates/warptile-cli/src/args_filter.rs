//! Options of commands that select alleles with an expression.

use std::path::PathBuf;

use clap::{ArgGroup, Args};

/// Options that `--group` is of use for. A command can add its own to `--where`.
pub const USES_GROUPS: &str = "uses_groups";
/// The same for `--define` and `--definitions`.
pub const USES_DEFINITIONS: &str = "uses_definitions";

/// An expression and the names in it.
#[derive(Debug, Args)]
#[command(next_help_heading = "Filter")]
#[command(group(ArgGroup::new(USES_GROUPS).multiple(true)))]
#[command(group(ArgGroup::new(USES_DEFINITIONS).multiple(true)))]
pub struct FilterArgs {
    /// Keep only alleles for which this holds, such as `impact >= MODERATE and af < 0.01 and
    /// none(controls, carrier)`. The language is described in docs/spec/filter-language.md.
    #[arg(
        long = "where",
        value_name = "EXPR",
        allow_hyphen_values = true,
        groups = [USES_GROUPS, USES_DEFINITIONS]
    )]
    pub expression: Option<String>,
    /// Names a group of samples by a condition on the sample table, as in 'old=age >= 60'. It can
    /// use the names of groups before it. Can be repeated.
    #[arg(long, value_name = "NAME=EXPR", requires = USES_GROUPS)]
    pub group: Vec<String>,
    /// Names an expression that --where can use as a word, as in 'coding=impact >= LOW'. Can be
    /// repeated.
    #[arg(long, value_name = "NAME=EXPR", requires = USES_DEFINITIONS)]
    pub define: Vec<String>,
    /// File with one such definition per line. Can be repeated.
    #[arg(long, value_name = "FILE", requires = USES_DEFINITIONS)]
    pub definitions: Vec<PathBuf>,
}

/// Opt-in `--assume-hom-ref` / `--assume-hom-ref-bed` / `--assume-hom-ref-coverage` options
/// flattened ONLY into commands that wire [`crate::store_open::apply_assume_hom_ref_args`] (`#70` B3,
/// `#83.5`).
#[derive(Debug, Clone, Default, Args)]
#[allow(clippy::struct_field_names)]
pub struct AssumeHomRefArgs {
    /// Opt in to treating absent (`Band0Uncallable`) sites as homozygous-reference (`0/0`) on
    /// variant-only stores (`total_ref_blocks == 0`, matching `bcftools merge -0`). Explicit
    /// `./.` no-calls on VCF variant lines stay missing (`#83.4`).
    #[arg(long, default_value_t = false)]
    pub assume_hom_ref: bool,
    /// Scope `--assume-hom-ref` to 0-based target BED intervals (implies `--assume-hom-ref`).
    #[arg(long, value_name = "BED")]
    pub assume_hom_ref_bed: Option<PathBuf>,
    /// Scope `--assume-hom-ref` per subject to each sample's stored `.wcov` target/depth track
    /// (`warptile coverage --targets` / `--input`), keeping explicit `./.` as missing (`#83.5`).
    #[arg(long, default_value_t = false)]
    pub assume_hom_ref_coverage: bool,
}
