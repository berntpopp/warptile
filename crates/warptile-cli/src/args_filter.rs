//! Options of commands that select alleles with an expression.

use std::path::PathBuf;

use clap::Args;

/// An expression and the names in it.
#[derive(Debug, Args)]
#[command(next_help_heading = "Filter")]
pub struct FilterArgs {
    /// Keep only alleles for which this holds, such as `impact >= MODERATE and af < 0.01 and
    /// none(controls, carrier)`. The language is described in docs/spec/filter-language.md.
    #[arg(long = "where", value_name = "EXPR", allow_hyphen_values = true)]
    pub expression: Option<String>,
    /// Names a group of samples by a condition on the sample table, as in 'old=age >= 60'. Can be
    /// repeated.
    #[arg(long, value_name = "NAME=EXPR", requires = "expression")]
    pub group: Vec<String>,
    /// Names an expression that --where can use as a word, as in 'coding=impact >= LOW'. Can be
    /// repeated.
    #[arg(long, value_name = "NAME=EXPR", requires = "expression")]
    pub define: Vec<String>,
    /// File with one such definition per line. Can be repeated.
    #[arg(long, value_name = "FILE", requires = "expression")]
    pub definitions: Vec<PathBuf>,
}
