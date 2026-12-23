//! `clap` argument definitions for compressive analytics subcommands (`prs` and `gwas`).

use std::path::PathBuf;

use clap::Args;

use crate::args::{ModalityArg, StoreAccessArgs};

/// Arguments for `warptile prs` (compressive multi-trait batch Polygenic Risk Scoring).
#[derive(Debug, Args)]
pub struct PrsArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Path to weights TSV (`TRAIT\tCHROM\tPOS_1BASED\tREF\tALT\tWEIGHT` or
    /// `TRAIT\tALLELE_UID_HEX\tWEIGHT`).
    #[arg(long)]
    pub weights: PathBuf,
    /// Optional sequencing/assay modality filter (omit to use highest-precedence active modality).
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
    /// Optional TSV output file path (`SUBJECT_ID\t<trait1>\t...`).
    #[arg(long, visible_alias = "output")]
    pub out: Option<PathBuf>,
}

/// Arguments for `warptile gwas` (compressive multi-trait GWAS `X^T · Y` sufficient statistics).
#[derive(Debug, Args)]
pub struct GwasArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Path to phenotype TSV (`SUBJECT_ID\t<pheno1>[\t<pheno2>...]`).
    #[arg(long)]
    pub phenotypes: PathBuf,
    /// Optional contig name filter (e.g., `chr1`).
    #[arg(long)]
    pub contig: Option<String>,
    /// Optional inclusive 0-based start coordinate filter.
    #[arg(long)]
    pub start: Option<u32>,
    /// Optional exclusive 0-based end coordinate filter.
    #[arg(long)]
    pub end: Option<u32>,
    /// Optional sequencing/assay modality filter (omit to use highest-precedence active modality).
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
    /// Optional TSV output file path (`CHROM\tPOS\tALLELE_UID\tXTY_0...`, 1-based `POS`).
    #[arg(long, visible_alias = "output")]
    pub out: Option<PathBuf>,
}
