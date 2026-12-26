//! Arguments of the commands about what a store holds: `replace` and `regions`.

use std::path::PathBuf;

use clap::Args;

use crate::args::{CapsuleModeArg, StoreAccessArgs};

/// Arguments for `warptile replace`.
#[derive(Debug, Args)]
pub struct ReplaceArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Active `CallsetId` (`v1`) to replace.
    #[arg(long)]
    pub old_callset_id: u64,
    /// Fresh `CallsetId` (`v2`) for the replacement.
    #[arg(long)]
    pub new_callset_id: u64,
    /// Replacement `VCF`/`GVCF`/`BCF` input path.
    #[arg(long)]
    pub input: PathBuf,
    /// Capsule fidelity mode (default: `quantized` for `biobank-dual`, otherwise `lossless`).
    #[arg(long, value_enum)]
    pub mode: Option<CapsuleModeArg>,
    /// Coordinate system of the input (`GRCh38`, `GRCh37`, `T2T-CHM13v2.0` or another `seqcol` /
    /// `pggname` descriptor). Fixed by the first ingest (default `GRCh38`); input of another one is
    /// rejected.
    #[arg(long)]
    pub coord_system: Option<String>,
    /// Accept an input whose sample has another name than the replaced callset's.
    #[arg(long)]
    pub allow_sample_rename: bool,
}

/// Arguments for `warptile regions`.
#[derive(Debug, Args)]
pub struct RegionsArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Store the regions of a `BED` file (plain, gzipped or bgzipped) under a name, in place of an
    /// older set of that name. Overlapping and adjacent intervals are merged. Repeatable.
    #[arg(long, value_name = "NAME=FILE", value_parser = NamedFile::parse)]
    pub add: Vec<NamedFile>,
    /// Remove a set, before anything is added. Repeatable.
    #[arg(long, value_name = "NAME")]
    pub remove: Vec<String>,
    /// Print `JSON` instead of a table.
    #[arg(long)]
    pub json: bool,
}

/// A file and the name that it gets in the store, given as `NAME=FILE`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NamedFile {
    pub name: String,
    pub path: PathBuf,
}

impl NamedFile {
    /// Splits at the first `=`.
    ///
    /// # Errors
    /// Returns a message if there is none.
    pub fn parse(text: &str) -> Result<Self, String> {
        let (name, path) = text.split_once('=').ok_or("expected NAME=FILE")?;
        if name.is_empty() || path.is_empty() {
            return Err("expected NAME=FILE".to_owned());
        }
        Ok(Self {
            name: name.to_owned(),
            path: path.into(),
        })
    }
}
