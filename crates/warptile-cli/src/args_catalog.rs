//! Arguments of the commands about what a store holds: `replace`, `callsets`, `fields` and `regions`.

use std::path::PathBuf;

use clap::Args;

use crate::args::{CapsuleModeArg, StoreAccessArgs};
use crate::sample_values::ValueArgs;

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
    /// Genome to align indels to and to check `REF` with, see `warptile ingest`.
    #[arg(long, value_name = "FASTA")]
    pub reference: Option<PathBuf>,
    /// Text to tell this import from others in `warptile callsets`, such as `2026-reanalysis`.
    #[arg(long, value_parser = crate::import_log::parse_label)]
    pub label: Option<String>,
    /// Store imputed dosages too, see `warptile ingest`.
    #[arg(long)]
    pub dosages: bool,
    /// Minimum alternate read count (`AD_alt`) required for a `0/0` hom-ref call to emit a
    /// `SubthresholdWitness` (default: `2` on `locus-bcf`, `1` on dual-axis profiles).
    #[arg(long, value_name = "N")]
    pub min_witness_ad: Option<u16>,
    /// Tags and values of the person.
    #[command(flatten)]
    pub values: ValueArgs,
}

/// Arguments for `warptile cleanup`.
#[derive(Debug, Args)]
pub struct CleanupArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Only show how many files would be deleted and how large they are.
    #[arg(long)]
    pub dry_run: bool,
}

/// Arguments for `warptile callsets`.
#[derive(Debug, Args)]
pub struct CallsetsArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// List only the callsets of these samples: names or `id:<number>`.
    #[arg(long, value_delimiter = ',', value_name = "NAME")]
    pub sample: Vec<String>,
    /// Also list callsets that were replaced or deleted, or whose subject was erased. Without it, the
    /// list has the current callsets and the ones stored beside them.
    #[arg(long)]
    pub all: bool,
    /// Write a tab-separated table to this file (`-` for standard output), with `NA` for what is not
    /// known.
    #[arg(long, visible_alias = "output")]
    pub out: Option<PathBuf>,
    /// Print `JSON` instead of a table.
    #[arg(long, conflicts_with = "out")]
    pub json: bool,
    /// Make a stored callset the current one of its person and technology. The one that was current
    /// is kept. Counts, exports and analyses use the current callsets only.
    #[arg(long = "use", value_name = "CALLSET", group = "action", conflicts_with_all = LISTING)]
    pub use_callset: Option<u64>,
    /// Make the callsets with this label current, for the persons of `--sample` or for everyone.
    #[arg(long, value_name = "LABEL", group = "action", conflicts_with_all = ["all", "json", "out"])]
    pub use_label: Option<String>,
    /// Keep a current callset without a successor, so that another technology of the person decides.
    #[arg(long, value_name = "CALLSET", group = "action", conflicts_with_all = LISTING)]
    pub set_aside: Option<u64>,
    /// Compare the genotypes of two stored callsets: alleles that only one has, that both have with
    /// different genotypes, and equal ones. `--out` writes one line for each difference.
    #[arg(
        long,
        value_names = ["CALLSET", "CALLSET"],
        num_args = 2,
        group = "action",
        conflicts_with_all = ["all", "json", "sample"]
    )]
    pub compare: Option<Vec<u64>>,
}

/// Options of the list, which make no sense together with a change of one callset.
const LISTING: [&str; 4] = ["all", "json", "out", "sample"];

/// Arguments for `warptile fields`.
#[derive(Debug, Args)]
pub struct FieldsArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Show the field of this name in full, or else the names and values with this text in them,
    /// such as `missense`.
    pub name: Option<String>,
    /// Read the annotations in full and add how often each value occurs and the range of numbers.
    #[arg(long)]
    pub stats: bool,
    /// Print `JSON` instead of a table.
    #[arg(long)]
    pub json: bool,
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
