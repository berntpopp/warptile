//! `clap` argument definitions of `warptile samples`.

use std::path::PathBuf;

use clap::{ArgGroup, Args};

use crate::args::StoreAccessArgs;

/// What `--samples` chooses persons for.
const CHANGES_PERSONS: &str = "changes_persons";

/// Arguments for `warptile samples` (tags, attributes and saved groups of samples).
#[derive(Debug, Args)]
#[command(group(ArgGroup::new(CHANGES_PERSONS).multiple(true).requires("samples")))]
pub struct SamplesArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Table to add: a header, then one row per sample, with the sample name (or `id:<number>`)
    /// first. Columns are free, such as `status`, `batch`, `kit` or `mean_depth`. Values replace
    /// those stored before; `NA`, `.` and empty cells remove them. Other samples and columns stay. The
    /// column `tags` has the tags of a person, separated by commas, and replaces all that it had.
    #[arg(long, value_name = "FILE")]
    pub input: Option<PathBuf>,
    /// Remove these columns, before `--input` is read.
    #[arg(long, value_delimiter = ',', value_name = "NAME")]
    pub remove: Vec<String>,
    /// Write the sample table with name, subject, sex, attributes and tags of every sample. `--input`
    /// reads it again.
    #[arg(long, visible_alias = "output")]
    pub out: Option<PathBuf>,
    /// The persons for `--add-tag`, `--remove-tag` and `--set`: samples or groups between commas,
    /// `@FILE` with a sample per line, or a condition such as 'batch == 7 and not ukb'. `everyone` is
    /// all of them. They are chosen before the command changes anything.
    #[arg(
        long,
        value_name = "LIST|EXPR|@FILE",
        allow_hyphen_values = true,
        requires = CHANGES_PERSONS
    )]
    pub samples: Vec<String>,
    /// Give the persons of `--samples` these tags. A tag is a fixed list of persons, such as a cohort.
    #[arg(long, value_delimiter = ',', value_name = "NAME", group = CHANGES_PERSONS)]
    pub add_tag: Vec<String>,
    /// Take these tags from the persons of `--samples`. A tag that nobody has is gone.
    #[arg(long, value_delimiter = ',', value_name = "NAME", group = CHANGES_PERSONS)]
    pub remove_tag: Vec<String>,
    /// Give the persons of `--samples` this value of a column. `NA` or nothing removes the value. Can
    /// be repeated.
    #[arg(long, value_name = "COLUMN=VALUE", group = CHANGES_PERSONS)]
    pub set: Vec<String>,
    /// Give a tag another name.
    #[arg(long, value_name = "OLD=NEW")]
    pub rename_tag: Option<String>,
    /// Save a condition on the sample table as a group, such as 'eur_cases=ancestry == EUR and status
    /// == 2'. It is evaluated anew at each use and so follows the data; `--add-tag NAME --samples
    /// GROUP` makes a fixed list of it. Can be repeated.
    #[arg(long, value_name = "NAME=EXPR")]
    pub save_group: Vec<String>,
    /// Remove these saved groups.
    #[arg(long, value_delimiter = ',', value_name = "NAME")]
    pub remove_group: Vec<String>,
    /// Show the result and how many persons would change, but change nothing.
    #[arg(long)]
    pub dry_run: bool,
    /// Allow `--save-group` to replace a group, and changes after which a saved group cannot be used
    /// any more.
    #[arg(long)]
    pub force: bool,
}
