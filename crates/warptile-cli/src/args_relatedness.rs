//! `clap` argument definitions of `warptile relatedness`.

use std::path::PathBuf;

use clap::Args;

use crate::args::{ModalityArg, StoreAccessArgs};
use crate::args_filter::{AssumeHomRefArgs, FilterArgs, USES_GROUPS};

/// Arguments for `warptile relatedness` (kinship of all pairs of samples).
#[derive(Debug, Args)]
pub struct RelatednessArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Compare only these persons, who also decide which positions are used: samples or groups between
    /// commas, `@FILE` with a sample per line, or a condition on the sample table such as 'ukb and not
    /// withdrawn'.
    #[arg(
        long,
        value_name = "LIST|EXPR|@FILE",
        allow_hyphen_values = true,
        group = USES_GROUPS
    )]
    pub samples: Vec<String>,
    /// Which alleles to include (`--where`, `--group`, `--define`).
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Opt-in `--assume-hom-ref` / `--assume-hom-ref-bed` for variant-only stores (`#70`).
    #[command(flatten)]
    pub hom_ref: AssumeHomRefArgs,
    /// Annotation layer name used when `--where` refers to annotation fields (default: `default`).
    #[arg(long, value_name = "NAME")]
    pub annotation: Option<String>,
    /// Restrict kinship sites to 0-based BED target intervals (file path or stored `.wreg` region
    /// name).
    #[arg(long, value_name = "BED|NAME", visible_alias = "regions")]
    pub bed: Option<String>,
    /// Exclude kinship sites overlapping this 0-based BED file or stored `.wreg` region name.
    #[arg(long, value_name = "BED|NAME")]
    pub exclude_bed: Option<String>,
    /// Use only alleles listed in this TSV (`CHROM`, `POS`, `REF`, `ALT`), such as `warptile ld --out`.
    #[arg(long, value_name = "FILE")]
    pub alleles: Option<PathBuf>,
    /// Include all non-sex contigs (including unplaced/decoy contigs such as `GL*`/`KI*`) instead
    /// of restricting to canonical autosomes (`1..=22` / `chr1..=chr22`) by default.
    #[arg(long, default_value_t = false)]
    pub all_contigs: bool,
    /// Table of related pairs, for `--related` of `gwas` and `gene-test`: columns of
    /// `plink2 --make-king-table`, and the relationship.
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
    /// Write the names of samples of which no two are related, as many as can be found, for `--keep`
    /// of `gwas` and `gene-test`.
    #[arg(long, value_name = "FILE")]
    pub unrelated: Option<PathBuf>,
    /// Compare with the family relationships in this file (`PED` or `FAM`: family, sample, father,
    /// mother). It adds their kinship and the pairs that differ to the table.
    #[arg(long, value_name = "FILE")]
    pub pedigree: Option<PathBuf>,
    /// Smallest kinship of related pairs. Expected are 0.5 for duplicates and identical twins, 0.25
    /// for parents, children and siblings, 0.125 for relatives of second and 0.0625 of third degree.
    #[arg(long, default_value_t = 0.0442, allow_negative_numbers = true)]
    pub min_kinship: f64,
    /// Use positions where the rarer allele has at least this frequency.
    #[arg(long, visible_alias = "min-af", default_value_t = 0.01)]
    pub min_maf: f64,
    /// Use positions where at least this part of the samples has a genotype.
    #[arg(long, default_value_t = 0.95)]
    pub min_call_rate: f64,
    /// Leave out every second position until at most so many remain. 0 uses all.
    #[arg(long, default_value_t = 500_000)]
    pub max_sites: usize,
    /// Treat homozygous-reference genotypes with a quality below this value as missing, as for `gwas`.
    #[arg(long, value_parser = ["0", "20", "30"])]
    pub min_gq: Option<String>,
    /// Treat genotypes at positions with fewer reads as missing, as for `gwas`.
    #[arg(long, value_name = "READS")]
    pub min_depth: Option<u32>,
    /// Optional contig name filter (e.g., `chr1`). Only autosomes are used.
    #[arg(long)]
    pub contig: Option<String>,
    /// Optional sequencing/assay modality filter, as for `gwas`.
    #[arg(long, value_enum)]
    pub modality: Option<ModalityArg>,
}
