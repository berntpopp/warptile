//! `clap` arguments of `warptile export`.

use std::path::PathBuf;

use clap::{Args, ValueEnum};
use warptile_core::ConsequenceClass;

use crate::args::StoreAccessArgs;
use crate::args_filter::{FilterArgs, USES_GROUPS};

/// Arguments for `warptile export`.
#[derive(Debug, Args)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "CLI boolean flags for export"
)]
pub struct ExportArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Output format (`vcf`, `bcf`, `arrow-json`, `parquet`, `arrow-ipc`, `pgen`, `vcz`, `vrs`,
    /// `vrs-jsonl`).
    #[arg(long, value_enum)]
    pub format: ExportFormatArg,
    /// Output file path (output prefix for `--format pgen`, or directory for `--format vcz`).
    /// `-` streams `vcf`, `bcf`, `arrow-json`, `parquet`, `arrow-ipc`, or `vrs` to standard output
    /// and the status to standard error. A `.gz`/`.bgz` path makes `vcf` output `BGZF`-compressed.
    #[arg(long, visible_alias = "output-prefix")]
    pub output: PathBuf,
    /// Optional `CallsetId` for single-callset `vcf`, `bcf`, `arrow-json`, `parquet`, or
    /// `arrow-ipc` export (omit for cohort export).
    #[arg(long)]
    pub callset_id: Option<u64>,
    /// Do not write an index beside a compressed `vcf` or a `bcf` file. By default there is one:
    /// `.tbi` for `vcf` (`.csi` if a position is beyond 512 Mb) and `.csi` for `bcf`.
    #[arg(long, default_value_t = false, conflicts_with = "write_index")]
    pub no_index: bool,
    /// Explicit sibling index format for compressed `vcf` or `bcf` exports (`auto`, `tbi`, `csi`,
    /// or `none`). Default is `auto` (`.tbi` for `vcf.gz <= 512 Mb`, `.csi` for `> 512 Mb` or
    /// `bcf`).
    #[arg(long, value_enum)]
    pub write_index: Option<WriteIndexArg>,
    /// Write only the per-allele summary rows (`AC`, `AN`, ...) without genotype columns, for
    /// cohort `vcf` and `bcf`.
    #[arg(long, default_value_t = false, conflicts_with = "callset_id")]
    pub sites_only: bool,
    /// Write every allele of a cohort `vcf` or `bcf` export as a record of its own, so that the
    /// records do not depend on the chosen samples. Otherwise alleles that share `POS` and `REF` are
    /// joined where the genotypes allow it. A spanning deletion stays in the record as `*`.
    #[arg(long, default_value_t = false, conflicts_with = "callset_id")]
    pub split_alleles: bool,
    /// Restrict a cohort export to records overlapping these comma-separated regions: `chr`,
    /// `chr:pos`, or `chr:start-end` (1-based, inclusive, as in `bcftools -r`).
    #[arg(long, value_delimiter = ',', conflicts_with = "callset_id")]
    pub regions: Vec<String>,
    /// Restrict a cohort export to these samples: names between commas, in this order, a tag or group,
    /// `@FILE` with a name per line, or a condition on the sample table such as 'ukb and age >= 60'.
    /// Counts are computed over the selected samples.
    #[arg(long, value_name = "LIST|EXPR|@FILE", conflicts_with = "callset_id", group = USES_GROUPS)]
    pub samples: Vec<String>,
    /// Which alleles to export. The expression sees all samples of the store, whatever `--samples`
    /// says.
    #[command(flatten)]
    pub filter: FilterArgs,
    /// Annotation whose fields `--where` can use (default: `default`).
    #[arg(long, value_name = "NAME", requires = "expression")]
    pub annotation: Option<String>,
    /// Optional consequence filter pushed down onto `AlleleAnnotationTable` for `arrow-json`.
    #[arg(long, value_enum, value_delimiter = ',')]
    pub consequence: Vec<ConsequenceArg>,
    /// Optional comma-separated column names for `arrow-json` projection.
    #[arg(long, value_delimiter = ',')]
    pub fields: Vec<String>,
    /// Reference genome for `--format vrs` / `vrs-jsonl`: FASTA, which can be compressed.
    #[arg(long, value_name = "FASTA")]
    pub reference: Option<PathBuf>,
    /// Emit VRS 2.0 `ga4gh:VA.*` alleles for precise symbolic `<DEL>` variants using the loaded
    /// reference FASTA and stored symbolic span (`--format vrs` / `vrs-jsonl`). Assumes exact
    /// breakpoints (filter VCF `IMPRECISE`/`CIPOS` calls before ingest or with `--where`).
    #[arg(long, default_value_t = false)]
    pub precise_symbolic: bool,
    /// Optional IEEE-754 mantissa `BitRound` kept bits (`1..=23`) for `call_DS` in `--format vcz`.
    #[arg(long)]
    pub bitround: Option<u8>,
    /// Treat genotypes at positions with fewer reads (`.wcov` coverage track) as missing when
    /// evaluating `--where` and cohort export filters.
    #[arg(long, value_name = "READS")]
    pub min_depth: Option<u32>,
}

/// Sibling index selector for `--write-index` on `warptile export`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum WriteIndexArg {
    /// Automatically choose `.tbi` for `vcf.gz` (`<= 512 Mb`) and `.csi` for `bcf` or `> 512 Mb`.
    Auto,
    /// Write a Tabix `.tbi` index (`vcf.gz` only, coordinates `<= 512 Mb`).
    Tbi,
    /// Write a Coordinate-Sorted Index `.csi` (`vcf.gz` or `bcf`, supports contigs `> 512 Mb`).
    Csi,
    /// Disable sibling index emission.
    None,
}

/// Export format selector for `warptile export`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ExportFormatArg {
    /// Single-callset `VCF`, or a multi-sample cohort `VCF`.
    Vcf,
    /// `BCFv2.2`.
    Bcf,
    /// Apache Arrow `RecordBatch` serialized as JSON rows.
    ArrowJson,
    /// Streaming binary Apache Parquet (Zstd-compressed, `8,192`-row batches).
    Parquet,
    /// Streaming binary Apache Arrow IPC (Feather v2 `.arrow`, `8,192`-row batches).
    ArrowIpc,
    /// PLINK 2 `.pgen` / `.pvar` / `.psam` fileset.
    Pgen,
    /// VCF Zarr v2 (`vcz`) directory store.
    Vcz,
    /// TSV of the alleles with their GA4GH `VRS` 2.0 identifiers.
    Vrs,
    /// JSON Lines of GA4GH `VRS` 2.0 `Allele` and paired `BND` `Adjacency` objects.
    VrsJsonl,
}

/// Functional consequence class CLI enum mapping 1:1 to [`ConsequenceClass`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ConsequenceArg {
    /// Missense substitution.
    Missense,
    /// Loss-of-function (stop-gained / frameshift / canonical splice).
    LossOfFunction,
    /// Synonymous substitution.
    Synonymous,
    /// Splice-region variant.
    Splice,
    /// Intronic variant.
    Intronic,
    /// Intergenic variant.
    Intergenic,
    /// Regulatory variant.
    Regulatory,
    /// Structural variant consequence.
    Structural,
    /// Tandem-repeat expansion.
    RepeatExpansion,
}

impl ConsequenceArg {
    /// Converts 1:1 to canonical [`ConsequenceClass`].
    #[must_use]
    pub const fn to_class(self) -> ConsequenceClass {
        match self {
            Self::Missense => ConsequenceClass::Missense,
            Self::LossOfFunction => ConsequenceClass::LossOfFunction,
            Self::Synonymous => ConsequenceClass::Synonymous,
            Self::Splice => ConsequenceClass::Splice,
            Self::Intronic => ConsequenceClass::Intronic,
            Self::Intergenic => ConsequenceClass::Intergenic,
            Self::Regulatory => ConsequenceClass::Regulatory,
            Self::Structural => ConsequenceClass::Structural,
            Self::RepeatExpansion => ConsequenceClass::RepeatExpansion,
        }
    }
}

impl From<ConsequenceArg> for ConsequenceClass {
    fn from(value: ConsequenceArg) -> Self {
        value.to_class()
    }
}
