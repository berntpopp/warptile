//! Arguments of `warptile annotate`.

use std::path::PathBuf;

use clap::{ArgGroup, Args};

use crate::args::{ConsequenceArg, StoreAccessArgs};

/// Arguments for `warptile annotate`.
#[derive(Debug, Args)]
#[allow(clippy::struct_excessive_bools)]
#[command(group(ArgGroup::new("import").args(["input", "refresh", "vep", "gene_table"]).multiple(true)))]
#[command(group(ArgGroup::new("annotator").args(["input", "vep", "gene_table"])))]
pub struct AnnotateArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Import genes, effects and scores for all alleles from the output of VEP (`--vcf`, `--json` or
    /// `--tab --uploaded_allele`, or the directory of vep-rs with `--output_format parquet
    /// --uploaded_allele`), from `VCF` files of `SnpEff` (`ANN`), or from tables with the columns `CHROM POS REF ALT` and any of
    /// `GENE GENE_ID IMPACT CONSEQUENCE LOF`. Plain or bgzipped. Genotypes in the files are ignored
    /// and those of the store are not rewritten.
    #[arg(long, num_args = 1.., value_name = "FILE", conflicts_with_all = ["allele", "contig", "consequence"])]
    pub input: Vec<PathBuf>,
    /// Annotate all alleles of the store with VEP or vep-rs, without files in between. The options that
    /// say how come last, after `--`: `--vep vep --fields CADD_PHRED -- --cache --offline --symbol`.
    /// Those for input and output are added. Run it again after alleles were added to the store.
    #[arg(long, value_name = "PROGRAM", conflicts_with_all = ["input", "refresh", "allele", "contig", "consequence"])]
    pub vep: Option<PathBuf>,
    /// Options for the program of `--vep`.
    #[arg(last = true, requires = "vep", value_name = "VEP OPTIONS")]
    pub vep_arguments: Vec<String>,
    /// Force `--vep` to re-annotate every allele from scratch instead of reusing existing rows
    /// (use after upgrading VEP, its cache, plugins, or changing `--custom` / field options).
    #[arg(long = "force-full-refresh", alias = "full-refresh", requires = "vep")]
    pub full_refresh: bool,
    /// Skip pre-flight executable/`--custom`/`--plugin` path checks before launching `--vep`
    /// (use when VEP runs inside a container whose mount paths are not visible on the host).
    #[arg(long, requires = "vep")]
    pub skip_preflight: bool,
    /// Import the annotation `--name` again, with the options of the last import and from the same
    /// files. Do so after alleles were added to the store, and if a command says that an older version
    /// wrote the annotation. `--input` names the files if they are not where they were.
    #[arg(long, conflicts_with_all = ["allele", "contig", "consequence", "fields", "text_fields", "transcripts_with", "gene_table", "merge"])]
    pub refresh: bool,
    /// Join a gene-level annotation TSV (plain or gzipped) onto an existing annotation layer in
    /// place without rewriting per-window allele payloads. Use with `--fields` / `--text-fields`.
    #[arg(long, value_name = "TSV", conflicts_with_all = ["input", "vep", "refresh", "merge", "allele", "contig", "consequence", "transcripts_with"])]
    pub gene_table: Option<PathBuf>,
    /// Gene identifier column in `--gene-table` (default: auto-detect `SYMBOL`, `GENE`,
    /// `HGNC_SYMBOL`, `GENE_ID`, or `ENSEMBL_GENE_ID`).
    #[arg(long, value_name = "COL", requires = "gene_table")]
    pub gene_key: Option<String>,
    /// Merge new or updated variant-level `--fields` / `--text-fields` from `--input` onto an
    /// existing annotation layer without overwriting existing transcripts, consequences, genes, or
    /// provenance.
    #[arg(long, requires = "input", conflicts_with_all = ["vep", "refresh", "gene_table", "allele", "contig", "consequence"])]
    pub merge: bool,
    /// Name of the annotation. Importing under the same name again replaces its variant columns
    /// while preserving and remapping any gene-level `--gene-table` fields.
    #[arg(long, default_value = "default", requires = "import")]
    pub name: String,
    /// Numeric fields to keep, such as `gnomADe_AF,CADD_PHRED`: of `CSQ`, `INFO`, or the table.
    /// Transcripts of a gene that disagree give the largest number, or the smallest for scores that
    /// fall with the damage, such as `SIFT` and `LOEUF`, and for `DISTANCE` the one nearest to zero.
    /// `NAME:min`, `NAME:max` and `NAME:abs` choose.
    #[arg(long, value_delimiter = ',', requires = "annotator")]
    pub fields: Vec<String>,
    /// Text fields to keep, such as `CLIN_SIG,HGVSp`: of `CSQ`, `INFO`, or the table. Lists are
    /// divided into their terms, and transcripts of a gene united. A `VCF` without `CSQ` and `ANN`,
    /// such as that of `ClinVar`, needs only these fields in `INFO`.
    #[arg(long, value_delimiter = ',', requires = "annotator")]
    pub text_fields: Vec<String>,
    /// Use only transcripts that have a value in this field, such as `MANE_SELECT` or `CANONICAL`.
    #[arg(long, value_name = "FIELD", requires = "annotator")]
    pub transcripts_with: Option<String>,
    /// Target 128-character hex `AlleleUid` (or omit and specify `--contig` + `--pos`).
    #[arg(long)]
    pub allele: Option<String>,
    /// Target contig name when selecting alleles by locus.
    #[arg(long)]
    pub contig: Option<String>,
    /// Target 0-based genomic position when selecting alleles by locus.
    #[arg(long)]
    pub pos: Option<u32>,
    /// Optional ALT base filter when selecting alleles by locus.
    #[arg(long)]
    pub alt: Option<String>,
    /// Functional consequence class(es) to attach to the selected alleles.
    #[arg(
        long,
        value_enum,
        value_delimiter = ',',
        required_unless_present_any = ["input", "refresh", "vep", "gene_table"]
    )]
    pub consequence: Vec<ConsequenceArg>,
}
