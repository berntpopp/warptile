//! Arguments of `warptile annotate`.

use std::path::PathBuf;

use clap::{ArgGroup, Args};

use crate::args::{ConsequenceArg, StoreAccessArgs};

/// Arguments for `warptile annotate`.
#[derive(Debug, Args)]
#[command(group(ArgGroup::new("import").args(["input", "refresh"]).multiple(true)))]
pub struct AnnotateArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Import genes, effects and scores for all alleles from the output of VEP (`--vcf`, `--json` or
    /// `--tab --uploaded_allele`), from `VCF` files of `SnpEff` (`ANN`), or from tables with the columns `CHROM POS REF ALT` and any of
    /// `GENE GENE_ID IMPACT CONSEQUENCE LOF`. Plain or bgzipped. Genotypes in the files are ignored
    /// and those of the store are not rewritten.
    #[arg(long, num_args = 1.., value_name = "FILE", conflicts_with_all = ["allele", "contig", "consequence"])]
    pub input: Vec<PathBuf>,
    /// Import the annotation `--name` again, with the options of the last import and from the same
    /// files. Do so after alleles were added to the store, and if a command says that an older version
    /// wrote the annotation. `--input` names the files if they are not where they were.
    #[arg(long, conflicts_with_all = ["allele", "contig", "consequence", "fields", "text_fields", "transcripts_with"])]
    pub refresh: bool,
    /// Name of the annotation. Importing under the same name again replaces it.
    #[arg(long, default_value = "default", requires = "import")]
    pub name: String,
    /// Numeric fields to keep, such as `gnomADe_AF,CADD_PHRED`: of `CSQ`, `INFO`, or the table.
    /// Transcripts of a gene that disagree give the largest number, or the smallest for scores that
    /// fall with the damage, such as `SIFT` and `LOEUF`, and for `DISTANCE` the one nearest to zero.
    /// `NAME:min`, `NAME:max` and `NAME:abs` choose.
    #[arg(long, value_delimiter = ',', requires = "input")]
    pub fields: Vec<String>,
    /// Text fields to keep, such as `CLIN_SIG,HGVSp`: of `CSQ`, `INFO`, or the table. Lists are
    /// divided into their terms, and transcripts of a gene united. A `VCF` without `CSQ` and `ANN`,
    /// such as that of `ClinVar`, needs only these fields in `INFO`.
    #[arg(long, value_delimiter = ',', requires = "input")]
    pub text_fields: Vec<String>,
    /// Use only transcripts that have a value in this field, such as `MANE_SELECT` or `CANONICAL`.
    #[arg(long, value_name = "FIELD", requires = "input")]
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
        required_unless_present_any = ["input", "refresh"]
    )]
    pub consequence: Vec<ConsequenceArg>,
}
