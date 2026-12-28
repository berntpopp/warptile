//! `warptile tr`: native `TRGT` / `ExpansionHunter` / `GangSTR` tandem-repeat ingestion,
//! summary statistics, and cohort outlier queries.

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs;
use std::io::Read as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{Args, Subcommand};
use flate2::read::MultiGzDecoder;
use serde_json::{Value, json};
use sha2::{Digest as _, Sha256};
use warptile_catalog::{TrCatalog, TrOutlierQuery, parse_trgt_vcf};
use warptile_core::{ContigId, CoreError, GlobalSubjectId};

use crate::args::StoreAccessArgs;
use crate::cmd_analytics::finish;
use crate::cmd_relatedness::write_file;
use crate::sample_lookup::SampleLookup;
use crate::store_lock::atomic_write_bytes;
use crate::store_meta::StoreMeta;
use crate::store_open::open_store_for_read;

const TR_CATALOG_FILE: &str = "tr_catalog.wtr";

/// Arguments for `warptile tr` (tandem-repeat allele length/motif catalog & outlier queries).
#[derive(Debug, Args)]
pub struct TrArgs {
    /// Subcommand for tandem-repeat management and queries.
    #[command(subcommand)]
    pub command: TrCommand,
}

/// Subcommands of `warptile tr`.
#[derive(Debug, Subcommand)]
pub enum TrCommand {
    /// Ingest a `TRGT`, `ExpansionHunter`, or `GangSTR` VCF (plain or `.vcf.gz`) into the store.
    Ingest(TrIngestArgs),
    /// Query tandem-repeat calls and cohort expansion outliers.
    Query(TrQueryArgs),
    /// Compute per-locus cohort repeat length/unit distribution statistics.
    Stats(TrStatsArgs),
}

/// Arguments for `warptile tr ingest`.
#[derive(Debug, Args)]
pub struct TrIngestArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Input `TRGT` / `ExpansionHunter` / `GangSTR` VCF (plain text or `.gz`).
    #[arg(long, value_name = "VCF")]
    pub input: PathBuf,
}

/// Arguments for `warptile tr query`.
#[derive(Debug, Args)]
pub struct TrQueryArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Restrict to exact `TRID` locus identifier (e.g., `FMR1_CGG`).
    #[arg(long)]
    pub trid: Option<String>,
    /// Genomic interval (`chrX:147911000-147913000` or `chrX`).
    #[arg(long)]
    pub region: Option<String>,
    /// Minimum longest-allele repeat units (`repeat_units >= N`).
    #[arg(long)]
    pub min_units: Option<u32>,
    /// Minimum longest-allele length in base pairs (`repeat_bp >= N`).
    #[arg(long)]
    pub min_bp: Option<u32>,
    /// Minimum robust MAD-based Z-score across cohort alleles.
    #[arg(long)]
    pub min_z: Option<f64>,
    /// Minimum empirical cohort percentile (`0.0..=1.0`).
    #[arg(long)]
    pub min_percentile: Option<f64>,
    /// Return only calls meeting or exceeding known clinical pathogenic expansion thresholds.
    #[arg(long, default_value_t = false)]
    pub pathogenic_only: bool,
    /// Minimum spanning read support (`FORMAT/SD`).
    #[arg(long, default_value_t = 0)]
    pub min_sd: u16,
    /// Comma-separated sample names to include.
    #[arg(long, value_delimiter = ',')]
    pub samples: Vec<String>,
    /// TSV output file path (or `-` for stdout).
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
}

/// Arguments for `warptile tr stats`.
#[derive(Debug, Args)]
pub struct TrStatsArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Restrict to exact `TRID` locus identifier.
    #[arg(long)]
    pub trid: Option<String>,
    /// Minimum spanning read support (`FORMAT/SD`).
    #[arg(long, default_value_t = 0)]
    pub min_sd: u16,
    /// TSV output file path (or `-` for stdout).
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
}

/// Executes `warptile tr`.
///
/// # Errors
/// Returns [`CoreError`] on malformed VCF inputs, missing catalog, or I/O errors.
pub async fn run_tr(args: &TrArgs) -> Result<Value, CoreError> {
    match &args.command {
        TrCommand::Ingest(a) => run_ingest(a).await,
        TrCommand::Query(a) => run_query(a).await,
        TrCommand::Stats(a) => run_stats(a).await,
    }
}

fn tr_catalog_path(meta: &StoreMeta) -> PathBuf {
    meta.annotations_dir()
        .parent()
        .map_or_else(|| meta.annotations_dir(), Path::to_path_buf)
        .join(TR_CATALOG_FILE)
}

fn load_tr_catalog(meta: &StoreMeta) -> Result<TrCatalog, CoreError> {
    let path = tr_catalog_path(meta);
    if !path.exists() {
        return Ok(TrCatalog::new());
    }
    let bytes =
        fs::read(&path).map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    TrCatalog::decode(&bytes)
}

fn save_tr_catalog(meta: &StoreMeta, catalog: &TrCatalog) -> Result<(), CoreError> {
    let path = tr_catalog_path(meta);
    let bytes = catalog.encode()?;
    atomic_write_bytes(&path, &bytes)
}

/// Reads plain or gzip-compressed UTF-8 text from `path`.
pub(crate) fn read_text_maybe_gz(path: &Path) -> Result<String, CoreError> {
    let bytes =
        fs::read(path).map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut decoder = MultiGzDecoder::new(bytes.as_slice());
        let mut out = String::new();
        decoder
            .read_to_string(&mut out)
            .map_err(|e| CoreError::Codec(format!("gunzip {}: {e}", path.display())))?;
        Ok(out)
    } else {
        String::from_utf8(bytes)
            .map_err(|e| CoreError::Codec(format!("UTF-8 {}: {e}", path.display())))
    }
}

async fn run_ingest(args: &TrIngestArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_samples_loaded()?;
    let live = engine.live_subjects(None)?;
    let lookup = SampleLookup::new(&meta, &live);
    let text = read_text_maybe_gz(&args.input)?;

    let incoming = parse_trgt_vcf(
        &text,
        &|name| {
            lookup
                .resolve(name)
                .ok()
                .flatten()
                .unwrap_or_else(|| fallback_subject_id(name))
        },
        &|chrom| meta.contigs.id_of(chrom).unwrap_or(ContigId(0)),
    )?;
    let ingested_loci = incoming.len();
    let ingested_calls = incoming.total_calls();
    let mut catalog = load_tr_catalog(&meta)?;
    catalog.merge(incoming);
    save_tr_catalog(&meta, &catalog)?;

    Ok(finish(
        json!({
            "ingested_loci": ingested_loci,
            "ingested_calls": ingested_calls,
            "total_loci": catalog.len(),
            "total_calls": catalog.total_calls(),
            "input": args.input.display().to_string(),
        }),
        started,
        engine.range_fetch_stats(),
    ))
}

async fn run_query(args: &TrQueryArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (engine, meta, _keyring) = open_store_for_read(&args.access).await?;
    let catalog = load_tr_catalog(&meta)?;
    let (contig, start_0based, end_0based_excl) = match &args.region {
        Some(spec) => {
            let (c, s, e) = parse_region_spec(spec)?;
            (Some(c), s, e)
        }
        None => (None, None, None),
    };
    let samples = (!args.samples.is_empty())
        .then(|| args.samples.iter().cloned().collect::<BTreeSet<String>>());
    let query = TrOutlierQuery {
        trid: args.trid.clone(),
        contig,
        start_0based,
        end_0based_excl,
        min_repeat_units: args.min_units,
        min_repeat_bp: args.min_bp,
        min_z_score: args.min_z,
        min_percentile: args.min_percentile,
        pathogenic_only: args.pathogenic_only,
        min_span_reads: args.min_sd,
        samples,
    };
    let hits = catalog.query_outliers(&query);
    let mut tsv = String::from(
        "TRID\tCHROM\tSTART\tEND\tMOTIF\tSAMPLE\tHAP1_BP\tHAP2_BP\tHAP1_UNITS\tHAP2_UNITS\t\
         MAX_UNITS\tMIN_SD\tHAP1_AM\tHAP2_AM\tZ_SCORE\tPERCENTILE\tCOHORT_MEDIAN_BP\t\
         COHORT_P99_BP\tPATHOGENIC\n",
    );
    for h in &hits {
        let h2_bp = h.hap2_bp.map_or_else(|| ".".to_owned(), |v| v.to_string());
        let h2_u = h
            .hap2_units
            .map_or_else(|| ".".to_owned(), |v| v.to_string());
        let am1 = h
            .hap1_meth
            .map_or_else(|| ".".to_owned(), |v| format!("{v:.3}"));
        let am2 = h
            .hap2_meth
            .map_or_else(|| ".".to_owned(), |v| format!("{v:.3}"));
        let _ = writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{h2_bp}\t{}\t{h2_u}\t{}\t{}\t{am1}\t{am2}\t{:.2}\t{:.4}\t{:.1}\t{}\t{}",
            h.trid,
            h.contig,
            h.start_0based,
            h.end_0based_excl,
            h.motif,
            h.sample_name,
            h.hap1_bp,
            h.hap1_units,
            h.max_units,
            h.min_span_reads,
            h.z_score,
            h.empirical_percentile,
            h.cohort_median_bp,
            h.cohort_p99_bp,
            if h.pathogenic_flag { "yes" } else { "no" },
        );
    }
    write_file(&args.out, &tsv)?;
    let pathogenic_hits = hits.iter().filter(|h| h.pathogenic_flag).count();
    Ok(finish(
        json!({
            "hits": hits.len(),
            "pathogenic_hits": pathogenic_hits,
            "loci_in_catalog": catalog.len(),
            "out": args.out.display().to_string(),
        }),
        started,
        engine.range_fetch_stats(),
    ))
}

async fn run_stats(args: &TrStatsArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (engine, meta, _keyring) = open_store_for_read(&args.access).await?;
    let catalog = load_tr_catalog(&meta)?;
    let stats = catalog.locus_stats(args.trid.as_deref(), args.min_sd);
    let mut tsv = String::from(
        "TRID\tCHROM\tSTART\tEND\tMOTIF\tSAMPLES\tALLELES\tMEDIAN_BP\tMAD_BP\tMEAN_BP\t\
         STD_BP\tP95_BP\tP99_BP\tMAX_BP\tMEDIAN_UNITS\tPATHOGENIC_UNITS\n",
    );
    for s in &stats {
        let thresh = s
            .pathogenic_units
            .map_or_else(|| ".".to_owned(), |v| v.to_string());
        let _ = writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{:.1}\t{thresh}",
            s.trid,
            s.contig,
            s.start_0based,
            s.end_0based_excl,
            s.motif,
            s.n_samples,
            s.n_alleles,
            s.median_bp,
            s.mad_bp,
            s.mean_bp,
            s.std_bp,
            s.p95_bp,
            s.p99_bp,
            s.max_bp,
            s.median_units,
        );
    }
    write_file(&args.out, &tsv)?;
    Ok(finish(
        json!({
            "loci": stats.len(),
            "out": args.out.display().to_string(),
        }),
        started,
        engine.range_fetch_stats(),
    ))
}

/// Deterministic fallback `GlobalSubjectId` from sample name when sample is not yet in `SampleTable`.
pub(crate) fn fallback_subject_id(name: &str) -> GlobalSubjectId {
    let digest = Sha256::digest(name.as_bytes());
    let mut bytes = [0_u8; 8];
    if let Some(prefix) = digest.get(..8) {
        bytes.copy_from_slice(prefix);
    }
    GlobalSubjectId(u64::from_le_bytes(bytes))
}

/// Parses `chrX:100-200` or `chrX` into `(contig, Option<start>, Option<end>)`.
pub(crate) fn parse_region_spec(
    spec: &str,
) -> Result<(String, Option<u32>, Option<u32>), CoreError> {
    let trimmed = spec.trim();
    if let Some((chrom, range)) = trimmed.split_once(':') {
        let (s, e) = range.split_once('-').ok_or_else(|| {
            CoreError::Codec(format!("invalid region '{spec}': expected CHROM:START-END"))
        })?;
        let start = s
            .replace(',', "")
            .parse::<u32>()
            .map_err(|_| CoreError::Codec(format!("invalid region start in '{spec}'")))?;
        let end = e
            .replace(',', "")
            .parse::<u32>()
            .map_err(|_| CoreError::Codec(format!("invalid region end in '{spec}'")))?;
        if end <= start {
            return Err(CoreError::Codec(format!(
                "invalid region '{spec}': end must exceed start"
            )));
        }
        Ok((chrom.to_owned(), Some(start), Some(end)))
    } else if !trimmed.is_empty() {
        Ok((trimmed.to_owned(), None, None))
    } else {
        Err(CoreError::Codec("empty region specification".to_owned()))
    }
}
