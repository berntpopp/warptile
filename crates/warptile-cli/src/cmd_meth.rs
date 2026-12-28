//! `warptile meth`: haplotype-resolved `bedMethyl` `5mC` / `5hmC` ingestion & region queries.

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{Args, Subcommand, ValueEnum};
use serde_json::{Value, json};
use warptile_catalog::{
    HaplotypeTrack, MethCatalog, MethModKind, MethQueryOptions, MethRegion, parse_bedmethyl,
};
use warptile_core::CoreError;

use crate::args::StoreAccessArgs;
use crate::cmd_analytics::finish;
use crate::cmd_relatedness::write_file;
use crate::cmd_tr::{fallback_subject_id, parse_region_spec, read_text_maybe_gz};
use crate::sample_lookup::SampleLookup;
use crate::store_lock::atomic_write_bytes;
use crate::store_meta::StoreMeta;
use crate::store_open::open_store_for_read;

const METH_CATALOG_FILE: &str = "meth_catalog.wmeth";

/// Arguments for `warptile meth` (haplotype-resolved `5mC`/`5hmC` `bedMethyl` tracks).
#[derive(Debug, Args)]
pub struct MethArgs {
    /// Subcommand for methylation track ingestion and region queries.
    #[command(subcommand)]
    pub command: MethCommand,
}

/// Subcommands of `warptile meth`.
#[derive(Debug, Subcommand)]
pub enum MethCommand {
    /// Ingest a `modkit` / `pb-CpG-tools` `bedMethyl` track (plain or `.gz`) for a sample.
    Ingest(MethIngestArgs),
    /// Query `5mC`/`5hmC` levels, haplotype ASM (`|hap1 - hap2|`), and cohort epi-outliers.
    Query(MethQueryArgs),
}

/// CLI haplotype selector for `warptile meth ingest`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum HaplotypeArg {
    /// Combined / unphased reads.
    Unphased,
    /// Haplotype 1 (`HP1`).
    Hap1,
    /// Haplotype 2 (`HP2`).
    Hap2,
}

impl From<HaplotypeArg> for HaplotypeTrack {
    fn from(v: HaplotypeArg) -> Self {
        match v {
            HaplotypeArg::Unphased => Self::Unphased,
            HaplotypeArg::Hap1 => Self::Hap1,
            HaplotypeArg::Hap2 => Self::Hap2,
        }
    }
}

/// CLI modification kind selector.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ModKindArg {
    /// 5-methylcytosine (`5mC`, `FieldId::M5MC`).
    M5mc,
    /// 5-hydroxymethylcytosine (`5hmC`, `FieldId::M5HMC`).
    M5hmc,
}

impl From<ModKindArg> for MethModKind {
    fn from(v: ModKindArg) -> Self {
        match v {
            ModKindArg::M5mc => Self::M5mC,
            ModKindArg::M5hmc => Self::M5hmC,
        }
    }
}

/// Arguments for `warptile meth ingest`.
#[derive(Debug, Args)]
pub struct MethIngestArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Input `bedMethyl` file (plain text or `.gz`).
    #[arg(long, value_name = "BEDMETHYL")]
    pub input: PathBuf,
    /// Sample name associated with this track.
    #[arg(long)]
    pub sample: String,
    /// Haplotype partition (`unphased`, `hap1`, or `hap2`).
    #[arg(long, value_enum, default_value_t = HaplotypeArg::Unphased)]
    pub haplotype: HaplotypeArg,
    /// Optional filter to ingest only `5mC` or `5hmC` rows (default: ingest both).
    #[arg(long, value_enum)]
    pub mod_kind: Option<ModKindArg>,
    /// Minimum valid `CpG` coverage (`Nvalid_cov`) to retain on ingest.
    #[arg(long, default_value_t = 1)]
    pub min_cov: u16,
}

/// Arguments for `warptile meth query`.
#[derive(Debug, Args)]
pub struct MethQueryArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Single genomic region (`chr15:25200000-25201000`).
    #[arg(long, required_unless_present = "bed")]
    pub region: Option<String>,
    /// Optional BED file of regions (`chrom\tstart\tend[\tname]`).
    #[arg(long, value_name = "BED")]
    pub bed: Option<PathBuf>,
    /// Modification kind to query (`m5mc` or `m5hmc`).
    #[arg(long, value_enum, default_value_t = ModKindArg::M5mc)]
    pub mod_kind: ModKindArg,
    /// Minimum valid coverage per `CpG` site.
    #[arg(long, default_value_t = 5)]
    pub min_cov: u16,
    /// Minimum `|hap1 - hap2|` methylation fraction difference to flag ASM (default `0.30`).
    #[arg(long, default_value_t = 0.30)]
    pub asm_threshold: f64,
    /// Comma-separated sample names to report (cohort Z-scores still use all samples).
    #[arg(long, value_delimiter = ',')]
    pub samples: Vec<String>,
    /// TSV output file path (or `-` for stdout).
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
}

/// Executes `warptile meth`.
///
/// # Errors
/// Returns [`CoreError`] on malformed `bedMethyl`/BED inputs or I/O errors.
pub async fn run_meth(args: &MethArgs) -> Result<Value, CoreError> {
    match &args.command {
        MethCommand::Ingest(a) => run_ingest(a).await,
        MethCommand::Query(a) => run_query(a).await,
    }
}

fn meth_catalog_path(meta: &StoreMeta) -> PathBuf {
    meta.annotations_dir()
        .parent()
        .map_or_else(|| meta.annotations_dir(), Path::to_path_buf)
        .join(METH_CATALOG_FILE)
}

fn load_meth_catalog(meta: &StoreMeta) -> Result<MethCatalog, CoreError> {
    let path = meth_catalog_path(meta);
    if !path.exists() {
        return Ok(MethCatalog::new());
    }
    let bytes =
        fs::read(&path).map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    MethCatalog::decode(&bytes)
}

fn save_meth_catalog(meta: &StoreMeta, catalog: &MethCatalog) -> Result<(), CoreError> {
    let path = meth_catalog_path(meta);
    let bytes = catalog.encode()?;
    atomic_write_bytes(&path, &bytes)
}

async fn run_ingest(args: &MethIngestArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_samples_loaded()?;
    let live = engine.live_subjects(None)?;
    let lookup = SampleLookup::new(&meta, &live);
    let subject_id = lookup
        .resolve(&args.sample)
        .ok()
        .flatten()
        .unwrap_or_else(|| fallback_subject_id(&args.sample));

    let text = read_text_maybe_gz(&args.input)?;
    let tracks = parse_bedmethyl(
        &text,
        &args.sample,
        subject_id,
        args.haplotype.into(),
        args.mod_kind.map(Into::into),
        args.min_cov,
    )?;
    let ingested_tracks = tracks.len();
    let ingested_sites: usize = tracks
        .iter()
        .flat_map(|t| t.contigs.values())
        .map(Vec::len)
        .sum();
    let mut catalog = load_meth_catalog(&meta)?;
    for track in tracks {
        catalog.upsert_track(track);
    }
    save_meth_catalog(&meta, &catalog)?;

    Ok(finish(
        json!({
            "sample": args.sample,
            "haplotype": HaplotypeTrack::from(args.haplotype).as_str(),
            "ingested_tracks": ingested_tracks,
            "ingested_sites": ingested_sites,
            "total_tracks": catalog.len(),
            "total_sites": catalog.total_sites(),
            "input": args.input.display().to_string(),
        }),
        started,
        engine.range_fetch_stats(),
    ))
}

#[expect(
    clippy::too_many_lines,
    reason = "BED parsing + region query + TSV formatting"
)]
async fn run_query(args: &MethQueryArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (engine, meta, _keyring) = open_store_for_read(&args.access).await?;
    let catalog = load_meth_catalog(&meta)?;
    let mut regions = Vec::new();
    if let Some(spec) = &args.region {
        let (contig, start, end) = parse_region_spec(spec)?;
        let (Some(start_0based), Some(end_0based_excl)) = (start, end) else {
            return Err(CoreError::Codec(format!(
                "meth query --region requires CHROM:START-END, got '{spec}'"
            )));
        };
        regions.push(MethRegion {
            name: spec.clone(),
            contig,
            start_0based,
            end_0based_excl,
        });
    }
    if let Some(bed_path) = &args.bed {
        let text = read_text_maybe_gz(bed_path)?;
        for (idx, line) in text.lines().enumerate() {
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with("track ") {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            let line_no = idx.saturating_add(1);
            let contig = cols
                .first()
                .copied()
                .ok_or_else(|| CoreError::Codec(format!("BED line {line_no}: missing chrom")))?;
            let start_0based = cols
                .get(1)
                .and_then(|s| s.parse::<u32>().ok())
                .ok_or_else(|| CoreError::Codec(format!("BED line {line_no}: invalid start")))?;
            let end_0based_excl = cols
                .get(2)
                .and_then(|s| s.parse::<u32>().ok())
                .ok_or_else(|| CoreError::Codec(format!("BED line {line_no}: invalid end")))?;
            let name = cols.get(3).copied().filter(|s| !s.is_empty()).map_or_else(
                || format!("{contig}:{start_0based}-{end_0based_excl}"),
                ToOwned::to_owned,
            );
            regions.push(MethRegion {
                name,
                contig: contig.to_owned(),
                start_0based,
                end_0based_excl,
            });
        }
    }

    let opts = MethQueryOptions {
        mod_kind: args.mod_kind.into(),
        min_cov: args.min_cov,
        asm_threshold: args.asm_threshold,
        samples: (!args.samples.is_empty())
            .then(|| args.samples.iter().cloned().collect::<BTreeSet<String>>()),
    };
    let mut rows = Vec::new();
    for region in &regions {
        rows.extend(catalog.query_region(region, &opts));
    }

    let mut tsv = String::from(
        "REGION\tCHROM\tSTART\tEND\tMOD\tSAMPLE\tN_CPG\tMEAN_COV\tMOD_FRAC\tHAP1_FRAC\t\
         HAP2_FRAC\tHAP_DELTA\tASM\tCOHORT_Z\n",
    );
    for r in &rows {
        let fmt_opt = |v: Option<f64>| v.map_or_else(|| ".".to_owned(), |x| format!("{x:.4}"));
        let _ = writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.4}\t{}\t{}\t{}\t{}\t{:.2}",
            r.region_name,
            r.contig,
            r.start_0based,
            r.end_0based_excl,
            r.mod_kind.as_str(),
            r.sample_name,
            r.n_cpg,
            r.mean_cov,
            r.mod_frac,
            fmt_opt(r.hap1_frac),
            fmt_opt(r.hap2_frac),
            fmt_opt(r.hap_delta),
            if r.asm_flag { "yes" } else { "no" },
            r.cohort_z_score,
        );
    }
    write_file(&args.out, &tsv)?;
    let asm_hits = rows.iter().filter(|r| r.asm_flag).count();
    Ok(finish(
        json!({
            "regions": regions.len(),
            "rows": rows.len(),
            "asm_hits": asm_hits,
            "mod_kind": MethModKind::from(args.mod_kind).as_str(),
            "out": args.out.display().to_string(),
        }),
        started,
        engine.range_fetch_stats(),
    ))
}
