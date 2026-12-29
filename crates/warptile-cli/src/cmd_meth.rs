//! `warptile meth`: haplotype-resolved `bedMethyl` `5mC` / `5hmC` ingestion & region queries.
//!
//! Sharded per `(contig, subject)` under `warptile_meta/meth/c<cid>_s<sid>.wmeth` for `O(1)`
//! per-sample ingest and targeted contig/subject queries, written under the store write lock with
//! `0600` permissions, zero persisted patient names, store-keyring AEAD encryption when enabled,
//! and full GDPR subject erasure support (retaining set-aside callsets).

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::io::BufRead as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{Args, Subcommand, ValueEnum};
use serde_json::{Value, json};
use warptile_analytics::{
    HaplotypeTrack, MethCatalog, MethModKind, MethQueryOptions, MethRegion, MethSampleTrack,
    parse_bedmethyl_reader,
};
use warptile_capsule::FileEnvelopeKeyring;
use warptile_core::{ContigId, CoreError, GlobalSubjectId, SexKaryotype};

use crate::args::StoreAccessArgs;
use crate::cmd_analytics::finish;
use crate::cmd_relatedness::{name_of, write_file};
use crate::cmd_tr::{
    atomic_write_private_bytes, meta_root, open_buf_reader, open_sidecar, parse_region_1based,
    seal_sidecar,
};
use crate::sample_lookup::SampleLookup;
use crate::shared_state::changing;
use crate::store_lock::sync_dir;
use crate::store_meta::StoreMeta;
use crate::store_open::{open_store_for_read, open_store_for_write};

/// Subdirectory under `warptile_meta/` holding per-contig `.wmeth` shards.
pub(crate) const METH_DIR: &str = "meth";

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
    /// Query `5mC`/`5hmC` levels, shared-CpG Fisher ASM, and cohort epi-outliers.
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
    /// Sample name associated with this track (must be registered in the store).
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
    /// Single genomic region (`chr15:25200001-25201000`, 1-based inclusive).
    #[arg(long, required_unless_present = "bed")]
    pub region: Option<String>,
    /// Optional BED file of regions (`chrom\tstart\tend[\tname]`, 0-based half-open).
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
    /// Minimum shared `CpG` sites covered on both `HP1` and `HP2` to flag ASM.
    #[arg(long, default_value_t = 3)]
    pub min_asm_cpg: u32,
    /// Maximum two-sided Fisher exact p-value to flag ASM.
    #[arg(long, default_value_t = 0.01)]
    pub asm_max_p: f64,
    /// Comma-separated sample names to report (cohort Z-scores still use all live samples).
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
        MethCommand::Ingest(a) => Box::pin(run_ingest(a)).await,
        MethCommand::Query(a) => run_query(a).await,
    }
}

fn meth_dir(meta: &StoreMeta) -> PathBuf {
    meta_root(meta).join(METH_DIR)
}

fn meth_shard_path(meta: &StoreMeta, contig_id: ContigId, subject_id: GlobalSubjectId) -> PathBuf {
    meth_dir(meta).join(format!("c{}_s{}.wmeth", contig_id.0, subject_id.0))
}

fn parse_meth_shard_name(name: &str) -> Option<(ContigId, Option<GlobalSubjectId>)> {
    let stem = name.strip_suffix(".wmeth")?.strip_prefix('c')?;
    if let Some((cid_s, sid_s)) = stem.split_once("_s") {
        let cid = cid_s.parse::<u16>().ok()?;
        let sid = sid_s.parse::<u64>().ok()?;
        Some((ContigId(cid), Some(GlobalSubjectId(sid))))
    } else {
        let cid = stem.parse::<u16>().ok()?;
        Some((ContigId(cid), None))
    }
}

fn load_contig_meth_shards(
    meta: &StoreMeta,
    cid: ContigId,
    live: &BTreeSet<GlobalSubjectId>,
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<MethCatalog, CoreError> {
    let dir = meth_dir(meta);
    let mut combined = MethCatalog::new();
    if !dir.exists() {
        return Ok(combined);
    }
    let mut paths = Vec::new();
    for entry in fs::read_dir(&dir)
        .map_err(|e| CoreError::Storage(format!("read_dir {}: {e}", dir.display())))?
    {
        let path = entry
            .map_err(|e| CoreError::Storage(format!("meth dir entry: {e}")))?
            .path();
        let Some(name) = path.file_name().and_then(|n| n.to_str()) else {
            continue;
        };
        if let Some((file_cid, file_sid)) = parse_meth_shard_name(name)
            && file_cid == cid
            && file_sid.is_none_or(|sid| live.contains(&sid))
        {
            paths.push(path);
        }
    }
    paths.sort();
    for path in paths {
        combined.merge(load_meth_shard(&path, keyring)?);
    }
    Ok(combined)
}

fn shard_aad(file_name: &str) -> Vec<u8> {
    format!("{METH_DIR}/{file_name}").into_bytes()
}

fn load_meth_shard(
    path: &Path,
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<MethCatalog, CoreError> {
    if !path.exists() {
        return Ok(MethCatalog::new());
    }
    let stored =
        fs::read(path).map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    let name = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or_default();
    let plain = open_sidecar(&stored, &shard_aad(name), keyring)?;
    MethCatalog::decode(&plain)
}

fn save_meth_shard(
    path: &Path,
    catalog: &MethCatalog,
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<(), CoreError> {
    let mut stripped = catalog.clone();
    stripped.strip_sample_names();
    let plain = stripped.encode()?;
    let name = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or_default();
    let sealed = seal_sidecar(&plain, &shard_aad(name), keyring)?;
    atomic_write_private_bytes(path, &sealed)
}

/// Removes erased subjects (`!keep(subject_id)`) from every `.wmeth` shard while retaining
/// set-aside subjects (GDPR erasure hook).
///
/// # Errors
/// Returns storage, decryption, or codec errors.
pub(crate) fn erase_subjects(
    meta: &StoreMeta,
    keep: &dyn Fn(GlobalSubjectId) -> bool,
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<(), CoreError> {
    let dir = meth_dir(meta);
    if !dir.exists() {
        return Ok(());
    }
    let mut removed_any = false;
    for entry in fs::read_dir(&dir)
        .map_err(|e| CoreError::Storage(format!("read_dir {}: {e}", dir.display())))?
    {
        let path = entry
            .map_err(|e| CoreError::Storage(format!("meth dir entry: {e}")))?
            .path();
        let Some(name) = path.file_name().and_then(|n| n.to_str()) else {
            continue;
        };
        let Some((_, file_sid)) = parse_meth_shard_name(name) else {
            continue;
        };
        if let Some(sid) = file_sid {
            if !keep(sid) {
                fs::remove_file(&path)
                    .map_err(|e| CoreError::Storage(format!("remove {}: {e}", path.display())))?;
                removed_any = true;
            }
            continue;
        }
        let mut shard = load_meth_shard(&path, keyring)?;
        if shard.retain_subjects_where(keep) {
            if shard.is_empty() {
                fs::remove_file(&path)
                    .map_err(|e| CoreError::Storage(format!("remove {}: {e}", path.display())))?;
                removed_any = true;
            } else {
                save_meth_shard(&path, &shard, keyring)?;
            }
        }
    }
    if removed_any {
        sync_dir(&dir)?;
    }
    Ok(())
}

async fn run_ingest(args: &MethIngestArgs) -> Result<Value, CoreError> {
    Box::pin(changing(&args.access, async {
        let started = Instant::now();
        let (engine, mut meta, keyring) = open_store_for_write(&args.access).await?;
        meta.ensure_samples_loaded()?;
        let live = engine.live_subjects(None)?;
        let lookup = SampleLookup::new(&meta, &live);
        let subject_id = lookup
            .resolve(&args.sample)
            .map_err(CoreError::Codec)?
            .ok_or_else(|| {
                CoreError::NotFound(format!(
                    "methylation sample {:?} is not registered in the store",
                    args.sample
                ))
            })?;

        let reader = open_buf_reader(&args.input)?;
        let tracks = parse_bedmethyl_reader(
            reader,
            &args.sample,
            subject_id,
            args.haplotype.into(),
            args.mod_kind.map(Into::into),
            args.min_cov,
            &|chrom| {
                meta.contigs.id_of(chrom).map(|_| ()).ok_or_else(|| {
                    CoreError::NotFound(format!("methylation contig {chrom:?} is not in the store"))
                })
            },
        )?;

        let ingested_tracks = tracks.len();
        let ingested_sites: usize = tracks
            .iter()
            .flat_map(|t| t.contigs.values())
            .map(Vec::len)
            .sum();

        let mut by_contig: BTreeMap<ContigId, Vec<MethSampleTrack>> = BTreeMap::new();
        for track in tracks {
            for (contig, sites) in track.contigs {
                let cid = meta.contigs.id_of(&contig).ok_or_else(|| {
                    CoreError::NotFound(format!(
                        "methylation contig {contig:?} is not in the store"
                    ))
                })?;
                let canon = meta.contigs.name_of(cid).unwrap_or(&contig).to_owned();
                let mut single = BTreeMap::new();
                single.insert(canon, sites);
                by_contig.entry(cid).or_default().push(MethSampleTrack {
                    subject_id: track.subject_id,
                    sample_name: String::new(),
                    mod_kind: track.mod_kind,
                    haplotype: track.haplotype,
                    contigs: single,
                });
            }
        }

        for (cid, part_tracks) in by_contig {
            let path = meth_shard_path(&meta, cid, subject_id);
            let mut shard = load_meth_shard(&path, keyring.as_deref())?;
            for t in part_tracks {
                shard.upsert_track(t);
            }
            save_meth_shard(&path, &shard, keyring.as_deref())?;
        }

        Ok(finish(
            json!({
                "sample": args.sample,
                "haplotype": HaplotypeTrack::from(args.haplotype).as_str(),
                "ingested_tracks": ingested_tracks,
                "ingested_sites": ingested_sites,
                "encrypted": keyring.is_some(),
                "input": args.input.display().to_string(),
            }),
            started,
            engine.range_fetch_stats(),
        ))
    }))
    .await
}

#[expect(
    clippy::too_many_lines,
    reason = "BED parsing + per-contig shard query + TSV formatting"
)]
async fn run_query(args: &MethQueryArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (engine, mut meta, keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_samples_loaded()?;
    let live_vec = engine.live_subjects(None)?;
    let lookup = SampleLookup::new(&meta, &live_vec);
    let live: BTreeSet<GlobalSubjectId> = live_vec.iter().copied().collect();
    let samples = if args.samples.is_empty() {
        None
    } else {
        let mut set = BTreeSet::new();
        for name in &args.samples {
            let sid = lookup
                .resolve(name)
                .map_err(CoreError::Codec)?
                .filter(|s| live.contains(s))
                .ok_or_else(|| {
                    CoreError::NotFound(format!("--samples: sample {name:?} is not in the store"))
                })?;
            set.insert(name_of(&meta, sid));
        }
        Some(set)
    };
    let mut regions: Vec<(ContigId, MethRegion)> = Vec::new();
    if let Some(spec) = &args.region {
        let (cid, contig, start_0based, end_0based_excl) =
            parse_region_1based(spec, &meta.contigs)?;
        if end_0based_excl == u32::MAX {
            return Err(CoreError::Codec(format!(
                "meth query --region requires CHROM:START-END, got '{spec}'"
            )));
        }
        regions.push((
            cid,
            MethRegion {
                name: spec.clone(),
                contig,
                start_0based,
                end_0based_excl,
            },
        ));
    }
    if let Some(bed_path) = &args.bed {
        let mut reader = open_buf_reader(bed_path)?;
        let mut buf = String::new();
        let mut line_no = 0_usize;
        loop {
            buf.clear();
            if reader
                .read_line(&mut buf)
                .map_err(|e| CoreError::Storage(format!("read {}: {e}", bed_path.display())))?
                == 0
            {
                break;
            }
            line_no = line_no.saturating_add(1);
            let trimmed = buf.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with("track ") {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            let contig = cols
                .first()
                .copied()
                .ok_or_else(|| CoreError::Codec(format!("BED line {line_no}: missing chrom")))?;
            let cid = meta.contigs.id_of(contig).ok_or_else(|| {
                CoreError::NotFound(format!("BED line {line_no}: unknown contig {contig:?}"))
            })?;
            let start_0based = cols
                .get(1)
                .and_then(|s| s.parse::<u32>().ok())
                .ok_or_else(|| CoreError::Codec(format!("BED line {line_no}: invalid start")))?;
            let end_0based_excl = cols
                .get(2)
                .and_then(|s| s.parse::<u32>().ok())
                .ok_or_else(|| CoreError::Codec(format!("BED line {line_no}: invalid end")))?;
            let canon = meta.contigs.name_of(cid).unwrap_or(contig).to_owned();
            let name = cols.get(3).copied().filter(|s| !s.is_empty()).map_or_else(
                || format!("{canon}:{start_0based}-{end_0based_excl}"),
                ToOwned::to_owned,
            );
            regions.push((
                cid,
                MethRegion {
                    name,
                    contig: canon,
                    start_0based,
                    end_0based_excl,
                },
            ));
        }
    }

    let mut sex_bucket = BTreeMap::new();
    for &sid in &live {
        let bucket = match engine.subject_karyotype(sid).ok() {
            Some(SexKaryotype::XY | SexKaryotype::XYY | SexKaryotype::XO) => 1_u8,
            Some(SexKaryotype::XX | SexKaryotype::XXY) => 2_u8,
            _ => 0_u8,
        };
        sex_bucket.insert(sid, bucket);
    }

    let opts = MethQueryOptions {
        mod_kind: args.mod_kind.into(),
        min_cov: args.min_cov,
        asm_threshold: args.asm_threshold,
        min_asm_cpg: args.min_asm_cpg,
        asm_max_p: args.asm_max_p,
        samples,
        live_subjects: Some(live.clone()),
        subject_sex_bucket: Some(sex_bucket),
        ..MethQueryOptions::default()
    };

    let mut shard_cache: BTreeMap<ContigId, MethCatalog> = BTreeMap::new();
    let mut rows = Vec::new();
    for (cid, region) in &regions {
        if !shard_cache.contains_key(cid) {
            let mut shard = load_contig_meth_shards(&meta, *cid, &live, keyring.as_deref())?;
            shard.hydrate_sample_names(|sid| Some(name_of(&meta, sid)));
            shard_cache.insert(*cid, shard);
        }
        if let Some(shard) = shard_cache.get(cid) {
            rows.extend(shard.query_region(region, &opts));
        }
    }

    let mut tsv = String::from(
        "REGION\tCHROM\tSTART\tEND\tMOD\tSAMPLE\tN_CPG\tMEAN_COV\tMOD_FRAC\tHAP1_FRAC\t\
         HAP2_FRAC\tHAP_DELTA\tASM_SHARED_CPG\tASM_P\tASM\tCOHORT_Z\n",
    );
    for r in &rows {
        let fmt_opt = |v: Option<f64>| v.map_or_else(|| ".".to_owned(), |x| format!("{x:.4}"));
        let asm_p = r
            .asm_p_value
            .map_or_else(|| ".".to_owned(), |p| format!("{p:.3e}"));
        let z = r
            .cohort_z_score
            .map_or_else(|| ".".to_owned(), |v| format!("{v:.2}"));
        let _ = writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.4}\t{}\t{}\t{}\t{}\t{asm_p}\t{}\t{z}",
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
            r.asm_shared_cpg,
            if r.asm_flag { "yes" } else { "no" },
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
