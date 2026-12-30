//! `warptile meth`: haplotype-resolved `bedMethyl` `5mC` / `5hmC` ingestion (`WMTH\x02` 1 file
//! per person), `O(1)` region queries + 11-column `bedMethyl` export, and `meth assoc`.
//!
//! Writes `warptile_meta/meth/s<sid>.wmeth` (`WMTH\x02`) + a `c0.wmeth` fail-closed v0.5 GDPR
//! guard sentinel under the store write lock with `0600` permissions, zero persisted patient names,
//! per-block subject-key AEAD encryption when enabled, and full legacy `WMTH\x01` read compat.

#[path = "cmd_meth_assoc.rs"]
mod assoc;
#[path = "cmd_meth_query.rs"]
mod query;

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::BufRead as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{Args, Subcommand, ValueEnum};
use rayon::prelude::*;
use serde_json::{Value, json};
use warptile_analytics::{
    BedMethylParseOptions, HaplotypeTrack, MethCatalog, MethModKind, ParsedMethTrack,
    parse_bedmethyl_exact_reader,
};
use warptile_capsule::FileEnvelopeKeyring;
use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId};
use warptile_io::meth_v2::{
    METH_V2_SENTINEL_NAME, MethFileKind, MethV2Haplotype, MethV2Metadata, MethV2ModKind,
    MethV2Reader, MethV2Site, MethV2SubjectData, list_meth_files, v2_sentinel_bytes,
};

use crate::args::StoreAccessArgs;
use crate::cmd_analytics::finish;
use crate::cmd_tr::{
    atomic_write_private_bytes, meta_root, open_buf_reader, open_sidecar, seal_sidecar,
};
use crate::sample_lookup::SampleLookup;
use crate::shared_state::changing;
use crate::store_lock::sync_dir;
use crate::store_meta::StoreMeta;
use crate::store_open::open_store_for_write;

pub use assoc::MethAssocArgs;
#[allow(unused_imports, reason = "used by cmd_diagnose on merged main")]
pub(crate) use query::{MethRegionReader, load_region_v2_and_legacy, parse_bed_regions};

/// Subdirectory under `warptile_meta/` holding `.wmeth` files.
pub(crate) const METH_DIR: &str = "meth";

/// Arguments for `warptile meth`.
#[derive(Debug, Args)]
pub struct MethArgs {
    /// Subcommand for methylation track ingestion, queries, and association.
    #[command(subcommand)]
    pub command: MethCommand,
}

/// Subcommands of `warptile meth`.
#[derive(Debug, Subcommand)]
pub enum MethCommand {
    /// Ingest `modkit` / `pb-CpG-tools` `bedMethyl` track(s) into `WMTH\x02` (`s<sid>.wmeth`).
    Ingest(MethIngestArgs),
    /// Query `5mC`/`5hmC` levels, shared-CpG Fisher ASM, epi-outliers, or 11-col `bedMethyl`.
    Query(MethQueryArgs),
    /// Run methylation-as-outcome FWL OLS + HC3 association (`beta` / `M-value ~ trait + covars`).
    Assoc(MethAssocArgs),
}

/// CLI haplotype selector for `warptile meth ingest`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum HaplotypeArg {
    /// Combined all-reads track (alias: `unphased`).
    #[value(alias = "unphased")]
    Combined,
    /// Haplotype 1 (`HP1`).
    Hap1,
    /// Haplotype 2 (`HP2`).
    Hap2,
    /// Reads lacking an `HP` tag (`modkit --partition-tag HP` ungrouped; disjoint from `HP1`/`HP2`).
    Unassigned,
}

impl From<HaplotypeArg> for HaplotypeTrack {
    fn from(v: HaplotypeArg) -> Self {
        match v {
            HaplotypeArg::Combined => Self::Unphased,
            HaplotypeArg::Hap1 => Self::Hap1,
            HaplotypeArg::Hap2 => Self::Hap2,
            HaplotypeArg::Unassigned => Self::Unassigned,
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

/// Output format for `warptile meth query`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, ValueEnum)]
pub enum MethFormatArg {
    /// Region summary TSV (default).
    #[default]
    Tsv,
    /// 11-column ENCODE/`modkit` `bedMethyl` site export.
    Bedmethyl,
}

/// Arguments for `warptile meth ingest`.
#[derive(Debug, Args)]
pub struct MethIngestArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Input `bedMethyl` file (plain text or `.gz`).
    #[arg(
        long,
        value_name = "BEDMETHYL",
        conflicts_with = "input_list",
        required_unless_present = "input_list"
    )]
    pub input: Option<PathBuf>,
    /// Batch TSV (`sample\thaplotype\tpath`) for parallel per-sample single-write ingest.
    #[arg(long, value_name = "TSV", conflicts_with = "input")]
    pub input_list: Option<PathBuf>,
    /// Sample name associated with `--input` (must be registered in the store).
    #[arg(long, required_unless_present = "input_list")]
    pub sample: Option<String>,
    /// Haplotype partition (`combined`/`unphased`, `hap1`, `hap2`, or `unassigned`).
    #[arg(long, value_enum, default_value_t = HaplotypeArg::Combined)]
    pub haplotype: HaplotypeArg,
    /// Optional filter to ingest only `5mC` or `5hmC` rows (default: ingest both).
    #[arg(long, value_enum)]
    pub mod_kind: Option<ModKindArg>,
    /// Minimum valid `CpG` coverage (`Nvalid_cov`) to retain on ingest.
    #[arg(long, default_value_t = 1)]
    pub min_cov: u16,
    /// Collapse `-`-strand `CpG` rows onto canonical `+`-strand coordinate (`pos - 1`, default `true`).
    #[arg(long, default_value_t = true, num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set)]
    pub combine_strands: bool,
    /// Optional caller provenance string stored in `WMTH\x02` header (inferred if omitted).
    #[arg(long, default_value = "")]
    pub caller: String,
    /// Optional basecaller/methylation model string stored in `WMTH\x02` header.
    #[arg(long, default_value = "")]
    pub model: String,
    /// Optional sequencing chemistry string stored in `WMTH\x02` header.
    #[arg(long, default_value = "")]
    pub chemistry: String,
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
    /// Output format (`tsv` region summary or 11-column `bedmethyl` site export).
    #[arg(long, value_enum, default_value_t = MethFormatArg::Tsv)]
    pub format: MethFormatArg,
    /// Output file path (or `-` for stdout).
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
}

/// Executes `warptile meth`.
///
/// # Errors
/// Returns [`CoreError`] on malformed inputs or I/O errors.
pub async fn run_meth(args: &MethArgs) -> Result<Value, CoreError> {
    match &args.command {
        MethCommand::Ingest(a) => Box::pin(run_ingest(a)).await,
        MethCommand::Query(a) => query::run_query(a).await,
        MethCommand::Assoc(a) => Box::pin(assoc::run_assoc(a)).await,
    }
}

pub(crate) fn meth_dir(meta: &StoreMeta) -> PathBuf {
    meta_root(meta).join(METH_DIR)
}

pub(crate) fn meth_v2_path(meta: &StoreMeta, subject_id: GlobalSubjectId) -> PathBuf {
    meth_dir(meta).join(format!("s{}.wmeth", subject_id.0))
}

pub(crate) fn to_v2_mod(k: MethModKind) -> MethV2ModKind {
    match k {
        MethModKind::M5mC => MethV2ModKind::M5mC,
        MethModKind::M5hmC => MethV2ModKind::M5hmC,
    }
}

pub(crate) fn to_v2_hap(h: HaplotypeTrack) -> MethV2Haplotype {
    match h {
        HaplotypeTrack::Unphased => MethV2Haplotype::Combined,
        HaplotypeTrack::Hap1 => MethV2Haplotype::Hap1,
        HaplotypeTrack::Hap2 => MethV2Haplotype::Hap2,
        HaplotypeTrack::Unassigned => MethV2Haplotype::Unassigned,
    }
}

pub(crate) fn from_v2_hap(h: MethV2Haplotype) -> HaplotypeTrack {
    match h {
        MethV2Haplotype::Combined => HaplotypeTrack::Unphased,
        MethV2Haplotype::Hap1 => HaplotypeTrack::Hap1,
        MethV2Haplotype::Hap2 => HaplotypeTrack::Hap2,
        MethV2Haplotype::Unassigned => HaplotypeTrack::Unassigned,
    }
}

pub(crate) fn shard_aad(file_name: &str) -> Vec<u8> {
    format!("{METH_DIR}/{file_name}").into_bytes()
}

/// Removes erased subjects (`!keep(subject_id)`) from every `.wmeth` file (`WMTH\x02` `s<sid>.wmeth`
/// and legacy `WMTH\x01` shards) while retaining set-aside subjects (GDPR erasure hook).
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
    let mut remaining_v2 = 0_usize;
    let mut sentinel_path: Option<PathBuf> = None;

    for (path, kind) in list_meth_files(&dir)? {
        match kind {
            MethFileKind::V2Subject(sid) => {
                if keep(sid) {
                    remaining_v2 = remaining_v2.saturating_add(1);
                } else {
                    fs::remove_file(&path).map_err(|e| {
                        CoreError::Storage(format!("remove {}: {e}", path.display()))
                    })?;
                    removed_any = true;
                }
            }
            MethFileKind::LegacyContigSubject(_, sid) => {
                if !keep(sid) {
                    fs::remove_file(&path).map_err(|e| {
                        CoreError::Storage(format!("remove {}: {e}", path.display()))
                    })?;
                    removed_any = true;
                }
            }
            MethFileKind::LegacyContigOrSentinel(_) => {
                let stored = fs::read(&path)
                    .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
                if stored == v2_sentinel_bytes() {
                    sentinel_path = Some(path);
                    continue;
                }
                let name = path
                    .file_name()
                    .and_then(|n| n.to_str())
                    .unwrap_or_default();
                let plain = open_sidecar(&stored, &shard_aad(name), keyring)?;
                let mut shard = MethCatalog::decode(&plain)?;
                if shard.retain_subjects_where(keep) {
                    if shard.is_empty() {
                        fs::remove_file(&path).map_err(|e| {
                            CoreError::Storage(format!("remove {}: {e}", path.display()))
                        })?;
                        removed_any = true;
                    } else {
                        shard.strip_sample_names();
                        let encoded = shard.encode()?;
                        let sealed = seal_sidecar(&encoded, &shard_aad(name), keyring)?;
                        atomic_write_private_bytes(&path, &sealed)?;
                    }
                }
            }
        }
    }
    if remaining_v2 == 0
        && let Some(sp) = sentinel_path
    {
        fs::remove_file(&sp)
            .map_err(|e| CoreError::Storage(format!("remove {}: {e}", sp.display())))?;
        removed_any = true;
    }
    if removed_any {
        sync_dir(&dir)?;
    }
    Ok(())
}

struct IngestItem {
    sample: String,
    subject_id: GlobalSubjectId,
    haplotype: HaplotypeTrack,
    path: PathBuf,
}

fn parse_haplotype_str(raw: &str) -> Result<HaplotypeTrack, CoreError> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "combined" | "unphased" => Ok(HaplotypeTrack::Unphased),
        "hap1" | "hp1" => Ok(HaplotypeTrack::Hap1),
        "hap2" | "hp2" => Ok(HaplotypeTrack::Hap2),
        "unassigned" | "ungrouped" => Ok(HaplotypeTrack::Unassigned),
        other => Err(CoreError::Codec(format!(
            "unknown haplotype {other:?} (expected combined, unphased, hap1, hap2, or unassigned)"
        ))),
    }
}

fn parse_input_list(
    list_path: &Path,
    lookup: &SampleLookup<'_>,
) -> Result<Vec<IngestItem>, CoreError> {
    let mut reader = open_buf_reader(list_path)?;
    let mut buf = String::new();
    let mut line_no = 0_usize;
    let mut seen: BTreeSet<(GlobalSubjectId, HaplotypeTrack)> = BTreeSet::new();
    let mut items = Vec::new();
    loop {
        buf.clear();
        if reader
            .read_line(&mut buf)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", list_path.display())))?
            == 0
        {
            break;
        }
        line_no = line_no.saturating_add(1);
        let trimmed = buf.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 3 {
            return Err(CoreError::Codec(format!(
                "--input-list line {line_no}: expected 3 tab-separated columns (sample, haplotype, path)"
            )));
        }
        let sample = cols.first().copied().unwrap_or_default().trim();
        let hap_s = cols.get(1).copied().unwrap_or_default().trim();
        let path_s = cols.get(2).copied().unwrap_or_default().trim();
        if line_no == 1
            && sample.eq_ignore_ascii_case("sample")
            && hap_s.eq_ignore_ascii_case("haplotype")
        {
            continue;
        }
        let subject_id = lookup
            .resolve(sample)
            .map_err(CoreError::Codec)?
            .ok_or_else(|| {
                CoreError::NotFound(format!(
                    "--input-list line {line_no}: sample {sample:?} is not registered in the store"
                ))
            })?;
        let haplotype = parse_haplotype_str(hap_s)?;
        if !seen.insert((subject_id, haplotype)) {
            return Err(CoreError::Codec(format!(
                "--input-list line {line_no}: duplicate (sample={sample:?}, haplotype={hap_s:?})"
            )));
        }
        items.push(IngestItem {
            sample: sample.to_owned(),
            subject_id,
            haplotype,
            path: PathBuf::from(path_s),
        });
    }
    if items.is_empty() {
        return Err(CoreError::Codec(
            "--input-list contained 0 entries".to_owned(),
        ));
    }
    Ok(items)
}

#[expect(
    clippy::too_many_lines,
    reason = "single-file and parallel --input-list WMTHv2 ingest"
)]
async fn run_ingest(args: &MethIngestArgs) -> Result<Value, CoreError> {
    Box::pin(changing(&args.access, async {
        let started = Instant::now();
        let (engine, mut meta, keyring) = open_store_for_write(&args.access).await?;
        meta.ensure_samples_loaded()?;
        let live = engine.live_subjects(None)?;
        let lookup = SampleLookup::new(&meta, &live);

        let items = if let Some(list_path) = &args.input_list {
            parse_input_list(list_path, &lookup)?
        } else {
            let sample = args
                .sample
                .as_deref()
                .ok_or_else(|| CoreError::Codec("--sample is required with --input".to_owned()))?;
            let input = args.input.as_ref().ok_or_else(|| {
                CoreError::Codec("--input or --input-list is required".to_owned())
            })?;
            let subject_id = lookup
                .resolve(sample)
                .map_err(CoreError::Codec)?
                .ok_or_else(|| {
                    CoreError::NotFound(format!(
                        "methylation sample {sample:?} is not registered in the store"
                    ))
                })?;
            vec![IngestItem {
                sample: sample.to_owned(),
                subject_id,
                haplotype: args.haplotype.into(),
                path: input.clone(),
            }]
        };

        let mut by_subject: BTreeMap<GlobalSubjectId, Vec<IngestItem>> = BTreeMap::new();
        for item in items {
            by_subject.entry(item.subject_id).or_default().push(item);
        }
        if let Some(ref kr) = keyring {
            let sids: Vec<GlobalSubjectId> = by_subject.keys().copied().collect();
            kr.provision_subjects_batch(&sids)?;
        }

        let dir = meth_dir(&meta);
        fs::create_dir_all(&dir)
            .map_err(|e| CoreError::Storage(format!("mkdir {}: {e}", dir.display())))?;
        // Write `c0.wmeth` sentinel BEFORE writing any `s<sid>.wmeth` so even a crash mid-ingest
        // leaves the fail-closed v0.5 GDPR erasure guard in place.
        let sentinel = dir.join(METH_V2_SENTINEL_NAME);
        atomic_write_private_bytes(&sentinel, &v2_sentinel_bytes())?;
        let parse_opts = BedMethylParseOptions {
            combine_strands: args.combine_strands,
        };
        let only_mod = args.mod_kind.map(Into::into);
        let cryptor: Option<&dyn EnvelopeCryptor> =
            keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
        let work: Vec<(GlobalSubjectId, Vec<IngestItem>)> = by_subject.into_iter().collect();

        let results: Result<Vec<(usize, usize)>, CoreError> = work
            .par_iter()
            .map(|(sid, sub_items)| {
                let mut parsed_tracks: Vec<ParsedMethTrack> = Vec::new();
                for item in sub_items {
                    let reader = open_buf_reader(&item.path)?;
                    let tracks = parse_bedmethyl_exact_reader(
                        reader,
                        &item.sample,
                        *sid,
                        item.haplotype,
                        only_mod,
                        args.min_cov,
                        parse_opts,
                        &|chrom| {
                            meta.contigs.id_of(chrom).map(|_| ()).ok_or_else(|| {
                                CoreError::NotFound(format!(
                                    "methylation contig {chrom:?} is not in the store"
                                ))
                            })
                        },
                    )?;
                    parsed_tracks.extend(tracks);
                }

                let target_path = meth_v2_path(&meta, *sid);
                let mut data = if target_path.exists() {
                    let mut existing = MethV2Reader::open(&target_path)?;
                    existing.read_all(cryptor)?
                } else {
                    MethV2SubjectData::new(*sid, MethV2Metadata::default())
                };
                let inferred = parsed_tracks
                    .first()
                    .map(|t| t.inferred_caller.clone())
                    .unwrap_or_default();
                data.metadata.caller = if args.caller.is_empty() {
                    if data.metadata.caller.is_empty() {
                        inferred
                    } else {
                        data.metadata.caller
                    }
                } else {
                    args.caller.clone()
                };
                if !args.model.is_empty() {
                    data.metadata.model.clone_from(&args.model);
                }
                if !args.chemistry.is_empty() {
                    data.metadata.chemistry.clone_from(&args.chemistry);
                }
                data.metadata.strand_normalized = args.combine_strands;

                let mut n_tracks = 0_usize;
                let mut n_sites = 0_usize;
                for track in parsed_tracks {
                    n_tracks = n_tracks.saturating_add(1);
                    let mk = to_v2_mod(track.mod_kind);
                    let hp = to_v2_hap(track.haplotype);
                    for (contig, sites) in track.contigs {
                        let cid = meta.contigs.id_of(&contig).ok_or_else(|| {
                            CoreError::NotFound(format!(
                                "methylation contig {contig:?} is not in the store"
                            ))
                        })?;
                        let canon = meta.contigs.name_of(cid).unwrap_or(&contig).to_owned();
                        n_sites = n_sites.saturating_add(sites.len());
                        let v2_sites: Vec<MethV2Site> = sites
                            .into_iter()
                            .map(|s| MethV2Site {
                                pos_0based: s.pos_0based,
                                valid_cov: s.valid_cov,
                                mod_count: s.mod_count,
                            })
                            .collect();
                        data.tracks.insert((canon, mk, hp), v2_sites);
                    }
                }
                let encoded = data.encode(cryptor)?;
                atomic_write_private_bytes(&target_path, &encoded)?;
                Ok((n_tracks, n_sites))
            })
            .collect();
        let counts = results?;
        let ingested_tracks: usize = counts.iter().map(|c| c.0).sum();
        let ingested_sites: usize = counts.iter().map(|c| c.1).sum();

        Ok(finish(
            json!({
                "format": "WMTHv2",
                "samples": work.len(),
                "ingested_tracks": ingested_tracks,
                "ingested_sites": ingested_sites,
                "combine_strands": args.combine_strands,
                "encrypted": keyring.is_some(),
            }),
            started,
            engine.range_fetch_stats(),
        ))
    }))
    .await
}
