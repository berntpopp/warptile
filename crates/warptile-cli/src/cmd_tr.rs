//! `warptile tr`: native `tralala` / `TRGT` / `ExpansionHunter` / `GangSTR` tandem-repeat
//! ingestion (single or batched `--input-list`), summary statistics, cohort outlier queries,
//! and CI-aware trio de novo expansion calling.
//!
//! Sharded per contig under `warptile_meta/tr/c<contig_id>.wtr` in `WTRG\x02` format (with full
//! `WTRG\x01` read compatibility), written under the store write lock with `0600` permissions,
//! zero persisted patient names, per-chunk AEAD encryption when enabled, and GDPR erasure support.

#[path = "args_tr.rs"]
mod args;
#[path = "cmd_tr_trios.rs"]
mod trios;

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, Read as _, Seek as _, SeekFrom, Write as _};
use std::path::{Path, PathBuf};
use std::time::Instant;

use flate2::read::MultiGzDecoder;
use serde_json::{Value, json};
use tempfile::Builder;
use warptile_analytics::{
    TrCatalog, TrOutlierQuery, WTR_V2_HEADER_LEN, parse_trgt_vcf_reader_with_subjects,
    peek_wtr_v2_header,
};
use warptile_capsule::FileEnvelopeKeyring;
use warptile_core::{ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId, SexKaryotype};

pub(crate) use args::parse_region_1based;
pub use args::{TrArgs, TrCommand, TrIngestArgs, TrQueryArgs, TrStatsArgs};
pub use trios::TrTriosArgs;

use crate::cmd_analytics::finish;
use crate::cmd_relatedness::{name_of, write_file};
use crate::sample_lookup::SampleLookup;
use crate::shared_state::{NAMES_SUBJECT, changing};
use crate::store_lock::sync_dir;
use crate::store_meta::StoreMeta;
use crate::store_open::{open_store_for_read, open_store_for_write};

/// Subdirectory under `warptile_meta/` holding per-contig `.wtr` shards.
pub(crate) const TR_DIR: &str = "tr";
const ENC_ENVELOPE_MAGIC: [u8; 8] = *b"WTCE\x01\x00\x00\x00";

/// Executes `warptile tr`.
///
/// # Errors
/// Returns [`CoreError`] on malformed VCF inputs, missing catalog, or I/O errors.
pub async fn run_tr(args: &TrArgs) -> Result<Value, CoreError> {
    match &args.command {
        TrCommand::Ingest(a) => Box::pin(run_ingest(a)).await,
        TrCommand::Query(a) => run_query(a).await,
        TrCommand::Stats(a) => run_stats(a).await,
        TrCommand::Trios(a) => trios::run_trios(a).await,
    }
}

pub(crate) fn meta_root(meta: &StoreMeta) -> PathBuf {
    meta.annotations_dir()
        .parent()
        .map_or_else(|| meta.annotations_dir(), Path::to_path_buf)
}

fn tr_dir(meta: &StoreMeta) -> PathBuf {
    meta_root(meta).join(TR_DIR)
}

fn tr_shard_path(meta: &StoreMeta, contig_id: ContigId) -> PathBuf {
    tr_dir(meta).join(format!("c{}.wtr", contig_id.0))
}

/// Writes `bytes` atomically with strict `0600` permissions on Unix.
pub(crate) fn atomic_write_private_bytes(target: &Path, bytes: &[u8]) -> Result<(), CoreError> {
    let parent = target
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(parent)
        .map_err(|e| CoreError::Storage(format!("create {}: {e}", parent.display())))?;
    // Default tempfile prefix `.tmp` + 6 random chars = 10 chars, matching `erasure::is_partial_file`.
    let mut tmp = Builder::new()
        .tempfile_in(parent)
        .map_err(|e| CoreError::Storage(format!("create temp in {}: {e}", parent.display())))?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        tmp.as_file()
            .set_permissions(fs::Permissions::from_mode(0o600))
            .map_err(|e| CoreError::Storage(format!("chmod 0600 {}: {e}", target.display())))?;
    }
    tmp.write_all(bytes)
        .and_then(|()| tmp.as_file().sync_all())
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", target.display())))?;
    tmp.persist(target)
        .map_err(|e| CoreError::Storage(format!("persist {}: {}", target.display(), e.error)))?;
    sync_dir(parent)
}

/// Seals `plain` with the store keyring when `keyring` is present; writes raw plaintext otherwise.
pub(crate) fn seal_sidecar(
    plain: &[u8],
    aad: &[u8],
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<Vec<u8>, CoreError> {
    let Some(kr) = keyring else {
        return Ok(plain.to_vec());
    };
    let ct = kr.encrypt_with_aad(NAMES_SUBJECT, plain, aad)?;
    let mut out = Vec::with_capacity(ENC_ENVELOPE_MAGIC.len().saturating_add(ct.len()));
    out.extend_from_slice(&ENC_ENVELOPE_MAGIC);
    out.extend_from_slice(&ct);
    Ok(out)
}

/// Opens a sidecar payload written by [`seal_sidecar`]. Fails closed if encrypted without a key.
pub(crate) fn open_sidecar(
    stored: &[u8],
    aad: &[u8],
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<Vec<u8>, CoreError> {
    if let Some(ct) = stored.strip_prefix(&ENC_ENVELOPE_MAGIC) {
        let kr = keyring.ok_or_else(|| {
            CoreError::Storage(
                "encrypted clinical sidecar cannot be read without the store keyring".to_owned(),
            )
        })?;
        kr.decrypt_with_aad(NAMES_SUBJECT, ct, aad)
    } else {
        Ok(stored.to_vec())
    }
}

fn shard_aad(dir: &str, file_name: &str) -> Vec<u8> {
    format!("{dir}/{file_name}").into_bytes()
}

fn load_tr_shard(
    path: &Path,
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<TrCatalog, CoreError> {
    if !path.exists() {
        return Ok(TrCatalog::new());
    }
    let stored =
        fs::read(path).map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    let name = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or_default();
    let cryptor: Option<&dyn EnvelopeCryptor> = keyring.map(|k| k as &dyn EnvelopeCryptor);
    TrCatalog::decode_with_cryptor(&stored, &shard_aad(TR_DIR, name), cryptor)
}

fn save_tr_shard(
    path: &Path,
    catalog: &mut TrCatalog,
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<(), CoreError> {
    catalog.strip_sample_names();
    let name = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or_default();
    let cryptor: Option<&dyn EnvelopeCryptor> = keyring.map(|k| k as &dyn EnvelopeCryptor);
    let encoded = catalog.encode_with_cryptor(&shard_aad(TR_DIR, name), cryptor)?;
    atomic_write_private_bytes(path, &encoded)
}

pub(crate) fn load_tr_catalog(
    meta: &StoreMeta,
    contig_filter: Option<ContigId>,
    trid_filter: Option<&str>,
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<TrCatalog, CoreError> {
    let mut combined = TrCatalog::new();
    let cryptor: Option<&dyn EnvelopeCryptor> = keyring.map(|k| k as &dyn EnvelopeCryptor);
    let load_one = |path: &Path, combined: &mut TrCatalog| -> Result<(), CoreError> {
        if !path.exists() {
            return Ok(());
        }
        let stored = fs::read(path)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
        let name = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or_default();
        let aad = shard_aad(TR_DIR, name);
        if let Some(trid) = trid_filter {
            if let Some(locus) = TrCatalog::decode_locus_with_cryptor(&stored, trid, &aad, cryptor)?
            {
                let mut part = TrCatalog::new();
                part.loci.insert(locus.trid.clone(), locus);
                combined.merge(part);
            }
        } else {
            combined.merge(TrCatalog::decode_with_cryptor(&stored, &aad, cryptor)?);
        }
        Ok(())
    };
    if let Some(cid) = contig_filter {
        let path = tr_shard_path(meta, cid);
        load_one(&path, &mut combined)?;
        return Ok(combined);
    }
    let dir = tr_dir(meta);
    if !dir.exists() {
        return Ok(combined);
    }
    let mut paths: Vec<PathBuf> = fs::read_dir(&dir)
        .map_err(|e| CoreError::Storage(format!("read_dir {}: {e}", dir.display())))?
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| p.extension().and_then(|e| e.to_str()) == Some("wtr"))
        .collect();
    paths.sort();
    for path in paths {
        load_one(&path, &mut combined)?;
    }
    Ok(combined)
}

/// Counts `(total_loci, total_calls)` across all `.wtr` shards using `O(1)` 28-byte `WTRG\x02`
/// header peeks for untouched shards (avoiding a full-genome reload on ingest).
fn count_all_tr_shards(
    meta: &StoreMeta,
    touched: &BTreeMap<ContigId, (usize, usize)>,
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<(usize, usize), CoreError> {
    let mut total_loci = 0_usize;
    let mut total_calls = 0_usize;
    let dir = tr_dir(meta);
    if !dir.exists() {
        return Ok((0, 0));
    }
    for entry in fs::read_dir(&dir)
        .map_err(|e| CoreError::Storage(format!("read_dir {}: {e}", dir.display())))?
    {
        let path = entry
            .map_err(|e| CoreError::Storage(format!("tr dir entry: {e}")))?
            .path();
        if path.extension().and_then(|e| e.to_str()) != Some("wtr") {
            continue;
        }
        if let Some(cid) = parse_contig_id_from_shard_name(&path)
            && let Some(&(loci, calls)) = touched.get(&cid)
        {
            total_loci = total_loci.saturating_add(loci);
            total_calls = total_calls.saturating_add(calls);
            continue;
        }
        let mut file = File::open(&path)
            .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
        let mut prefix = [0_u8; WTR_V2_HEADER_LEN];
        let n = file
            .read(&mut prefix)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
        if let Some(hdr) = peek_wtr_v2_header(prefix.get(..n).unwrap_or_default()) {
            total_loci = total_loci.saturating_add(usize::try_from(hdr.locus_count).unwrap_or(0));
            total_calls = total_calls.saturating_add(usize::try_from(hdr.call_count).unwrap_or(0));
        } else {
            let shard = load_tr_shard(&path, keyring)?;
            total_loci = total_loci.saturating_add(shard.len());
            total_calls = total_calls.saturating_add(shard.total_calls());
        }
    }
    Ok((total_loci, total_calls))
}

fn parse_contig_id_from_shard_name(path: &Path) -> Option<ContigId> {
    let stem = path.file_stem()?.to_str()?;
    let id = stem.strip_prefix('c')?.parse::<u16>().ok()?;
    Some(ContigId(id))
}

/// Removes erased subjects (`!keep(subject_id)`) from every `.wtr` shard while retaining
/// set-aside subjects (GDPR erasure hook).
///
/// # Errors
/// Returns storage, decryption, or codec errors.
pub(crate) fn erase_subjects(
    meta: &StoreMeta,
    keep: &dyn Fn(GlobalSubjectId) -> bool,
    keyring: Option<&FileEnvelopeKeyring>,
) -> Result<(), CoreError> {
    let dir = tr_dir(meta);
    if !dir.exists() {
        return Ok(());
    }
    for entry in fs::read_dir(&dir)
        .map_err(|e| CoreError::Storage(format!("read_dir {}: {e}", dir.display())))?
    {
        let path = entry
            .map_err(|e| CoreError::Storage(format!("tr dir entry: {e}")))?
            .path();
        if path.extension().and_then(|e| e.to_str()) != Some("wtr") {
            continue;
        }
        let mut shard = load_tr_shard(&path, keyring)?;
        if shard.retain_subjects_where(keep) {
            if shard.is_empty() {
                fs::remove_file(&path)
                    .map_err(|e| CoreError::Storage(format!("remove {}: {e}", path.display())))?;
                sync_dir(&dir)?;
            } else {
                save_tr_shard(&path, &mut shard, keyring)?;
            }
        }
    }
    Ok(())
}

/// Opens a streaming buffered reader for plain or gzip-compressed text files (zero full-file RAM).
pub(crate) fn open_buf_reader(path: &Path) -> Result<Box<dyn BufRead>, CoreError> {
    let mut file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
    let mut magic = [0_u8; 2];
    let n = file
        .read(&mut magic)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    file.seek(SeekFrom::Start(0))
        .map_err(|e| CoreError::Storage(format!("seek {}: {e}", path.display())))?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

fn resolve_tr_input_paths(args: &TrIngestArgs) -> Result<Vec<PathBuf>, CoreError> {
    if let Some(ref p) = args.input {
        return Ok(vec![p.clone()]);
    }
    let list_path = args
        .input_list
        .as_deref()
        .ok_or_else(|| CoreError::Codec("either --input or --input-list is required".to_owned()))?;
    let text = fs::read_to_string(list_path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", list_path.display())))?;
    let paths: Vec<PathBuf> = text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(PathBuf::from)
        .collect();
    if paths.is_empty() {
        return Err(CoreError::Codec(format!(
            "TR input list {} contains no file paths",
            list_path.display()
        )));
    }
    Ok(paths)
}

async fn run_ingest(args: &TrIngestArgs) -> Result<Value, CoreError> {
    Box::pin(changing(&args.access, async {
        let started = Instant::now();
        let input_paths = resolve_tr_input_paths(args)?;
        let (engine, mut meta, keyring) = open_store_for_write(&args.access).await?;
        meta.ensure_samples_loaded()?;
        let live = engine.live_subjects(None)?;
        let lookup = SampleLookup::new(&meta, &live);

        let mut seen_subjects: BTreeSet<GlobalSubjectId> = BTreeSet::new();
        let mut by_contig: BTreeMap<ContigId, TrCatalog> = BTreeMap::new();
        let mut ingested_calls = 0_usize;

        for input_path in &input_paths {
            let reader = open_buf_reader(input_path)?;
            let (incoming, file_samples) = parse_trgt_vcf_reader_with_subjects(
                reader,
                &|name| {
                    lookup
                        .resolve(name)
                        .map_err(CoreError::Codec)?
                        .ok_or_else(|| {
                            CoreError::NotFound(format!(
                                "TR sample {name:?} is not registered in the store"
                            ))
                        })
                },
                &|chrom| {
                    meta.contigs.id_of(chrom).ok_or_else(|| {
                        CoreError::NotFound(format!("TR contig {chrom:?} is not in the store"))
                    })
                },
            )?;
            for (name, sid) in file_samples {
                if !seen_subjects.insert(sid) {
                    return Err(CoreError::Codec(format!(
                        "duplicate TR sample {name:?} (subject_id={}) in batched --input-list ({})",
                        sid.0,
                        input_path.display()
                    )));
                }
            }
            ingested_calls = ingested_calls.saturating_add(incoming.total_calls());
            for (trid, mut locus) in incoming.loci {
                if let Some(canon) = meta.contigs.name_of(locus.contig_id) {
                    canon.clone_into(&mut locus.contig);
                }
                let mut single = TrCatalog::new();
                single.loci.insert(trid, locus);
                by_contig
                    .entry(
                        single
                            .loci
                            .values()
                            .next()
                            .map_or(ContigId(0), |l| l.contig_id),
                    )
                    .or_default()
                    .merge(single);
            }
        }

        let ingested_loci: usize = by_contig.values().map(TrCatalog::len).sum();
        let mut touched_counts: BTreeMap<ContigId, (usize, usize)> = BTreeMap::new();
        for (cid, part) in by_contig {
            let path = tr_shard_path(&meta, cid);
            let mut shard = load_tr_shard(&path, keyring.as_deref())?;
            shard.merge(part);
            let shard_loci = shard.len();
            let shard_calls = shard.total_calls();
            save_tr_shard(&path, &mut shard, keyring.as_deref())?;
            touched_counts.insert(cid, (shard_loci, shard_calls));
        }

        let (total_loci, total_calls) =
            count_all_tr_shards(&meta, &touched_counts, keyring.as_deref())?;
        let input_desc = args
            .input
            .as_ref()
            .or(args.input_list.as_ref())
            .map_or_else(String::new, |p| p.display().to_string());
        Ok(finish(
            json!({
                "ingested_files": input_paths.len(),
                "ingested_loci": ingested_loci,
                "ingested_calls": ingested_calls,
                "total_loci": total_loci,
                "total_calls": total_calls,
                "encrypted": keyring.is_some(),
                "input": input_desc,
            }),
            started,
            engine.range_fetch_stats(),
        ))
    }))
    .await
}

#[expect(
    clippy::too_many_lines,
    reason = "validates samples/region, hydrates X-ploidy, runs TR outlier query, formats TSV"
)]
async fn run_query(args: &TrQueryArgs) -> Result<Value, CoreError> {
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
    let (contig_id, contig_name, start_0based, end_0based_excl) = match &args.region {
        Some(spec) => {
            let (cid, name, s, e) = parse_region_1based(spec, &meta.contigs)?;
            (Some(cid), Some(name), Some(s), Some(e))
        }
        None => (None, None, None, None),
    };
    let mut catalog = load_tr_catalog(&meta, contig_id, args.trid.as_deref(), keyring.as_deref())?;
    catalog.hydrate_sample_names(|sid| Some(name_of(&meta, sid)));

    let mut subject_is_one_x = BTreeMap::new();
    for &sid in &live {
        if let Ok(karyo) = engine.subject_karyotype(sid) {
            let one_x = matches!(
                karyo,
                SexKaryotype::XY | SexKaryotype::XYY | SexKaryotype::XO
            );
            let two_x = matches!(karyo, SexKaryotype::XX | SexKaryotype::XXY);
            if one_x || two_x {
                subject_is_one_x.insert(sid, one_x);
            }
        }
    }
    let query = TrOutlierQuery {
        trid: args.trid.clone(),
        contig_id,
        contig: contig_name,
        start_0based,
        end_0based_excl,
        min_repeat_units: args.min_units,
        min_repeat_bp: args.min_bp,
        min_z_score: args.min_z,
        min_percentile: args.min_percentile,
        pathogenic_only: args.pathogenic_only,
        min_span_reads: args.min_sd,
        samples,
        live_subjects: Some(live),
        subject_is_one_x: Some(subject_is_one_x),
    };
    let hits = catalog.query_outliers(&query);
    let mut tsv = String::from(
        "TRID\tCHROM\tSTART\tEND\tMOTIF\tSAMPLE\tHAP1_BP\tHAP2_BP\tHAP1_UNITS\tHAP2_UNITS\t\
         MAX_UNITS\tMIN_SD\tHAP1_AM\tHAP2_AM\tZ_SCORE\tPERCENTILE\tCOHORT_MEDIAN_BP\t\
         COHORT_P99_BP\tCLINICAL_CLASS\tPATHOGENIC\n",
    );
    for h in &hits {
        let fmt_u32 = |v: Option<u32>| v.map_or_else(|| ".".to_owned(), |x| x.to_string());
        let sd = h
            .min_span_reads
            .map_or_else(|| ".".to_owned(), |v| v.to_string());
        let am1 = h
            .hap1_meth
            .map_or_else(|| ".".to_owned(), |v| format!("{v:.3}"));
        let am2 = h
            .hap2_meth
            .map_or_else(|| ".".to_owned(), |v| format!("{v:.3}"));
        let _ = writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{sd}\t{am1}\t{am2}\t{:.2}\t{:.4}\t{:.1}\t{}\t{}\t{}",
            h.trid,
            h.contig,
            h.start_0based,
            h.end_0based_excl,
            h.motif,
            h.sample_name,
            fmt_u32(h.hap1_bp),
            fmt_u32(h.hap2_bp),
            fmt_u32(h.hap1_units),
            fmt_u32(h.hap2_units),
            h.max_units,
            h.z_score,
            h.empirical_percentile,
            h.cohort_median_bp,
            h.cohort_p99_bp,
            h.clinical_class.as_str(),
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
    let (engine, meta, keyring) = open_store_for_read(&args.access).await?;
    let live: BTreeSet<GlobalSubjectId> = engine.live_subjects(None)?.into_iter().collect();
    let catalog = load_tr_catalog(&meta, None, args.trid.as_deref(), keyring.as_deref())?;
    let stats = catalog.locus_stats(args.trid.as_deref(), args.min_sd, Some(&live));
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

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use warptile_io::ContigRegistry;

    #[test]
    fn region_parser_matches_cli_one_based_inclusive_contract() {
        let contigs = ContigRegistry::grch38_default();
        let (cid, name, s, e) = parse_region_1based("chr1:5-9", &contigs).unwrap();
        assert_eq!((cid, name.as_str(), s, e), (ContigId(1), "chr1", 4, 9));
        let (_, _, s1, e1) = parse_region_1based("1:5", &contigs).unwrap();
        assert_eq!((s1, e1), (4, 5));
        for bad in ["chr1:0-4", "chr1:9-5", "chr1:x", "nope:1-2", ""] {
            assert!(parse_region_1based(bad, &contigs).is_err(), "{bad}");
        }
    }
}
