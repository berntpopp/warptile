//! Compressive linear algebra CLI handlers: `warptile prs` (`X · W`) and `warptile gwas`
//! (`X^T · Y`) operating directly on `.wtl` Super-Tile wire bytes.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write as _};
use std::path::Path;
use std::time::Instant;

use serde_json::json;
use warptile_catalog::{BatchPrsOutput, BatchPrsTraitSpec, GwasSiteScore};
use warptile_core::{
    AllelePayload, AlleleUid, CoordSystemDigest, CoreError, GlobalSubjectId, LocusAnchor,
    ModalitySlot,
};
use warptile_io::{decode_uid_hex, encode_uid_hex};

use crate::args_analytics::{GwasArgs, PrsArgs};
use crate::cmd_write::open_store_for_query;
use crate::store_meta::StoreMeta;

/// Maximum site rows returned inline in `warptile gwas` JSON preview when `--out` is omitted.
const GWAS_JSON_PREVIEW_LIMIT: usize = 50;

/// Executes `warptile prs`, scoring all traits in a single compressive pass per touched `.wtl`
/// Super-Tile via [`warptile_catalog::WarptileEngine::score_prs_batch`].
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on unreadable or malformed weights TSV
/// files, or propagates engine/output write errors.
pub async fn run_prs(args: &PrsArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let (engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    let specs = parse_prs_weights_tsv(&args.weights, &mut meta)?;
    let modality = args.modality.map(ModalitySlot::from);

    let output = engine.score_prs_batch(&specs, modality)?;
    let (range_requests, range_bytes_fetched) = engine.range_fetch_stats();
    let elapsed_ms = started.elapsed().as_secs_f64() * 1_000.0;

    if let Some(out_path) = &args.out {
        write_prs_tsv(out_path, &output)?;
        return Ok(json!({
            "traits": output.trait_names,
            "subjects": output.subjects.len(),
            "matched_alleles_per_trait": output.matched_alleles_per_trait,
            "out": out_path.display().to_string(),
            "elapsed_ms": elapsed_ms,
            "range_requests": range_requests,
            "range_bytes_fetched": range_bytes_fetched,
        }));
    }

    let scores_json: Vec<serde_json::Value> = output
        .subjects
        .iter()
        .zip(output.scores.iter())
        .map(|(sid, row)| {
            json!({
                "subject_id": sid.0,
                "scores": row,
            })
        })
        .collect();
    Ok(json!({
        "traits": output.trait_names,
        "subjects": output.subjects.len(),
        "matched_alleles_per_trait": output.matched_alleles_per_trait,
        "scores": scores_json,
        "elapsed_ms": elapsed_ms,
        "range_requests": range_requests,
        "range_bytes_fetched": range_bytes_fetched,
    }))
}

/// Executes `warptile gwas`, computing exact multi-trait `X^T · Y` sufficient statistics directly
/// over `.wtl` Super-Tile wire bytes via [`warptile_catalog::WarptileEngine::gwas_xty`].
///
/// # Errors
/// Returns [`CoreError::NotFound`] on unknown `--contig`, [`CoreError::Codec`] on malformed
/// phenotype TSV input, or propagates engine/output write errors.
pub async fn run_gwas(args: &GwasArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let (engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    let contig = match &args.contig {
        Some(name) => Some(
            meta.contigs
                .id_of(name)
                .ok_or_else(|| CoreError::NotFound(format!("contig {name}")))?,
        ),
        None => None,
    };
    let modality = args.modality.map(ModalitySlot::from);

    // Align phenotype vectors to the engine's exact live cohort subject order (zero tile I/O).
    let live_subjects = engine.score_prs_batch(&[], modality)?.subjects;
    meta.ensure_samples_loaded()?;
    let parsed = parse_phenotypes_tsv(&args.phenotypes, &live_subjects, &meta)?;

    let results = engine.gwas_xty(&parsed.phenotypes, contig, args.start, args.end, modality)?;
    let (range_requests, range_bytes_fetched) = engine.range_fetch_stats();
    let elapsed_ms = started.elapsed().as_secs_f64() * 1_000.0;

    if let Some(out_path) = &args.out {
        write_gwas_tsv(out_path, &meta, parsed.trait_names.len(), &results)?;
        return Ok(json!({
            "sites": results.len(),
            "traits": parsed.trait_names,
            "subjects": live_subjects.len(),
            "matched_subjects": parsed.matched_subjects,
            "out": out_path.display().to_string(),
            "elapsed_ms": elapsed_ms,
            "range_requests": range_requests,
            "range_bytes_fetched": range_bytes_fetched,
        }));
    }

    let preview: Vec<serde_json::Value> = results
        .iter()
        .take(GWAS_JSON_PREVIEW_LIMIT)
        .map(|row| {
            json!({
                "contig": meta.contigs.name_or_fallback(row.contig),
                "pos_0based": row.pos_0based,
                "pos_1based": row.pos_0based.saturating_add(1),
                "allele_uid": encode_uid_hex(&row.allele_uid),
                "xty": row.xty,
            })
        })
        .collect();
    Ok(json!({
        "sites": results.len(),
        "traits": parsed.trait_names,
        "subjects": live_subjects.len(),
        "matched_subjects": parsed.matched_subjects,
        "preview": preview,
        "elapsed_ms": elapsed_ms,
        "range_requests": range_requests,
        "range_bytes_fetched": range_bytes_fetched,
    }))
}

fn parse_prs_weights_tsv(
    path: &Path,
    meta: &mut StoreMeta,
) -> Result<Vec<BatchPrsTraitSpec>, CoreError> {
    let text = fs::read_to_string(path)
        .map_err(|e| CoreError::Storage(format!("read weights TSV {}: {e}", path.display())))?;
    let mut specs: Vec<BatchPrsTraitSpec> = Vec::new();
    let mut trait_indices: HashMap<String, usize> = HashMap::new();
    let mut saw_first_non_comment = false;
    let mut alleles_loaded = false;

    for (line_idx, raw_line) in text.lines().enumerate() {
        let line_no = line_idx.saturating_add(1);
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if !saw_first_non_comment {
            saw_first_non_comment = true;
            if is_weights_header(&cols) {
                continue;
            }
        }
        match cols.as_slice() {
            [trait_name, uid_hex, weight_str] => {
                let uid = decode_uid_hex(uid_hex).map_err(|e| {
                    CoreError::Codec(format!("weights TSV line {line_no} allele_uid: {e}"))
                })?;
                let weight = parse_finite_f64(weight_str, "weights TSV", line_no)?;
                push_trait_weight(
                    &mut specs,
                    &mut trait_indices,
                    trait_name,
                    Some((uid, weight)),
                );
            }
            [trait_name, chrom, pos_str, ref_str, alt_str, weight_str] => {
                if !alleles_loaded {
                    meta.ensure_alleles_loaded()?;
                    alleles_loaded = true;
                }
                let pos_1based: u32 = pos_str.parse().map_err(|e| {
                    CoreError::Codec(format!(
                        "weights TSV line {line_no} invalid POS_1BASED: {e}"
                    ))
                })?;
                let pos_0based = pos_1based.checked_sub(1).ok_or_else(|| {
                    CoreError::Codec(format!(
                        "weights TSV line {line_no} POS_1BASED must be >= 1"
                    ))
                })?;
                let weight = parse_finite_f64(weight_str, "weights TSV", line_no)?;
                let resolved = resolve_locus_allele_uid(meta, chrom, pos_0based, ref_str, alt_str)?;
                push_trait_weight(
                    &mut specs,
                    &mut trait_indices,
                    trait_name,
                    resolved.map(|uid| (uid, weight)),
                );
            }
            _ => {
                return Err(CoreError::Codec(format!(
                    "weights TSV line {line_no}: expected 3 (TRAIT, ALLELE_UID_HEX, WEIGHT) or 6 \
                     (TRAIT, CHROM, POS_1BASED, REF, ALT, WEIGHT) tab-separated columns, found {}",
                    cols.len()
                )));
            }
        }
    }
    Ok(specs)
}

fn is_weights_header(cols: &[&str]) -> bool {
    match cols {
        [_, _, weight_str] => weight_str.parse::<f64>().is_err(),
        [_, _, pos_str, _, _, weight_str] => {
            pos_str.parse::<u32>().is_err() && weight_str.parse::<f64>().is_err()
        }
        _ => false,
    }
}

fn push_trait_weight(
    specs: &mut Vec<BatchPrsTraitSpec>,
    trait_indices: &mut HashMap<String, usize>,
    trait_name: &str,
    entry: Option<(AlleleUid, f64)>,
) {
    let idx = if let Some(&existing) = trait_indices.get(trait_name) {
        existing
    } else {
        let next = specs.len();
        specs.push(BatchPrsTraitSpec {
            name: trait_name.to_owned(),
            weights: Vec::new(),
        });
        trait_indices.insert(trait_name.to_owned(), next);
        next
    };
    if let (Some(spec), Some(pair)) = (specs.get_mut(idx), entry) {
        spec.weights.push(pair);
    }
}

fn resolve_locus_allele_uid(
    meta: &StoreMeta,
    chrom: &str,
    pos_0based: u32,
    ref_str: &str,
    alt_str: &str,
) -> Result<Option<AlleleUid>, CoreError> {
    let Some(contig) = meta.contigs.id_of(chrom) else {
        return Ok(None);
    };
    let ref_upper = ref_str.as_bytes().to_ascii_uppercase();
    let alt_upper = alt_str.as_bytes().to_ascii_uppercase();
    if let Some(site) = meta.sites_at(contig, pos_0based).iter().find(|s| {
        s.ref_bases.eq_ignore_ascii_case(&ref_upper) && s.alt_bases.eq_ignore_ascii_case(&alt_upper)
    }) {
        return Ok(Some(site.allele_uid));
    }
    let ref_len = u32::try_from(ref_upper.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "PRS REF allele length (u32)",
    })?;
    let coord = CoordSystemDigest::from_descriptor("GRCh38");
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: ref_upper,
        alt_bases: alt_upper,
    };
    Ok(Some(AlleleUid::compute(coord, &anchor, &payload)))
}

struct ParsedPhenotypes {
    trait_names: Vec<String>,
    phenotypes: Vec<Vec<f64>>,
    matched_subjects: usize,
}

fn parse_phenotypes_tsv(
    path: &Path,
    live_subjects: &[GlobalSubjectId],
    meta: &StoreMeta,
) -> Result<ParsedPhenotypes, CoreError> {
    let text = fs::read_to_string(path)
        .map_err(|e| CoreError::Storage(format!("read phenotypes TSV {}: {e}", path.display())))?;
    let mut sid_to_idx: HashMap<GlobalSubjectId, usize> =
        HashMap::with_capacity(live_subjects.len());
    for (idx, &sid) in live_subjects.iter().enumerate() {
        sid_to_idx.insert(sid, idx);
    }
    let mut name_to_sid: HashMap<&str, GlobalSubjectId> =
        HashMap::with_capacity(meta.samples.len());
    for entry in meta.samples.values() {
        name_to_sid
            .entry(entry.sample_name.as_str())
            .or_insert(GlobalSubjectId(entry.subject_id));
    }

    let mut trait_names: Vec<String> = Vec::new();
    let mut phenotypes: Vec<Vec<f64>> = Vec::new();
    let mut seen_live = vec![false; live_subjects.len()];
    let mut initialized = false;

    for (line_idx, raw_line) in text.lines().enumerate() {
        let line_no = line_idx.saturating_add(1);
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 2 {
            return Err(CoreError::Codec(format!(
                "phenotypes TSV line {line_no}: expected at least 2 tab-separated columns"
            )));
        }
        let value_cols = cols.get(1..).unwrap_or(&[]);
        if !initialized {
            initialized = true;
            let is_header = value_cols.iter().any(|c| c.parse::<f64>().is_err());
            if is_header {
                trait_names = value_cols.iter().map(|s| (*s).to_owned()).collect();
                phenotypes = vec![vec![0.0_f64; live_subjects.len()]; trait_names.len()];
                continue;
            }
            trait_names = (0..value_cols.len())
                .map(|t| format!("PHENO_{t}"))
                .collect();
            phenotypes = vec![vec![0.0_f64; live_subjects.len()]; trait_names.len()];
        }
        if value_cols.len() != trait_names.len() {
            return Err(CoreError::Codec(format!(
                "phenotypes TSV line {line_no}: expected {} phenotype columns, found {}",
                trait_names.len(),
                value_cols.len()
            )));
        }
        let subject_col = cols.first().copied().unwrap_or_default();
        let sid = resolve_subject_id(subject_col, &name_to_sid, line_no)?;
        let mut parsed_vals = Vec::with_capacity(value_cols.len());
        for raw_val in value_cols {
            parsed_vals.push(parse_finite_f64(raw_val, "phenotypes TSV", line_no)?);
        }
        if let Some(&subj_idx) = sid_to_idx.get(&sid) {
            if let Some(flag) = seen_live.get_mut(subj_idx) {
                *flag = true;
            }
            for (trait_vec, val) in phenotypes.iter_mut().zip(parsed_vals) {
                if let Some(slot) = trait_vec.get_mut(subj_idx) {
                    *slot = val;
                }
            }
        }
    }

    let matched_subjects = seen_live.iter().filter(|&&b| b).count();
    Ok(ParsedPhenotypes {
        trait_names,
        phenotypes,
        matched_subjects,
    })
}

fn resolve_subject_id(
    token: &str,
    name_to_sid: &HashMap<&str, GlobalSubjectId>,
    line_no: usize,
) -> Result<GlobalSubjectId, CoreError> {
    if let Ok(raw) = token.parse::<u64>() {
        return Ok(GlobalSubjectId(raw));
    }
    if let Some(&sid) = name_to_sid.get(token) {
        return Ok(sid);
    }
    Err(CoreError::Codec(format!(
        "phenotypes TSV line {line_no}: unknown SUBJECT_ID {token:?}"
    )))
}

fn parse_finite_f64(raw: &str, ctx: &str, line_no: usize) -> Result<f64, CoreError> {
    let val: f64 = raw.parse().map_err(|e| {
        CoreError::Codec(format!("{ctx} line {line_no} invalid float {raw:?}: {e}"))
    })?;
    if !val.is_finite() {
        return Err(CoreError::Codec(format!(
            "{ctx} line {line_no}: non-finite value {raw:?}"
        )));
    }
    Ok(val)
}

fn write_prs_tsv(out_path: &Path, output: &BatchPrsOutput) -> Result<(), CoreError> {
    let file = File::create(out_path)
        .map_err(|e| CoreError::Storage(format!("create {}: {e}", out_path.display())))?;
    let mut writer = BufWriter::new(file);
    write!(writer, "SUBJECT_ID")
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
    for name in &output.trait_names {
        write!(writer, "\t{name}")
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
    }
    writeln!(writer)
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;

    for (sid, row) in output.subjects.iter().zip(output.scores.iter()) {
        write!(writer, "{}", sid.0)
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
        for val in row {
            write!(writer, "\t{val}")
                .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
        }
        writeln!(writer)
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
    }
    writer
        .flush()
        .map_err(|e| CoreError::Storage(format!("flush {}: {e}", out_path.display())))
}

fn write_gwas_tsv(
    out_path: &Path,
    meta: &StoreMeta,
    n_traits: usize,
    rows: &[GwasSiteScore],
) -> Result<(), CoreError> {
    let file = File::create(out_path)
        .map_err(|e| CoreError::Storage(format!("create {}: {e}", out_path.display())))?;
    let mut writer = BufWriter::new(file);
    write!(writer, "CHROM\tPOS\tALLELE_UID")
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
    for t in 0..n_traits {
        write!(writer, "\tXTY_{t}")
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
    }
    writeln!(writer)
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;

    for row in rows {
        let chrom = meta.contigs.name_or_fallback(row.contig);
        let pos_1based = row.pos_0based.saturating_add(1);
        let uid_hex = encode_uid_hex(&row.allele_uid);
        write!(writer, "{chrom}\t{pos_1based}\t{uid_hex}")
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
        for val in &row.xty {
            write!(writer, "\t{val}")
                .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
        }
        writeln!(writer)
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", out_path.display())))?;
    }
    writer
        .flush()
        .map_err(|e| CoreError::Storage(format!("flush {}: {e}", out_path.display())))
}
