//! Per-chromosome multi-file ingest of the same subjects (#40):
//!
//! 1. **Single-command multi-chromosome ingest** (`--input chr1.vcf --input chr2.vcf` or
//!    `--input-list chrs.txt` when all files share the same sample set on disjoint chromosomes):
//!    streams per-chromosome `SpooledCallsets` in bounded sample batches, preserves `INFO` tags
//!    and merged `##contig` headers, and commits atomically in one snapshot.
//! 2. **Sequential per-chromosome ingest** (`warptile ingest --input chr1.vcf` followed by
//!    `warptile ingest --input chr2.vcf` for the same subjects): verifies sample identity,
//!    strictly disjoint contigs, `--samples` matches/karyotypes, and atomically swaps in the
//!    merged callset via `plan_replacement` / `change_callsets`.

mod append;

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use serde_json::{Value, json};
use warptile_capsule::{
    HeaderTemplateStore, VcfHeaderTemplate, WarpCapsuleData, WarpCapsuleWriter,
};
use warptile_catalog::WarptileEngine;
use warptile_core::{
    CallsetId, ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId, LocusAnchor,
};
use warptile_io::{
    CohortVariantSite, IngestRegion, IngestedCallset, SpooledCallsets, VcfIngestOptions,
    header_contigs, into_callset_submission, is_stdin_path, sample_names, spool_vcf_or_bcf_path,
    validate_regions_against_header,
};

pub(crate) use self::append::try_append_disjoint_chromosomes;
use crate::args::IngestArgs;
use crate::cmd_ingest::{ResolvedIngestParams, commit_scope_first};
use crate::cmd_write::{
    apply_scope_and_sync, finish_sites_after_commit, prepare_sites_for_commit,
    refresh_summaries_after_adding, stripes_of, sync_contig_ploidy_kinds,
};
use crate::import_log::{ImportRecord, ImportedFile};
use crate::ingest_plan::{
    PlannedCallset, SampleMap, check_duplicate_active_sample_names, check_empty_genotypes,
    check_new_callsets_in_domain, register_samples,
};
use crate::sample_values::ImportValues;
use crate::store_meta::StoreMeta;

/// Upper bound on in-RAM buffered samples when per-chromosome files list samples in differing
/// column orders (matching sample order streams 1 sample at a time with `O(1)` sample RAM).
const MAX_UNORDERED_CHROM_SAMPLES: usize = 256;

/// Returns `true` when `paths` contains `>= 2` files whose sample sets match (per-chromosome
/// split of the same cohort), as opposed to distinct single-/multi-sample files per wave.
pub(crate) fn is_same_subject_chrom_split(paths: &[PathBuf]) -> Result<bool, CoreError> {
    if paths.len() < 2 {
        return Ok(false);
    }
    if paths.iter().any(|p| is_stdin_path(p)) {
        return Err(CoreError::Codec(
            "stdin (`-`) cannot be used with multi-file ingest".to_owned(),
        ));
    }
    let Some(first_path) = paths.first() else {
        return Ok(false);
    };
    let first = header_sample_set(first_path)?;
    if first.is_empty() {
        return Ok(false);
    }
    let mut any_overlap = false;
    for path in paths.iter().skip(1) {
        let cur = header_sample_set(path)?;
        if cur == first {
            any_overlap = true;
            continue;
        }
        if !cur.is_disjoint(&first) {
            return Err(CoreError::Codec(format!(
                "{} shares some samples with {} but has a different sample set; per-chromosome \
                 multi-file ingest requires matching sample sets across files",
                path.display(),
                first_path.display()
            )));
        }
        if any_overlap {
            return Err(CoreError::Codec(format!(
                "{} has disjoint samples while earlier files repeated the same cohort",
                path.display()
            )));
        }
        return Ok(false);
    }
    Ok(any_overlap)
}

fn header_sample_set(path: &Path) -> Result<BTreeSet<String>, CoreError> {
    Ok(sample_names(path)?.into_iter().collect())
}

/// Fuses per-chromosome `VCF`/`GVCF`/`BCF` files of the same cohort into one unified callset per
/// subject and commits them atomically in a single MVCC snapshot.
///
/// # Errors
/// Returns [`CoreError::Codec`] if two files carry overlapping contigs for the same subject.
#[allow(clippy::too_many_arguments)]
pub(crate) async fn ingest_per_chrom_files(
    paths: &[PathBuf],
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    options: &VcfIngestOptions,
    sample_map: Option<&SampleMap>,
    values: Option<&ImportValues>,
) -> Result<Value, CoreError> {
    let cap_cryptor = cryptor.filter(|_| !params.storage_profile.is_locus_only());
    let (mut spooled_files, all_sites, imports, sample_order, same_order, header_shas) =
        spool_chrom_files(paths, meta, args, params, options)?;

    let first_path = paths
        .first()
        .ok_or_else(|| CoreError::Codec("empty per-chromosome file list".to_owned()))?;
    let real_samples = sample_order.iter().filter(|s| !s.is_empty()).count();
    let _ = check_empty_genotypes(
        first_path,
        real_samples,
        params.partition,
        &options.notes,
        args.allow_empty_genotypes,
    )?;

    let planned = assign_planned_ids(&sample_order, params.callset_id, options);
    check_duplicate_active_sample_names(
        engine,
        meta,
        &planned,
        args.subject_id.is_some(),
        sample_map,
    )?;
    apply_scope_and_sync(engine, meta, args, params.modality)?;
    check_new_callsets_in_domain(
        engine,
        sample_map,
        &planned,
        params.modality,
        params.partition,
        params.domain,
    )?;
    if let Some(vals) = values {
        vals.plan(&meta.samples, &planned)?.save(meta)?;
    }

    let is_known = planned
        .iter()
        .any(|p| !engine.callsets_for_subject(p.subject).is_empty());
    let touched = stripes_of(planned.iter().map(|p| p.subject));
    let merged_header_sha = merge_header_templates(&mut meta.headers, &header_shas)?;
    meta.index_sites(all_sites);
    register_samples(engine, meta, sample_map, params.karyotype, &planned)?;
    let all_cids: Vec<CallsetId> = planned.iter().map(|p| p.callset).collect();
    let import_pairs: Vec<_> = imports
        .into_iter()
        .map(|rec| (rec, all_cids.clone()))
        .collect();
    meta.import_log().add_many(engine, import_pairs)?;
    meta.save_without_sites()?;
    commit_scope_first(engine, args).await?;
    prepare_sites_for_commit(&args.access, engine, meta)?;

    let per_callset = stream_merged_callsets_to_engine(
        engine,
        &mut spooled_files,
        &planned,
        same_order,
        merged_header_sha,
        (
            params.storage_profile.is_locus_only(),
            options.effective_min_witness_ad(),
            params.domain,
        ),
        cap_cryptor,
    )
    .await?;

    let committed_seq = engine.flush().await?.seq.0;
    finish_sites_after_commit(&args.access, meta)?;
    refresh_summaries_after_adding(engine, meta, is_known, Some(&touched)).await;
    sync_contig_ploidy_kinds(engine, meta);

    Ok(json!({
        "status": "ingested",
        "per_chromosome": true,
        "files_ingested": paths.len(),
        "storage_profile": params.storage_profile.as_str(),
        "committed_seq": committed_seq,
        "callset_count": per_callset.len(),
        "callsets": per_callset,
    }))
}

type SpooledChromSet = (
    Vec<(PathBuf, SpooledCallsets)>,
    Vec<CohortVariantSite>,
    Vec<ImportRecord>,
    Vec<String>,
    bool,
    Vec<[u8; 32]>,
);

fn spool_chrom_files(
    paths: &[PathBuf],
    meta: &mut StoreMeta,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    options: &VcfIngestOptions,
) -> Result<SpooledChromSet, CoreError> {
    let collapse =
        args.collapse_hom_ref || args.bulk_load || params.storage_profile.is_locus_only();
    let per_file_contigs: Vec<Vec<String>> = paths
        .iter()
        .map(|p| header_contigs(p))
        .collect::<Result<_, _>>()?;
    if !options.regions.is_empty() {
        let union_contigs: Vec<String> = per_file_contigs.iter().flatten().cloned().collect();
        validate_regions_against_header(&options.regions, &union_contigs)?;
    }

    let mut spooled_files = Vec::with_capacity(paths.len());
    let mut seen_contigs: BTreeSet<ContigId> = BTreeSet::new();
    let mut all_sites: Vec<CohortVariantSite> = Vec::new();
    let mut imports = Vec::with_capacity(paths.len());
    let mut sample_order: Vec<String> = Vec::new();
    let mut same_order = true;
    let mut header_shas: Vec<[u8; 32]> = Vec::with_capacity(paths.len());

    for (path, declared) in paths.iter().zip(&per_file_contigs) {
        let file_opts = if options.regions.is_empty() || declared.is_empty() {
            options.clone()
        } else {
            let matched: Vec<IngestRegion> = options
                .regions
                .iter()
                .filter(|r| declared.iter().any(|c| r.matches_contig(c)))
                .cloned()
                .collect();
            if matched.is_empty() {
                continue;
            }
            VcfIngestOptions {
                regions: matched,
                ..options.clone()
            }
        };
        let import =
            ImportedFile::new(path, args.label.as_deref()).aligned_to(options.reference.as_deref());
        // Preserve INFO tags in lossless capsules (never call without_info_in_rows here).
        let mut spooled = spool_vcf_or_bcf_path(
            path,
            &file_opts,
            collapse,
            &mut meta.headers,
            &mut meta.contigs,
        )?;
        if let Some(sha) = spooled.header_template_sha256() {
            header_shas.push(sha);
        }
        let file_sites = spooled.take_sites();
        let mut file_contigs: BTreeSet<ContigId> = file_sites.iter().map(|s| s.contig).collect();
        file_contigs.extend(spooled.first_sample_contigs());
        for &cid in &file_contigs {
            if !seen_contigs.insert(cid) {
                return Err(CoreError::Codec(format!(
                    "{}: contig {} already appeared in an earlier chromosome file; per-chromosome \
                     ingest requires disjoint contigs across files",
                    path.display(),
                    meta.contigs.name_or_fallback(cid)
                )));
            }
        }
        let cur_names: Vec<String> = spooled.planned().map(|(s, ..)| s.to_owned()).collect();
        if sample_order.is_empty() {
            sample_order = cur_names;
        } else if cur_names != sample_order {
            same_order = false;
        }
        all_sites.extend(file_sites);
        imports.push(import.finish()?);
        spooled_files.push((path.clone(), spooled));
    }
    if !same_order && sample_order.len() > MAX_UNORDERED_CHROM_SAMPLES {
        return Err(CoreError::Codec(format!(
            "per-chromosome files have differing sample column orders with {} samples (cap \
             {MAX_UNORDERED_CHROM_SAMPLES}); align column order with `bcftools view -S`",
            sample_order.len()
        )));
    }
    Ok((
        spooled_files,
        all_sites,
        imports,
        sample_order,
        same_order,
        header_shas,
    ))
}

fn assign_planned_ids(
    sample_order: &[String],
    base_callset: CallsetId,
    options: &VcfIngestOptions,
) -> Vec<PlannedCallset> {
    let mut next_cid = base_callset.0;
    let mut next_subject = options.base_subject_id.0;
    let mut planned = Vec::with_capacity(sample_order.len());
    for name in sample_order {
        let callset = CallsetId(next_cid);
        next_cid = next_cid.saturating_add(1);
        let subject = if let Some(&ov) = options.subject_overrides.get(name) {
            ov
        } else {
            let sid = GlobalSubjectId(next_subject);
            next_subject = next_subject.saturating_add(1);
            sid
        };
        planned.push(PlannedCallset {
            sample: name.clone(),
            callset,
            subject,
        });
    }
    planned
}

async fn stream_merged_callsets_to_engine(
    engine: &mut WarptileEngine,
    spooled_files: &mut [(PathBuf, SpooledCallsets)],
    planned: &[PlannedCallset],
    same_order: bool,
    merged_header_sha: Option<[u8; 32]>,
    (skip_caps, min_witness_ad, domain): (bool, u16, warptile_core::CallsetDomain),
    cap_cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<Value>, CoreError> {
    let mut per_callset = Vec::with_capacity(planned.len());
    if same_order {
        // Lockstep streaming: only ONE merged sample capsule in RAM at a time!
        for p in planned {
            let mut merged: Option<WarpCapsuleData> = None;
            let mut seen_contigs = BTreeSet::new();
            for (path, spooled) in spooled_files.iter_mut() {
                let Some(item) = spooled.next_callset(None)? else {
                    return Err(CoreError::Codec(format!(
                        "{}: ended early before sample {:?}",
                        path.display(),
                        p.sample
                    )));
                };
                if item.sample_name != p.sample {
                    return Err(CoreError::Codec(format!(
                        "{}: expected sample {:?}, got {:?}",
                        path.display(),
                        p.sample,
                        item.sample_name
                    )));
                }
                check_and_merge_sample(path, &mut merged, item.data, &mut seen_contigs)?;
            }
            if let Some(data) = merged {
                let entry = submit_merged_sample(
                    engine,
                    p,
                    data,
                    merged_header_sha,
                    (skip_caps, min_witness_ad, domain),
                    cap_cryptor,
                )
                .await?;
                per_callset.push(entry);
            }
        }
        return Ok(per_callset);
    }

    // Bounded unordered fallback (<= MAX_UNORDERED_CHROM_SAMPLES).
    let mut by_sample: BTreeMap<String, (WarpCapsuleData, BTreeSet<ContigId>)> = BTreeMap::new();
    for (path, spooled) in spooled_files.iter_mut() {
        while let Some(item) = spooled.next_callset(None)? {
            let mut contigs = BTreeSet::new();
            collect_capsule_contigs(&item.data, &mut contigs);
            if let Some((existing, seen)) = by_sample.get_mut(&item.sample_name) {
                if let Some(&dup) = seen.intersection(&contigs).next() {
                    return Err(CoreError::Codec(format!(
                        "{}: overlapping contig id {} for sample {:?}",
                        path.display(),
                        dup.0,
                        item.sample_name
                    )));
                }
                seen.extend(contigs);
                merge_capsule_data(existing, item.data);
            } else {
                by_sample.insert(item.sample_name, (item.data, contigs));
            }
        }
    }
    for p in planned {
        if let Some((data, _)) = by_sample.remove(&p.sample) {
            let entry = submit_merged_sample(
                engine,
                p,
                data,
                merged_header_sha,
                (skip_caps, min_witness_ad, domain),
                cap_cryptor,
            )
            .await?;
            per_callset.push(entry);
        }
    }
    Ok(per_callset)
}

fn check_and_merge_sample(
    path: &Path,
    merged: &mut Option<WarpCapsuleData>,
    incoming: WarpCapsuleData,
    seen_contigs: &mut BTreeSet<ContigId>,
) -> Result<(), CoreError> {
    let mut cur_contigs = BTreeSet::new();
    collect_capsule_contigs(&incoming, &mut cur_contigs);
    if let Some(&dup) = seen_contigs.intersection(&cur_contigs).next() {
        return Err(CoreError::Codec(format!(
            "{}: overlapping contig id {} across chromosome files",
            path.display(),
            dup.0
        )));
    }
    seen_contigs.extend(cur_contigs);
    if let Some(dst) = merged.as_mut() {
        merge_capsule_data(dst, incoming);
    } else {
        *merged = Some(incoming);
    }
    Ok(())
}

async fn submit_merged_sample(
    engine: &mut WarptileEngine,
    p: &PlannedCallset,
    mut data: WarpCapsuleData,
    merged_header_sha: Option<[u8; 32]>,
    (skip_caps, min_witness_ad, domain): (bool, u16, warptile_core::CallsetDomain),
    cap_cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Value, CoreError> {
    sort_capsule_by_contig(&mut data);
    data.callset_id = p.callset;
    data.subject = p.subject;
    if let Some(sha) = merged_header_sha {
        data.header_template_sha256 = sha;
    }
    let header_template_sha256 = data.header_template_sha256;
    let provenance = data.provenance.clone();
    let capsule_bytes = if skip_caps {
        Vec::new()
    } else {
        WarpCapsuleWriter::write(&data, cap_cryptor)?
    };
    let item = IngestedCallset {
        sample_name: p.sample.clone(),
        data,
        capsule_bytes,
        header_template_sha256,
        provenance,
    };
    let mut sub = into_callset_submission(item);
    sub.min_witness_ad = min_witness_ad;
    sub.domain = domain;
    if skip_caps {
        sub.capsule_bytes.clear();
    }
    let receipt = engine.ingest_callset(sub).await?;
    Ok(json!({
        "callset_id": p.callset.0,
        "subject_id": p.subject.0,
        "added_events": receipt.added_events,
    }))
}

/// Merges actual source VCF header templates (preserving `##fileformat`, `##reference`,
/// `##contig`, `##INFO`, `##FORMAT`, `##FILTER`, `##ALT`, etc.) in stable deduplicated order.
///
/// Deduplicates structured headers by `(kind, ID)` keeping the first definition, and rejects
/// conflicting `##INFO`/`##FORMAT` `Number` or `Type` declarations before commit.
pub(super) fn merge_header_templates(
    headers: &mut HeaderTemplateStore,
    shas: &[[u8; 32]],
) -> Result<Option<[u8; 32]>, CoreError> {
    let mut seen_raw: BTreeSet<String> = BTreeSet::new();
    let mut seen_ids: BTreeMap<(String, String), (Option<String>, Option<String>)> =
        BTreeMap::new();
    let mut seen_fileformat = false;
    let mut meta_lines: Vec<String> = Vec::new();
    let mut fixed_columns: Option<Vec<String>> = None;
    for sha in shas {
        let Some(tpl) = headers.get(sha) else {
            continue;
        };
        if fixed_columns.is_none() {
            fixed_columns = Some(tpl.fixed_columns().to_vec());
        }
        for line in tpl.meta_lines() {
            if line.starts_with("##fileformat=") {
                if !seen_fileformat {
                    seen_fileformat = true;
                    meta_lines.push(line.clone());
                }
                continue;
            }
            if let Some((kind, id, num, ty)) = parse_structured_meta(line) {
                let key = (kind.to_owned(), id.to_owned());
                if let Some((prev_num, prev_ty)) = seen_ids.get(&key) {
                    if matches!(kind, "INFO" | "FORMAT")
                        && (prev_num.as_deref() != num || prev_ty.as_deref() != ty)
                    {
                        return Err(CoreError::Codec(format!(
                            "conflicting ##{kind} definition for ID={id} across chromosome files \
                             (Number={prev_num:?}/Type={prev_ty:?} vs Number={num:?}/Type={ty:?})"
                        )));
                    }
                    continue;
                }
                seen_ids.insert(key, (num.map(str::to_owned), ty.map(str::to_owned)));
                meta_lines.push(line.clone());
                continue;
            }
            if seen_raw.insert(line.clone()) {
                meta_lines.push(line.clone());
            }
        }
    }
    let Some(fixed) = fixed_columns else {
        return Ok(None);
    };
    let merged = VcfHeaderTemplate::new(meta_lines, fixed)?;
    Ok(Some(headers.register(merged)))
}

fn parse_structured_meta(line: &str) -> Option<(&str, &str, Option<&str>, Option<&str>)> {
    let body = line.strip_prefix("##")?;
    let (kind, rest) = body.split_once("=<")?;
    if !matches!(kind, "contig" | "INFO" | "FORMAT" | "FILTER" | "ALT") {
        return None;
    }
    let inner = rest.strip_suffix('>')?;
    let (mut id, mut number, mut ty) = (None, None, None);
    let mut in_quotes = false;
    let mut start = 0_usize;
    let bytes = inner.as_bytes();
    for (idx, &b) in bytes.iter().enumerate() {
        if b == b'"' && (idx == 0 || bytes.get(idx - 1) != Some(&b'\\')) {
            in_quotes = !in_quotes;
        } else if b == b',' && !in_quotes {
            record_meta_kv(inner.get(start..idx)?, &mut id, &mut number, &mut ty);
            start = idx + 1;
        }
    }
    record_meta_kv(inner.get(start..)?, &mut id, &mut number, &mut ty);
    Some((kind, id?, number, ty))
}

fn record_meta_kv<'a>(
    field: &'a str,
    id: &mut Option<&'a str>,
    number: &mut Option<&'a str>,
    ty: &mut Option<&'a str>,
) {
    if let Some((k, v)) = field.split_once('=') {
        match k {
            "ID" => *id = Some(v),
            "Number" => *number = Some(v),
            "Type" => *ty = Some(v),
            _ => {}
        }
    }
}

pub(super) fn collect_capsule_contigs(data: &WarpCapsuleData, out: &mut BTreeSet<ContigId>) {
    for r in &data.records {
        if let Some(c) = anchor_contig(&r.anchor) {
            out.insert(c);
        }
    }
    for b in &data.ref_blocks {
        out.insert(b.contig);
    }
    for s in &data.spanning_deletions {
        out.insert(s.contig);
    }
    for w in &data.witnesses {
        out.insert(w.contig);
    }
}

pub(super) fn merge_capsule_data(dst: &mut WarpCapsuleData, src: WarpCapsuleData) {
    dst.records.extend(src.records);
    dst.ref_blocks.extend(src.ref_blocks);
    dst.spanning_deletions.extend(src.spanning_deletions);
    dst.witnesses.extend(src.witnesses);
    dst.keeps_phase_sets |= src.keeps_phase_sets;
}

pub(super) fn sort_capsule_by_contig(data: &mut WarpCapsuleData) {
    data.records.sort_by_key(|r| {
        let (c, p) = match r.anchor {
            LocusAnchor::Linear {
                contig, pos_0based, ..
            } => (contig.0, pos_0based),
            LocusAnchor::RegionRepeat {
                contig,
                start_0based,
                ..
            } => (contig.0, start_0based),
            LocusAnchor::GraphSnarl { start_node_id, .. } => {
                (u16::MAX, u32::try_from(start_node_id).unwrap_or(u32::MAX))
            }
        };
        (c, p, r.allele_uid)
    });
    data.ref_blocks
        .sort_by_key(|b| (b.contig, b.start_0based, b.end_0based_excl));
    data.spanning_deletions
        .sort_by_key(|s| (s.contig, s.start_0based, s.end_0based_excl));
    data.witnesses
        .sort_by_key(|w| (w.contig, w.pos_0based, w.allele_uid));
}

const fn anchor_contig(anchor: &LocusAnchor) -> Option<ContigId> {
    match *anchor {
        LocusAnchor::Linear { contig, .. } | LocusAnchor::RegionRepeat { contig, .. } => {
            Some(contig)
        }
        LocusAnchor::GraphSnarl { .. } => None,
    }
}
