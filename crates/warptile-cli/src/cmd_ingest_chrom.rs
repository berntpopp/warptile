//! Per-chromosome multi-file ingest of the same subjects (#40):
//!
//! 1. **Single-command multi-chromosome ingest** (`--input chr1.vcf --input chr2.vcf` or
//!    `--input-list chrs.txt` when all files share the same sample set on disjoint chromosomes):
//!    fuses all chromosome files into ONE unified callset per subject and commits atomically.
//! 2. **Sequential per-chromosome ingest** (`warptile ingest --input chr1.vcf` followed by
//!    `warptile ingest --input chr2.vcf` for the same subjects): verifies strictly disjoint
//!    contigs against each subject's existing active callset and atomically swaps in the merged
//!    callset via `plan_replacement` / `change_callsets`.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use serde_json::{Value, json};
use warptile_capsule::{WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter};
use warptile_catalog::{CallsetStatus, CallsetSubmission, WarptileEngine};
use warptile_core::{
    CallsetId, ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId, LocusAnchor, ModalitySlot,
    PartitionKind,
};
use warptile_io::{
    CohortVariantSite, IngestedCallset, SpooledCallsets, VcfIngestOptions, into_callset_submission,
    sample_names, spool_vcf_or_bcf_path,
};

use crate::args::IngestArgs;
use crate::cmd_ingest::{ResolvedIngestParams, commit_scope_first};
use crate::cmd_write::{
    apply_scope_and_sync, finish_sites_after_commit, next_callset_id, prepare_sites_for_commit,
    refresh_summaries_after_adding, refresh_summaries_for_stripes, stripes_of,
    sync_contig_ploidy_kinds,
};
use crate::import_log::ImportedFile;
use crate::ingest_plan::{
    PlannedCallset, SampleMap, check_empty_genotypes, check_new_callsets, register_samples,
};
use crate::sample_values::ImportValues;
use crate::store_meta::StoreMeta;

/// Returns `true` when `paths` contains `>= 2` files whose sample sets match (per-chromosome
/// split of the same cohort), as opposed to distinct single-/multi-sample files per wave.
pub(crate) fn is_same_subject_chrom_split(paths: &[PathBuf]) -> Result<bool, CoreError> {
    if paths.len() < 2 {
        return Ok(false);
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
/// subject and commits them atomically (works in any chromosome order, e.g. `chr22..chr1`).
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
    let (mut ordered_callsets, all_sites, imports) =
        spool_and_merge_chrom_files(paths, meta, args, params, options)?;

    // Reassign sequential CallsetIds and resolved SubjectIds in canonical sample order.
    let mut next_callset_id = params.callset_id.0;
    let mut next_subject_id = options.base_subject_id.0;
    for (name, data) in &mut ordered_callsets {
        data.callset_id = CallsetId(next_callset_id);
        next_callset_id = next_callset_id.saturating_add(1);
        data.subject = if let Some(&ov) = options.subject_overrides.get(name) {
            ov
        } else {
            let sid = GlobalSubjectId(next_subject_id);
            next_subject_id = next_subject_id.saturating_add(1);
            sid
        };
    }

    let planned: Vec<PlannedCallset> = ordered_callsets
        .iter()
        .map(|(name, d)| PlannedCallset {
            sample: name.clone(),
            callset: d.callset_id,
            subject: d.subject,
        })
        .collect();
    apply_scope_and_sync(engine, meta, args, params.modality)?;
    check_new_callsets(
        engine,
        sample_map,
        &planned,
        params.modality,
        params.partition,
    )?;
    if let Some(vals) = values {
        vals.plan(&meta.samples, &planned)?.save(meta)?;
    }

    let is_known = ordered_callsets
        .iter()
        .any(|(_, d)| !engine.callsets_for_subject(d.subject).is_empty());
    let touched = stripes_of(planned.iter().map(|p| p.subject));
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

    let skip_caps = params.storage_profile.is_locus_only();
    let mut per_callset = Vec::with_capacity(ordered_callsets.len());
    for (sample_name, data) in ordered_callsets {
        let header_template_sha256 = data.header_template_sha256;
        let provenance = data.provenance.clone();
        let capsule_bytes = if skip_caps {
            Vec::new()
        } else {
            WarpCapsuleWriter::write(&data, cap_cryptor)?
        };
        let item = IngestedCallset {
            sample_name,
            data,
            capsule_bytes,
            header_template_sha256,
            provenance,
        };
        let mut sub = into_callset_submission(item);
        if skip_caps {
            sub.capsule_bytes.clear();
        }
        let cid = sub.callset_id.0;
        let sid = sub.subject.0;
        let receipt = engine.ingest_callset(sub).await?;
        per_callset.push(json!({
            "callset_id": cid,
            "subject_id": sid,
            "added_events": receipt.added_events,
        }));
    }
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

/// Attempts sequential per-chromosome append when an incoming single file targets subjects that
/// already have active callsets for `(modality, partition)` on strictly disjoint chromosomes (#40).
///
/// Returns `Ok(None)` if the subjects do NOT all match existing active callsets (so normal ingest
/// proceeds). Returns `Err(...)` if any contig overlaps an already-stored contig for that subject.
#[allow(clippy::too_many_arguments)]
pub(crate) async fn try_append_disjoint_chromosomes(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    sample_map: Option<&SampleMap>,
    callsets: &mut SpooledCallsets,
    incoming_sites: &[CohortVariantSite],
    input: ImportedFile,
) -> Result<Result<Value, ImportedFile>, CoreError> {
    if engine.storage_profile().is_locus_only() {
        return Ok(Err(input));
    }
    let planned_raw: Vec<(String, CallsetId, GlobalSubjectId)> = callsets
        .planned()
        .map(|(s, c, sub)| (s.to_owned(), c, sub))
        .collect();
    if planned_raw.is_empty() || planned_raw.iter().any(|(s, ..)| s.is_empty()) {
        return Ok(Err(input));
    }
    // Resolve existing subjects either from `--samples` or by matching existing sample names.
    let mut existing_slots: Vec<(String, GlobalSubjectId, CallsetId)> =
        Vec::with_capacity(planned_raw.len());
    for (name, _, planned_sub) in &planned_raw {
        let subject = if sample_map.is_some() || args.subject_id.is_some() {
            *planned_sub
        } else if let Some(found) =
            find_active_subject_by_name(engine, meta, name, params.modality, params.partition)?
        {
            found
        } else {
            return Ok(Err(input));
        };
        let Some(active_cid) =
            active_callset_for(engine, subject, params.modality, params.partition)
        else {
            return Ok(Err(input));
        };
        existing_slots.push((name.clone(), subject, active_cid));
    }

    let mut incoming_items = Vec::with_capacity(existing_slots.len());
    while let Some(item) = callsets.next_callset(None)? {
        incoming_items.push(item);
    }
    let (changes, new_cids, touched_subjects, per_callset) = build_appended_changes(
        engine,
        meta,
        cryptor,
        args,
        params,
        &existing_slots,
        incoming_items,
    )
    .await?;

    apply_scope_and_sync(engine, meta, args, params.modality)?;
    meta.index_sites(incoming_sites.to_vec());
    meta.import_log().add(engine, input.finish()?, new_cids)?;
    meta.save_without_sites()?;
    prepare_sites_for_commit(&args.access, engine, meta)?;
    let _receipts = engine.change_callsets(changes).await?;
    let committed_seq = engine.flush().await?.seq.0;
    finish_sites_after_commit(&args.access, meta)?;
    let touched = stripes_of(touched_subjects);
    refresh_summaries_for_stripes(engine, meta, Some(&touched)).await;
    sync_contig_ploidy_kinds(engine, meta);

    Ok(Ok(json!({
        "status": "ingested",
        "appended_chromosomes": true,
        "storage_profile": params.storage_profile.as_str(),
        "committed_seq": committed_seq,
        "callsets": per_callset,
    })))
}

type MergedChromFiles = (
    Vec<(String, WarpCapsuleData)>,
    Vec<CohortVariantSite>,
    Vec<crate::import_log::ImportRecord>,
);

fn spool_and_merge_chrom_files(
    paths: &[PathBuf],
    meta: &mut StoreMeta,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    options: &VcfIngestOptions,
) -> Result<MergedChromFiles, CoreError> {
    let collapse =
        args.collapse_hom_ref || args.bulk_load || params.storage_profile.is_locus_only();
    let mut merged_by_sample: BTreeMap<String, WarpCapsuleData> = BTreeMap::new();
    let mut sample_order: Vec<String> = Vec::new();
    let mut seen_contigs: BTreeSet<ContigId> = BTreeSet::new();
    let mut all_sites: Vec<CohortVariantSite> = Vec::new();
    let mut imports = Vec::with_capacity(paths.len());

    for path in paths {
        let import =
            ImportedFile::new(path, args.label.as_deref()).aligned_to(options.reference.as_deref());
        let mut spooled = spool_vcf_or_bcf_path(
            path,
            options,
            collapse,
            &mut meta.headers,
            &mut meta.contigs,
        )?
        .without_info_in_rows();
        let file_sites = spooled.take_sites();
        let mut file_contigs: BTreeSet<ContigId> = BTreeSet::new();
        let mut file_callsets = Vec::with_capacity(spooled.len());
        while let Some(item) = spooled.next_callset(None)? {
            collect_capsule_contigs(&item.data, &mut file_contigs);
            file_callsets.push(item);
        }
        for site in &file_sites {
            file_contigs.insert(site.contig);
        }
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
        all_sites.extend(file_sites);
        for item in file_callsets {
            if let Some(existing) = merged_by_sample.get_mut(&item.sample_name) {
                merge_capsule_data(existing, item.data);
            } else {
                sample_order.push(item.sample_name.clone());
                merged_by_sample.insert(item.sample_name, item.data);
            }
        }
        imports.push(import.finish()?);
    }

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

    let mut ordered_callsets: Vec<(String, WarpCapsuleData)> =
        Vec::with_capacity(sample_order.len());
    for name in sample_order {
        if let Some(mut data) = merged_by_sample.remove(&name) {
            sort_capsule_by_contig(&mut data);
            ordered_callsets.push((name, data));
        }
    }
    Ok((ordered_callsets, all_sites, imports))
}

type AppendedChanges = (
    Vec<warptile_catalog::PlannedChange>,
    Vec<CallsetId>,
    Vec<GlobalSubjectId>,
    Vec<Value>,
);

async fn build_appended_changes(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    cap_cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    existing_slots: &[(String, GlobalSubjectId, CallsetId)],
    incoming_items: Vec<IngestedCallset>,
) -> Result<AppendedChanges, CoreError> {
    let mut next_cid = args.callset_id.unwrap_or_else(|| next_callset_id(engine));
    let mut changes = Vec::with_capacity(existing_slots.len());
    let mut new_cids = Vec::with_capacity(existing_slots.len());
    let mut per_callset = Vec::with_capacity(existing_slots.len());
    let mut touched_subjects = Vec::with_capacity(existing_slots.len());

    for ((sample_name, subject, old_cid), incoming) in existing_slots.iter().zip(incoming_items) {
        let old_bytes = engine.read_callset_capsule(*old_cid).await?;
        let mut merged = WarpCapsuleReader::open(&old_bytes, cap_cryptor)?.read_all()?;
        let mut old_contigs = BTreeSet::new();
        let mut new_contigs = BTreeSet::new();
        collect_capsule_contigs(&merged, &mut old_contigs);
        collect_capsule_contigs(&incoming.data, &mut new_contigs);
        if let Some(&overlap) = old_contigs.intersection(&new_contigs).next() {
            return Err(CoreError::Storage(format!(
                "active {:?} callset {} already exists for subject {} (sample {sample_name}) \
                 modality {:?} on contig {}; use replace, or ingest with --keep-current or \
                 --make-current to store both; nothing was ingested",
                params.partition,
                old_cid.0,
                subject.0,
                params.modality,
                meta.contigs.name_or_fallback(overlap)
            )));
        }
        merge_capsule_data(&mut merged, incoming.data);
        sort_capsule_by_contig(&mut merged);
        let new_cid = CallsetId(next_cid);
        next_cid = next_cid.saturating_add(1);
        merged.callset_id = new_cid;
        merged.subject = *subject;
        let capsule_bytes = WarpCapsuleWriter::write(&merged, cap_cryptor)?;
        let mut sub = CallsetSubmission::new(new_cid, *subject, params.modality, params.partition);
        sub.header_template_sha256 = Some(merged.header_template_sha256);
        sub.capsule_bytes = capsule_bytes;
        sub.records = merged.records;
        sub.ref_blocks = merged.ref_blocks;
        sub.spanning_deletions = merged.spanning_deletions;
        sub.witnesses = merged.witnesses;
        changes.push(engine.plan_replacement(*old_cid, sub, None)?);
        new_cids.push(new_cid);
        touched_subjects.push(*subject);
        per_callset.push(json!({
            "old_callset_id": old_cid.0,
            "callset_id": new_cid.0,
            "subject_id": subject.0,
            "sample_name": sample_name,
        }));
    }
    Ok((changes, new_cids, touched_subjects, per_callset))
}

fn find_active_subject_by_name(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    name: &str,
    modality: ModalitySlot,
    partition: PartitionKind,
) -> Result<Option<GlobalSubjectId>, CoreError> {
    meta.ensure_samples_loaded()?;
    let mut matched = None;
    for (sid_raw, entry) in meta.samples.iter() {
        if entry.name() == name {
            let sid = GlobalSubjectId(sid_raw);
            if active_callset_for(engine, sid, modality, partition).is_some() {
                if matched.is_some() {
                    return Ok(None);
                }
                matched = Some(sid);
            }
        }
    }
    Ok(matched)
}

fn active_callset_for(
    engine: &WarptileEngine,
    subject: GlobalSubjectId,
    modality: ModalitySlot,
    partition: PartitionKind,
) -> Option<CallsetId> {
    engine
        .callsets_for_subject(subject)
        .into_iter()
        .filter(|id| {
            engine.callset(*id).is_some_and(|c| {
                c.status == CallsetStatus::Active
                    && c.modality == modality
                    && c.partition == partition
            })
        })
        .max()
}

fn collect_capsule_contigs(data: &WarpCapsuleData, out: &mut BTreeSet<ContigId>) {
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

fn merge_capsule_data(dst: &mut WarpCapsuleData, src: WarpCapsuleData) {
    dst.records.extend(src.records);
    dst.ref_blocks.extend(src.ref_blocks);
    dst.spanning_deletions.extend(src.spanning_deletions);
    dst.witnesses.extend(src.witnesses);
    dst.keeps_phase_sets |= src.keeps_phase_sets;
}

fn sort_capsule_by_contig(data: &mut WarpCapsuleData) {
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
