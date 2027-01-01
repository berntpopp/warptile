//! Sequential per-chromosome append for existing active callsets (#40).

use std::collections::BTreeSet;

use serde_json::{Value, json};
use warptile_capsule::{WarpCapsuleReader, WarpCapsuleWriter};
use warptile_catalog::{CallsetStatus, CallsetSubmission, WarptileEngine};
use warptile_core::{
    CallsetDomain, CallsetId, CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot,
    PartitionKind,
};
use warptile_io::{CohortVariantSite, SpooledCallsets, VcfIngestOptions};

use super::{
    collect_capsule_contigs, merge_capsule_data, merge_header_templates, sort_capsule_by_contig,
};
use crate::args::IngestArgs;
use crate::cmd_ingest::{ResolvedIngestParams, commit_scope_first};
use crate::cmd_write::{
    apply_scope_and_sync, finish_sites_after_commit, next_callset_id, prepare_sites_for_commit,
    refresh_summaries_for_stripes, stripes_of, sync_contig_ploidy_kinds,
};
use crate::dosage_import;
use crate::dosage_layer::{Dosages, Person};
use crate::import_log::ImportedFile;
use crate::ingest_plan::{PlannedCallset, SampleMap, register_samples};
use crate::selection::persist_sv_metrics;
use crate::store_meta::StoreMeta;
use crate::versions::with_beside;

/// Attempts sequential per-chromosome append when an incoming single file targets subjects that
/// already have active callsets for `(modality, partition)` on strictly disjoint chromosomes (#40).
///
/// Returns `Ok(Err(input))` when the subjects do not all match existing active callsets so normal
/// ingest proceeds. Verifies stored sample identity, absence of stored `WDOS` dosages (which are
/// keyed by `CallsetId` and would otherwise be orphaned), `--samples` matches/karyotypes, and
/// strictly disjoint contigs before replacing each callset via `change_callsets`.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(crate) async fn try_append_disjoint_chromosomes(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    options: &VcfIngestOptions,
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
    meta.ensure_samples_loaded()?;
    let mut existing_slots: Vec<(String, GlobalSubjectId, CallsetId)> =
        Vec::with_capacity(planned_raw.len());
    for (name, _, planned_sub) in &planned_raw {
        let subject = if sample_map.is_some() || args.subject_id.is_some() {
            *planned_sub
        } else if let Some(found) = find_active_subject_by_name(
            engine,
            meta,
            name,
            params.modality,
            params.partition,
            params.domain,
        ) {
            found
        } else {
            return Ok(Err(input));
        };
        let Some(active_cid) = active_callset_for(
            engine,
            subject,
            params.modality,
            params.partition,
            params.domain,
        ) else {
            return Ok(Err(input));
        };
        // Never silently merge two different people into one subject ID.
        if let Some(stored) = meta.samples.get(subject.0)
            && stored.name() != name
        {
            return Err(CoreError::Storage(format!(
                "subject {} is registered as sample {:?}, cannot append chromosome file for {:?}",
                subject.0,
                stored.name(),
                name
            )));
        }
        existing_slots.push((name.clone(), subject, active_cid));
    }

    // Never orphan stored imputed dosages (`WDOS` is keyed by active `CallsetId`).
    let dosage_people = Dosages::open(&meta.dosages_dir())?.people();
    if !dosage_people.is_empty() {
        for (name, subject, old_cid) in &existing_slots {
            if dosage_people.contains(&Person {
                subject: *subject,
                callset: *old_cid,
            }) {
                return Err(CoreError::Storage(format!(
                    "active callset {} for subject {} (sample {name}) has stored imputed dosages; \
                     sequential per-chromosome append would orphan those dosages (and multi-file \
                     ingest does not support dosages) — combine chromosomes into one file (e.g. \
                     `bcftools concat`) and ingest with `--dosages` into a fresh store",
                    old_cid.0, subject.0
                )));
            }
        }
    }

    let (changes, new_planned, touched_subjects, per_callset) = build_appended_changes(
        engine,
        meta,
        cryptor,
        args,
        params,
        options.effective_min_witness_ad(),
        &existing_slots,
        callsets,
    )
    .await?;

    if let Some(map) = sample_map {
        map.check_matches(&new_planned)?;
    }
    let new_cids: Vec<CallsetId> = new_planned.iter().map(|p| p.callset).collect();
    dosage_import::prepare(meta, new_cids.iter().copied(), None)?;
    apply_scope_and_sync(engine, meta, args, params.modality)?;
    register_samples(engine, meta, sample_map, params.karyotype, &new_planned)?;
    meta.index_sites(incoming_sites.to_vec());
    meta.import_log()
        .add(engine, input.finish()?, new_cids.iter().copied())?;
    meta.save_without_sites()?;
    commit_scope_first(engine, args).await?;
    // The callsets are numbered as the input was.
    let extended: Vec<_> = existing_slots
        .iter()
        .map(|slot| slot.2)
        .zip(new_cids)
        .collect();
    persist_sv_metrics(engine, meta, options.notes.take_sv_metrics(), &extended)?;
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

type AppendedChanges = (
    Vec<warptile_catalog::PlannedChange>,
    Vec<PlannedCallset>,
    Vec<GlobalSubjectId>,
    Vec<Value>,
);

#[allow(clippy::too_many_arguments)]
async fn build_appended_changes(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    cap_cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    min_witness_ad: u16,
    existing_slots: &[(String, GlobalSubjectId, CallsetId)],
    callsets: &mut SpooledCallsets,
) -> Result<AppendedChanges, CoreError> {
    let mut next_cid = args.callset_id.unwrap_or_else(|| next_callset_id(engine));
    let mut changes = Vec::with_capacity(existing_slots.len());
    let mut new_planned = Vec::with_capacity(existing_slots.len());
    let mut per_callset = Vec::with_capacity(existing_slots.len());
    let mut touched_subjects = Vec::with_capacity(existing_slots.len());

    // Stream incoming spooled callsets one sample at a time so old+new decoded capsules are never
    // held simultaneously for the whole cohort; all validation runs before `change_callsets`.
    for (sample_name, subject, old_cid) in existing_slots {
        let Some(incoming) = callsets.next_callset(None)? else {
            return Err(CoreError::Codec(format!(
                "spooled callset stream ended early before sample {sample_name}"
            )));
        };
        let old_bytes = engine.read_callset_capsule(*old_cid).await?;
        let mut merged = WarpCapsuleReader::open(&old_bytes, cap_cryptor)?.read_all()?;
        if merged.site_calls.is_some() || merged.ref_blocks.iter().any(|b| b.attrs.sites_only) {
            return Err(CoreError::Codec(format!(
                "cannot sequentially append chromosomes to bulk-loaded site-list callset {}; \
                 pass all chromosome files together via `--input` or `--input-list`",
                old_cid.0
            )));
        }
        let incoming_data = if incoming.capsule_bytes.is_empty() {
            incoming.data
        } else {
            WarpCapsuleReader::open(&incoming.capsule_bytes, None)?.read_all()?
        };
        let mut old_contigs = BTreeSet::new();
        let mut new_contigs = BTreeSet::new();
        collect_capsule_contigs(&merged, &mut old_contigs);
        collect_capsule_contigs(&incoming_data, &mut new_contigs);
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
        if let Some(sha) = merge_header_templates(
            &mut meta.headers,
            &[
                merged.header_template_sha256,
                incoming_data.header_template_sha256,
            ],
        )? {
            merged.header_template_sha256 = sha;
        }
        merge_capsule_data(&mut merged, incoming_data);
        sort_capsule_by_contig(&mut merged);
        let new_cid = CallsetId(next_cid);
        next_cid = next_cid.saturating_add(1);
        merged.callset_id = new_cid;
        merged.subject = *subject;
        let capsule_bytes = WarpCapsuleWriter::write(&merged, cap_cryptor)?;
        let mut sub = CallsetSubmission::new(new_cid, *subject, params.modality, params.partition);
        sub.domain = params.domain;
        sub.header_template_sha256 = Some(merged.header_template_sha256);
        sub.min_witness_ad = min_witness_ad;
        sub.capsule_bytes = capsule_bytes;
        sub.records = merged.records;
        sub.ref_blocks = merged.ref_blocks;
        sub.spanning_deletions = merged.spanning_deletions;
        sub.witnesses = merged.witnesses;
        let change = engine.plan_replacement(*old_cid, sub, None)?;
        changes.push(with_beside(engine, meta, change).await?);
        new_planned.push(PlannedCallset {
            sample: sample_name.clone(),
            callset: new_cid,
            subject: *subject,
        });
        touched_subjects.push(*subject);
        per_callset.push(json!({
            "old_callset_id": old_cid.0,
            "callset_id": new_cid.0,
            "subject_id": subject.0,
            "sample_name": sample_name,
        }));
    }
    Ok((changes, new_planned, touched_subjects, per_callset))
}

fn find_active_subject_by_name(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    name: &str,
    modality: ModalitySlot,
    partition: PartitionKind,
    domain: CallsetDomain,
) -> Option<GlobalSubjectId> {
    let mut matched = None;
    for (sid_raw, entry) in meta.samples.iter() {
        if entry.name() == name {
            let sid = GlobalSubjectId(sid_raw);
            if active_callset_for(engine, sid, modality, partition, domain).is_some() {
                if matched.is_some() {
                    return None;
                }
                matched = Some(sid);
            }
        }
    }
    matched
}

fn active_callset_for(
    engine: &WarptileEngine,
    subject: GlobalSubjectId,
    modality: ModalitySlot,
    partition: PartitionKind,
    domain: CallsetDomain,
) -> Option<CallsetId> {
    engine
        .callsets_for_subject(subject)
        .into_iter()
        .filter(|id| {
            engine.callset(*id).is_some_and(|c| {
                c.status == CallsetStatus::Active
                    && c.modality == modality
                    && c.partition == partition
                    && c.domain == domain
            })
        })
        .max()
}
