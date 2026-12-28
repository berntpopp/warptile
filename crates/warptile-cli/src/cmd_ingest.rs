//! Format-specific ingest handlers (`VCF`/`GVCF`/`BCF`, `rGFA`, `GAF`) for `warptile ingest`.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

use rayon::prelude::*;
use serde_json::json;
use warptile_capsule::CapsuleMode;
use warptile_catalog::{
    BulkIngestReport, BulkWindowIngestSession, Fact, WarptileEngine, WindowFact,
    derive_callset_facts,
};
use warptile_core::{
    CallsetId, CoordSystemDigest, CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot,
    PartitionKind, SexKaryotype, StorageProfile, SubjectStripeId, WindowId,
};
use warptile_io::{
    HeldCapsules, IngestedCallset, ReferenceGenome, SpooledCallsets, StreamedCallsetMeta,
    StreamedCapsule, StreamingBulkConfig, VcfIngestOptions, into_callset_submission,
    spool_vcf_or_bcf_path, stream_vcf_bulk, unusual_source,
};

use crate::args::IngestArgs;

#[path = "cmd_ingest_graph.rs"]
mod graph;
use crate::cmd_write::{
    apply_scope_and_sync, finish_sites_after_commit, has_callset_of, prepare_sites_for_commit,
    refresh_summaries_after_adding, refresh_summaries_for_stripes, stripes_of,
    sync_contig_ploidy_kinds,
};
use crate::dosage_import::{self, FileWithDosages, Source, prepare};
use crate::import_log::ImportedFile;
use crate::ingest_plan::{
    PlannedCallset, SampleMap, check_empty_genotypes, check_new_callsets, register_samples,
    takes_all_at_once, with_callsets,
};
use crate::ingest_versions;
use crate::sample_values::ImportValues;
use crate::store_meta::StoreMeta;
use crate::store_open::coord_system_of;
pub(crate) use graph::{ingest_gaf_file, ingest_rgfa_file, resolve_ingest_format};

/// Callsets up to which default ingest streams one after the other through the WAL.
const FEW_CALLSETS: usize = 16;

fn callset_batch() -> usize {
    rayon::current_num_threads().max(FEW_CALLSETS)
}

#[derive(Clone, Copy)]
pub(crate) struct ResolvedIngestParams {
    pub(crate) callset_id: CallsetId,
    pub(crate) modality: ModalitySlot,
    pub(crate) partition: PartitionKind,
    pub(crate) mode: CapsuleMode,
    pub(crate) karyotype: SexKaryotype,
    pub(crate) storage_profile: StorageProfile,
}

/// Validates and registers the planned callsets, then persists the sidecar files. Everything a
/// reader needs to interpret the callsets (contig ids, headers, names, sites) is therefore on disk
/// before the engine commits the first of them.
/// What is imported.
pub type Input<'a> = (ImportedFile, FileWithDosages<'a>, Option<&'a ImportValues>);

fn check_and_register(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    map: Option<&SampleMap>,
    params: ResolvedIngestParams,
    planned: &[PlannedCallset],
    (input, dosages, values): Input<'_>,
) -> Result<Option<serde_json::Value>, CoreError> {
    check_new_callsets(engine, map, planned, params.modality, params.partition)?;
    if let Some(values) = values {
        values.plan(&meta.samples, planned)?.save(meta)?;
    }
    let source = dosages.map(|(file, options)| Source {
        file,
        options,
        people: planned.iter().map(PlannedCallset::person).collect(),
    });
    let dosages = prepare(meta, planned.iter().map(|p| p.callset), source)?;
    register_samples(engine, meta, map, params.karyotype, planned)?;
    meta.import_log()
        .add(engine, input.finish()?, planned.iter().map(|p| p.callset))?;
    meta.save_without_sites()?;
    Ok(dosages)
}

pub(crate) fn build_vcf_options(
    engine: &WarptileEngine,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    sample_map: Option<&SampleMap>,
    reference: Option<Arc<ReferenceGenome>>,
) -> VcfIngestOptions {
    VcfIngestOptions {
        coord_system: CoordSystemDigest::from_descriptor(coord_system_of(engine)),
        base_callset_id: params.callset_id,
        base_subject_id: GlobalSubjectId(args.subject_id.unwrap_or(1)),
        subject_overrides: sample_map.map(SampleMap::subjects).unwrap_or_default(),
        catalog_epoch: engine.staged_snapshot().epoch,
        modality: params.modality,
        mode: params.mode,
        partition: params.partition,
        min_dp: engine.staged_snapshot().policy.min_dp,
        strip_cohort_info: args.bulk_load || params.storage_profile.is_locus_only(),
        storage_profile: params.storage_profile,
        notes: Arc::default(),
        reference,
    }
}

pub(crate) async fn ingest_vcf_or_bcf_file(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
) -> Result<serde_json::Value, CoreError> {
    let input_path = args.input_path()?;
    dosage_import::check(input_path, args.dosages)?;
    let values = ImportValues::read(&args.values, meta)?;
    let genome = open_genome(args.reference.as_deref())?;
    let input = ImportedFile::new(input_path, args.label.as_deref()).aligned_to(genome.as_deref());
    let sample_map = args.samples.as_deref().map(SampleMap::read).transpose()?;
    let options = build_vcf_options(engine, args, params, sample_map.as_ref(), genome);
    let file = args.dosages.then_some((input_path, &options));
    let how = (
        &options,
        sample_map.as_ref(),
        (input, file, values.as_ref()),
    );
    let mut report = if args.keep_current || args.make_current {
        ingest_versions::ingest(engine, meta, cryptor, args, params, how).await?
    } else if takes_all_at_once(engine, args, params.storage_profile)? {
        ingest_vcf_bulk_streaming(engine, meta, cryptor, args, params, how).await?
    } else {
        ingest_vcf_by_callset(engine, meta, cryptor, args, params, how).await?
    };
    report_notes(input_path, &options, &mut report)?;
    Ok(report)
}

/// Opens the genome given with `--reference`.
pub(crate) fn open_genome(path: Option<&Path>) -> Result<Option<Arc<ReferenceGenome>>, CoreError> {
    let genome = path.map(ReferenceGenome::open).transpose()?;
    Ok(genome.map(Arc::new))
}

/// Emits standard ingest quality/conflict/alignment warnings to stderr.
pub(crate) fn emit_note_warnings(
    profile: StorageProfile,
    (capped, conflicting, unaligned): (u64, u64, u64),
) {
    if capped > 0 {
        let kept = if profile == StorageProfile::ClinicalDual {
            "filters and cohort exports use 255, and only an export of one callset has the value"
        } else {
            "it is stored as 255"
        };
        eprintln!("warning: {capped} calls have GQ above 255: {kept}");
    }
    if conflicting > 0 {
        eprintln!(
            "warning: {conflicting} calls differ from the call of the same sample and allele on an earlier line; their copies were added up"
        );
    }
    if unaligned > 0 {
        eprintln!(
            "warning: {unaligned} records have an indel that could be moved to the left and are stored as written, because they also have an allele such as `*` or `<NON_REF>`, or the repeat has more than 1000 bases"
        );
    }
}

/// Warns if `file` is unusual or had values that were not stored as written, and adds counts.
pub(crate) fn report_notes(
    file: &Path,
    options: &VcfIngestOptions,
    report: &mut serde_json::Value,
) -> Result<(), CoreError> {
    for remark in unusual_source(file)? {
        eprintln!("warning: {}: {remark}", file.display());
    }
    let n = &options.notes;
    let capped = if options.storage_profile.is_gt_only() {
        0
    } else {
        n.capped_gq()
    };
    let (conflicting, unaligned) = (n.conflicting_calls(), n.unaligned_lines());
    emit_note_warnings(options.storage_profile, (capped, conflicting, unaligned));
    if let Some(obj) = report.as_object_mut() {
        obj.insert("capped_gq_calls".to_owned(), capped.into());
        obj.insert("conflicting_duplicate_calls".to_owned(), conflicting.into());
        if options.reference.is_some() {
            obj.insert("left_aligned_records".to_owned(), n.aligned_lines().into());
            obj.insert("records_not_left_aligned".to_owned(), unaligned.into());
        }
    }
    Ok(())
}

/// Default ingest: every sample gets its capsule and its facts one after the other.
async fn ingest_vcf_by_callset(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    (options, sample_map, input): (&VcfIngestOptions, Option<&SampleMap>, Input<'_>),
) -> Result<serde_json::Value, CoreError> {
    let input_path = args.input_path()?;
    let cap_cryptor = cryptor.filter(|_| !params.storage_profile.is_locus_only());
    let mut callsets = spool_vcf_or_bcf_path(
        input_path,
        options,
        args.collapse_hom_ref,
        &mut meta.headers,
        &mut meta.contigs,
    )?
    .without_info_in_rows();
    apply_scope_and_sync(engine, meta, args, params.modality)?;

    let planned: Vec<PlannedCallset> = callsets
        .planned()
        .map(|(s, callset, subject)| PlannedCallset {
            sample: s.to_owned(),
            callset,
            subject,
        })
        .collect();
    let header_digests: Vec<[u8; 32]> = callsets.planned_header_digests().collect();
    let real_samples = planned.iter().filter(|p| !p.sample.is_empty()).count();
    let all_missing = check_empty_genotypes(
        input_path,
        real_samples,
        params.partition,
        &options.notes,
        args.allow_empty_genotypes,
    )?;
    let is_known = has_callset_of(engine, planned.iter().map(|p| p.subject));
    let touched = stripes_of(planned.iter().map(|p| p.subject));
    meta.index_sites(callsets.take_sites());
    let dosages = check_and_register(engine, meta, sample_map, params, &planned, input)?;
    commit_scope_first(engine, args).await?;
    prepare_sites_for_commit(&args.access, engine, meta)?;
    let (committed_seq, per_callset) = if callsets.len() > FEW_CALLSETS {
        ingest_spooled_bulk(
            engine,
            &mut callsets,
            (&planned, &header_digests),
            cap_cryptor,
            params,
        )
        .await?
    } else {
        let (mut per_callset, batch_size) = (Vec::with_capacity(callsets.len()), callset_batch());
        while !callsets.is_empty() {
            let batch = callsets.next_callset_batch(batch_size, cap_cryptor)?;
            per_callset.extend(stream_ingested_callsets(engine, batch, params).await?);
        }
        (engine.flush().await?.seq.0, per_callset)
    };
    finish_sites_after_commit(&args.access, meta)?;
    refresh_summaries_after_adding(engine, meta, is_known, Some(&touched)).await;
    let mut report = json!({
        "status": "ingested",
        "storage_profile": params.storage_profile.as_str(),
        "encrypted": cap_cryptor.is_some(),
        "committed_seq": committed_seq,
        "callsets": per_callset,
    });
    if all_missing && let Some(obj) = report.as_object_mut() {
        obj.insert("all_genotypes_missing".to_owned(), true.into());
    }
    Ok(dosage_import::state(report, dosages))
}

/// Memory for facts of windows whose tiles wait to be written during a bulk import.
const MAX_WAITING_BYTES: usize = 256 * 1024 * 1024;
/// Cap on spooled records materialized in one `ingest_spooled_bulk` wave.
const MAX_WAVE_RECORDS: usize = 4_000_000;

async fn ingest_vcf_bulk_streaming(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    (options, sample_map, input): (&VcfIngestOptions, Option<&SampleMap>, Input<'_>),
) -> Result<serde_json::Value, CoreError> {
    let input_path = args.input_path()?;
    apply_scope_and_sync(engine, meta, args, params.modality)?;

    let t_stream = Instant::now();
    let mut stream_compact_ms = 0.0_f64;
    let mut session: Option<BulkWindowIngestSession> = None;
    let handle = tokio::runtime::Handle::current();

    let list_id = args
        .bulk_load
        .then(|| meta.site_lists().next_id())
        .transpose()?;
    let sample_count =
        usize::try_from(warptile_io::sample_count(input_path)?).unwrap_or(usize::MAX);
    let stream_cfg = StreamingBulkConfig {
        chunk_windows: (64_000_usize / sample_count.max(1)).clamp(1, 256),
        storage_profile: params.storage_profile,
        columnar: sample_count > 1,
        site_list: list_id,
        max_waiting_bytes: MAX_WAITING_BYTES,
        ..StreamingBulkConfig::default()
    };
    let cap_cryptor = cryptor.filter(|_| !params.storage_profile.is_locus_only());
    let (output, mut held) = stream_vcf_bulk(
        input_path,
        options,
        &mut meta.headers,
        &mut meta.contigs,
        cap_cryptor,
        stream_cfg,
        &args.access.local_state_root()?,
        |chunk| {
            let t_chunk = Instant::now();
            let res = tokio::task::block_in_place(|| {
                handle.block_on(push_stream_chunk(
                    &mut session,
                    engine,
                    &meta.samples,
                    sample_map,
                    params,
                    input.2,
                    chunk,
                ))
            });
            stream_compact_ms += t_chunk.elapsed().as_secs_f64() * 1_000.0;
            res
        },
    )?;
    let parse_ms = (t_stream.elapsed().as_secs_f64() * 1_000.0 - stream_compact_ms).max(0.0);
    let all_missing = check_empty_genotypes(
        input_path,
        sample_count,
        params.partition,
        &options.notes,
        args.allow_empty_genotypes,
    )?;

    sync_contig_ploidy_kinds(engine, meta);
    let planned = planned_from_stream(&output.callsets_meta);
    let touched = stripes_of(planned.iter().map(|p| p.subject));
    let mut active_session = if let Some(s) = session {
        s
    } else {
        let (m, p) = (params.modality, params.partition);
        check_new_callsets(engine, sample_map, &planned, m, p)?;
        let metas = output
            .callsets_meta
            .iter()
            .map(StreamedCallsetMeta::as_meta_tuple);
        engine.begin_bulk_window_ingest(metas, SexKaryotype::Unknown)?
    };
    if !params.storage_profile.is_locus_only() {
        upload_bulk_capsules(&mut active_session, engine, &mut held, cap_cryptor).await?;
    }
    let t_meta_idx = Instant::now();
    meta.index_sites(output.unique_sites);
    let meta_index_ms = t_meta_idx.elapsed().as_secs_f64() * 1_000.0;
    let t_meta_save = Instant::now();
    meta.site_lists().save(output.site_list.as_deref())?;
    let dosages = check_and_register(engine, meta, sample_map, params, &planned, input)?;
    prepare_sites_for_commit(&args.access, engine, meta)?;
    let report = commit_bulk_session(active_session, engine, params.storage_profile).await?;
    finish_sites_after_commit(&args.access, meta)?;
    let meta_save_ms = t_meta_save.elapsed().as_secs_f64() * 1_000.0;
    refresh_summaries_for_stripes(engine, meta, Some(&touched)).await;

    let mut out = format_bulk_streaming_response(
        &report,
        output.chunks_emitted,
        params.storage_profile,
        (cap_cryptor.is_some(), dosages),
        (parse_ms, stream_compact_ms, meta_index_ms, meta_save_ms),
    );
    if all_missing && let Some(obj) = out.as_object_mut() {
        obj.insert("all_genotypes_missing".to_owned(), true.into());
    }
    Ok(if args.bulk_load {
        out
    } else {
        with_callsets(out, &planned)
    })
}

async fn push_stream_chunk(
    session: &mut Option<BulkWindowIngestSession>,
    engine: &mut WarptileEngine,
    samples: &crate::sample_table::SampleTable,
    sample_map: Option<&SampleMap>,
    params: ResolvedIngestParams,
    values: Option<&ImportValues>,
    chunk: warptile_io::WindowFactChunk,
) -> Result<(), CoreError> {
    let sess = if let Some(s) = session.as_mut() {
        s
    } else {
        let planned = planned_from_stream(chunk.callsets_meta.iter().flatten());
        check_new_callsets(
            engine,
            sample_map,
            &planned,
            params.modality,
            params.partition,
        )?;
        if let Some(vals) = values {
            vals.plan(samples, &planned)?;
        }
        let metas = chunk
            .callsets_meta
            .iter()
            .flatten()
            .map(StreamedCallsetMeta::as_meta_tuple);
        session.insert(engine.begin_bulk_window_ingest(metas, SexKaryotype::Unknown)?)
    };
    sess.record_counts(chunk.record_count, chunk.ref_block_count);
    let (cols, facts) = (chunk.columns_by_stripe_window, chunk.facts_by_stripe_window);
    sess.compact_and_upload_columns(engine, cols, facts)
        .await
        .map(|_| ())
}

pub(crate) fn planned_from_stream<'a>(
    callsets: impl IntoIterator<Item = &'a StreamedCallsetMeta>,
) -> Vec<PlannedCallset> {
    callsets
        .into_iter()
        .map(|m| PlannedCallset {
            sample: m.sample_name.clone(),
            callset: m.callset_id,
            subject: m.subject,
        })
        .collect()
}

/// Commits a scope or `QC` change before the callsets it applies to.
pub(crate) async fn commit_scope_first(
    engine: &mut WarptileEngine,
    args: &IngestArgs,
) -> Result<(), CoreError> {
    if args.assay_scope.is_some()
        || !args.site_qc_fail.is_empty()
        || !args.resolution_pass.is_empty()
    {
        engine.flush().await?;
    }
    Ok(())
}

pub(crate) async fn commit_bulk_session(
    session: BulkWindowIngestSession,
    engine: &mut WarptileEngine,
    profile: StorageProfile,
) -> Result<BulkIngestReport, CoreError> {
    if profile.is_locus_only() {
        session.finish_locus_only(engine).await
    } else {
        let none = std::iter::empty::<(CallsetId, GlobalSubjectId, Vec<u8>)>();
        session.finish_with_capsules(engine, none).await
    }
}

pub(crate) async fn upload_bulk_capsules(
    session: &mut BulkWindowIngestSession,
    engine: &mut WarptileEngine,
    held: &mut HeldCapsules,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<(), CoreError> {
    loop {
        let capsules = held.next_capsules(cryptor)?;
        if capsules.is_empty() {
            return Ok(());
        }
        let items = capsules
            .into_iter()
            .map(StreamedCapsule::into_payload_tuple);
        session.seal_and_upload_capsule_chunk(engine, items).await?;
    }
}

fn format_bulk_streaming_response(
    report: &BulkIngestReport,
    streaming_chunks: usize,
    storage_profile: StorageProfile,
    (encrypted, dosages): (bool, Option<serde_json::Value>),
    (parse_ms, stream_compact_ms, meta_index_ms, meta_save_ms): (f64, f64, f64, f64),
) -> serde_json::Value {
    let out = json!({
        "status": "ingested",
        "bulk_load": true,
        "storage_profile": storage_profile.as_str(),
        "streaming_chunks": streaming_chunks,
        "encrypted": encrypted,
        "committed_seq": report.committed_seq,
        "callset_count": report.callset_count,
        "total_records": report.total_records,
        "total_ref_blocks": report.total_ref_blocks,
        "total_added_events": report.total_added_events,
        "compacted_stripes": report.compacted_stripes,
        "parse_and_compress_ms": parse_ms,
        "stream_compact_ms": stream_compact_ms,
        "meta_index_ms": meta_index_ms,
        "seal_and_pack_ms": report.seal_and_pack_ms,
        "fact_and_compact_ms": report.fact_and_compact_ms,
        "upload_and_commit_ms": report.upload_and_commit_ms,
        "meta_save_ms": meta_save_ms,
        "catalog_ingest_ms": meta_index_ms + report.seal_and_pack_ms,
        "compact_and_flush_ms": stream_compact_ms + report.upload_and_commit_ms + meta_save_ms,
    });
    dosage_import::state(out, dosages)
}

fn callset_receipt(item: &IngestedCallset, added_events: u64) -> serde_json::Value {
    json!({
        "callset_id": item.data.callset_id.0,
        "subject_id": item.data.subject.0,
        "sample_name": item.sample_name,
        "records": item.data.records.len(),
        "ref_blocks": item.data.ref_blocks.len(),
        "spanning_deletions": item.data.spanning_deletions.len(),
        "witnesses": item.data.witnesses.len(),
        "added_events": added_events,
    })
}

async fn ingest_spooled_bulk(
    engine: &mut WarptileEngine,
    callsets: &mut SpooledCallsets,
    (planned, header_digests): (&[PlannedCallset], &[[u8; 32]]),
    cap_cryptor: Option<&dyn EnvelopeCryptor>,
    params: ResolvedIngestParams,
) -> Result<(u64, Vec<serde_json::Value>), CoreError> {
    let (m, part) = (params.modality, params.partition);
    let metas = planned
        .iter()
        .zip(header_digests)
        .map(|(p, d)| (p.callset, p.subject, m, part, Some(*d)));
    let mut session = engine.begin_bulk_window_ingest(metas, SexKaryotype::Unknown)?;
    let batch_size = (MAX_WAVE_RECORDS / callsets.avg_records_per_callset().max(1))
        .clamp(1, callset_batch().min(64));
    let (skip_caps, min_dp) = (
        params.storage_profile.is_locus_only(),
        engine.staged_snapshot().policy.min_dp,
    );
    let mut per_callset = Vec::with_capacity(callsets.len());
    let mut window_facts: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>> = BTreeMap::new();
    let mut waiting_bytes = 0_usize;

    while !callsets.is_empty() {
        let batch = callsets.next_callset_batch(batch_size, cap_cryptor)?;
        if batch.is_empty() {
            break;
        }
        let prepared: Vec<(_, _, BTreeSet<WindowFact>, _, _)> = batch
            .into_par_iter()
            .map(|item| {
                let counts = (item.data.records.len(), item.data.ref_blocks.len());
                let (cid, sid) = (item.data.callset_id, item.data.subject);
                let stripe = sid.stripe_id()?;
                let mut receipt = callset_receipt(&item, 0);
                let sub = into_callset_submission(item);
                let facts = derive_callset_facts(&sub, min_dp)?;
                if let Some(obj) = receipt.as_object_mut() {
                    obj.insert("added_events".to_owned(), facts.len().into());
                }
                Ok((
                    stripe,
                    (!skip_caps).then_some((cid, sid, sub.capsule_bytes)),
                    facts,
                    counts,
                    receipt,
                ))
            })
            .collect::<Result<_, CoreError>>()?;

        let mut capsules = Vec::with_capacity(if skip_caps { 0 } else { prepared.len() });
        for (stripe, capsule, facts, counts, receipt) in prepared {
            session.record_counts(counts.0, counts.1);
            capsules.extend(capsule);
            per_callset.push(receipt);
            waiting_bytes =
                waiting_bytes.saturating_add(facts.len().saturating_mul(size_of::<Fact>()));
            for (window, fact) in facts {
                window_facts.entry((stripe, window)).or_default().push(fact);
            }
        }
        if !capsules.is_empty() {
            session
                .seal_and_upload_capsule_chunk(engine, capsules)
                .await?;
        }
        if waiting_bytes >= MAX_WAITING_BYTES {
            // shortcut: wave flushes re-merge staged windows; route dual-axis bulk to stream_vcf_bulk for >10k-sample multi-window cohorts
            waiting_bytes = 0;
            let chunk = std::mem::take(&mut window_facts);
            session
                .compact_and_upload_window_chunk(engine, chunk)
                .await?;
        }
    }
    if !window_facts.is_empty() {
        session
            .compact_and_upload_window_chunk(engine, window_facts)
            .await?;
    }
    let report = commit_bulk_session(session, engine, params.storage_profile).await?;
    Ok((report.committed_seq, per_callset))
}

async fn stream_ingested_callsets(
    engine: &mut WarptileEngine,
    ingested: Vec<IngestedCallset>,
    params: ResolvedIngestParams,
) -> Result<Vec<serde_json::Value>, CoreError> {
    let (mut per_callset, skip_caps) = (
        Vec::with_capacity(ingested.len()),
        params.storage_profile.is_locus_only(),
    );
    for item in ingested {
        let mut entry = callset_receipt(&item, 0);
        let mut sub = into_callset_submission(item);
        if skip_caps {
            sub.capsule_bytes.clear();
        }
        let added = engine.ingest_callset(sub).await?.added_events;
        if let Some(obj) = entry.as_object_mut() {
            obj.insert("added_events".to_owned(), added.into());
        }
        per_callset.push(entry);
    }
    Ok(per_callset)
}
