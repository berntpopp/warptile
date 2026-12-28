//! Format-specific ingest handlers (`VCF`/`GVCF`/`BCF`, `rGFA`, `GAF`) for `warptile ingest`.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::BufReader;
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

use serde_json::json;
use warptile_capsule::{CapsuleMode, WarpCapsuleData, WarpCapsuleWriter};
use warptile_catalog::{
    BulkIngestReport, BulkWindowIngestSession, CallsetSubmission, WarptileEngine,
};
use warptile_core::{
    CallsetId, CoordSystemDigest, CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot,
    PartitionKind, SexKaryotype, StorageProfile,
};
use warptile_io::{
    HeldCapsules, IngestedCallset, ReferenceGenome, RgfaGraph, StreamedCallsetMeta,
    StreamedCapsule, StreamingBulkConfig, VcfIngestOptions, ingest_gaf_reader,
    into_callset_submission, sample_count, spool_vcf_or_bcf_path, stream_vcf_bulk, unusual_source,
};

use crate::args::{IngestArgs, IngestFormatArg};
use crate::bed_qc::apply_modality_scope_and_qc;
use crate::cmd_write::{
    has_callset_of, refresh_summaries, refresh_summaries_after_adding, sync_contig_ploidy_kinds,
};
use crate::dosage_import::{self, FileWithDosages, Source, prepare};
use crate::import_log::ImportedFile;
use crate::ingest_plan::{
    PlannedCallset, SampleMap, check_new_callsets, register_samples, with_callsets,
};
use crate::ingest_versions;
use crate::sample_values::ImportValues;
use crate::store_meta::StoreMeta;
use crate::store_open::coord_system_of;

/// People of a file up to which a store without capsules takes them one after the other.
const FEW_PEOPLE: u64 = 16;
/// Callsets held uncompressed at a time during default ingest.
const CALLSET_BATCH: usize = 16;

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
    meta.save()?;
    Ok(dosages)
}

/// Whether the people of the file are imported together, as with `--bulk-load`. Stores without
/// capsules give the same answers either way, so that the faster way is taken: one after the other
/// for a few people, whose tiles are written later.
fn takes_all_at_once(
    engine: &WarptileEngine,
    args: &IngestArgs,
    profile: StorageProfile,
) -> Result<bool, CoreError> {
    if args.bulk_load || !profile.is_locus_only() {
        return Ok(args.bulk_load);
    }
    let people = sample_count(&args.input)?;
    let stored = engine.partitions().callsets.len();
    Ok(people > FEW_PEOPLE && people.saturating_mul(100) >= stored)
}

pub(crate) async fn ingest_vcf_or_bcf_file(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
) -> Result<serde_json::Value, CoreError> {
    dosage_import::check(&args.input, args.dosages)?;
    let values = ImportValues::read(&args.values, meta)?;
    let input = ImportedFile::new(&args.input, args.label.as_deref());
    let genome = open_genome(args.reference.as_deref())?;
    let input = input.aligned_to(genome.as_deref());
    let sample_map = args.samples.as_deref().map(SampleMap::read).transpose()?;
    let options = VcfIngestOptions {
        coord_system: CoordSystemDigest::from_descriptor(coord_system_of(engine)),
        base_callset_id: params.callset_id,
        base_subject_id: GlobalSubjectId(args.subject_id.unwrap_or(1)),
        subject_overrides: sample_map
            .as_ref()
            .map(SampleMap::subjects)
            .unwrap_or_default(),
        catalog_epoch: engine.staged_snapshot().epoch,
        modality: params.modality,
        mode: params.mode,
        partition: params.partition,
        min_dp: engine.staged_snapshot().policy.min_dp,
        // Stores without capsules have no place for it.
        strip_cohort_info: args.bulk_load || params.storage_profile.is_locus_only(),
        storage_profile: params.storage_profile,
        notes: Arc::default(),
        reference: genome,
    };
    let file = args.dosages.then_some((args.input.as_path(), &options));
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
    report_notes(&args.input, &options, &mut report)?;
    Ok(report)
}

/// Opens the genome given with `--reference`.
pub(crate) fn open_genome(path: Option<&Path>) -> Result<Option<Arc<ReferenceGenome>>, CoreError> {
    let genome = path.map(ReferenceGenome::open).transpose()?;
    Ok(genome.map(Arc::new))
}

/// Warns if `file` is unusual or had values that were not stored as written, and adds the number of
/// these to `report`.
pub(crate) fn report_notes(
    file: &Path,
    options: &VcfIngestOptions,
    report: &mut serde_json::Value,
) -> Result<(), CoreError> {
    for remark in unusual_source(file)? {
        eprintln!("warning: {}: {remark}", file.display());
    }
    // Without quality fields there is nothing to cap.
    let capped = if options.storage_profile.is_gt_only() {
        0
    } else {
        options.notes.capped_gq()
    };
    let conflicting = options.notes.conflicting_calls();
    if capped > 0 {
        eprintln!("warning: {capped} calls have GQ above 255, which is stored as 255");
    }
    if conflicting > 0 {
        eprintln!(
            "warning: {conflicting} calls differ from the call of the same sample and allele on \
             an earlier line; their copies were added up"
        );
    }
    let unaligned = options.notes.unaligned_lines();
    if unaligned > 0 {
        eprintln!(
            "warning: {unaligned} records have an indel that could be moved to the left and are \
             stored as written, because they also have an allele such as `*` or `<NON_REF>`, or the \
             repeat has more than 1000 bases"
        );
    }
    if let Some(report) = report.as_object_mut() {
        report.insert("capped_gq_calls".to_owned(), capped.into());
        report.insert("conflicting_duplicate_calls".to_owned(), conflicting.into());
        if options.reference.is_some() {
            let aligned = options.notes.aligned_lines();
            report.insert("left_aligned_records".to_owned(), aligned.into());
            report.insert("records_not_left_aligned".to_owned(), unaligned.into());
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
    let cap_cryptor = if params.storage_profile.is_locus_only() {
        None
    } else {
        cryptor
    };
    let mut callsets = spool_vcf_or_bcf_path(
        &args.input,
        options,
        args.collapse_hom_ref,
        &mut meta.headers,
        &mut meta.contigs,
    )?
    .without_info_in_rows();
    apply_modality_scope_and_qc(
        engine,
        &mut meta.contigs,
        params.modality,
        args.assay_scope.as_deref(),
        &args.site_qc_fail,
        &args.resolution_pass,
    )?;
    sync_contig_ploidy_kinds(engine, meta);

    let planned: Vec<PlannedCallset> = callsets
        .planned()
        .map(|(sample, callset, subject)| PlannedCallset {
            sample: sample.to_owned(),
            callset,
            subject,
        })
        .collect();
    let is_known = has_callset_of(engine, planned.iter().map(|p| p.subject));
    meta.index_sites(callsets.take_sites());
    let dosages = check_and_register(engine, meta, sample_map, params, &planned, input)?;
    commit_scope_first(engine, args).await?;
    let mut per_callset = Vec::with_capacity(callsets.len());
    while !callsets.is_empty() {
        let mut batch = Vec::new();
        while batch.len() < CALLSET_BATCH
            && let Some(callset) = callsets.next_callset(cap_cryptor)?
        {
            batch.push(callset);
        }
        per_callset.extend(stream_ingested_callsets(engine, batch, params).await?);
    }
    let snapshot = engine.flush().await?;
    refresh_summaries_after_adding(engine, meta, is_known).await;
    let report = json!({
        "status": "ingested",
        "storage_profile": params.storage_profile.as_str(),
        "encrypted": cap_cryptor.is_some(),
        "committed_seq": snapshot.seq.0,
        "callsets": per_callset,
    });
    Ok(dosage_import::state(report, dosages))
}

/// Memory for facts of windows whose tiles wait to be written during a bulk import.
const MAX_WAITING_BYTES: usize = 256 * 1024 * 1024;

async fn ingest_vcf_bulk_streaming(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    (options, sample_map, input): (&VcfIngestOptions, Option<&SampleMap>, Input<'_>),
) -> Result<serde_json::Value, CoreError> {
    apply_modality_scope_and_qc(
        engine,
        &mut meta.contigs,
        params.modality,
        args.assay_scope.as_deref(),
        &args.site_qc_fail,
        &args.resolution_pass,
    )?;
    sync_contig_ploidy_kinds(engine, meta);

    let t_stream = Instant::now();
    let mut stream_compact_ms = 0.0_f64;
    let mut session: Option<BulkWindowIngestSession> = None;
    let handle = tokio::runtime::Handle::current();

    let list_id = args.bulk_load.then(|| meta.site_lists().next_id());
    let list_id = list_id.transpose()?;
    let stream_cfg = StreamingBulkConfig {
        storage_profile: params.storage_profile,
        columnar: true,
        // Filters would know more about the reads than after an import without it.
        site_list: list_id,
        max_waiting_bytes: MAX_WAITING_BYTES,
        ..StreamingBulkConfig::default()
    };
    let cap_cryptor = cryptor.filter(|_| !params.storage_profile.is_locus_only());
    let (output, held) = stream_vcf_bulk(
        &args.input,
        options,
        &mut meta.headers,
        &mut meta.contigs,
        cap_cryptor,
        stream_cfg,
        &args.access.local_state_root()?,
        |chunk| {
            let t_chunk = Instant::now();
            tokio::task::block_in_place(|| {
                handle.block_on(async {
                    let sess = if let Some(s) = session.as_mut() {
                        s
                    } else {
                        let planned = planned_from_stream(chunk.callsets_meta.iter().flatten());
                        let (modality, partition) = (params.modality, params.partition);
                        check_new_callsets(engine, sample_map, &planned, modality, partition)?;
                        if let Some(values) = input.2 {
                            values.plan(&meta.samples, &planned)?;
                        }
                        let metas = chunk.callsets_meta.iter().flatten();
                        session.insert(begin_session(engine, metas)?)
                    };
                    sess.record_counts(chunk.record_count, chunk.ref_block_count);
                    let columns = chunk.columns_by_stripe_window;
                    let facts = chunk.facts_by_stripe_window;
                    sess.compact_and_upload_columns(engine, columns, facts)
                        .await?;
                    Ok::<(), CoreError>(())
                })
            })?;
            stream_compact_ms += t_chunk.elapsed().as_secs_f64() * 1_000.0;
            Ok(())
        },
    )?;
    let parse_ms = (t_stream.elapsed().as_secs_f64() * 1_000.0 - stream_compact_ms).max(0.0);

    sync_contig_ploidy_kinds(engine, meta);
    let t_meta_idx = Instant::now();
    let planned = planned_from_stream(&output.callsets_meta);
    meta.index_sites(output.unique_sites);
    let meta_index_ms = t_meta_idx.elapsed().as_secs_f64() * 1_000.0;
    let t_meta_save = Instant::now();
    meta.site_lists().save(output.site_list.as_deref())?;
    let dosages = check_and_register(engine, meta, sample_map, params, &planned, input)?;
    let meta_save_ms = t_meta_save.elapsed().as_secs_f64() * 1_000.0;

    let active_session = if let Some(s) = session {
        s
    } else {
        begin_session(engine, output.callsets_meta.iter())?
    };
    let report = finish_bulk_session(
        active_session,
        engine,
        params.storage_profile,
        (held, cap_cryptor),
    )
    .await?;
    refresh_summaries(engine, meta).await;

    let out = format_bulk_streaming_response(
        &report,
        output.chunks_emitted,
        params.storage_profile,
        (cap_cryptor.is_some(), dosages),
        (parse_ms, stream_compact_ms, meta_index_ms, meta_save_ms),
    );
    Ok(if args.bulk_load {
        out
    } else {
        with_callsets(out, &planned)
    })
}

fn begin_session<'a>(
    engine: &WarptileEngine,
    callsets: impl Iterator<Item = &'a StreamedCallsetMeta>,
) -> Result<BulkWindowIngestSession, CoreError> {
    let callsets = callsets.map(StreamedCallsetMeta::as_meta_tuple);
    engine.begin_bulk_window_ingest(callsets, SexKaryotype::Unknown)
}

fn planned_from_stream<'a>(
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

/// Commits a scope or `QC` change before the callsets it applies to: callsets reach the write-ahead
/// log one by one, and a crash must not leave them readable without their scope.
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

async fn finish_bulk_session(
    mut session: BulkWindowIngestSession,
    engine: &mut WarptileEngine,
    storage_profile: StorageProfile,
    (mut held, cryptor): (HeldCapsules, Option<&dyn EnvelopeCryptor>),
) -> Result<BulkIngestReport, CoreError> {
    if storage_profile.is_locus_only() {
        session.finish_locus_only(engine).await
    } else {
        loop {
            let capsules = held.next_capsules(cryptor)?;
            if capsules.is_empty() {
                break;
            }
            let capsules = capsules
                .into_iter()
                .map(StreamedCapsule::into_payload_tuple);
            session
                .seal_and_upload_capsule_chunk(engine, capsules)
                .await?;
        }
        let none: [(CallsetId, GlobalSubjectId, Vec<u8>); 0] = [];
        session.finish_with_capsules(engine, none).await
    }
}

fn format_bulk_streaming_response(
    report: &BulkIngestReport,
    streaming_chunks: usize,
    storage_profile: StorageProfile,
    (encrypted, dosages): (bool, Option<serde_json::Value>),
    timings_ms: (f64, f64, f64, f64),
) -> serde_json::Value {
    let (parse_ms, stream_compact_ms, meta_index_ms, meta_save_ms) = timings_ms;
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

async fn stream_ingested_callsets(
    engine: &mut WarptileEngine,
    ingested: Vec<IngestedCallset>,
    params: ResolvedIngestParams,
) -> Result<Vec<serde_json::Value>, CoreError> {
    let mut per_callset = Vec::with_capacity(ingested.len());
    let skip_capsules = params.storage_profile.is_locus_only();
    for item in ingested {
        let variant_ct = item.data.records.len();
        let block_ct = item.data.ref_blocks.len();
        let star_ct = item.data.spanning_deletions.len();
        let wit_ct = item.data.witnesses.len();
        let cid = item.data.callset_id.0;
        let sid = item.data.subject.0;
        let sname = item.sample_name.clone();

        let mut sub = into_callset_submission(item);
        if skip_capsules {
            sub.capsule_bytes.clear();
        }
        let receipt = engine.ingest_callset(sub).await?;
        per_callset.push(json!({
            "callset_id": cid,
            "subject_id": sid,
            "sample_name": sname,
            "records": variant_ct,
            "ref_blocks": block_ct,
            "spanning_deletions": star_ct,
            "witnesses": wit_ct,
            "added_events": receipt.added_events,
        }));
    }
    Ok(per_callset)
}

pub(crate) async fn ingest_rgfa_file(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
) -> Result<serde_json::Value, CoreError> {
    let input = ImportedFile::new(&args.input, args.label.as_deref());
    let values = ImportValues::read(&args.values, meta)?;
    let graph = RgfaGraph::from_path(&args.input, coord_system_of(engine))?;
    let snarls = graph.detect_snarls();
    let records = graph.walks_to_records();
    let subject = GlobalSubjectId(args.subject_id.unwrap_or(1));
    let mut data = WarpCapsuleData::new(params.callset_id, subject, params.modality, params.mode);
    data.partition = params.partition;
    data.records = records;
    let capsule_bytes = if params.storage_profile.is_locus_only() {
        Vec::new()
    } else {
        WarpCapsuleWriter::write(&data, cryptor)?
    };
    apply_modality_scope_and_qc(
        engine,
        &mut meta.contigs,
        params.modality,
        args.assay_scope.as_deref(),
        &args.site_qc_fail,
        &args.resolution_pass,
    )?;
    sync_contig_ploidy_kinds(engine, meta);
    let mut sub = CallsetSubmission::new(
        params.callset_id,
        subject,
        params.modality,
        params.partition,
    );
    sub.capsule_bytes = capsule_bytes;
    sub.records.clone_from(&data.records);
    meta.index_capsule(&data);
    let planned = PlannedCallset {
        sample: format!("rgfa_{}", subject.0),
        callset: params.callset_id,
        subject,
    };
    let input = (input, None, values.as_ref());
    check_and_register(engine, meta, None, params, &[planned], input)?;
    commit_scope_first(engine, args).await?;
    let receipt = engine.ingest_callset(sub).await?;
    let snapshot = engine.flush().await?;
    Ok(json!({
        "status": "ingested",
        "format": "rgfa",
        "storage_profile": params.storage_profile.as_str(),
        "encrypted": !params.storage_profile.is_locus_only() && cryptor.is_some(),
        "callset_id": params.callset_id.0,
        "nodes": graph.node_count(),
        "snarls": snarls.len(),
        "records": data.records.len(),
        "added_events": receipt.added_events,
        "committed_seq": snapshot.seq.0,
    }))
}

pub(crate) async fn ingest_gaf_file(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
) -> Result<serde_json::Value, CoreError> {
    let input = ImportedFile::new(&args.input, args.label.as_deref());
    let values = ImportValues::read(&args.values, meta)?;
    let graph = if let Some(rgfa_path) = &args.rgfa {
        RgfaGraph::from_path(rgfa_path, coord_system_of(engine))?
    } else {
        RgfaGraph::parse_str("", coord_system_of(engine))?
    };
    let gaf_file = File::open(&args.input)
        .map_err(|e| CoreError::Storage(format!("open GAF {}: {e}", args.input.display())))?;
    let records = ingest_gaf_reader(&graph, BufReader::new(gaf_file), &BTreeMap::new())?;
    let subject = GlobalSubjectId(args.subject_id.unwrap_or(1));
    let mut data = WarpCapsuleData::new(params.callset_id, subject, params.modality, params.mode);
    data.partition = params.partition;
    data.records = records;
    let capsule_bytes = if params.storage_profile.is_locus_only() {
        Vec::new()
    } else {
        WarpCapsuleWriter::write(&data, cryptor)?
    };
    apply_modality_scope_and_qc(
        engine,
        &mut meta.contigs,
        params.modality,
        args.assay_scope.as_deref(),
        &args.site_qc_fail,
        &args.resolution_pass,
    )?;
    sync_contig_ploidy_kinds(engine, meta);
    let mut sub = CallsetSubmission::new(
        params.callset_id,
        subject,
        params.modality,
        params.partition,
    );
    sub.capsule_bytes = capsule_bytes;
    sub.records.clone_from(&data.records);
    meta.index_capsule(&data);
    let planned = PlannedCallset {
        sample: format!("gaf_{}", subject.0),
        callset: params.callset_id,
        subject,
    };
    let input = (input, None, values.as_ref());
    check_and_register(engine, meta, None, params, &[planned], input)?;
    commit_scope_first(engine, args).await?;
    let receipt = engine.ingest_callset(sub).await?;
    let snapshot = engine.flush().await?;
    Ok(json!({
        "status": "ingested",
        "format": "gaf",
        "storage_profile": params.storage_profile.as_str(),
        "encrypted": !params.storage_profile.is_locus_only() && cryptor.is_some(),
        "callset_id": params.callset_id.0,
        "nodes_unchanged": graph.node_count(),
        "records": data.records.len(),
        "added_events": receipt.added_events,
        "committed_seq": snapshot.seq.0,
    }))
}

pub(crate) fn resolve_ingest_format(
    explicit: IngestFormatArg,
    path: &std::path::Path,
) -> IngestFormatArg {
    if explicit != IngestFormatArg::Auto {
        return explicit;
    }
    match path.extension().and_then(|e| e.to_str()) {
        Some(ext) if ext.eq_ignore_ascii_case("rgfa") || ext.eq_ignore_ascii_case("gfa") => {
            IngestFormatArg::Rgfa
        }
        Some(ext) if ext.eq_ignore_ascii_case("gaf") => IngestFormatArg::Gaf,
        Some(ext) if ext.eq_ignore_ascii_case("bcf") => IngestFormatArg::Bcf,
        _ => IngestFormatArg::Auto,
    }
}
