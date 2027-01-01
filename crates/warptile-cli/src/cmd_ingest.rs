//! Format-specific ingest handlers (`VCF`/`GVCF`/`BCF`, `rGFA`, `GAF`) for `warptile ingest`.

use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

use serde_json::json;
use warptile_capsule::CapsuleMode;
use warptile_catalog::{
    BulkCallsetMeta, BulkIngestReport, BulkWindowIngestSession, WarptileEngine,
};
use warptile_core::{
    CallsetDomain, CallsetId, CoordSystemDigest, CoreError, EnvelopeCryptor, GlobalSubjectId,
    ModalitySlot, PartitionKind, SexKaryotype, StorageProfile,
};
use warptile_io::{
    HeldCapsules, IngestRegion, IngestedCallset, ReferenceGenome, StreamedCallsetMeta,
    StreamedCapsule, VcfIngestOptions, spool_vcf_or_bcf_path, stream_vcf_bulk,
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
    PlannedCallset, SampleMap, check_duplicate_active_sample_names, check_empty_genotypes,
    check_new_callsets_in_domain, register_samples, takes_all_at_once, with_callsets,
};
pub(crate) use crate::ingest_plan::{maybe_prune_superseded, next_subject_id};
use crate::ingest_versions;
use crate::sample_values::ImportValues;
use crate::store_meta::StoreMeta;
use crate::store_open::coord_system_of;
pub(crate) use graph::{
    emit_note_warnings, ingest_gaf_file, ingest_rgfa_file, report_notes, resolve_ingest_format,
};

/// Callsets up to which default ingest streams one after the other through the WAL.
const FEW_CALLSETS: usize = 16;

pub(super) fn callset_batch() -> usize {
    rayon::current_num_threads().max(FEW_CALLSETS)
}

#[derive(Clone, Copy)]
pub(crate) struct ResolvedIngestParams {
    pub(crate) callset_id: CallsetId,
    pub(crate) modality: ModalitySlot,
    pub(crate) domain: CallsetDomain,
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

pub(super) fn check_and_register(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    map: Option<&SampleMap>,
    params: ResolvedIngestParams,
    planned: &[PlannedCallset],
    (input, dosages, values): Input<'_>,
) -> Result<Option<serde_json::Value>, CoreError> {
    let (m, p, d) = (params.modality, params.partition, params.domain);
    check_new_callsets_in_domain(engine, map, planned, m, p, d)?;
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
) -> Result<VcfIngestOptions, CoreError> {
    let regions: Vec<IngestRegion> = args
        .regions
        .iter()
        .map(|r| IngestRegion::parse(r))
        .collect::<Result<_, _>>()?;
    Ok(VcfIngestOptions {
        coord_system: CoordSystemDigest::from_descriptor(coord_system_of(engine)),
        base_callset_id: params.callset_id,
        base_subject_id: GlobalSubjectId(
            args.subject_id.unwrap_or_else(|| next_subject_id(engine)),
        ),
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
        regions,
        min_witness_ad: args.min_witness_ad,
        max_spanning_del_bp: args.max_spanning_del_bp,
        sv_cluster_map: None,
    })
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
    if let Some(ref_path) = args.reference.as_deref() {
        record_and_verify_seqcol(meta, ref_path)?;
    }
    let input = ImportedFile::new(input_path, args.label.as_deref()).aligned_to(genome.as_deref());
    let sample_map = args.samples.as_deref().map(SampleMap::read).transpose()?;
    let mut options = build_vcf_options(engine, args, params, sample_map.as_ref(), genome)?;
    if let Some(ro) = args.sv_cluster_ro {
        let map = warptile_io::build_sv_cluster_map(
            &[input_path],
            &options.regions,
            &mut meta.contigs,
            ro,
        )?;
        options.sv_cluster_map = Some(Arc::new(map));
    }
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
    if options.notes.has_sv_metrics() {
        crate::selection::persist_sv_metrics(meta, options.notes.take_sv_metrics(), cryptor)?;
    }
    maybe_prune_superseded(engine, args.prune_superseded, &mut report).await?;
    Ok(report)
}

/// Opens the genome given with `--reference`.
pub(crate) fn open_genome(path: Option<&Path>) -> Result<Option<Arc<ReferenceGenome>>, CoreError> {
    let genome = path.map(ReferenceGenome::open).transpose()?;
    Ok(genome.map(Arc::new))
}

const SEQCOL_FILE: &str = "seqcol.json";

/// Loads persisted GA4GH `seqcol` reference metadata from `warptile_meta/seqcol.json` if present.
pub(crate) fn load_stored_seqcol(
    state_root: &Path,
) -> Result<Option<warptile_core::seqcol::SeqColMetadata>, CoreError> {
    let path = state_root.join("warptile_meta").join(SEQCOL_FILE);
    if !path.exists() {
        return Ok(None);
    }
    let raw = std::fs::read(&path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    let parsed = serde_json::from_slice(&raw)
        .map_err(|e| CoreError::Codec(format!("parse {}: {e}", path.display())))?;
    Ok(Some(parsed))
}

/// Computes `seqcol` Level-1 RFC-8785 metadata from `fasta_path`, verifies shared contigs against
/// any stored `seqcol.json` (warning on NCBI `chrY` PAR-masking, rejecting hard length/sequence
/// mismatches), and persists `seqcol.json` if absent. Never alters `AlleleUid`.
pub(crate) fn record_and_verify_seqcol(
    meta: &StoreMeta,
    fasta_path: &Path,
) -> Result<(), CoreError> {
    let reader = crate::cmd_tr::open_buf_reader(fasta_path)?;
    let incoming = warptile_core::seqcol::SeqColMetadata::from_fasta_reader(reader)?;
    let seqcol_path = crate::cmd_tr::meta_root(meta).join(SEQCOL_FILE);
    if seqcol_path.exists() {
        let raw = std::fs::read(&seqcol_path)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", seqcol_path.display())))?;
        let existing: warptile_core::seqcol::SeqColMetadata = serde_json::from_slice(&raw)
            .map_err(|e| CoreError::Codec(format!("parse {}: {e}", seqcol_path.display())))?;
        verify_seqcol_pair(&existing, &incoming, fasta_path)?;
    } else {
        let encoded = serde_json::to_vec_pretty(&incoming)
            .map_err(|e| CoreError::Codec(format!("serialize seqcol metadata: {e}")))?;
        crate::cmd_tr::atomic_write_private_bytes(&seqcol_path, &encoded)?;
    }
    Ok(())
}

/// Verifies `fasta_path` against stored `seqcol.json` (if present), emitting `tracing::warn!` on
/// NCBI `chrY` PAR-masking differences and rejecting hard length/sequence mismatches.
pub(crate) fn verify_reference_seqcol_file(
    state_root: &Path,
    fasta_path: &Path,
) -> Result<(), CoreError> {
    let Some(existing) = load_stored_seqcol(state_root)? else {
        return Ok(());
    };
    let reader = crate::cmd_tr::open_buf_reader(fasta_path)?;
    let incoming = warptile_core::seqcol::SeqColMetadata::from_fasta_reader(reader)?;
    verify_seqcol_pair(&existing, &incoming, fasta_path)
}

fn verify_seqcol_pair(
    existing: &warptile_core::seqcol::SeqColMetadata,
    incoming: &warptile_core::seqcol::SeqColMetadata,
    fasta_path: &Path,
) -> Result<(), CoreError> {
    let cmp = warptile_core::seqcol::compare_shared_contigs(&existing.contigs, &incoming.contigs);
    for w in &cmp.par_masking_warnings {
        tracing::warn!("{w}");
    }
    if cmp.has_hard_mismatch() {
        return Err(CoreError::Codec(format!(
            "reference FASTA {} disagrees with store seqcol on {} length and {} sequence contigs",
            fasta_path.display(),
            cmp.length_mismatches.len(),
            cmp.sequence_mismatches.len()
        )));
    }
    Ok(())
}

/// Default ingest: every sample gets its capsule and its facts one after the other.
#[allow(clippy::too_many_lines)]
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
    if cap_cryptor.is_none()
        && params.storage_profile.has_axis1_capsules()
        && callsets.len() > FEW_CALLSETS
    {
        callsets = callsets.with_raw_sections(true);
    }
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
    let (mut import_file, dosage_src, import_vals) = input;
    let incoming_sites = callsets.take_sites();
    if dosage_src.is_none() && import_vals.is_none() {
        match crate::cmd_ingest_chrom::try_append_disjoint_chromosomes(
            engine,
            meta,
            cap_cryptor,
            args,
            params,
            options.effective_min_witness_ad(),
            sample_map,
            &mut callsets,
            &incoming_sites,
            import_file,
        )
        .await?
        {
            Ok(mut report) => {
                if all_missing && let Some(obj) = report.as_object_mut() {
                    obj.insert("all_genotypes_missing".to_owned(), true.into());
                }
                return Ok(report);
            }
            Err(returned_file) => import_file = returned_file,
        }
    }
    let is_known = has_callset_of(engine, planned.iter().map(|p| p.subject));
    let touched = stripes_of(planned.iter().map(|p| p.subject));
    let (m, p, d) = (params.modality, params.partition, params.domain);
    check_new_callsets_in_domain(engine, sample_map, &planned, m, p, d)?;
    check_duplicate_active_sample_names(
        engine,
        meta,
        &planned,
        args.subject_id.is_some(),
        sample_map,
    )?;
    meta.index_sites(incoming_sites);
    let dosages = check_and_register(
        engine,
        meta,
        sample_map,
        params,
        &planned,
        (import_file, dosage_src, import_vals),
    )?;
    commit_scope_first(engine, args).await?;
    prepare_sites_for_commit(&args.access, engine, meta)?;
    let min_witness_ad = options.effective_min_witness_ad();
    let (committed_seq, per_callset) = if callsets.len() > FEW_CALLSETS {
        ingest_spooled_bulk(
            engine,
            &mut callsets,
            (&planned, &header_digests),
            cap_cryptor,
            params,
            min_witness_ad,
        )
        .await?
    } else {
        let (mut per_callset, batch_size) = (Vec::with_capacity(callsets.len()), callset_batch());
        while !callsets.is_empty() {
            let batch = callsets.next_callset_batch(batch_size, cap_cryptor)?;
            per_callset
                .extend(stream_ingested_callsets(engine, batch, params, min_witness_ad).await?);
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
pub(super) const MAX_WAITING_BYTES: usize = 256 * 1024 * 1024;
/// Cap on spooled records materialized in one `ingest_spooled_bulk` wave.
pub(super) const MAX_WAVE_RECORDS: usize = 4_000_000;

#[allow(clippy::too_many_lines)]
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
    let (sample_count, mut stream_cfg) =
        build_bulk_stream_cfg(input_path, params.storage_profile, list_id)?;
    if options.sv_cluster_map.is_some() {
        stream_cfg.columnar = false;
    }
    let cap_cryptor = cryptor.filter(|_| !params.storage_profile.is_locus_only());
    let spool_dir = crate::cmd_ingest_multi::held_capsules_spool_dir(&args.access);
    let (output, mut held) = stream_vcf_bulk(
        input_path,
        options,
        &mut meta.headers,
        &mut meta.contigs,
        cap_cryptor,
        stream_cfg,
        &spool_dir,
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
    check_duplicate_active_sample_names(
        engine,
        meta,
        &planned,
        args.subject_id.is_some(),
        sample_map,
    )?;
    let touched = stripes_of(planned.iter().map(|p| p.subject));
    let mut active_session = if let Some(s) = session {
        s
    } else {
        let (m, p, d) = (params.modality, params.partition, params.domain);
        check_new_callsets_in_domain(engine, sample_map, &planned, m, p, d)?;
        let metas = output
            .callsets_meta
            .iter()
            .map(|c| BulkCallsetMeta::from(c.as_meta_tuple()).with_domain(d));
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
        let (m, p, d) = (params.modality, params.partition, params.domain);
        check_new_callsets_in_domain(engine, sample_map, &planned, m, p, d)?;
        if let Some(vals) = values {
            vals.plan(samples, &planned)?;
        }
        let metas = chunk
            .callsets_meta
            .iter()
            .flatten()
            .map(|c| BulkCallsetMeta::from(c.as_meta_tuple()).with_domain(d));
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

pub(super) fn callset_receipt(item: &IngestedCallset, added_events: u64) -> serde_json::Value {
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

#[path = "cmd_ingest_spool.rs"]
mod spool;
pub(crate) use spool::SpooledBulk;
use spool::{build_bulk_stream_cfg, ingest_spooled_bulk, stream_ingested_callsets};
