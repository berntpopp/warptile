//! Format-specific ingest handlers (`VCF`/`GVCF`/`BCF`, `rGFA`, `GAF`) for `warptile ingest`.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::BufReader;
use std::time::Instant;

use serde_json::json;
use warptile_capsule::{CapsuleMode, WarpCapsuleData, WarpCapsuleWriter};
use warptile_catalog::{BulkIngestReport, CallsetSubmission, WarptileEngine};
use warptile_core::{
    CallsetId, CoordSystemDigest, CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot,
    PartitionKind, SexKaryotype,
};
use warptile_io::{
    IngestedCallset, RgfaGraph, VcfIngestOptions, ingest_gaf_reader, ingest_vcf_or_bcf_path,
    ingest_vcf_or_bcf_path_collapsing, into_callset_submission,
};

use crate::args::{IngestArgs, IngestFormatArg};
use crate::bed_qc::apply_modality_scope_and_qc;
use crate::cmd_write::sync_contig_ploidy_kinds;
use crate::store_meta::StoreMeta;

#[derive(Clone, Copy)]
pub(crate) struct ResolvedIngestParams {
    pub(crate) callset_id: CallsetId,
    pub(crate) modality: ModalitySlot,
    pub(crate) partition: PartitionKind,
    pub(crate) mode: CapsuleMode,
    pub(crate) karyotype: SexKaryotype,
}

pub(crate) async fn ingest_vcf_or_bcf_file(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
) -> Result<serde_json::Value, CoreError> {
    let options = VcfIngestOptions {
        coord_system: CoordSystemDigest::from_descriptor(&args.coord_system),
        base_callset_id: params.callset_id,
        base_subject_id: GlobalSubjectId(args.subject_id),
        subject_overrides: BTreeMap::new(),
        catalog_epoch: engine.staged_snapshot().epoch,
        modality: params.modality,
        mode: params.mode,
        partition: params.partition,
        min_dp: engine.staged_snapshot().policy.min_dp,
        strip_cohort_info: args.bulk_load,
    };
    let t_parse = Instant::now();
    let ingested = if args.collapse_hom_ref || args.bulk_load {
        ingest_vcf_or_bcf_path_collapsing(
            &args.input,
            &options,
            &mut meta.headers,
            &mut meta.contigs,
            cryptor,
        )?
    } else {
        ingest_vcf_or_bcf_path(
            &args.input,
            &options,
            &mut meta.headers,
            &mut meta.contigs,
            cryptor,
        )?
    };
    let parse_ms = t_parse.elapsed().as_secs_f64() * 1_000.0;
    apply_modality_scope_and_qc(
        engine,
        &mut meta.contigs,
        params.modality,
        args.assay_scope.as_deref(),
        &args.site_qc_fail,
        &args.resolution_pass,
    )?;
    sync_contig_ploidy_kinds(engine, meta);

    if args.bulk_load {
        return ingest_vcf_bulk(
            engine,
            meta,
            ingested,
            params.karyotype,
            cryptor.is_some(),
            parse_ms,
        )
        .await;
    }

    let per_callset = stream_ingested_callsets(engine, meta, ingested, params.karyotype).await?;
    let snapshot = engine.flush().await?;
    meta.save()?;
    Ok(json!({
        "status": "ingested",
        "encrypted": cryptor.is_some(),
        "committed_seq": snapshot.seq.0,
        "callsets": per_callset,
    }))
}

async fn ingest_vcf_bulk(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    ingested: Vec<IngestedCallset>,
    karyotype: SexKaryotype,
    encrypted: bool,
    parse_ms: f64,
) -> Result<serde_json::Value, CoreError> {
    let t_meta_idx = Instant::now();
    meta.index_capsules_bulk(&ingested, karyotype);
    let submissions: Vec<CallsetSubmission> =
        ingested.into_iter().map(into_callset_submission).collect();
    let meta_index_ms = t_meta_idx.elapsed().as_secs_f64() * 1_000.0;

    let report: BulkIngestReport = engine
        .ingest_bulk_and_compact(submissions, karyotype)
        .await?;

    let t_meta_save = Instant::now();
    meta.save()?;
    let meta_save_ms = t_meta_save.elapsed().as_secs_f64() * 1_000.0;

    Ok(json!({
        "status": "ingested",
        "bulk_load": true,
        "encrypted": encrypted,
        "committed_seq": report.committed_seq,
        "callset_count": report.callset_count,
        "total_records": report.total_records,
        "total_ref_blocks": report.total_ref_blocks,
        "total_added_events": report.total_added_events,
        "compacted_stripes": report.compacted_stripes,
        "parse_and_compress_ms": parse_ms,
        "meta_index_ms": meta_index_ms,
        "seal_and_pack_ms": report.seal_and_pack_ms,
        "fact_and_compact_ms": report.fact_and_compact_ms,
        "upload_and_commit_ms": report.upload_and_commit_ms,
        "meta_save_ms": meta_save_ms,
        "catalog_ingest_ms": meta_index_ms + report.seal_and_pack_ms,
        "compact_and_flush_ms": report.fact_and_compact_ms + report.upload_and_commit_ms + meta_save_ms,
    }))
}

async fn stream_ingested_callsets(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    ingested: Vec<IngestedCallset>,
    karyotype: SexKaryotype,
) -> Result<Vec<serde_json::Value>, CoreError> {
    let mut per_callset = Vec::with_capacity(ingested.len());
    let bulk_indexed = ingested.len() > 1;
    if bulk_indexed {
        meta.index_capsules_bulk(&ingested, karyotype);
    }
    for item in ingested {
        engine.register_subject_karyotype(item.data.subject, karyotype);
        if !bulk_indexed {
            meta.index_capsule(&item.sample_name, karyotype, &item.data);
        }

        let variant_ct = item.data.records.len();
        let block_ct = item.data.ref_blocks.len();
        let star_ct = item.data.spanning_deletions.len();
        let wit_ct = item.data.witnesses.len();
        let cid = item.data.callset_id.0;
        let sid = item.data.subject.0;
        let sname = item.sample_name.clone();

        let receipt = engine.ingest_callset(into_callset_submission(item)).await?;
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
    let graph = RgfaGraph::from_path(&args.input, &args.coord_system)?;
    let snarls = graph.detect_snarls();
    let records = graph.walks_to_records();
    let subject = GlobalSubjectId(args.subject_id);
    let mut data = WarpCapsuleData::new(params.callset_id, subject, params.modality, params.mode);
    data.partition = params.partition;
    data.records = records;
    let capsule_bytes = WarpCapsuleWriter::write(&data, cryptor)?;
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
    engine.register_subject_karyotype(subject, params.karyotype);
    let receipt = engine.ingest_callset(sub).await?;
    meta.index_capsule(&format!("rgfa_{}", subject.0), params.karyotype, &data);
    let snapshot = engine.flush().await?;
    meta.save()?;
    Ok(json!({
        "status": "ingested",
        "format": "rgfa",
        "encrypted": cryptor.is_some(),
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
    let graph = if let Some(rgfa_path) = &args.rgfa {
        RgfaGraph::from_path(rgfa_path, &args.coord_system)?
    } else {
        RgfaGraph::parse_str("", &args.coord_system)?
    };
    let gaf_file = File::open(&args.input)
        .map_err(|e| CoreError::Storage(format!("open GAF {}: {e}", args.input.display())))?;
    let records = ingest_gaf_reader(&graph, BufReader::new(gaf_file), &BTreeMap::new())?;
    let subject = GlobalSubjectId(args.subject_id);
    let mut data = WarpCapsuleData::new(params.callset_id, subject, params.modality, params.mode);
    data.partition = params.partition;
    data.records = records;
    let capsule_bytes = WarpCapsuleWriter::write(&data, cryptor)?;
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
    engine.register_subject_karyotype(subject, params.karyotype);
    let receipt = engine.ingest_callset(sub).await?;
    meta.index_capsule(&format!("gaf_{}", subject.0), params.karyotype, &data);
    let snapshot = engine.flush().await?;
    meta.save()?;
    Ok(json!({
        "status": "ingested",
        "format": "gaf",
        "encrypted": cryptor.is_some(),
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
