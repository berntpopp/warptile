//! Format-specific ingest handlers (`VCF`/`GVCF`/`BCF`, `rGFA`, `GAF`) for `warptile ingest`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::BufReader;
use std::time::Instant;

use serde_json::json;
use warptile_capsule::{CapsuleMode, WarpCapsuleData, WarpCapsuleWriter};
use warptile_catalog::{CallsetSubmission, CompactionOptions, IngestReceipt, WarptileEngine};
use warptile_core::{
    CallsetId, CoordSystemDigest, CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot,
    PartitionKind, SexKaryotype, SubjectStripeId,
};
use warptile_io::{
    IngestedCallset, RgfaGraph, VcfIngestOptions, ingest_gaf_reader, ingest_into_engine,
    ingest_vcf_or_bcf_path, ingest_vcf_or_bcf_path_collapsing,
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
    let mut touched_stripes = BTreeSet::new();
    for item in &ingested {
        engine.register_subject_karyotype(item.data.subject, params.karyotype);
        touched_stripes.insert(item.data.subject.stripe_id()?);
    }
    let t_ingest = Instant::now();
    let receipts = ingest_into_engine(engine, &ingested).await?;
    let ingest_ms = t_ingest.elapsed().as_secs_f64() * 1_000.0;
    for item in &ingested {
        meta.index_capsule(&item.sample_name, params.karyotype, &item.data);
    }
    let t_commit = Instant::now();
    let (committed_seq, compacted_stripes) = if args.bulk_load {
        let stripes: Vec<SubjectStripeId> = touched_stripes.into_iter().collect();
        let _ = engine.flush().await?;
        let compacted = engine
            .compact_stripes_batch(&stripes, CompactionOptions { force: true })
            .await?;
        (engine.current_snapshot().seq.0, compacted.len())
    } else {
        let snapshot = engine.flush().await?;
        (snapshot.seq.0, 0)
    };
    meta.save()?;
    let commit_ms = t_commit.elapsed().as_secs_f64() * 1_000.0;
    Ok(format_ingest_response(
        args.bulk_load,
        cryptor.is_some(),
        committed_seq,
        compacted_stripes,
        (parse_ms, ingest_ms, commit_ms),
        &ingested,
        &receipts,
    ))
}

fn format_ingest_response(
    bulk_load: bool,
    encrypted: bool,
    committed_seq: u64,
    compacted_stripes: usize,
    timings_ms: (f64, f64, f64),
    ingested: &[IngestedCallset],
    receipts: &[IngestReceipt],
) -> serde_json::Value {
    let (parse_and_compress_ms, catalog_ingest_ms, compact_and_flush_ms) = timings_ms;
    if bulk_load {
        let total_records: usize = ingested.iter().map(|i| i.data.records.len()).sum();
        let total_ref_blocks: usize = ingested.iter().map(|i| i.data.ref_blocks.len()).sum();
        let total_added_events: u64 = receipts.iter().map(|r| r.added_events).sum();
        return json!({
            "status": "ingested",
            "bulk_load": true,
            "encrypted": encrypted,
            "committed_seq": committed_seq,
            "callset_count": ingested.len(),
            "total_records": total_records,
            "total_ref_blocks": total_ref_blocks,
            "total_added_events": total_added_events,
            "compacted_stripes": compacted_stripes,
            "parse_and_compress_ms": parse_and_compress_ms,
            "catalog_ingest_ms": catalog_ingest_ms,
            "compact_and_flush_ms": compact_and_flush_ms,
        });
    }
    let summary: Vec<serde_json::Value> = ingested
        .iter()
        .zip(receipts.iter())
        .map(|(item, receipt)| {
            json!({
                "callset_id": item.data.callset_id.0,
                "subject_id": item.data.subject.0,
                "sample_name": item.sample_name,
                "records": item.data.records.len(),
                "ref_blocks": item.data.ref_blocks.len(),
                "spanning_deletions": item.data.spanning_deletions.len(),
                "witnesses": item.data.witnesses.len(),
                "added_events": receipt.added_events,
            })
        })
        .collect();
    json!({
        "status": "ingested",
        "encrypted": encrypted,
        "committed_seq": committed_seq,
        "callsets": summary,
    })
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
