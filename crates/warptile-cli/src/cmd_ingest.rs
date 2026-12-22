//! Format-specific ingest handlers (`VCF`/`GVCF`/`BCF`, `rGFA`, `GAF`) for `warptile ingest`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::BufReader;
use std::time::Instant;

use serde_json::json;
use warptile_capsule::{CapsuleMode, WarpCapsuleData, WarpCapsuleWriter};
use warptile_catalog::{CallsetSubmission, CompactionOptions, WarptileEngine};
use warptile_core::{
    CallsetId, CoordSystemDigest, CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot,
    PartitionKind, SexKaryotype, SubjectStripeId,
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

struct IngestSummaryAcc {
    callset_count: usize,
    total_records: usize,
    total_ref_blocks: usize,
    total_added_events: u64,
    per_callset: Vec<serde_json::Value>,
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

    let t_ingest = Instant::now();
    let (touched_stripes, acc) =
        stream_ingested_callsets(engine, meta, ingested, params.karyotype, args.bulk_load).await?;
    let ingest_ms = t_ingest.elapsed().as_secs_f64() * 1_000.0;

    let t_commit = Instant::now();
    let (committed_seq, compacted_stripes) = if args.bulk_load {
        let stripes: Vec<SubjectStripeId> = touched_stripes.into_iter().collect();
        if stripes.is_empty() {
            let snapshot = engine.flush().await?;
            (snapshot.seq.0, 0)
        } else {
            let compacted = engine
                .compact_stripes_batch(&stripes, CompactionOptions { force: true })
                .await?;
            (engine.current_snapshot().seq.0, compacted.len())
        }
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
        &acc,
    ))
}

async fn stream_ingested_callsets(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    ingested: Vec<IngestedCallset>,
    karyotype: SexKaryotype,
    bulk_load: bool,
) -> Result<(BTreeSet<SubjectStripeId>, IngestSummaryAcc), CoreError> {
    let mut touched_stripes = BTreeSet::new();
    let mut acc = IngestSummaryAcc {
        callset_count: ingested.len(),
        total_records: 0,
        total_ref_blocks: 0,
        total_added_events: 0,
        per_callset: if bulk_load {
            Vec::new()
        } else {
            Vec::with_capacity(ingested.len())
        },
    };
    for item in ingested {
        engine.register_subject_karyotype(item.data.subject, karyotype);
        touched_stripes.insert(item.data.subject.stripe_id()?);
        meta.index_capsule(&item.sample_name, karyotype, &item.data);

        let variant_ct = item.data.records.len();
        let block_ct = item.data.ref_blocks.len();
        let star_ct = item.data.spanning_deletions.len();
        let wit_ct = item.data.witnesses.len();
        let cid = item.data.callset_id.0;
        let sid = item.data.subject.0;
        let sname = if bulk_load {
            String::new()
        } else {
            item.sample_name.clone()
        };

        let receipt = engine.ingest_callset(into_callset_submission(item)).await?;
        acc.total_records = acc.total_records.saturating_add(variant_ct);
        acc.total_ref_blocks = acc.total_ref_blocks.saturating_add(block_ct);
        acc.total_added_events = acc.total_added_events.saturating_add(receipt.added_events);
        if !bulk_load {
            acc.per_callset.push(json!({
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
    }
    Ok((touched_stripes, acc))
}

fn format_ingest_response(
    bulk_load: bool,
    encrypted: bool,
    committed_seq: u64,
    compacted_stripes: usize,
    timings_ms: (f64, f64, f64),
    acc: &IngestSummaryAcc,
) -> serde_json::Value {
    let (parse_and_compress_ms, catalog_ingest_ms, compact_and_flush_ms) = timings_ms;
    if bulk_load {
        return json!({
            "status": "ingested",
            "bulk_load": true,
            "encrypted": encrypted,
            "committed_seq": committed_seq,
            "callset_count": acc.callset_count,
            "total_records": acc.total_records,
            "total_ref_blocks": acc.total_ref_blocks,
            "total_added_events": acc.total_added_events,
            "compacted_stripes": compacted_stripes,
            "parse_and_compress_ms": parse_and_compress_ms,
            "catalog_ingest_ms": catalog_ingest_ms,
            "compact_and_flush_ms": compact_and_flush_ms,
        });
    }
    json!({
        "status": "ingested",
        "encrypted": encrypted,
        "committed_seq": committed_seq,
        "callsets": acc.per_callset,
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
