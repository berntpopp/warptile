//! Write-path CLI command handlers: `init`, `ingest`, `replace`, `delete`, `annotate`, `compact`.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use serde_json::json;
use tracing::info;
use warptile_capsule::{
    CapsuleDiffer, CapsuleMode, WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter,
};
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, ConsequenceSet, EngineConfig, WarptileEngine,
    allele_linear_locus,
};
use warptile_core::{
    CallsetId, CatalogEpochId, CoordSystemDigest, CoreError, GlobalSubjectId, ModalitySlot,
    PartitionKind, SexKaryotype, SubjectStripeId, WindowId,
};
use warptile_io::{
    IngestedCallset, RgfaGraph, VcfIngestOptions, decode_uid_hex, encode_uid_hex, ingest_gaf_walks,
    ingest_into_engine, ingest_vcf_or_bcf_path, to_callset_submission,
};
use warptile_stripe::ConsequenceClass;

use crate::args::{
    AnnotateArgs, CompactArgs, DeleteArgs, IngestArgs, IngestFormatArg, InitArgs, ReplaceArgs,
};
use crate::store_meta::StoreMeta;

/// Opens an existing local [`WarptileEngine`] + [`StoreMeta`].
///
/// # Errors
/// Propagates storage, catalog, or sidecar metadata errors.
pub async fn open_store(store: &Path) -> Result<(WarptileEngine, StoreMeta), CoreError> {
    let meta = StoreMeta::load_or_init(store)?;
    let config = EngineConfig {
        contig_kinds: meta.contigs.ploidy_kind_map(),
        ..EngineConfig::default()
    };
    let engine = WarptileEngine::open_local(store, config).await?;
    Ok((engine, meta))
}

/// Executes `warptile init`.
///
/// # Errors
/// Returns storage or catalog bootstrap errors.
pub async fn run_init(args: &InitArgs) -> Result<serde_json::Value, CoreError> {
    fs::create_dir_all(&args.store)
        .map_err(|e| CoreError::Storage(format!("create store {}: {e}", args.store.display())))?;
    let meta = StoreMeta::load_or_init(&args.store)?;
    let config = EngineConfig {
        epoch: CatalogEpochId(args.epoch),
        contig_kinds: meta.contigs.ploidy_kind_map(),
        ..EngineConfig::default()
    };
    let mut engine = WarptileEngine::open_local(&args.store, config).await?;
    let snapshot = engine.flush().await?;
    meta.save()?;
    info!(store = %args.store.display(), seq = snapshot.seq.0, "initialized Warptile store");
    Ok(json!({
        "status": "initialized",
        "store": args.store.display().to_string(),
        "epoch": args.epoch,
        "committed_seq": snapshot.seq.0,
    }))
}

/// Executes `warptile ingest` for `VCF`/`GVCF`/`BCF`, `rGFA`, or `GAF` inputs.
///
/// # Errors
/// Returns parse, capsule, catalog, or storage errors.
pub async fn run_ingest(args: &IngestArgs) -> Result<serde_json::Value, CoreError> {
    let (mut engine, mut meta) = open_store(&args.store).await?;
    let base_callset = CallsetId(args.callset_id.unwrap_or_else(|| next_callset_id(&engine)));
    let format = resolve_ingest_format(args.format, &args.input);
    let modality = ModalitySlot::from(args.modality);
    let partition = PartitionKind::from(args.partition);
    let mode = CapsuleMode::from(args.mode);
    let karyotype = SexKaryotype::from(args.karyotype);

    match format {
        IngestFormatArg::Rgfa => {
            ingest_rgfa_file(
                &mut engine,
                &mut meta,
                args,
                base_callset,
                modality,
                partition,
                mode,
                karyotype,
            )
            .await
        }
        IngestFormatArg::Gaf => {
            ingest_gaf_file(
                &mut engine,
                &mut meta,
                args,
                base_callset,
                modality,
                partition,
                mode,
                karyotype,
            )
            .await
        }
        IngestFormatArg::Auto | IngestFormatArg::Vcf | IngestFormatArg::Bcf => {
            let options = VcfIngestOptions {
                coord_system: CoordSystemDigest::from_descriptor(&args.coord_system),
                base_callset_id: base_callset,
                base_subject_id: GlobalSubjectId(args.subject_id),
                subject_overrides: BTreeMap::new(),
                catalog_epoch: engine.staged_snapshot().epoch,
                modality,
                mode,
                partition,
                min_dp: engine.staged_snapshot().policy.min_dp,
            };
            let ingested = ingest_vcf_or_bcf_path(
                &args.input,
                &options,
                &mut meta.headers,
                &mut meta.contigs,
                None,
            )?;
            for (contig_id, kind) in meta.contigs.ploidy_kind_map() {
                engine.set_contig_ploidy_kind(contig_id, kind);
            }
            for item in &ingested {
                engine.register_subject_karyotype(item.data.subject, karyotype);
            }
            let receipts = ingest_into_engine(&mut engine, &ingested).await?;
            for item in &ingested {
                meta.index_capsule(&item.sample_name, karyotype, &item.data);
            }
            let snapshot = engine.flush().await?;
            meta.save()?;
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
            Ok(json!({
                "status": "ingested",
                "committed_seq": snapshot.seq.0,
                "callsets": summary,
            }))
        }
    }
}

/// Executes `warptile replace` (`v1 -> v2`) using streaming [`CapsuleDiffer::diff_readers`].
///
/// # Errors
/// Returns [`CoreError::NotFound`] if `old_callset_id` does not exist or propagates ingest/replace errors.
pub async fn run_replace(args: &ReplaceArgs) -> Result<serde_json::Value, CoreError> {
    let (mut engine, mut meta) = open_store(&args.store).await?;
    let old_id = CallsetId(args.old_callset_id);
    let old_desc = engine
        .callset(old_id)
        .cloned()
        .ok_or_else(|| CoreError::NotFound(format!("callset {}", old_id.0)))?;
    let old_bytes = engine.read_callset_capsule(old_id).await?;
    let old_reader = WarpCapsuleReader::open(&old_bytes, None)?;

    let options = VcfIngestOptions {
        coord_system: CoordSystemDigest::from_descriptor(&args.coord_system),
        base_callset_id: CallsetId(args.new_callset_id),
        base_subject_id: old_desc.subject,
        subject_overrides: BTreeMap::new(),
        catalog_epoch: engine.staged_snapshot().epoch,
        modality: old_desc.modality,
        mode: CapsuleMode::from(args.mode),
        partition: old_desc.partition,
        min_dp: engine.staged_snapshot().policy.min_dp,
    };
    let mut ingested_list = ingest_vcf_or_bcf_path(
        &args.input,
        &options,
        &mut meta.headers,
        &mut meta.contigs,
        None,
    )?;
    let ingested: IngestedCallset = ingested_list
        .drain(..)
        .next()
        .ok_or_else(|| CoreError::Codec("replacement input produced zero callsets".to_owned()))?;

    let new_reader = WarpCapsuleReader::open(&ingested.capsule_bytes, None)?;
    let diff_events = CapsuleDiffer::diff_readers(&old_reader, &new_reader)?;
    let receipt = engine
        .replace_callset(old_id, to_callset_submission(&ingested))
        .await?;
    let karyotype = engine.staged_snapshot().karyotype(old_desc.subject);
    meta.index_capsule(&ingested.sample_name, karyotype, &ingested.data);
    let snapshot = engine.flush().await?;
    meta.save()?;
    Ok(json!({
        "status": "replaced",
        "old_callset_id": old_id.0,
        "new_callset_id": ingested.data.callset_id.0,
        "differ_events": diff_events.len(),
        "added_events": receipt.added_events,
        "retracted_events": receipt.retracted_events,
        "committed_seq": snapshot.seq.0,
    }))
}

/// Executes `warptile delete` (callset retraction and/or O(1) GDPR subject crypto-shredding).
///
/// # Errors
/// Returns [`CoreError::Codec`] if neither `--callset-id` nor `--shred-subject` was provided.
pub async fn run_delete(args: &DeleteArgs) -> Result<serde_json::Value, CoreError> {
    if args.callset_id.is_none() && args.shred_subject.is_none() {
        return Err(CoreError::Codec(
            "delete requires --callset-id and/or --shred-subject".to_owned(),
        ));
    }
    let (mut engine, _meta) = open_store(&args.store).await?;
    let mut deleted_callset = None;
    let mut shredded_subject = None;
    let mut newly_shredded = false;
    if let Some(cid) = args.callset_id {
        engine.delete_callset(CallsetId(cid))?;
        deleted_callset = Some(cid);
    }
    if let Some(sid) = args.shred_subject {
        newly_shredded = engine.shred_subject(GlobalSubjectId(sid))?;
        shredded_subject = Some(sid);
    }
    let snapshot = engine.flush().await?;
    Ok(json!({
        "status": "deleted",
        "deleted_callset_id": deleted_callset,
        "shredded_subject_id": shredded_subject,
        "newly_shredded": newly_shredded,
        "committed_seq": snapshot.seq.0,
    }))
}

/// Executes `warptile annotate`, attaching consequences to both the catalog manifest and
/// `.wtl.ann` [`warptile_stripe::AlleleAnnotationTable`] bitmaps.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::NotFound`] if target alleles cannot be resolved.
pub async fn run_annotate(args: &AnnotateArgs) -> Result<serde_json::Value, CoreError> {
    let (mut engine, meta) = open_store(&args.store).await?;
    let targets = resolve_annotation_targets(args, &meta)?;
    let stripe_classes: Vec<ConsequenceClass> = args
        .consequence
        .iter()
        .map(|c| c.to_stripe_class())
        .collect();
    let catalog_items: Vec<_> = args
        .consequence
        .iter()
        .map(|c| c.to_catalog_consequence())
        .collect();
    let catalog_set = ConsequenceSet::of(&catalog_items);

    let mut annotated_uids = Vec::with_capacity(targets.len());
    for (uid, window) in targets {
        engine.set_allele_consequence_in_window(window, uid, catalog_set);
        let _row = meta.annotate_allele_in_window(window, uid, &stripe_classes)?;
        annotated_uids.push(encode_uid_hex(&uid));
    }
    let snapshot = engine.flush().await?;
    Ok(json!({
        "status": "annotated",
        "annotated_count": annotated_uids.len(),
        "alleles": annotated_uids,
        "committed_seq": snapshot.seq.0,
    }))
}

/// Executes `warptile compact` on eligible (`>= 5%` tombstone) or specified stripes.
///
/// # Errors
/// Propagates compaction or manifest commit errors.
pub async fn run_compact(args: &CompactArgs) -> Result<serde_json::Value, CoreError> {
    let (mut engine, _meta) = open_store(&args.store).await?;
    let mut results = Vec::new();
    if let Some(stripe_raw) = args.stripe {
        let stripe = SubjectStripeId(stripe_raw);
        if let Some(res) = engine
            .compact_stripe(stripe, CompactionOptions { force: args.force })
            .await?
        {
            results.push(res);
        }
    } else if args.force {
        let all_stripes: Vec<SubjectStripeId> = engine
            .staged_snapshot()
            .stripe_vectors
            .keys()
            .copied()
            .collect();
        for stripe in all_stripes {
            if let Some(res) = engine
                .compact_stripe(stripe, CompactionOptions { force: true })
                .await?
            {
                results.push(res);
            }
        }
    } else {
        results = engine.compact_eligible_stripes().await?;
    }
    let summary: Vec<serde_json::Value> = results
        .iter()
        .map(|r| {
            json!({
                "stripe": r.stripe.0,
                "generation": r.generation,
                "tombstone_ratio_before": r.tombstone_ratio_before,
                "forced": r.forced,
                "purged_subjects": r.purged_subjects.len(),
                "facts_before": r.facts_before,
                "facts_after": r.facts_after,
            })
        })
        .collect();
    Ok(json!({
        "status": "compacted",
        "compacted_stripes": summary,
        "committed_seq": engine.current_snapshot().seq.0,
    }))
}

#[allow(clippy::too_many_arguments)]
async fn ingest_rgfa_file(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    args: &IngestArgs,
    callset_id: CallsetId,
    modality: ModalitySlot,
    partition: PartitionKind,
    mode: CapsuleMode,
    karyotype: SexKaryotype,
) -> Result<serde_json::Value, CoreError> {
    let text = fs::read_to_string(&args.input)
        .map_err(|e| CoreError::Storage(format!("read rGFA {}: {e}", args.input.display())))?;
    let graph = RgfaGraph::parse_str(&text, &args.coord_system)?;
    let snarls = graph.detect_snarls();
    let records = graph.walks_to_records();
    let subject = GlobalSubjectId(args.subject_id);
    let mut data = WarpCapsuleData::new(callset_id, subject, modality, mode);
    data.partition = partition;
    data.records = records;
    let capsule_bytes = WarpCapsuleWriter::write(&data, None)?;
    let mut sub = CallsetSubmission::new(callset_id, subject, modality, partition);
    sub.capsule_bytes = capsule_bytes;
    sub.records.clone_from(&data.records);
    engine.register_subject_karyotype(subject, karyotype);
    let receipt = engine.ingest_callset(sub).await?;
    meta.index_capsule(&format!("rgfa_{}", subject.0), karyotype, &data);
    let snapshot = engine.flush().await?;
    meta.save()?;
    Ok(json!({
        "status": "ingested",
        "format": "rgfa",
        "callset_id": callset_id.0,
        "nodes": graph.node_count(),
        "snarls": snarls.len(),
        "records": data.records.len(),
        "added_events": receipt.added_events,
        "committed_seq": snapshot.seq.0,
    }))
}

#[allow(clippy::too_many_arguments)]
async fn ingest_gaf_file(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    args: &IngestArgs,
    callset_id: CallsetId,
    modality: ModalitySlot,
    partition: PartitionKind,
    mode: CapsuleMode,
    karyotype: SexKaryotype,
) -> Result<serde_json::Value, CoreError> {
    let graph = if let Some(rgfa_path) = &args.rgfa {
        let rgfa_text = fs::read_to_string(rgfa_path)
            .map_err(|e| CoreError::Storage(format!("read rGFA {}: {e}", rgfa_path.display())))?;
        RgfaGraph::parse_str(&rgfa_text, &args.coord_system)?
    } else {
        RgfaGraph::parse_str("", &args.coord_system)?
    };
    let gaf_text = fs::read_to_string(&args.input)
        .map_err(|e| CoreError::Storage(format!("read GAF {}: {e}", args.input.display())))?;
    let records = ingest_gaf_walks(&graph, &gaf_text, &BTreeMap::new())?;
    let subject = GlobalSubjectId(args.subject_id);
    let mut data = WarpCapsuleData::new(callset_id, subject, modality, mode);
    data.partition = partition;
    data.records = records;
    let capsule_bytes = WarpCapsuleWriter::write(&data, None)?;
    let mut sub = CallsetSubmission::new(callset_id, subject, modality, partition);
    sub.capsule_bytes = capsule_bytes;
    sub.records.clone_from(&data.records);
    engine.register_subject_karyotype(subject, karyotype);
    let receipt = engine.ingest_callset(sub).await?;
    meta.index_capsule(&format!("gaf_{}", subject.0), karyotype, &data);
    let snapshot = engine.flush().await?;
    meta.save()?;
    Ok(json!({
        "status": "ingested",
        "format": "gaf",
        "callset_id": callset_id.0,
        "nodes_unchanged": graph.node_count(),
        "records": data.records.len(),
        "added_events": receipt.added_events,
        "committed_seq": snapshot.seq.0,
    }))
}

fn next_callset_id(engine: &WarptileEngine) -> u64 {
    engine
        .staged_snapshot()
        .callsets
        .keys()
        .map(|c| c.0)
        .max()
        .unwrap_or(0)
        .saturating_add(1)
}

fn resolve_ingest_format(explicit: IngestFormatArg, path: &Path) -> IngestFormatArg {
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

fn resolve_annotation_targets(
    args: &AnnotateArgs,
    meta: &StoreMeta,
) -> Result<Vec<(warptile_core::AlleleUid, WindowId)>, CoreError> {
    if let Some(hex) = &args.allele {
        let uid = decode_uid_hex(hex)?;
        let (contig, pos, _) = allele_linear_locus(&uid).ok_or_else(|| {
            CoreError::InvalidAllele("allele does not carry a linear anchor".to_owned())
        })?;
        let (window, _) = WindowId::from_linear_pos(contig, pos);
        return Ok(vec![(uid, window)]);
    }
    let contig_name = args.contig.as_deref().ok_or_else(|| {
        CoreError::Codec("annotate requires --allele or (--contig and --pos)".to_owned())
    })?;
    let pos = args
        .pos
        .ok_or_else(|| CoreError::Codec("annotate requires --pos with --contig".to_owned()))?;
    let contig = meta
        .contigs
        .id_of(contig_name)
        .ok_or_else(|| CoreError::NotFound(format!("contig {contig_name}")))?;
    let mut sites = meta.sites_at(contig, pos);
    if let Some(alt_filter) = &args.alt {
        let want = alt_filter.as_bytes().to_ascii_uppercase();
        sites.retain(|s| s.alt_bases == want);
    }
    if sites.is_empty() {
        return Err(CoreError::NotFound(format!(
            "no alleles indexed at {contig_name}:{pos}"
        )));
    }
    let (window, _) = WindowId::from_linear_pos(contig, pos);
    Ok(sites.into_iter().map(|s| (s.allele_uid, window)).collect())
}
