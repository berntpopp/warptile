//! Write-path CLI command handlers: `init`, `ingest`, `replace`, `delete`, `annotate`, `compact`.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::BufReader;
use std::sync::Arc;

use serde_json::json;
use tracing::info;
use warptile_capsule::{
    CapsuleDiffer, CapsuleMode, FileEnvelopeKeyring, WarpCapsuleData, WarpCapsuleReader,
    WarpCapsuleWriter,
};
use warptile_catalog::{
    CallsetStatus, CallsetSubmission, CompactionOptions, EngineConfig, WarptileEngine,
    allele_graph_snarl_node, allele_linear_locus, graph_snarl_window_pos,
};
use warptile_core::{
    CallsetId, CatalogEpochId, ConsequenceClass, ConsequenceSet, CoordSystemDigest, CoreError,
    EnvelopeCryptor, GlobalSubjectId, ModalitySlot, PartitionKind, SexKaryotype, SubjectStripeId,
    WindowId,
};
use warptile_io::{
    IngestedCallset, RgfaGraph, VcfIngestOptions, decode_uid_hex, encode_uid_hex,
    ingest_gaf_reader, ingest_into_engine, ingest_vcf_or_bcf_path, to_callset_submission,
};

use crate::args::{
    AnnotateArgs, CompactArgs, DeleteArgs, IngestArgs, IngestFormatArg, InitArgs, ReplaceArgs,
    StoreAccessArgs,
};
use crate::bed_qc::apply_modality_scope_and_qc;
use crate::store_meta::{
    StoreMeta, acquire_write_lock, open_keyring_for_read, open_keyring_for_write,
};

/// Return tuple when opening a local Warptile store (`engine`, `sidecar_meta`, `optional_keyring`).
pub type OpenedStore = (WarptileEngine, StoreMeta, Option<Arc<FileEnvelopeKeyring>>);

/// Opens a [`WarptileEngine`], [`StoreMeta`], and persistent [`FileEnvelopeKeyring`] for a
/// mutating CLI operation (local path, `file://`, or `gs://`).
///
/// # Errors
/// Propagates storage, keyring, catalog, or sidecar metadata errors.
pub async fn open_store_for_write(access: &StoreAccessArgs) -> Result<OpenedStore, CoreError> {
    let state_root = access.local_state_root()?;
    let meta = StoreMeta::load_or_init(&state_root)?;
    let keyring = open_keyring_for_write(access)?;
    let config = EngineConfig {
        contig_kinds: meta.contigs.ploidy_kind_map(),
        ..EngineConfig::default()
    };
    let mut engine = WarptileEngine::open_uri(&access.store, config).await?;
    if let Some(ref kr) = keyring {
        let dyn_cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
        engine.set_cryptor(Some(dyn_cryptor));
    }
    Ok((engine, meta, keyring))
}

/// Opens a [`WarptileEngine`], [`StoreMeta`], and existing [`FileEnvelopeKeyring`] (if present)
/// for a read-only CLI operation (local path, `file://`, or `gs://`).
///
/// # Errors
/// Propagates storage, keyring, catalog, or sidecar metadata errors.
pub async fn open_store_for_read(access: &StoreAccessArgs) -> Result<OpenedStore, CoreError> {
    let state_root = access.local_state_root()?;
    let meta = StoreMeta::load_or_init(&state_root)?;
    let keyring = open_keyring_for_read(access)?;
    let config = EngineConfig {
        contig_kinds: meta.contigs.ploidy_kind_map(),
        ..EngineConfig::default()
    };
    let mut engine = WarptileEngine::open_uri(&access.store, config).await?;
    if let Some(ref kr) = keyring {
        let dyn_cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
        engine.set_cryptor(Some(dyn_cryptor));
    }
    Ok((engine, meta, keyring))
}

/// Executes `warptile init`.
///
/// # Errors
/// Returns storage, lock, keyring, or catalog bootstrap errors.
pub async fn run_init(args: &InitArgs) -> Result<serde_json::Value, CoreError> {
    let state_root = args.access.local_state_root()?;
    fs::create_dir_all(&state_root)
        .map_err(|e| CoreError::Storage(format!("create state {}: {e}", state_root.display())))?;
    let _lock = acquire_write_lock(&state_root)?;
    let meta = StoreMeta::load_or_init(&state_root)?;
    let keyring = open_keyring_for_write(&args.access)?;
    let config = EngineConfig {
        epoch: CatalogEpochId(args.epoch),
        contig_kinds: meta.contigs.ploidy_kind_map(),
        ..EngineConfig::default()
    };
    let mut engine = WarptileEngine::open_uri(&args.access.store, config).await?;
    if let Some(ref kr) = keyring {
        let dyn_cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
        engine.set_cryptor(Some(dyn_cryptor));
    }
    let snapshot = engine.flush().await?;
    meta.save()?;
    info!(store = %args.access.store, seq = snapshot.seq.0, "initialized Warptile store");
    Ok(json!({
        "status": "initialized",
        "store": args.access.store,
        "local_state_dir": state_root.display().to_string(),
        "epoch": args.epoch,
        "encrypted": keyring.is_some(),
        "committed_seq": snapshot.seq.0,
    }))
}

#[derive(Clone, Copy)]
struct ResolvedIngestParams {
    callset_id: CallsetId,
    modality: ModalitySlot,
    partition: PartitionKind,
    mode: CapsuleMode,
    karyotype: SexKaryotype,
}

/// Executes `warptile ingest` for `VCF`/`GVCF`/`BCF`, `rGFA`, or `GAF` inputs.
///
/// # Errors
/// Returns lock, parse, BED/QC, capsule, catalog, or storage errors.
pub async fn run_ingest(args: &IngestArgs) -> Result<serde_json::Value, CoreError> {
    let state_root = args.access.local_state_root()?;
    let _lock = acquire_write_lock(&state_root)?;
    let (mut engine, mut meta, keyring) = open_store_for_write(&args.access).await?;
    let cryptor_ref: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    let params = ResolvedIngestParams {
        callset_id: CallsetId(args.callset_id.unwrap_or_else(|| next_callset_id(&engine))),
        modality: ModalitySlot::from(args.modality),
        partition: PartitionKind::from(args.partition),
        mode: CapsuleMode::from(args.mode),
        karyotype: SexKaryotype::from(args.karyotype),
    };
    match resolve_ingest_format(args.format, &args.input) {
        IngestFormatArg::Rgfa => {
            ingest_rgfa_file(&mut engine, &mut meta, cryptor_ref, args, params).await
        }
        IngestFormatArg::Gaf => {
            ingest_gaf_file(&mut engine, &mut meta, cryptor_ref, args, params).await
        }
        IngestFormatArg::Auto | IngestFormatArg::Vcf | IngestFormatArg::Bcf => {
            ingest_vcf_or_bcf_file(&mut engine, &mut meta, cryptor_ref, args, params).await
        }
    }
}

/// Executes `warptile replace` (`v1 -> v2`) using streaming [`CapsuleDiffer::diff_readers`].
///
/// # Errors
/// Returns [`CoreError::NotFound`] if `old_callset_id` does not exist or propagates ingest/replace errors.
pub async fn run_replace(args: &ReplaceArgs) -> Result<serde_json::Value, CoreError> {
    let state_root = args.access.local_state_root()?;
    let _lock = acquire_write_lock(&state_root)?;
    let (mut engine, mut meta, keyring) = open_store_for_write(&args.access).await?;
    let cryptor_ref: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    let old_id = CallsetId(args.old_callset_id);
    let old_desc = engine
        .callset(old_id)
        .cloned()
        .ok_or_else(|| CoreError::NotFound(format!("callset {}", old_id.0)))?;
    let old_bytes = engine.read_callset_capsule(old_id).await?;
    let old_reader = WarpCapsuleReader::open(&old_bytes, cryptor_ref)?;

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
        cryptor_ref,
    )?;
    let ingested: IngestedCallset = ingested_list
        .drain(..)
        .next()
        .ok_or_else(|| CoreError::Codec("replacement input produced zero callsets".to_owned()))?;

    let new_reader = WarpCapsuleReader::open(&ingested.capsule_bytes, cryptor_ref)?;
    let diff_events = CapsuleDiffer::diff_readers(&old_reader, &new_reader)?;
    sync_contig_ploidy_kinds(&mut engine, &meta);
    let receipt = engine
        .replace_callset(old_id, to_callset_submission(&ingested))
        .await?;
    let karyotype = engine.subject_karyotype(old_desc.subject);
    let active_for_subject = engine
        .callsets_for_subject(old_desc.subject)
        .iter()
        .filter(|&&cid| {
            engine
                .callset(cid)
                .is_some_and(|d| d.status == CallsetStatus::Active)
        })
        .count();
    if active_for_subject <= 1 {
        meta.clear_subject_allele_ownership(old_desc.subject.0);
    }
    meta.index_capsule(&ingested.sample_name, karyotype, &ingested.data);
    let _ = meta.prune_orphaned_alleles(&engine, None)?;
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

/// Executes `warptile delete` (callset retraction and/or irreversible GDPR subject crypto-shredding,
/// sidecar scrubbing, and unreferenced object GC).
///
/// # Errors
/// Returns [`CoreError::Codec`] if neither `--callset-id` nor `--shred-subject` was provided.
pub async fn run_delete(args: &DeleteArgs) -> Result<serde_json::Value, CoreError> {
    if args.callset_id.is_none() && args.shred_subject.is_none() {
        return Err(CoreError::Codec(
            "delete requires --callset-id and/or --shred-subject".to_owned(),
        ));
    }
    let state_root = args.access.local_state_root()?;
    let _lock = acquire_write_lock(&state_root)?;
    let (mut engine, mut meta, _keyring) = open_store_for_write(&args.access).await?;
    let mut deleted_callset = None;
    let mut shredded_subject = None;
    let mut newly_shredded = false;
    let mut gc_deleted_objects = 0_u64;

    if let Some(cid) = args.callset_id {
        engine.delete_callset(CallsetId(cid))?;
        deleted_callset = Some(cid);
    }
    let pruned_alleles = if let Some(sid) = args.shred_subject {
        let subject = GlobalSubjectId(sid);
        newly_shredded = engine.shred_and_scrub_subject(subject).await?;
        gc_deleted_objects = engine.gc_unreferenced_objects().await?;
        shredded_subject = Some(sid);
        meta.scrub_subject(&engine, subject)?
    } else {
        let _ = engine.flush().await?;
        meta.prune_orphaned_alleles(&engine, None)?
    };
    meta.save()?;

    Ok(json!({
        "status": "deleted",
        "deleted_callset_id": deleted_callset,
        "shredded_subject_id": shredded_subject,
        "newly_shredded": newly_shredded,
        "pruned_alleles": pruned_alleles,
        "gc_deleted_objects": gc_deleted_objects,
        "committed_seq": engine.current_snapshot().seq.0,
    }))
}

/// Executes `warptile annotate`, attaching canonical [`ConsequenceClass`] values 1:1 onto both
/// the catalog manifest `.wtl.ann` partition and sidecar [`warptile_stripe::AlleleAnnotationTable`]s.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::NotFound`] if target alleles cannot be resolved.
pub async fn run_annotate(args: &AnnotateArgs) -> Result<serde_json::Value, CoreError> {
    let state_root = args.access.local_state_root()?;
    let _lock = acquire_write_lock(&state_root)?;
    let (mut engine, meta, _keyring) = open_store_for_write(&args.access).await?;
    let targets = resolve_annotation_targets(args, &meta)?;
    let classes: Vec<ConsequenceClass> = args
        .consequence
        .iter()
        .copied()
        .map(ConsequenceClass::from)
        .collect();
    let consequence_set = ConsequenceSet::of(&classes);

    let mut annotated_uids = Vec::with_capacity(targets.len());
    for (uid, window) in targets {
        engine.set_allele_consequence_in_window(window, uid, consequence_set);
        let _row = meta.annotate_allele_in_window(window, uid, &classes)?;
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
    let state_root = args.access.local_state_root()?;
    let _lock = acquire_write_lock(&state_root)?;
    let (mut engine, _meta, _keyring) = open_store_for_write(&args.access).await?;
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
        for stripe in engine.known_stripes() {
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

async fn ingest_vcf_or_bcf_file(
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
    let ingested = ingest_vcf_or_bcf_path(
        &args.input,
        &options,
        &mut meta.headers,
        &mut meta.contigs,
        cryptor,
    )?;
    apply_modality_scope_and_qc(
        engine,
        &mut meta.contigs,
        params.modality,
        args.assay_scope.as_deref(),
        &args.site_qc_fail,
        &args.resolution_pass,
    )?;
    sync_contig_ploidy_kinds(engine, meta);
    for item in &ingested {
        engine.register_subject_karyotype(item.data.subject, params.karyotype);
    }
    let receipts = ingest_into_engine(engine, &ingested).await?;
    for item in &ingested {
        meta.index_capsule(&item.sample_name, params.karyotype, &item.data);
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
        "encrypted": cryptor.is_some(),
        "committed_seq": snapshot.seq.0,
        "callsets": summary,
    }))
}

async fn ingest_rgfa_file(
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

async fn ingest_gaf_file(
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

fn sync_contig_ploidy_kinds(engine: &mut WarptileEngine, meta: &StoreMeta) {
    for (contig_id, kind) in meta.contigs.ploidy_kind_map() {
        engine.set_contig_ploidy_kind(contig_id, kind);
    }
}

fn next_callset_id(engine: &WarptileEngine) -> u64 {
    engine
        .callsets()
        .map(|(c, _)| c.0)
        .max()
        .unwrap_or(0)
        .saturating_add(1)
}

fn resolve_ingest_format(explicit: IngestFormatArg, path: &std::path::Path) -> IngestFormatArg {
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
        let window = if let Some((contig, pos, _)) = allele_linear_locus(&uid) {
            WindowId::from_linear_pos(contig, pos).0
        } else if let Some(start_node) = allele_graph_snarl_node(&uid) {
            graph_snarl_window_pos(start_node).0
        } else {
            return Err(CoreError::InvalidAllele(
                "allele does not carry a linear, repeat, or graph-snarl anchor".to_owned(),
            ));
        };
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
        sites.retain(|s| s.alt_bases.eq_ignore_ascii_case(&want));
    }
    if sites.is_empty() {
        return Err(CoreError::NotFound(format!(
            "no alleles indexed at {contig_name}:{pos}"
        )));
    }
    let (window, _) = WindowId::from_linear_pos(contig, pos);
    Ok(sites.into_iter().map(|s| (s.allele_uid, window)).collect())
}
