//! Write-path CLI command handlers: `init`, `ingest`, `replace`, `delete`, `annotate`, `compact`.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::fs;
use std::sync::Arc;

use serde_json::json;
use tracing::info;
use warptile_capsule::{CapsuleDiffer, CapsuleMode, FileEnvelopeKeyring, WarpCapsuleReader};
use warptile_catalog::{
    CallsetStatus, CompactionOptions, EngineConfig, WarptileEngine, allele_graph_snarl_node,
    allele_linear_locus, graph_snarl_window_pos,
};
use warptile_core::{
    AlleleUid, CallsetId, CatalogEpochId, ConsequenceClass, ConsequenceSet, CoordSystemDigest,
    CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot, PartitionKind, SexKaryotype,
    StorageProfile, SubjectStripeId, WindowId,
};
use warptile_io::{
    IngestedCallset, VcfIngestOptions, decode_uid_hex, encode_uid_hex, ingest_vcf_or_bcf_path,
    to_callset_submission,
};

use crate::args::{
    AnnotateArgs, CompactArgs, DeleteArgs, IngestArgs, IngestFormatArg, InitArgs, ReplaceArgs,
    StoreAccessArgs,
};
use crate::cmd_ingest::{
    ResolvedIngestParams, ingest_gaf_file, ingest_rgfa_file, ingest_vcf_or_bcf_file,
    resolve_ingest_format,
};
use crate::store_meta::{
    StoreMeta, acquire_write_lock, open_keyring_for_read, open_keyring_for_write,
};
use crate::store_meta_bin::record_is_indexable;

/// Return tuple when opening a local Warptile store (`engine`, `sidecar_meta`, `optional_keyring`).
pub type OpenedStore = (WarptileEngine, StoreMeta, Option<Arc<FileEnvelopeKeyring>>);

/// Opens a [`WarptileEngine`], [`StoreMeta`], and persistent [`FileEnvelopeKeyring`] for a
/// mutating CLI operation (local path, `file://`, or `gs://`).
///
/// # Errors
/// Propagates storage, keyring, catalog, or sidecar metadata errors.
pub async fn open_store_for_write(access: &StoreAccessArgs) -> Result<OpenedStore, CoreError> {
    open_store_for_write_mode(access, false, None).await
}

async fn open_store_for_write_mode(
    access: &StoreAccessArgs,
    bulk_load: bool,
    profile_override: Option<StorageProfile>,
) -> Result<OpenedStore, CoreError> {
    let state_root = access.local_state_root()?;
    let meta = StoreMeta::load_or_init(&state_root)?;
    let config = EngineConfig {
        contig_kinds: meta.contigs.ploidy_kind_map(),
        durable_wal: !bulk_load,
        max_wal_bytes: if bulk_load {
            u64::MAX
        } else {
            EngineConfig::default().max_wal_bytes
        },
        max_shard_entries: if bulk_load {
            usize::MAX
        } else {
            EngineConfig::default().max_shard_entries
        },
        ..EngineConfig::default()
    };
    let mut engine = WarptileEngine::open_uri(&access.store, config).await?;
    let effective_profile = profile_override.unwrap_or_else(|| engine.storage_profile());
    let keyring = if effective_profile.is_locus_only() && access.keyring.is_none() {
        open_keyring_for_read(access)?
    } else {
        open_keyring_for_write(access)?
    };
    if let Some(ref kr) = keyring {
        let dyn_cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
        engine.set_cryptor(Some(dyn_cryptor));
    }
    Ok((engine, meta, keyring))
}

/// Opens a [`WarptileEngine`], minimal [`StoreMeta`] (`contigs.json` only; alleles, headers, and
/// samples are lazily loaded on demand), and existing [`FileEnvelopeKeyring`] (if present) for a
/// read-only CLI operation (local path, `file://`, or `gs://`).
///
/// # Errors
/// Propagates storage, keyring, catalog, or sidecar metadata errors.
pub async fn open_store_for_read(access: &StoreAccessArgs) -> Result<OpenedStore, CoreError> {
    let state_root = access.local_state_root()?;
    let meta = StoreMeta::load_minimal(&state_root)?;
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

/// Opens a read-only query handle via [`WarptileEngine::open_readonly_uri`] (skipping `cs/`,
/// `pack/`, and `wal/` discovery) plus minimal [`StoreMeta`] (`contigs.json` only).
///
/// # Errors
/// Propagates storage, keyring, catalog, or sidecar metadata errors.
pub async fn open_store_for_query(access: &StoreAccessArgs) -> Result<OpenedStore, CoreError> {
    let state_root = access.local_state_root()?;
    let meta = StoreMeta::load_minimal(&state_root)?;
    let keyring = open_keyring_for_read(access)?;
    let config = EngineConfig {
        contig_kinds: meta.contigs.ploidy_kind_map(),
        ..EngineConfig::default()
    };
    let parsed_uri = warptile_catalog::StoreUri::parse(&access.store)?;
    let mut engine = WarptileEngine::open_readonly_uri(&parsed_uri, config).await?;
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
    let profile = StorageProfile::from(args.profile);
    let keyring = if profile.is_locus_only() && args.access.keyring.is_none() {
        open_keyring_for_read(&args.access)?
    } else {
        open_keyring_for_write(&args.access)?
    };
    let config = EngineConfig {
        epoch: CatalogEpochId(args.epoch),
        contig_kinds: meta.contigs.ploidy_kind_map(),
        storage_profile: profile,
        ..EngineConfig::default()
    };
    let mut engine = WarptileEngine::open_uri(&args.access.store, config).await?;
    engine.set_storage_profile(profile);
    if let Some(ref kr) = keyring {
        let dyn_cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
        engine.set_cryptor(Some(dyn_cryptor));
    }
    let snapshot = engine.flush().await?;
    meta.save()?;
    info!(
        store = %args.access.store,
        seq = snapshot.seq.0,
        profile = profile.as_str(),
        "initialized Warptile store"
    );
    Ok(json!({
        "status": "initialized",
        "store": args.access.store,
        "local_state_dir": state_root.display().to_string(),
        "epoch": args.epoch,
        "storage_profile": profile.as_str(),
        "encrypted": keyring.is_some(),
        "committed_seq": snapshot.seq.0,
    }))
}

/// Executes `warptile ingest` for `VCF`/`GVCF`/`BCF`, `rGFA`, or `GAF` inputs.
///
/// # Errors
/// Returns lock, parse, BED/QC, capsule, catalog, or storage errors.
pub async fn run_ingest(args: &IngestArgs) -> Result<serde_json::Value, CoreError> {
    let state_root = args.access.local_state_root()?;
    let _lock = acquire_write_lock(&state_root)?;
    let profile_override = args.profile.map(StorageProfile::from);
    let (mut engine, mut meta, keyring) =
        open_store_for_write_mode(&args.access, args.bulk_load, profile_override).await?;
    let storage_profile = profile_override.unwrap_or_else(|| engine.storage_profile());
    if profile_override.is_some() {
        engine.set_storage_profile(storage_profile);
    }
    let cryptor_ref: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    let params = ResolvedIngestParams {
        callset_id: CallsetId(args.callset_id.unwrap_or_else(|| next_callset_id(&engine))),
        modality: ModalitySlot::from(args.modality),
        partition: PartitionKind::from(args.partition),
        mode: CapsuleMode::from(args.mode),
        karyotype: SexKaryotype::from(args.karyotype),
        storage_profile,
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

/// Executes `warptile replace` (`v1 -> v2`) using streaming [`CapsuleDiffer::diff_readers`] when
/// Axis 1 capsules are retained, or direct locus-major replacement in locus-only stores.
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
    let storage_profile = engine.storage_profile();
    let old_capsule_bytes = if old_desc.location.is_some() {
        Some(engine.read_callset_capsule(old_id).await?)
    } else {
        None
    };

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
        strip_cohort_info: false,
        storage_profile,
    };
    let cap_cryptor = if storage_profile.is_locus_only() {
        None
    } else {
        cryptor_ref
    };
    let mut ingested_list = ingest_vcf_or_bcf_path(
        &args.input,
        &options,
        &mut meta.headers,
        &mut meta.contigs,
        cap_cryptor,
    )?;
    let ingested: IngestedCallset = ingested_list
        .drain(..)
        .next()
        .ok_or_else(|| CoreError::Codec("replacement input produced zero callsets".to_owned()))?;

    let (differ_events_opt, old_uids) = if let Some(ref old_bytes) = old_capsule_bytes {
        let old_reader = WarpCapsuleReader::open(old_bytes, cryptor_ref)?;
        let new_reader = WarpCapsuleReader::open(&ingested.capsule_bytes, cap_cryptor)?;
        let diff_events = CapsuleDiffer::diff_readers(&old_reader, &new_reader)?;
        let uids = collect_reader_allele_uids(&old_reader)?;
        (
            Some(u64::try_from(diff_events.len()).unwrap_or(u64::MAX)),
            Some(uids),
        )
    } else {
        (None, None)
    };
    sync_contig_ploidy_kinds(&mut engine, &meta);
    let mut sub = to_callset_submission(&ingested);
    if storage_profile.is_locus_only() {
        sub.capsule_bytes.clear();
    }
    let receipt = engine.replace_callset(old_id, sub).await?;
    let karyotype = engine.subject_karyotype(old_desc.subject);
    meta.index_capsule(&ingested.sample_name, karyotype, &ingested.data);
    let _ = meta.prune_candidate_alleles(&engine, old_uids.as_ref(), None)?;
    let snapshot = engine.flush().await?;
    meta.save()?;
    let differ_events = differ_events_opt.unwrap_or_else(|| {
        receipt
            .added_events
            .saturating_add(receipt.retracted_events)
    });
    Ok(json!({
        "status": "replaced",
        "old_callset_id": old_id.0,
        "new_callset_id": ingested.data.callset_id.0,
        "differ_events": differ_events,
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
    let (mut engine, mut meta, keyring) = open_store_for_write(&args.access).await?;
    let cryptor_ref: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);

    let will_inplace_scrub = args.callset_id.is_none()
        && args.shred_subject.is_some_and(|sid| {
            GlobalSubjectId(sid)
                .stripe_id()
                .is_ok_and(|st| engine.stripe_vector(st).is_some())
                && engine.inspect_summary().wal_entries == 0
        });
    let candidates = if will_inplace_scrub {
        None
    } else {
        let affected_cids = collect_affected_callset_ids(&engine, args);
        collect_callset_allele_uids(&engine, cryptor_ref, &affected_cids).await
    };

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
        let report = engine.shred_and_scrub_subject_detailed(subject).await?;
        newly_shredded = report.newly_shredded;
        gc_deleted_objects = report.gc_deleted_objects;
        let report_pruned = report.pruned_alleles;
        shredded_subject = Some(sid);
        if (will_inplace_scrub || !report_pruned.is_empty()) && args.callset_id.is_none() {
            if engine.known_stripes().len() <= 1 || report_pruned.is_empty() {
                meta.scrub_subject_with_pruned_alleles(subject, &report_pruned)?
            } else {
                let cand_set: HashSet<AlleleUid> = report_pruned.into_iter().collect();
                meta.scrub_subject_with_candidates(&engine, subject, Some(&cand_set))?
            }
        } else {
            match candidates.as_ref() {
                Some(cands) => meta.scrub_subject_with_candidates(&engine, subject, Some(cands))?,
                None => meta.scrub_subject(&engine, subject)?,
            }
        }
    } else {
        let _ = engine.flush().await?;
        match candidates.as_ref() {
            Some(cands) => meta.prune_candidate_alleles(&engine, Some(cands), None)?,
            None => meta.prune_orphaned_alleles(&engine, None)?,
        }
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

pub(crate) fn sync_contig_ploidy_kinds(engine: &mut WarptileEngine, meta: &StoreMeta) {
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
    let mut sites = meta.sites_at(contig, pos).to_vec();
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

fn collect_affected_callset_ids(engine: &WarptileEngine, args: &DeleteArgs) -> Vec<CallsetId> {
    let mut cids = BTreeSet::new();
    if let Some(sid) = args.shred_subject {
        let subject = GlobalSubjectId(sid);
        for (&cid, desc) in engine.callsets() {
            if desc.subject == subject
                && matches!(desc.status, CallsetStatus::Active | CallsetStatus::Shredded)
            {
                cids.insert(cid);
            }
        }
    }
    if let Some(cid) = args.callset_id {
        cids.insert(CallsetId(cid));
    }
    cids.into_iter().collect()
}

fn collect_reader_allele_uids(
    reader: &WarpCapsuleReader<'_>,
) -> Result<HashSet<AlleleUid>, CoreError> {
    let data = reader.read_all()?;
    let mut uids = HashSet::new();
    for rec in &data.records {
        if record_is_indexable(rec) {
            uids.insert(rec.allele_uid);
        }
    }
    Ok(uids)
}

async fn collect_callset_allele_uids(
    engine: &WarptileEngine,
    cryptor: Option<&dyn EnvelopeCryptor>,
    callset_ids: &[CallsetId],
) -> Option<HashSet<AlleleUid>> {
    let mut uids = HashSet::new();
    for &cid in callset_ids {
        let Ok(bytes) = engine.read_callset_capsule(cid).await else {
            return None;
        };
        let Ok(reader) = WarpCapsuleReader::open(&bytes, cryptor) else {
            return None;
        };
        let Ok(data) = reader.read_all() else {
            return None;
        };
        for rec in &data.records {
            if record_is_indexable(rec) {
                uids.insert(rec.allele_uid);
            }
        }
    }
    Some(uids)
}
