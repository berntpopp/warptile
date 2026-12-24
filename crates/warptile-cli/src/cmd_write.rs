//! Write-path CLI command handlers: `init`, `ingest`, `replace`, `delete`, `annotate`, `compact`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::sync::Arc;

use serde_json::json;
use tracing::{info, warn};
use warptile_capsule::{CapsuleDiffer, FileEnvelopeKeyring, WarpCapsuleReader};
use warptile_catalog::{
    CallsetDescriptor, CallsetStatus, CompactionOptions, EngineConfig, WarptileEngine,
    allele_graph_snarl_node, allele_linear_locus, graph_snarl_window_pos,
};
use warptile_core::{
    CallsetId, CatalogEpochId, ConsequenceClass, ConsequenceSet, CoordSystemDigest, CoreError,
    EnvelopeCryptor, GlobalSubjectId, ModalitySlot, PartitionKind, SexKaryotype, StorageProfile,
    SubjectStripeId, WindowId,
};
use warptile_io::{
    IngestedCallset, SiteList, VcfIngestOptions, decode_uid_hex, encode_uid_hex,
    ingest_vcf_or_bcf_path, into_callset_submission,
};

use crate::args::{
    AnnotateArgs, CapsuleModeArg, CompactArgs, DeleteArgs, IngestArgs, IngestFormatArg, InitArgs,
    ReplaceArgs,
};
use crate::cmd_ingest::{
    ResolvedIngestParams, ingest_gaf_file, ingest_rgfa_file, ingest_vcf_or_bcf_file, report_notes,
    resolve_ingest_format,
};
use crate::count_basis::warn_before_ingest;
use crate::erasure::{self, PendingErasure, Replacement};
use crate::store_meta::{
    StoreMeta, acquire_write_lock, open_keyring_for_read, open_keyring_for_write,
};
use crate::store_open::{
    coord_system_of, existing_manifest, finish_pending_erasure, open_store_for_write,
    open_store_for_write_mode, require_store, settle_coord_system,
};
pub use crate::store_open::{open_store_for_query, open_store_for_read};

/// Executes `warptile init`.
///
/// # Errors
/// Returns storage, lock, keyring, or catalog bootstrap errors.
pub async fn run_init(args: &InitArgs) -> Result<serde_json::Value, CoreError> {
    let existing = existing_manifest(&args.access).await?;
    let requested = args.profile.map(StorageProfile::from);
    let (profile, epoch) = if let Some(manifest) = &existing {
        let current = manifest.storage_profile;
        if let Some(other) = requested.filter(|p| *p != current) {
            return Err(CoreError::Codec(format!(
                "store {} already exists with profile {}; init cannot change it to {}",
                args.access.store,
                current.as_str(),
                other.as_str()
            )));
        }
        if let Some(other) = args.epoch.filter(|e| *e != manifest.epoch.0) {
            return Err(CoreError::Codec(format!(
                "store {} already exists with epoch {}; init cannot change it to {other}",
                args.access.store, manifest.epoch.0
            )));
        }
        (current, manifest.epoch.0)
    } else {
        (
            requested.unwrap_or(StorageProfile::ClinicalDual),
            args.epoch.unwrap_or(0),
        )
    };
    let state_root = args.access.local_state_root()?;
    fs::create_dir_all(&state_root)
        .map_err(|e| CoreError::Storage(format!("create state {}: {e}", state_root.display())))?;
    let _lock = acquire_write_lock(&state_root)?;
    if existing.is_some() {
        finish_pending_erasure(&args.access).await?;
    }
    let meta = StoreMeta::load_or_init(&state_root)?;
    let keyring = if profile.is_locus_only() && args.access.keyring.is_none() {
        open_keyring_for_read(&args.access)?
    } else {
        open_keyring_for_write(&args.access)?
    };
    let config = EngineConfig {
        epoch: CatalogEpochId(epoch),
        contig_kinds: meta.contigs.ploidy_kind_map(),
        storage_profile: profile,
        ..EngineConfig::default()
    };
    let mut engine = WarptileEngine::open_uri(&args.access.store, config).await?;
    engine.set_storage_profile(profile);
    if args.coord_system.is_some() {
        settle_coord_system(&mut engine, &meta, args.coord_system.as_deref())?;
    }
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
        "status": if existing.is_some() { "already_initialized" } else { "initialized" },
        "store": args.access.store,
        "local_state_dir": state_root.display().to_string(),
        "epoch": epoch,
        "storage_profile": profile.as_str(),
        "coord_system": engine.coord_system(),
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
    if storage_profile != engine.storage_profile() {
        // The profile describes how to read every callset in the store, not only the new ones.
        if engine.callsets().next().is_some() {
            return Err(CoreError::Codec(format!(
                "store {} already holds callsets with profile {}; --profile {} needs a new store",
                args.access.store,
                engine.storage_profile().as_str(),
                storage_profile.as_str()
            )));
        }
        engine.set_storage_profile(storage_profile);
    }
    settle_coord_system(&mut engine, &meta, args.coord_system.as_deref())?;
    warn_before_ingest(&engine);
    let format = resolve_ingest_format(args.format, &args.input);
    if args.samples.is_some() && matches!(format, IngestFormatArg::Rgfa | IngestFormatArg::Gaf) {
        return Err(CoreError::Codec(
            "--samples applies to VCF and BCF input only".to_owned(),
        ));
    }
    let cryptor_ref: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    let params = ResolvedIngestParams {
        callset_id: CallsetId(args.callset_id.unwrap_or_else(|| next_callset_id(&engine))),
        modality: ModalitySlot::from(args.modality),
        partition: PartitionKind::from(args.partition),
        mode: CapsuleModeArg::resolve(args.mode, storage_profile),
        karyotype: SexKaryotype::from(args.karyotype),
        storage_profile,
    };
    match format {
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
    require_store(&args.access).await?;
    let state_root = args.access.local_state_root()?;
    let _lock = acquire_write_lock(&state_root)?;
    let (mut engine, mut meta, keyring) = open_store_for_write(&args.access).await?;
    let cryptor_ref: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    settle_coord_system(&mut engine, &meta, args.coord_system.as_deref())?;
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
        coord_system: CoordSystemDigest::from_descriptor(coord_system_of(&engine)),
        base_callset_id: CallsetId(args.new_callset_id),
        base_subject_id: old_desc.subject,
        subject_overrides: BTreeMap::new(),
        catalog_epoch: engine.staged_snapshot().epoch,
        modality: old_desc.modality,
        mode: CapsuleModeArg::resolve(args.mode, storage_profile),
        partition: old_desc.partition,
        min_dp: engine.staged_snapshot().policy.min_dp,
        // Only capsules keep it.
        strip_cohort_info: storage_profile.is_locus_only(),
        storage_profile,
        notes: Arc::default(),
    };
    let cap_cryptor = cryptor_ref.filter(|_| !storage_profile.is_locus_only());
    let ingested_list = ingest_vcf_or_bcf_path(
        &args.input,
        &options,
        &mut meta.headers,
        &mut meta.contigs,
        cap_cryptor,
    )?;
    let [ingested]: [IngestedCallset; 1] = ingested_list.try_into().map_err(|list: Vec<_>| {
        CoreError::Codec(format!(
            "replace needs an input with exactly one sample, {} has {}",
            args.input.display(),
            list.len()
        ))
    })?;
    if engine.callset(ingested.data.callset_id).is_some() {
        return Err(CoreError::Storage(format!(
            "callset {} is already registered; nothing was replaced",
            args.new_callset_id
        )));
    }
    let renames = check_sample_name(&mut meta, &old_desc, &ingested, args)?;

    warn_before_ingest(&engine);
    let differ_events_opt = if let Some(ref old_bytes) = old_capsule_bytes {
        let old_reader = WarpCapsuleReader::open(old_bytes, cryptor_ref)?;
        let new_reader = WarpCapsuleReader::open(&ingested.capsule_bytes, cap_cryptor)?;
        count_diff_events(&meta, &old_reader, &new_reader)?
    } else {
        None
    };
    sync_contig_ploidy_kinds(&mut engine, &meta);
    drop(old_capsule_bytes);
    let stars = meta
        .site_lists()
        .star_sites(&engine, cryptor_ref, &[old_id])
        .await?;
    let mut erasure = PendingErasure::plan(&engine, &meta, [old_desc.subject].into(), None, stars)?;
    erasure.replacement = Some(plan_replacement(&meta, &ingested, renames));
    erasure.save(&state_root)?;
    // Contig ids, header and sites go to disk before the engine commits the callset using them, the
    // sample name after it.
    meta.index_capsule(&ingested.data);
    meta.save()?;
    let new_id = ingested.data.callset_id;
    let mut sub = into_callset_submission(ingested);
    if storage_profile.is_locus_only() {
        sub.capsule_bytes = Vec::new();
    }
    let receipt = engine.replace_callset(old_id, sub).await?;
    let snapshot = engine.flush().await?;
    erasure.finish(&args.access, &engine, &mut meta)?;
    let differ_events = differ_events_opt.unwrap_or_else(|| {
        receipt
            .added_events
            .saturating_add(receipt.retracted_events)
    });
    let mut report = json!({
        "status": "replaced",
        "old_callset_id": old_id.0,
        "new_callset_id": new_id.0,
        "differ_events": differ_events,
        "added_events": receipt.added_events,
        "retracted_events": receipt.retracted_events,
        "committed_seq": snapshot.seq.0,
    });
    report_notes(&options, &mut report);
    Ok(report)
}

/// What changes in the metadata files once `new` is committed.
fn plan_replacement(meta: &StoreMeta, new: &IngestedCallset, renames: bool) -> Replacement {
    let mut added: BTreeSet<_> = new.data.records.iter().map(|r| r.allele_uid).collect();
    for listed in meta.listed_among(&added) {
        added.remove(&listed);
    }
    Replacement {
        callset: new.data.callset_id,
        subject: new.data.subject,
        sample_name: new.sample_name.clone(),
        renames,
        added,
    }
}

/// Refuses to replace a callset by one of another sample, unless `args` allow it. Returns whether
/// the sample gets another name.
fn check_sample_name(
    meta: &mut StoreMeta,
    old: &CallsetDescriptor,
    new: &IngestedCallset,
    args: &ReplaceArgs,
) -> Result<bool, CoreError> {
    meta.ensure_samples_loaded()?;
    let known = meta.samples.get(&old.subject.0);
    let Some(known) = known.filter(|k| k.sample_name != new.sample_name) else {
        return Ok(false);
    };
    if args.allow_sample_rename {
        return Ok(true);
    }
    Err(CoreError::Codec(format!(
        "callset {} is of sample {:?}, but {} has sample {:?}; nothing was replaced. Give \
         --allow-sample-rename if this is the same person",
        args.old_callset_id,
        known.sample_name,
        args.input.display(),
        new.sample_name
    )))
}

/// Number of events that turn the old callset into the new one; `None` if the old capsule does not
/// tell which sites its hom-ref runs apply to.
fn count_diff_events(
    meta: &StoreMeta,
    old: &WarpCapsuleReader<'_>,
    new: &WarpCapsuleReader<'_>,
) -> Result<Option<u64>, CoreError> {
    let events = if let Some(calls) = old.site_calls() {
        let list = meta.site_lists().read(calls.list_id())?;
        let old = SiteList::open(&list)?.expand_runs(&old.read_all()?)?;
        CapsuleDiffer::diff_replace(&old, &new.read_all()?)?
    } else {
        let data = old.read_all()?;
        if data.ref_blocks.iter().any(|b| b.attrs.sites_only) {
            return Ok(None);
        }
        CapsuleDiffer::diff_readers(old, new)?
    };
    Ok(Some(u64::try_from(events.len()).unwrap_or(u64::MAX)))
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
    require_store(&args.access).await?;
    let state_root = args.access.local_state_root()?;
    let _lock = acquire_write_lock(&state_root)?;
    let (mut engine, mut meta, keyring) = open_store_for_write(&args.access).await?;
    let cryptor_ref: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    if let Some(subject) = args.shred_subject.map(GlobalSubjectId) {
        // Shredding again is allowed, for example after an interrupted run.
        let shredded = engine
            .staged_snapshot()
            .shredded_subjects
            .contains(&subject)
            || cryptor_ref.is_some_and(|c| c.is_shredded(subject));
        if !shredded && engine.callsets().all(|(_, c)| c.subject != subject) {
            return Err(CoreError::NotFound(format!("subject {}", subject.0)));
        }
    }

    let affected_cids = collect_affected_callset_ids(&engine, args);
    let stars = meta
        .site_lists()
        .star_sites(&engine, cryptor_ref, &affected_cids)
        .await?;
    let shred = args.shred_subject.map(GlobalSubjectId);
    let subjects = affected_cids
        .iter()
        .filter_map(|&cid| engine.callset(cid))
        .map(|c| c.subject)
        .chain(shred)
        .collect();
    let erasure = PendingErasure::plan(&engine, &meta, subjects, shred, stars)?;
    erasure.save(&state_root)?;

    let removal_state = |engine: &WarptileEngine| {
        let status = |cid: &CallsetId| engine.callset(*cid).map(|c| c.status);
        let shredded = &engine.staged_snapshot().shredded_subjects;
        (
            affected_cids.iter().map(status).collect::<Vec<_>>(),
            shred.is_some_and(|s| shredded.contains(&s)),
        )
    };
    let before = removal_state(&engine);
    let removed = remove_from_engine(&mut engine, args, &erasure).await;
    if removed.is_err() && removal_state(&engine) == before {
        // The engine refused before it removed anything. After any later error the removal may be in
        // the log or in a manifest, so the record stays.
        erasure::clear(&state_root)?;
    }
    let (newly_shredded, gc_deleted_objects) = removed?;
    let pruned_alleles = erasure.finish(&args.access, &engine, &mut meta)?;
    if newly_shredded {
        // The rewritten windows lost their summaries.
        refresh_summaries(&mut engine, &meta).await;
    }

    Ok(json!({
        "status": "deleted",
        "deleted_callset_id": args.callset_id,
        "shredded_subject_id": args.shred_subject,
        "newly_shredded": newly_shredded,
        "pruned_alleles": pruned_alleles,
        "gc_deleted_objects": gc_deleted_objects,
        "committed_seq": engine.current_snapshot().seq.0,
    }))
}

/// Removes the callset and the subject named by `args` and commits. Returns whether the subject was
/// newly shredded, and the number of deleted objects.
async fn remove_from_engine(
    engine: &mut WarptileEngine,
    args: &DeleteArgs,
    erasure: &PendingErasure,
) -> Result<(bool, u64), CoreError> {
    if let Some(cid) = args.callset_id {
        engine.delete_callset(CallsetId(cid))?;
    }
    let Some(subject) = erasure.shred else {
        engine.flush().await?;
        return Ok((false, 0));
    };
    erasure.stage_annotation_removal(engine)?;
    let report = engine.shred_and_scrub_subject_detailed(subject).await?;
    Ok((report.newly_shredded, report.gc_deleted_objects))
}

/// Executes `warptile annotate`, attaching canonical [`ConsequenceClass`] values 1:1 onto both
/// the catalog manifest `.wtl.ann` partition and sidecar [`warptile_stripe::AlleleAnnotationTable`]s.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::NotFound`] if target alleles cannot be resolved.
pub async fn run_annotate(args: &AnnotateArgs) -> Result<serde_json::Value, CoreError> {
    require_store(&args.access).await?;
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
    require_store(&args.access).await?;
    let state_root = args.access.local_state_root()?;
    let _lock = acquire_write_lock(&state_root)?;
    let (mut engine, meta, _keyring) = open_store_for_write(&args.access).await?;
    // Changes replayed from the WAL of an interrupted writer become part of the snapshot.
    engine.flush().await?;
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
    // Stores of older versions get summaries, and the site format these are matched with.
    meta.save()?;
    refresh_summaries(&mut engine, &meta).await;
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

/// Stores the summaries that `query --mode summary` reads instead of genotypes. They only save time
/// and the change before them is committed, so a failure is a warning.
pub(crate) async fn refresh_summaries(engine: &mut WarptileEngine, meta: &StoreMeta) {
    if let Err(e) = engine
        .refresh_window_summaries(&|window| meta.alleles_in(window))
        .await
    {
        warn!("window summaries were not written, region summaries will be slower: {e}");
    }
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
