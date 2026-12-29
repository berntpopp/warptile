//! Write-path CLI command handlers: `init`, `ingest`, `replace`, `delete`, `compact`.

use std::collections::BTreeSet;
use std::fs;
use std::sync::Arc;

use rayon::prelude::*;
use serde_json::json;
use tracing::{info, warn};
use warptile_capsule::{CapsuleMode, FileEnvelopeKeyring};
use warptile_catalog::{CallsetStatus, CompactionOptions, EngineConfig, WarptileEngine};
use warptile_core::{
    CallsetId, CatalogEpochId, CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot,
    PartitionKind, SexKaryotype, StorageProfile, SubjectStripeId, VariantClass, WindowId,
};

use crate::args::{
    CapsuleModeArg, CompactArgs, DeleteArgs, IngestArgs, IngestFormatArg, InitArgs, StoreAccessArgs,
};
use crate::cleanup;
use crate::cmd_analytics::set;
use crate::cmd_ingest::{
    ResolvedIngestParams, ingest_gaf_file, ingest_rgfa_file, ingest_vcf_or_bcf_file,
    resolve_ingest_format,
};
use crate::count_basis::warn_before_ingest;
use crate::erasure::{self, PendingErasure};
use crate::ingest_versions;
use crate::sample_values;
use crate::shared_state::{NameOptions, changing, changing_names};
use crate::slot_capsule::{Lists, SlotCapsule};
use crate::store_meta::{StoreMeta, open_keyring_for_read, open_keyring_for_write};
use crate::store_open::{
    WriteMode, existing_manifest, finish_pending_erasure, open_engine, open_store_for_few,
    open_store_for_write, open_store_for_write_mode, require_store, settle_coord_system,
};
pub use crate::store_open::{open_store_for_query, open_store_for_read};
use crate::versions::{CapsuleSource, CarriedSites};

/// Executes `warptile init`.
///
/// # Errors
/// Returns storage, lock, keyring, or catalog bootstrap errors.
pub async fn run_init(args: &InitArgs) -> Result<serde_json::Value, CoreError> {
    let options = NameOptions {
        share: args.share_names,
        adopt_local: args.adopt_local_names,
    };
    changing_names(&args.access, options, Box::pin(init(args))).await
}

async fn init(args: &InitArgs) -> Result<serde_json::Value, CoreError> {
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
    if existing.is_some() {
        finish_pending_erasure(&args.access).await?;
    }
    let mut meta = StoreMeta::load_for_change(&state_root)?;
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
    let mut engine = open_engine(&args.access, config).await?;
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
    cleanup::after_change(&mut engine, &args.access).await;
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
    changing(&args.access, Box::pin(ingest(args))).await
}

async fn ingest(args: &IngestArgs) -> Result<serde_json::Value, CoreError> {
    if args.input_list.is_some() || args.input.len() > 1 {
        return Box::pin(crate::cmd_ingest_multi::ingest_vcf_list(args)).await;
    }
    let input_path = args.input_path()?;
    let profile_override = args.profile.map(StorageProfile::from);
    let mode = WriteMode {
        bulk_load: args.bulk_load,
        few_people: !args.keep_current && !args.make_current,
    };
    let (mut engine, mut meta, keyring) =
        open_store_for_write_mode(&args.access, mode, profile_override).await?;
    let storage_profile = settle_ingest_profile(&mut engine, &args.access.store, profile_override)?;
    meta.site_lists().remove_interrupted(&engine)?;
    let format = resolve_ingest_format(args.format, input_path);
    if args.keep_current || args.make_current {
        ingest_versions::check_possible(format)?;
    }
    let only_adds = args.bulk_load
        && !args.keep_current
        && !args.make_current
        && !matches!(format, IngestFormatArg::Rgfa | IngestFormatArg::Gaf)
        && engine.coord_system().is_some();
    if args.make_current && storage_profile.is_locus_only() {
        meta.ensure_alleles_loaded()?;
    }
    if only_adds {
        meta.set_only_adds();
    }
    settle_coord_system(&mut engine, &meta, args.coord_system.as_deref())?;
    warn_before_ingest(&engine);
    let of_vcf = [
        ("--samples", args.samples.is_some()),
        ("--reference", args.reference.is_some()),
        ("--dosages", args.dosages),
        ("--region", !args.regions.is_empty()),
    ];
    if let Some((option, _)) = of_vcf.iter().find(|(_, given)| *given)
        && matches!(format, IngestFormatArg::Rgfa | IngestFormatArg::Gaf)
    {
        return Err(CoreError::Codec(format!(
            "{option} applies to VCF and BCF input only"
        )));
    }
    let cryptor_ref: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    let params = ResolvedIngestParams {
        callset_id: CallsetId(args.callset_id.unwrap_or_else(|| next_callset_id(&engine))),
        modality: ModalitySlot::from(args.modality),
        partition: PartitionKind::from(args.partition),
        mode: if args.keep_current || args.make_current {
            // The callsets are to be exchanged later, for which rounded values are not enough.
            args.mode.map_or(CapsuleMode::LosslessClinical, Into::into)
        } else {
            CapsuleModeArg::resolve(args.mode, storage_profile)
        },
        karyotype: SexKaryotype::from(args.karyotype),
        storage_profile,
    };
    let mut report = match format {
        IngestFormatArg::Rgfa => {
            ingest_rgfa_file(&mut engine, &mut meta, cryptor_ref, args, params).await
        }
        IngestFormatArg::Gaf => {
            ingest_gaf_file(&mut engine, &mut meta, cryptor_ref, args, params).await
        }
        IngestFormatArg::Bgen | IngestFormatArg::Pgen => {
            crate::cmd_ingest_dosage::ingest_imputed_file(
                &mut engine,
                &mut meta,
                cryptor_ref,
                args,
                params,
                format,
            )
            .await
        }
        IngestFormatArg::Auto | IngestFormatArg::Vcf | IngestFormatArg::Bcf => {
            ingest_vcf_or_bcf_file(&mut engine, &mut meta, cryptor_ref, args, params).await
        }
    }?;
    if let Some(values) = sample_values::settle(&engine, &mut meta)? {
        set(&mut report, "sample_values", values);
    }
    cleanup::after_change(&mut engine, &args.access).await;
    Ok(report)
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
    changing(&args.access, Box::pin(delete(args))).await
}

async fn delete(args: &DeleteArgs) -> Result<serde_json::Value, CoreError> {
    let state_root = args.access.local_state_root()?;
    let (mut engine, mut meta, keyring) = open_store_for_few(&args.access).await?;
    let cryptor_ref: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    if let Some(subject) = args.shred_subject.map(GlobalSubjectId) {
        // Shredding again is allowed, for example after an interrupted run.
        let shredded = engine
            .staged_snapshot()
            .shredded_subjects
            .contains(&subject)
            || cryptor_ref.is_some_and(|c| c.is_shredded(subject));
        if !shredded && engine.callsets_for_subject(subject).is_empty() {
            engine.partitions().callsets.ensure_read()?;
            return Err(CoreError::NotFound(format!("subject {}", subject.0)));
        }
    }

    let affected_cids = collect_affected_callset_ids(&engine, args);
    let stars = meta
        .site_lists()
        .star_sites(&engine, cryptor_ref, &affected_cids)
        .await?;
    let shred = args.shred_subject.map(GlobalSubjectId);
    let subjects: BTreeSet<GlobalSubjectId> = affected_cids
        .iter()
        .filter_map(|&cid| engine.callset(cid))
        .map(|c| c.subject)
        .chain(shred)
        .collect();
    let touched_stripes = stripes_of(subjects.iter().copied());
    let mut erasure = PendingErasure::plan(&engine, &meta, subjects, shred, stars)?;
    add_deleted_named(&mut erasure, &engine, &meta, &affected_cids, shred).await?;
    let set_aside = |id: &CallsetId| engine.callset(*id).is_some_and(|c| c.status.is_set_aside());
    erasure.purge = args.callset_id.map(CallsetId).filter(set_aside);
    let mut sites = CarriedSites::default();
    let mut capsules = CapsuleSource::new(&engine, &meta);
    let mut lists = Lists::new(&engine, meta.name_lists());
    for id in affected_cids.iter().filter(|id| set_aside(id)) {
        // The alleles of the current callset are planned from the tiles.
        let collected = if !engine.storage_profile().is_locus_only() {
            capsules.with(*id, |stored| sites.collect(stored)).await
        } else if engine.callset(*id).is_some_and(|c| c.location.is_some()) {
            match SlotCapsule::read(&engine, &mut lists, *id).await {
                Ok(capsule) => capsule.carried(&engine, *id).map(|s| sites.extend(s)),
                Err(e) => Err(e),
            }
        } else {
            // It was replaced without being kept.
            Ok(())
        };
        match collected {
            // A key may be destroyed already when an erasure is repeated.
            Err(e) if shred.is_none() => return Err(e),
            _ => {}
        }
    }
    drop(capsules);
    erasure.sites = sites.into_sorted();
    engine.partitions().callsets.ensure_read()?;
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
    let removed = remove_from_engine(&mut engine, &mut meta, args, &erasure).await;
    if removed.is_err() && removal_state(&engine) == before {
        // The engine refused before it removed anything. After any later error the removal may be in
        // the log or in a manifest, so the record stays.
        erasure::clear(&state_root)?;
    }
    let (newly_shredded, gc_deleted_objects) = removed?;
    let erases = erasure.shred.is_some() || erasure.purge.is_some();
    let pruned_alleles = erasure.finish(&args.access, &mut engine, &mut meta).await?;
    crate::store_meta_catalog::reconcile_after_erasure_if_unified(&mut engine, &mut meta).await?;
    if !erases {
        refresh_summaries_for_stripes(&mut engine, &meta, Some(&touched_stripes)).await;
    }
    cleanup::after_change(&mut engine, &args.access).await;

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

async fn add_deleted_named(
    erasure: &mut PendingErasure,
    engine: &WarptileEngine,
    meta: &StoreMeta,
    affected_cids: &[CallsetId],
    shred: Option<GlobalSubjectId>,
) -> Result<(), CoreError> {
    if engine.storage_profile().is_locus_only() {
        return Ok(());
    }
    let active_deleted_cids: Vec<CallsetId> = affected_cids
        .iter()
        .copied()
        .filter(|id| {
            engine
                .callset(*id)
                .is_some_and(|c| c.status == CallsetStatus::Active)
        })
        .collect();
    if active_deleted_cids.is_empty() {
        return Ok(());
    }
    // When an erasure is repeated after a crash, a shredded subject's key may already be gone.
    match erasure
        .add_named_by_deleted(engine, meta, &active_deleted_cids)
        .await
    {
        Err(e) if shred.is_none() => Err(e),
        Ok(()) | Err(_) => Ok(()),
    }
}

/// Removes the callset and the subject named by `args` and commits. Returns whether the subject was
/// newly shredded, and the number of deleted objects.
async fn remove_from_engine(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    args: &DeleteArgs,
    erasure: &PendingErasure,
) -> Result<(bool, u64), CoreError> {
    let mut purged_objects = 0;
    if let Some(callset) = erasure.purge {
        purged_objects = engine.purge_callset(callset).await?;
    } else if let Some(cid) = args.callset_id {
        engine.delete_callset(CallsetId(cid))?;
    }
    let Some(subject) = erasure.shred else {
        engine.flush().await?;
        return Ok((false, purged_objects));
    };
    // Alleles of callsets that were set aside may have other carriers, see `PendingErasure::finish`.
    engine.stage_annotation_removal(&erasure.alleles)?;
    crate::store_meta_catalog::remove_erased_alleles_if_unified(engine, meta, &erasure.alleles)?;
    let alleles = meta.window_alleles()?;
    let listed = |window| alleles.of(window).unwrap_or_default();
    let report = engine
        .shred_and_scrub_with_summaries(subject, &listed)
        .await?;
    let objects = report.gc_deleted_objects.saturating_add(purged_objects);
    Ok((report.newly_shredded, objects))
}

/// Executes `warptile compact` on eligible (`>= 5%` tombstone) or specified stripes.
///
/// # Errors
/// Propagates compaction or manifest commit errors.
pub async fn run_compact(args: &CompactArgs) -> Result<serde_json::Value, CoreError> {
    require_store(&args.access).await?;
    changing(&args.access, Box::pin(compact(args))).await
}

async fn compact(args: &CompactArgs) -> Result<serde_json::Value, CoreError> {
    let (mut engine, mut meta, _keyring) = open_store_for_write(&args.access).await?;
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
    crate::store_meta_catalog::reconcile_after_erasure_if_unified(&mut engine, &mut meta).await?;
    refresh_summaries(&mut engine, &meta).await;
    let cleaned = cleanup::everything(&mut engine, &args.access).await?;
    let summary: Vec<serde_json::Value> = results
        .iter()
        .map(|r| {
            json!({
                "stripe": r.stripe.0,
                "generation": r.generation,
                "tombstone_ratio_before": r.tombstone_ratio_before,
                "forced": r.forced,
                "purged_subjects": r.purged_subjects.len(),
            })
        })
        .collect();
    Ok(json!({
        "status": "compacted",
        "compacted_stripes": summary,
        "cleanup": cleaned,
        "committed_seq": engine.current_snapshot().seq.0,
    }))
}

/// Stages site-index changes before a local commit (so concurrent readers do not see uncommitted
/// `AC=0, AN=0` sites), or persists `alleles.wmeta` immediately on `gs://` so
/// `CommitGuard::before_commit` publishes it before the manifest.
///
/// # Errors
/// Returns storage or encoding errors.
pub(crate) fn prepare_sites_for_commit(
    access: &StoreAccessArgs,
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<(), CoreError> {
    crate::store_meta_catalog::sync_store_meta_if_unified(engine, meta)?;
    if access.is_remote()? {
        meta.save_sites()
    } else {
        meta.stage_pending_sites(&engine.current_snapshot())
    }
}

/// Persists staged local site-index changes into `alleles.wmeta` immediately after the catalog
/// manifest commits, and deletes `pending_sites.wmeta`.
///
/// # Errors
/// Returns storage or encoding errors.
pub(crate) fn finish_sites_after_commit(
    access: &StoreAccessArgs,
    meta: &mut StoreMeta,
) -> Result<(), CoreError> {
    if access.is_remote()? {
        Ok(())
    } else {
        meta.commit_staged_sites()
    }
}

/// Stripes containing `subjects`.
pub(crate) fn stripes_of(
    subjects: impl IntoIterator<Item = GlobalSubjectId>,
) -> BTreeSet<SubjectStripeId> {
    subjects
        .into_iter()
        .filter_map(|subject| subject.stripe_id().ok())
        .collect()
}

/// Stores the summaries that `query --mode summary` reads instead of genotypes. They only save time
/// and the change before them is committed, so a failure is a warning.
pub(crate) async fn refresh_summaries(engine: &mut WarptileEngine, meta: &StoreMeta) {
    refresh_summaries_for_stripes(engine, meta, None).await;
}

/// Like [`refresh_summaries`], restricting the outdated-summary scan to windows of `stripes` when
/// given (plus windows whose site index changed).
pub(crate) async fn refresh_summaries_for_stripes(
    engine: &mut WarptileEngine,
    meta: &StoreMeta,
    stripes: Option<&BTreeSet<SubjectStripeId>>,
) {
    if let Err(e) = write_summaries(engine, meta, stripes).await {
        warn!("window summaries were not written, region summaries will be slower: {e}");
    }
}

async fn write_summaries(
    engine: &mut WarptileEngine,
    meta: &StoreMeta,
    stripes: Option<&BTreeSet<SubjectStripeId>>,
) -> Result<u64, CoreError> {
    let alleles = meta.window_alleles()?;
    // A summary for other alleles than the store lists is not used, so this needs no error.
    let listed = |window| alleles.of(window).unwrap_or_default();
    let mut outdated: BTreeSet<WindowId> = BTreeSet::new();
    if !meta.only_adds() {
        // The identifiers of the alleles are not needed to find out that a summary is up to date.
        let is_outdated = |window: &WindowId| {
            let summary = engine.window_summary(*window, VariantClass::Snv);
            let listed = alleles.digest_of(*window);
            !matches!((summary, listed), (Ok(Some(summary)), Ok(listed)) if summary.covers(&listed))
        };
        let windows: BTreeSet<WindowId> = match stripes {
            Some(stripes) => stripes
                .iter()
                .flat_map(|stripe| engine.partitions().compacted_windows_of_stripe(*stripe))
                .collect(),
            None => engine
                .partitions()
                .super_tiles
                .keys()
                .map(|id| id.window)
                .collect(),
        };
        outdated = windows.into_par_iter().filter(is_outdated).collect();
    }
    let is_changed = |window| outdated.contains(&window) || meta.has_changed_sites(window);
    engine
        .refresh_window_summaries_of(&is_changed, &listed)
        .await
}

/// [`refresh_summaries_for_stripes`] after callsets were added. The summaries stay usable if these
/// are the first ones of their subjects (`!is_known`) and no tile was rewritten.
pub(crate) async fn refresh_summaries_after_adding(
    engine: &mut WarptileEngine,
    meta: &StoreMeta,
    is_known: bool,
    stripes: Option<&BTreeSet<SubjectStripeId>>,
) {
    if is_known || engine.has_unsummarized_windows() {
        refresh_summaries_for_stripes(engine, meta, stripes).await;
    }
}

/// Whether the store has a callset of one of the `subjects`.
pub(crate) fn has_callset_of(
    engine: &WarptileEngine,
    subjects: impl IntoIterator<Item = GlobalSubjectId>,
) -> bool {
    let mut subjects = subjects.into_iter();
    subjects.any(|subject| !engine.callsets_for_subject(subject).is_empty())
}

pub(crate) fn sync_contig_ploidy_kinds(engine: &mut WarptileEngine, meta: &StoreMeta) {
    for (contig_id, kind) in meta.contigs.ploidy_kind_map() {
        engine.set_contig_ploidy_kind(contig_id, kind);
    }
}

pub(crate) fn apply_scope_and_sync(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    args: &IngestArgs,
    modality: ModalitySlot,
) -> Result<(), CoreError> {
    crate::bed_qc::apply_modality_scope_and_qc(
        engine,
        &mut meta.contigs,
        modality,
        args.assay_scope.as_deref(),
        &args.site_qc_fail,
        &args.resolution_pass,
    )?;
    sync_contig_ploidy_kinds(engine, meta);
    Ok(())
}

pub(crate) fn settle_ingest_profile(
    engine: &mut WarptileEngine,
    store: &str,
    profile_override: Option<StorageProfile>,
) -> Result<StorageProfile, CoreError> {
    let profile = profile_override.unwrap_or_else(|| engine.storage_profile());
    if profile != engine.storage_profile() {
        if !engine.partitions().callsets.is_empty() {
            return Err(CoreError::Codec(format!(
                "store {store} already holds callsets with profile {}; --profile {} needs a new store",
                engine.storage_profile().as_str(),
                profile.as_str()
            )));
        }
        engine.set_storage_profile(profile);
    }
    Ok(profile)
}

pub(crate) fn next_callset_id(engine: &WarptileEngine) -> u64 {
    let last = engine.partitions().callsets.last_id();
    last.map_or(1, |id| id.0.saturating_add(1))
}

fn collect_affected_callset_ids(engine: &WarptileEngine, args: &DeleteArgs) -> Vec<CallsetId> {
    let mut cids = BTreeSet::new();
    if let Some(sid) = args.shred_subject {
        let subject = GlobalSubjectId(sid);
        cids.extend(
            engine
                .callsets_for_subject(subject)
                .into_iter()
                .filter(|id| {
                    engine.callset(*id).is_some_and(|desc| {
                        desc.status.is_set_aside()
                            || matches!(
                                desc.status,
                                CallsetStatus::Active | CallsetStatus::Shredded
                            )
                    })
                }),
        );
    }
    if let Some(cid) = args.callset_id {
        cids.insert(CallsetId(cid));
    }
    cids.into_iter().collect()
}
