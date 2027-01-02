//! Write-path CLI command handlers: `init`, `ingest`, `replace`, `delete`, `compact`.

use std::collections::BTreeSet;
use std::fs;
use std::sync::Arc;

use serde_json::json;
use tracing::info;
use warptile_capsule::{CapsuleMode, FileEnvelopeKeyring};
use warptile_catalog::{
    CallsetStatus, CompactionOptions, EngineConfig, PlannedChange, WarptileEngine,
};
use warptile_core::{
    CallsetId, CatalogEpochId, CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot,
    PartitionKind, SexKaryotype, StorageProfile, SubjectStripeId,
};

use crate::args::{CapsuleModeArg, CompactArgs, DeleteArgs, IngestArgs, IngestFormatArg, InitArgs};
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
use crate::store_meta_catalog as meta_cat;
use crate::store_open::{
    WriteMode, existing_manifest, finish_pending_erasure, open_engine, open_store_for_few,
    open_store_for_write, open_store_for_write_mode, require_store, settle_coord_system,
};
pub use crate::store_open::{open_store_for_query, open_store_for_read};
use crate::store_prune::is_set_aside;
use crate::versions::{CapsuleSource, CarriedSites, plan_retire};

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

/// Refuses options that the import of `format` would silently ignore.
fn check_format_options(args: &IngestArgs, format: IngestFormatArg) -> Result<(), CoreError> {
    let options = [
        (
            "--sample-file",
            args.sample_file.is_some(),
            IngestFormatArg::Bgen,
        ),
        (
            "--bgen-alleles",
            args.bgen_alleles.is_some(),
            IngestFormatArg::Bgen,
        ),
        ("--rgfa", args.rgfa.is_some(), IngestFormatArg::Gaf),
        (
            "--reference-sample",
            args.reference_sample.is_some(),
            IngestFormatArg::Rgfa,
        ),
        ("--fasta", args.paf.fasta.is_some(), IngestFormatArg::Paf),
        (
            "--ref-fasta",
            args.paf.ref_fasta.is_some(),
            IngestFormatArg::Paf,
        ),
        (
            "--haplotype",
            args.paf.haplotype.is_some(),
            IngestFormatArg::Paf,
        ),
        (
            "--flagger-bed",
            args.paf.flagger_bed.is_some(),
            IngestFormatArg::Paf,
        ),
    ];
    match options
        .iter()
        .find(|(_, given, of)| *given && *of != format)
    {
        Some((option, _, of)) => Err(CoreError::Codec(format!(
            "{option} applies to {} input only",
            format!("{of:?}").to_uppercase()
        ))),
        None => Ok(()),
    }
}

async fn ingest(args: &IngestArgs) -> Result<serde_json::Value, CoreError> {
    let first = args.input.first();
    let format = first.map_or(args.format, |p| resolve_ingest_format(args.format, p));
    check_format_options(args, format)?;
    if args.input_list.is_some() || args.input.len() > 1 {
        return Box::pin(crate::cmd_ingest_multi::ingest_vcf_list(args)).await;
    }
    let profile_override = args.profile.map(StorageProfile::from);
    let mode = WriteMode {
        bulk_load: args.bulk_load,
        few_people: !args.keep_current && !args.make_current,
    };
    let (mut engine, mut meta, keyring) =
        open_store_for_write_mode(&args.access, mode, profile_override).await?;
    let storage_profile = settle_ingest_profile(&mut engine, &args.access.store, profile_override)?;
    meta.site_lists().remove_interrupted(&engine)?;
    if args.keep_current || args.make_current {
        if format == IngestFormatArg::Paf {
            return Err(CoreError::Codec(
                "--keep-current and --make-current are not supported for PAF assembly ingest"
                    .to_owned(),
            ));
        }
        ingest_versions::check_possible(format)?;
    }
    let only_adds = args.bulk_load
        && !args.keep_current
        && !args.make_current
        && !matches!(
            format,
            IngestFormatArg::Rgfa | IngestFormatArg::Gaf | IngestFormatArg::Paf
        )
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
        domain: args.modality.domain(),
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
        IngestFormatArg::Paf => {
            crate::cmd_paf::ingest_paf_file(&mut engine, &mut meta, cryptor_ref, args, params).await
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
    let report = changing(&args.access, Box::pin(delete(args))).await?;
    if report.get("others_may_show_positions") == Some(&json!(true)) {
        eprintln!(
            "note: the person may have been imported from a file with other people, whose calls still \
             show positions, and in some stores alleles, that only the erased person had; to remove \
             these too, see \"Files with several people\" in docs/cli-guide.md"
        );
    }
    Ok(report)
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
    let others_may_show = shred.map(|s| shares_file_with_others(&engine, &meta, s));
    erasure.sites = sites.into_sorted();
    let is_current = |id: &CallsetId| {
        engine
            .callset(*id)
            .is_some_and(|c| c.status == CallsetStatus::Active)
    };
    let retired = match args.callset_id.map(CallsetId).filter(is_current) {
        Some(id) => plan_retire(&engine, &meta, id, false).await?,
        None => None,
    };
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
    let removed = remove_from_engine(&mut engine, &mut meta, args, retired, &erasure).await;
    if removed.is_err() && removal_state(&engine) == before {
        // The engine refused before it removed anything. After any later error the removal may be in
        // the log or in a manifest, so the record stays.
        erasure::clear(&state_root)?;
    }
    let (newly_shredded, gc_deleted_objects) = removed?;
    let erases = erasure.shred.is_some() || erasure.purge.is_some();
    let pruned_alleles = erasure.finish(&args.access, &mut engine, &mut meta).await?;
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
        "others_may_show_positions": others_may_show,
        "gc_deleted_objects": gc_deleted_objects,
        "committed_seq": engine.current_snapshot().seq.0,
    }))
}

/// Whether a callset of `subject` came from a file with other people whose callsets are still stored, or
/// that cannot be told, for example because its record went with an earlier deletion.
fn shares_file_with_others(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    subject: GlobalSubjectId,
) -> bool {
    let own = engine.callsets_for_subject(subject);
    let is_other = |id| {
        engine.callset(id).is_some_and(|c| {
            c.subject != subject
                && (c.status == CallsetStatus::Active
                    || is_set_aside(c.status, c.location.is_some()))
        })
    };
    // A store whose record of imports is damaged must still be able to erase a person.
    let shared = meta.import_log().share_file(&own, is_other);
    shared.unwrap_or(true)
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
    retired: Option<PlannedChange>,
    erasure: &PendingErasure,
) -> Result<(bool, u64), CoreError> {
    let mut purged_objects = 0;
    if let Some(callset) = erasure.purge {
        purged_objects = engine.purge_callset(callset).await?;
    } else if let Some(change) = retired {
        engine.change_callsets(vec![change]).await?;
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
    meta_cat::reconcile_after_erasure_if_unified(&mut engine, &mut meta, &BTreeSet::new()).await?;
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

#[path = "cmd_write_helpers.rs"]
mod helpers;
use helpers::collect_affected_callset_ids;
pub(crate) use helpers::{
    apply_scope_and_sync, finish_sites_after_commit, has_callset_of, next_callset_id,
    prepare_sites_for_commit, refresh_summaries, refresh_summaries_after_adding,
    refresh_summaries_for_stripes, settle_ingest_profile, stripes_of, sync_contig_ploidy_kinds,
};
