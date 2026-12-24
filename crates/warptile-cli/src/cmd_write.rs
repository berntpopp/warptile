//! Write-path CLI command handlers: `init`, `ingest`, `replace`, `delete`, `annotate`, `compact`.

use std::collections::{BTreeMap, BTreeSet, HashSet};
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
    AlleleUid, CallsetId, CatalogEpochId, ConsequenceClass, ConsequenceSet, CoordSystemDigest,
    CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot, PartitionKind, SexKaryotype,
    StorageProfile, SubjectStripeId, WindowId,
};
use warptile_io::{
    IngestedCallset, SiteList, VcfIngestOptions, decode_uid_hex, encode_uid_hex,
    ingest_vcf_or_bcf_path, to_callset_submission,
};

use crate::args::{
    AnnotateArgs, CapsuleModeArg, CompactArgs, DeleteArgs, IngestArgs, IngestFormatArg, InitArgs,
    ReplaceArgs,
};
use crate::cmd_ingest::{
    ResolvedIngestParams, ingest_gaf_file, ingest_rgfa_file, ingest_vcf_or_bcf_file, report_notes,
    resolve_ingest_format,
};
use crate::store_meta::{
    StoreMeta, acquire_write_lock, open_keyring_for_read, open_keyring_for_write,
};
use crate::store_meta_bin::record_is_indexable;
use crate::store_open::{
    coord_system_of, existing_manifest, open_store_for_write, open_store_for_write_mode,
    require_store, settle_coord_system,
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
        strip_cohort_info: false,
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
    check_sample_name(&mut meta, &old_desc, &ingested, args)?;

    let (differ_events_opt, old_uids) = if let Some(ref old_bytes) = old_capsule_bytes {
        let old_reader = WarpCapsuleReader::open(old_bytes, cryptor_ref)?;
        let new_reader = WarpCapsuleReader::open(&ingested.capsule_bytes, cap_cryptor)?;
        let diff_events = count_diff_events(&meta, &old_reader, &new_reader)?;
        (diff_events, Some(collect_reader_allele_uids(&old_reader)?))
    } else {
        (None, None)
    };
    sync_contig_ploidy_kinds(&mut engine, &meta);
    let mut sub = to_callset_submission(&ingested);
    if storage_profile.is_locus_only() {
        sub.capsule_bytes.clear();
    }
    // Contig ids, header and sites go to disk before the engine commits the callset using them.
    let karyotype = engine.subject_karyotype(old_desc.subject);
    meta.register_sample(old_desc.subject.0, &ingested.sample_name, karyotype);
    meta.index_capsule(&ingested.data);
    meta.save()?;
    let lists = meta.site_lists();
    let star_sites = lists.star_sites(&engine, cryptor_ref, &[old_id]).await?;
    let receipt = engine.replace_callset(old_id, sub).await?;
    let _ = meta.prune_candidate_alleles(&engine, old_uids.as_ref(), None)?;
    let snapshot = engine.flush().await?;
    lists.erase_stars(&engine, star_sites)?;
    lists.remove_unused(&engine)?;
    meta.save()?;
    let differ_events = differ_events_opt.unwrap_or_else(|| {
        receipt
            .added_events
            .saturating_add(receipt.retracted_events)
    });
    let mut report = json!({
        "status": "replaced",
        "old_callset_id": old_id.0,
        "new_callset_id": ingested.data.callset_id.0,
        "differ_events": differ_events,
        "added_events": receipt.added_events,
        "retracted_events": receipt.retracted_events,
        "committed_seq": snapshot.seq.0,
    });
    report_notes(&options, &mut report);
    Ok(report)
}

/// Refuses to replace a callset by one of another sample, unless `args` allow it.
fn check_sample_name(
    meta: &mut StoreMeta,
    old: &CallsetDescriptor,
    new: &IngestedCallset,
    args: &ReplaceArgs,
) -> Result<(), CoreError> {
    meta.ensure_samples_loaded()?;
    let known = meta.samples.get(&old.subject.0);
    let Some(known) = known.filter(|k| k.sample_name != new.sample_name) else {
        return Ok(());
    };
    if args.allow_sample_rename {
        return Ok(());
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

    let will_inplace_scrub = args.callset_id.is_none()
        && args.shred_subject.is_some_and(|sid| {
            GlobalSubjectId(sid)
                .stripe_id()
                .is_ok_and(|st| engine.stripe_vector(st).is_some())
                && engine.inspect_summary().wal_entries == 0
        });
    let affected_cids = collect_affected_callset_ids(&engine, args);
    let lists = meta.site_lists();
    let star_sites = lists
        .star_sites(&engine, cryptor_ref, &affected_cids)
        .await?;
    let candidates = if will_inplace_scrub {
        None
    } else {
        collect_callset_allele_uids(&engine, cryptor_ref, &affected_cids).await
    };

    let mut deleted_callset = None;
    let mut shredded_subject = None;
    let mut newly_shredded = false;
    let mut gc_deleted_objects = 0_u64;

    let affected_subjects: Vec<GlobalSubjectId> = args
        .callset_id
        .and_then(|cid| engine.callset(CallsetId(cid)))
        .map(|c| c.subject)
        .into_iter()
        .collect();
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
    meta.retain_active_samples(&engine, &affected_subjects);
    lists.erase_stars(&engine, star_sites)?;
    lists.remove_unused(&engine)?;
    meta.save()?;
    if newly_shredded {
        // The rewritten windows lost their summaries.
        refresh_summaries(&mut engine, &meta).await;
    }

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
