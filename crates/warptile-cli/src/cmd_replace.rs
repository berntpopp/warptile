//! `replace`: exchanges the callset of a subject for a new one.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::sync::Arc;

use serde_json::json;
use warptile_capsule::{CapsuleDiffer, CapsuleOpenOptions, WarpCapsuleReader};
use warptile_catalog::{CallsetDescriptor, WarptileEngine};
use warptile_core::{CallsetId, CoordSystemDigest, CoreError, EnvelopeCryptor};
use warptile_io::{
    CohortVariantSite, IngestedCallset, ReferenceGenome, SiteList, VcfIngestOptions,
    into_callset_submission, spool_vcf_or_bcf_path,
};

use crate::args::CapsuleModeArg;
use crate::args_catalog::ReplaceArgs;
use crate::cleanup;
use crate::cmd_analytics::set;
use crate::cmd_ingest::{open_genome, report_notes};
use crate::cmd_versions::plan_index_change;
use crate::cmd_write::{
    finish_sites_after_commit, prepare_sites_for_commit, refresh_summaries_for_stripes, stripes_of,
    sync_contig_ploidy_kinds,
};
use crate::count_basis::warn_before_ingest;
use crate::dosage_import::{self, Source, prepare};
use crate::dosage_layer::Person;
use crate::erasure::{PendingErasure, Replacement, Switch};
use crate::import_log::ImportedFile;
use crate::ingest_plan::PlannedCallset;
use crate::named_sites::plan_aside;
use crate::sample_values::{self, ImportValues, PendingValues};
use crate::selection::persist_sv_metrics;
use crate::shared_state::changing;
use crate::store_meta::StoreMeta;
use crate::store_open::{
    coord_system_of, open_store_for_write, require_store, settle_coord_system,
};
use crate::versions::with_beside;

/// Executes `warptile replace` (`v1 -> v2`) using streaming [`CapsuleDiffer::diff_readers`] when
/// Axis 1 capsules are retained, or direct locus-major replacement in locus-only stores.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if `old_callset_id` does not exist or propagates ingest/replace errors.
pub async fn run_replace(args: &ReplaceArgs) -> Result<serde_json::Value, CoreError> {
    require_store(&args.access).await?;
    changing(&args.access, Box::pin(replace(args))).await
}

#[allow(clippy::too_many_lines)]
async fn replace(args: &ReplaceArgs) -> Result<serde_json::Value, CoreError> {
    let state_root = args.access.local_state_root()?;
    let (mut engine, mut meta, keyring) = open_store_for_write(&args.access).await?;
    let cryptor_ref: Option<&dyn EnvelopeCryptor> =
        keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
    settle_coord_system(&mut engine, &meta, args.coord_system.as_deref())?;
    meta.site_lists().remove_interrupted(&engine)?;
    let old_id = CallsetId(args.old_callset_id);
    let old_desc = engine.partitions().callsets.known(old_id)?;
    engine.callsets_beside(old_id)?;
    let storage_profile = engine.storage_profile();
    let old_capsule_bytes = if old_desc.location.is_some() && !storage_profile.is_locus_only() {
        Some(engine.read_callset_capsule(old_id).await?)
    } else {
        None
    };

    let genome = open_genome(args.reference.as_deref())?;
    let imports = meta.import_log().of(&[old_id])?;
    let limit = imports.get(&old_id).and_then(|i| i.max_spanning_del_bp);
    let options = options_for(args, &engine, &old_desc, genome, limit);
    dosage_import::check(&args.input, args.dosages)?;
    let input = ImportedFile::new(&args.input, args.label.as_deref()).read_with(&options);
    let cap_cryptor = cryptor_ref.filter(|_| !storage_profile.is_locus_only());
    let (ingested, sites) = read_one_callset(&args.input, &options, &mut meta, cap_cryptor)?;
    if engine.callset(ingested.data.callset_id).is_some() {
        return Err(CoreError::Storage(format!(
            "callset {} is already registered; nothing was replaced",
            args.new_callset_id
        )));
    }
    let renames = check_sample_name(&mut meta, &old_desc, &ingested, args)?;
    let values = plan_values(&mut meta, args, &ingested)?;
    let dosages = import_dosages(&mut meta, args, &options)?;

    warn_before_ingest(&engine);
    let differ_events_opt = match &old_capsule_bytes {
        Some(old) => events_between(
            &meta,
            (old, cryptor_ref),
            (&ingested.capsule_bytes, cap_cryptor),
        )?,
        None => None,
    };
    sync_contig_ploidy_kinds(&mut engine, &meta);
    drop(old_capsule_bytes);
    // With its capsule the old callset can still be exported, for which it needs its site list.
    let stars = if storage_profile.is_locus_only() {
        let lists = meta.site_lists();
        lists.star_sites(&engine, cryptor_ref, &[old_id]).await?
    } else {
        BTreeSet::new()
    };
    let erasure = plan_replace_erasure(
        &mut engine,
        &mut meta,
        old_id,
        &old_desc,
        &ingested,
        sites,
        renames,
        stars,
    )
    .await?;
    erasure.save(&state_root)?;
    if let Some(values) = values {
        values.save(&meta)?;
    }
    meta.import_log()
        .add(&engine, input.finish()?, [ingested.data.callset_id])?;
    meta.save_without_sites()?;
    persist_sv_metrics(&engine, &meta, options.notes.take_sv_metrics(), &[])?;
    prepare_sites_for_commit(&args.access, &mut engine, &mut meta)?;
    let mut sub = into_callset_submission(ingested);
    sub.min_witness_ad = options.effective_min_witness_ad();
    sub.domain = old_desc.domain;
    if storage_profile.is_locus_only() {
        sub.capsule_bytes = Vec::new();
    }
    let change = engine.plan_replacement(old_id, sub, None)?;
    let change = with_beside(&engine, &meta, change).await?;
    let receipts = engine.change_callsets(vec![change]).await?;
    let events = receipts
        .first()
        .map(|r| (r.added_events, r.retracted_events));
    let (added_events, retracted_events) = events.unwrap_or_default();
    let snapshot = engine.flush().await?;
    finish_sites_after_commit(&args.access, &mut meta)?;
    erasure.finish(&args.access, &mut engine, &mut meta).await?;
    let values = sample_values::settle(&engine, &mut meta)?;
    let touched = stripes_of([old_desc.subject]);
    refresh_summaries_for_stripes(&mut engine, &meta, Some(&touched)).await;
    cleanup::after_change(&mut engine, &args.access).await;
    let report = build_replace_report(
        old_id,
        args,
        differ_events_opt,
        (added_events, retracted_events),
        snapshot.seq.0,
        dosages,
        values,
        &options,
    )?;
    Ok(report)
}

#[allow(clippy::too_many_arguments)]
fn build_replace_report(
    old_id: CallsetId,
    args: &ReplaceArgs,
    differ_events_opt: Option<u64>,
    (added_events, retracted_events): (u64, u64),
    committed_seq: u64,
    dosages: Option<serde_json::Value>,
    values: Option<serde_json::Value>,
    options: &VcfIngestOptions,
) -> Result<serde_json::Value, CoreError> {
    let differ_events =
        differ_events_opt.unwrap_or_else(|| added_events.saturating_add(retracted_events));
    let report = json!({
        "status": "replaced",
        "old_callset_id": old_id.0,
        "new_callset_id": args.new_callset_id,
        "differ_events": differ_events,
        "added_events": added_events,
        "retracted_events": retracted_events,
        "committed_seq": committed_seq,
    });
    let mut report = dosage_import::state(report, dosages);
    if let Some(values) = values {
        set(&mut report, "sample_values", values);
    }
    report_notes(Path::new(&args.input), options, &mut report)?;
    Ok(report)
}

/// Plans the site-index switch and sample-name replacement record using the same `Switch` path as
/// `ingest --make-current` and `callsets --use`.
#[allow(clippy::too_many_arguments)]
async fn plan_replace_erasure(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    old_id: CallsetId,
    old_desc: &CallsetDescriptor,
    ingested: &IngestedCallset,
    sites: Vec<CohortVariantSite>,
    renames: bool,
    stars: BTreeSet<(warptile_core::ContigId, u32)>,
) -> Result<PendingErasure, CoreError> {
    let mut erasure = if engine.storage_profile().is_locus_only() {
        meta.ensure_alleles_loaded()?;
        let former: BTreeSet<CallsetId> = [old_id].into();
        let plan = plan_aside(engine, meta, &former, None).await?;
        let mut planned = plan_index_change(
            engine,
            meta,
            &[ingested.data.callset_id],
            &former,
            &plan,
            sites,
        )?;
        planned.stars = stars;
        planned
    } else {
        let mut planned =
            PendingErasure::plan(engine, meta, [old_desc.subject].into(), None, stars)?;
        planned.add_named_by(engine, meta, &[old_id]).await?;
        let wanted: BTreeSet<_> = sites.iter().map(|s| s.allele_uid).collect();
        let mut added = wanted.clone();
        for listed in meta.listed_among(&wanted)? {
            added.remove(&listed);
        }
        planned.switch = Some(Switch {
            targets: [ingested.data.callset_id].into(),
            wanted,
            added,
            former: BTreeSet::new(),
        });
        meta.index_sites(sites);
        planned
    };
    let added = erasure
        .switch
        .as_ref()
        .map(|s| s.added.clone())
        .unwrap_or_default();
    erasure.replacement = Some(Replacement {
        callset: ingested.data.callset_id,
        subject: ingested.data.subject,
        sample_name: ingested.sample_name.clone(),
        renames,
        added,
    });
    Ok(erasure)
}

fn options_for(
    args: &ReplaceArgs,
    engine: &WarptileEngine,
    old_desc: &CallsetDescriptor,
    genome: Option<Arc<ReferenceGenome>>,
    max_spanning_del_bp: Option<u32>,
) -> VcfIngestOptions {
    let storage_profile = engine.storage_profile();
    VcfIngestOptions {
        coord_system: CoordSystemDigest::from_descriptor(coord_system_of(engine)),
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
        reference: genome,
        regions: Vec::new(),
        min_witness_ad: args.min_witness_ad,
        max_spanning_del_bp: max_spanning_del_bp
            .unwrap_or(warptile_io::DEFAULT_MAX_SPANNING_DEL_BP),
        sv_cluster_map: None,
    }
}

/// The values of `--tag`, `--set` and `--sample-info`.
fn plan_values(
    meta: &mut StoreMeta,
    args: &ReplaceArgs,
    ingested: &IngestedCallset,
) -> Result<Option<PendingValues>, CoreError> {
    let planned = PlannedCallset {
        sample: ingested.sample_name.clone(),
        callset: ingested.data.callset_id,
        subject: ingested.data.subject,
    };
    let values = ImportValues::read(&args.values, meta)?;
    let plan = |values: ImportValues| values.plan(&meta.samples, &[planned]);
    values.map(plan).transpose()
}

/// Number of events that differ between two capsules, each with what decrypts it.
fn events_between(
    meta: &StoreMeta,
    old: (&[u8], Option<&dyn EnvelopeCryptor>),
    new: (&[u8], Option<&dyn EnvelopeCryptor>),
) -> Result<Option<u64>, CoreError> {
    let read = CapsuleOpenOptions {
        skip_ext_tags: true,
        ..CapsuleOpenOptions::default()
    };
    let old = WarpCapsuleReader::open_with(old.0, old.1, read)?;
    let new = WarpCapsuleReader::open_with(new.0, new.1, read)?;
    count_diff_events(meta, &old, &new)
}

fn import_dosages(
    meta: &mut StoreMeta,
    args: &ReplaceArgs,
    options: &VcfIngestOptions,
) -> Result<Option<serde_json::Value>, CoreError> {
    let source = args.dosages.then(|| Source {
        file: &args.input,
        options,
        people: vec![Person {
            subject: options.base_subject_id,
            callset: options.base_callset_id,
        }],
    });
    prepare(meta, [options.base_callset_id].into_iter(), source)
}

/// Reads the callset and all variant sites (including `0/0` sites) of a single-sample file.
fn read_one_callset(
    path: &Path,
    options: &VcfIngestOptions,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<(IngestedCallset, Vec<CohortVariantSite>), CoreError> {
    let callsets =
        spool_vcf_or_bcf_path(path, options, false, &mut meta.headers, &mut meta.contigs)?;
    let mut callsets = callsets.without_info_in_rows();
    let samples = callsets.len();
    let sites = callsets.take_sites();
    match callsets.next_callset(cryptor)? {
        Some(callset) if samples == 1 => Ok((callset, sites)),
        _ => Err(CoreError::Codec(format!(
            "replace needs an input with exactly one sample, {} has {samples}",
            path.display()
        ))),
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
    meta.samples.load_subjects([old.subject.0])?;
    let known = meta.samples.get(old.subject.0);
    let Some(known) = known.filter(|k| k.name() != new.sample_name) else {
        return Ok(false);
    };
    if args.allow_sample_rename {
        return Ok(true);
    }
    Err(CoreError::Codec(format!(
        "callset {} is of sample {:?}, but {} has sample {:?}; nothing was replaced. Give \
         --allow-sample-rename if this is the same person",
        args.old_callset_id,
        known.name(),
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
