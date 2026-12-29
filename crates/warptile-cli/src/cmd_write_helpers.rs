//! Site/summary bookkeeping, scope/profile settling, and callset collection helpers for `cmd_write`.

use std::collections::BTreeSet;

use rayon::prelude::*;
use tracing::warn;
use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{
    CallsetId, CoreError, GlobalSubjectId, ModalitySlot, StorageProfile, SubjectStripeId,
    VariantClass, WindowId,
};

use crate::args::{DeleteArgs, IngestArgs, StoreAccessArgs};
use crate::store_meta::StoreMeta;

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

pub(super) async fn write_summaries(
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

pub(super) fn collect_affected_callset_ids(
    engine: &WarptileEngine,
    args: &DeleteArgs,
) -> Vec<CallsetId> {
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
