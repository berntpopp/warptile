//! `warptile callsets --use`, `--use-label` and `--set-aside`: which stored callset of a person and
//! technology is the current one.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Map, Value, json};
use tracing::warn;
use warptile_catalog::{CallsetDescriptor, CallsetStatus, SlotKind, UseReceipt, WarptileEngine};
use warptile_core::{CallsetId, CoreError, GlobalSubjectId, ModalitySlot};
use warptile_io::CohortVariantSite;

use crate::args::technology_name;
use crate::args_catalog::CallsetsArgs;
use crate::cmd_coverage::subjects_named;
use crate::cmd_write::{refresh_summaries, sync_contig_ploidy_kinds};
use crate::erasure::{PendingErasure, Switch};
use crate::listed_alleles::add_site_lists;
use crate::named_sites::{AsidePlan, plan_aside};
use crate::slot_capsule::{Lists, SlotCapsule};
use crate::store_meta::{StoreMeta, acquire_write_lock};
use crate::store_open::{open_store_for_write, require_store};
use crate::versions::{CapsuleSource, CarriedSites};

/// Executes the options of `warptile callsets` that change which callset is current. Every person is
/// changed atomically. After an interruption the command can be repeated.
///
/// # Errors
/// Returns [`CoreError::NotFound`] for unknown callsets, samples and labels, [`CoreError::Storage`]
/// or [`CoreError::Codec`] for callsets that cannot become current, and read and write errors.
pub async fn run_switch(args: &CallsetsArgs) -> Result<Value, CoreError> {
    require_store(&args.access).await?;
    let state_root = args.access.local_state_root()?;
    let _lock = acquire_write_lock(&state_root)?;
    let (mut engine, mut meta, _keyring) = open_store_for_write(&args.access).await?;
    sync_contig_ploidy_kinds(&mut engine, &meta);

    let targets = targets(&engine, &meta, args)?;
    let mut set_aside = args.set_aside.map(CallsetId);
    if let Some(id) = set_aside
        && stored(&engine, id)?.status.is_set_aside()
    {
        // Like `--use` for the current one, so that an interrupted command can be repeated.
        set_aside = None;
    }
    let changed: Vec<CallsetId> = targets.iter().chain(&set_aside).copied().collect();
    let mut subjects = BTreeSet::new();
    for id in &changed {
        subjects.insert(stored(&engine, *id)?.subject);
    }

    if engine.storage_profile().is_locus_only() {
        let switched = switch_tiles(&mut engine, &mut meta, args, &targets, set_aside).await?;
        return Ok(report(&engine, &meta, switched, set_aside, &[]));
    }

    // Everything that can be refused is read before the first person is changed.
    let mut rounded = Vec::new();
    let mut sites = CarriedSites::default();
    let mut lists = BTreeSet::new();
    let kinds = meta.contigs.ploidy_kind_map();
    let mut capsules = CapsuleSource::new(&engine, &meta);
    for id in &targets {
        let read = |stored: &warptile_io::StoredCallset<'_>| {
            stored.check_usable(&kinds)?;
            lists.extend(sites.collect_listed(stored)?);
            Ok(stored.is_quantized())
        };
        if capsules.with(*id, read).await? {
            rounded.push(id.0);
        }
    }
    drop(capsules);
    add_site_lists(&engine, &meta, &lists, &mut sites)?;
    if !rounded.is_empty() {
        warn!(
            "{} callsets were stored with rounded values: GQ is that of its step and DP at most 255, \
             so filters by GQ or DP can differ from those of the file; genotypes and counts do not",
            rounded.len()
        );
    }

    let mut erasure = PendingErasure::plan(&engine, &meta, subjects, None, BTreeSet::new())?;
    let slots: BTreeSet<_> = changed.iter().filter_map(|id| slot(&engine, *id)).collect();
    let is_former = |id: &CallsetId| slot(&engine, *id).is_some_and(|s| slots.contains(&s));
    let former = engine
        .callsets()
        .filter(|(_, c)| c.status == CallsetStatus::Active);
    let former: Vec<CallsetId> = former.map(|(id, _)| *id).filter(is_former).collect();
    erasure.add_named_by(&engine, &meta, &former).await?;
    let wanted = sites.alleles();
    let mut added = wanted.clone();
    for listed in meta.listed_among(&wanted) {
        added.remove(&listed);
    }
    erasure.switch = Some(Switch {
        targets: targets.iter().copied().collect(),
        wanted,
        added,
        former: BTreeSet::new(),
    });
    erasure.save(&state_root)?;
    meta.index_sites(sites.into_sorted());
    meta.save()?;

    let mut switched = Vec::new();
    for id in &targets {
        let mut capsules = CapsuleSource::new(&engine, &meta).genotypes_only();
        let content = capsules.with(*id, |s| s.submission(&kinds)).await?;
        switched.push((*id, engine.use_callset(&content).await?));
    }
    if let Some(id) = set_aside {
        engine.set_aside_callset(id).await?;
    }
    engine.flush().await?;
    erasure.finish(&args.access, &engine, &mut meta).await?;
    refresh_summaries(&mut engine, &meta).await;
    Ok(report(&engine, &meta, switched, set_aside, &rounded))
}

type Switched = Vec<(CallsetId, UseReceipt)>;

fn report(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    switched: Switched,
    set_aside: Option<CallsetId>,
    rounded: &[u64],
) -> Value {
    let unchanged = switched.is_empty() && set_aside.is_none();
    let rows = switched.into_iter().map(|(id, receipt)| {
        let mut row = describe(engine, meta, id);
        for (key, value) in [
            ("set_aside", json!(receipt.set_aside.map(|c| c.0))),
            ("added_events", json!(receipt.added_events)),
            ("retracted_events", json!(receipt.retracted_events)),
        ] {
            row.insert(key.to_owned(), value);
        }
        row
    });
    json!({
        "status": if unchanged { "unchanged" } else { "switched" },
        "current": rows.collect::<Vec<_>>(),
        "set_aside": set_aside.map(|id| describe(engine, meta, id)),
        "rounded_callsets": rounded,
        "committed_seq": engine.current_snapshot().seq.0,
    })
}

/// Changes the current callsets of a store that keeps only their tiles. Every callset that is set
/// aside gets a capsule with what the tiles have of it, in the same step that sets it aside.
async fn switch_tiles(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    args: &CallsetsArgs,
    targets: &[CallsetId],
    set_aside: Option<CallsetId>,
) -> Result<Switched, CoreError> {
    if targets.is_empty() && set_aside.is_none() {
        return Ok(Vec::new());
    }
    // Everything that can be refused is read before the first person is changed.
    let mut sites = CarriedSites::default();
    let mut lists = Lists::new(engine, meta.name_lists());
    for id in targets {
        let capsule = SlotCapsule::read(engine, &mut lists, *id).await?;
        capsule.facts_of(engine, *id)?;
        sites.extend(capsule.all_sites());
    }
    let mut current = BTreeMap::new();
    for (id, c) in engine.callsets() {
        if c.status == CallsetStatus::Active {
            current.insert(slot(engine, *id), *id);
        }
    }
    let mut former: BTreeSet<CallsetId> = set_aside.into_iter().collect();
    former.extend(
        targets
            .iter()
            .filter_map(|id| current.get(&slot(engine, *id))),
    );
    let mut plan = plan_aside(engine, meta, &former, None).await?;
    let erasure = plan_index_change(engine, meta, targets, &former, &plan, sites.into_sorted());
    plan.save_lists(meta)?;
    erasure.save(&args.access.local_state_root()?)?;
    meta.save()?;

    let mut switched = Vec::new();
    for id in targets {
        let facts = SlotCapsule::read(engine, &mut lists, *id)
            .await?
            .facts_of(engine, *id)?;
        let aside = match current.get(&slot(engine, *id)) {
            Some(old) => plan.capsule(engine, meta, &mut lists, *old)?,
            None => None,
        };
        let receipt = engine.use_callset_facts(*id, &facts, aside.as_deref());
        switched.push((*id, receipt.await?));
    }
    if let Some(id) = set_aside {
        let capsule = plan.capsule(engine, meta, &mut lists, id)?;
        engine
            .set_aside_with_capsule(id, capsule.as_deref())
            .await?;
    }
    engine.flush().await?;
    erasure.finish(&args.access, engine, meta).await?;
    refresh_summaries(engine, meta).await;
    Ok(switched)
}

/// The record of a change of current callsets in a store that keeps only their tiles, whose new ones
/// name `sites`. Adds these to the site index.
pub fn plan_index_change(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    targets: &[CallsetId],
    former: &BTreeSet<CallsetId>,
    plan: &AsidePlan,
    sites: Vec<CohortVariantSite>,
) -> PendingErasure {
    let wanted: BTreeSet<_> = sites.iter().map(|s| s.allele_uid).collect();
    let mut added = wanted.clone();
    for listed in meta.listed_among(&wanted) {
        added.remove(&listed);
    }
    let changed = targets.iter().chain(former);
    let subjects = changed.filter_map(|id| engine.callset(*id).map(|c| c.subject));
    let erasure = PendingErasure {
        subjects: subjects.collect(),
        alleles: plan.going.clone(),
        switch: Some(Switch {
            targets: targets.iter().copied().collect(),
            wanted,
            added,
            former: former.clone(),
        }),
        ..PendingErasure::default()
    };
    meta.index_sites(sites);
    erasure
}

fn stored(engine: &WarptileEngine, id: CallsetId) -> Result<&CallsetDescriptor, CoreError> {
    let desc = engine.callset(id);
    desc.ok_or_else(|| CoreError::NotFound(format!("callset {}", id.0)))
}

/// What a callset is the current one of.
fn slot(
    engine: &WarptileEngine,
    id: CallsetId,
) -> Option<(GlobalSubjectId, ModalitySlot, SlotKind)> {
    let desc = engine.callset(id)?;
    Some((desc.subject, desc.modality, SlotKind::of(desc.partition)))
}

/// Person, technology and callset, for a report.
fn describe(engine: &WarptileEngine, meta: &StoreMeta, id: CallsetId) -> Map<String, Value> {
    let desc = engine.callset(id);
    let sample = desc.and_then(|c| meta.samples.get(&c.subject.0));
    let fields = [
        ("callset_id", json!(id.0)),
        ("subject_id", json!(desc.map(|c| c.subject.0))),
        ("sample_name", json!(sample.map(|s| &s.sample_name))),
        (
            "technology",
            json!(desc.map(|c| technology_name(c.modality))),
        ),
    ];
    fields.map(|(k, v)| (k.to_owned(), v)).into_iter().collect()
}

/// Callsets that are to become current and are not.
fn targets(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    args: &CallsetsArgs,
) -> Result<Vec<CallsetId>, CoreError> {
    if let Some(id) = args.use_callset.map(CallsetId) {
        let desc = stored(engine, id)?;
        let reason = match desc.status {
            CallsetStatus::Active => return Ok(Vec::new()),
            CallsetStatus::Deleted => "was deleted",
            CallsetStatus::Shredded => "is of an erased person",
            CallsetStatus::Kept | CallsetStatus::Replaced { .. } if desc.location.is_none() => {
                "has no stored genotypes"
            }
            CallsetStatus::Kept | CallsetStatus::Replaced { .. } => return Ok(vec![id]),
        };
        return Err(CoreError::Storage(format!("callset {} {reason}", id.0)));
    }
    let Some(label) = &args.use_label else {
        return Ok(Vec::new());
    };
    let wanted = subjects_named(meta, &args.sample)?;
    let mut by_slot: BTreeMap<_, Vec<(CallsetId, CallsetStatus)>> = BTreeMap::new();
    for (id, import) in meta.import_log().by_callset()? {
        let Some(desc) = engine.callset(id) else {
            continue;
        };
        let usable = desc.location.is_some()
            && (desc.status == CallsetStatus::Active || desc.status.is_set_aside());
        if import.label.as_ref() == Some(label)
            && usable
            && (wanted.is_empty() || wanted.contains(&desc.subject.0))
            && let Some(slot) = slot(engine, id)
        {
            by_slot.entry(slot).or_default().push((id, desc.status));
        }
    }
    let found: BTreeSet<u64> = by_slot.keys().map(|(subject, ..)| subject.0).collect();
    let missing = wanted.iter().find(|s| !found.contains(s));
    if by_slot.is_empty() || missing.is_some() {
        let who = missing
            .map(|s| format!(" of subject {s}"))
            .unwrap_or_default();
        return Err(CoreError::NotFound(format!(
            "stored callset{who} with label {label:?}; `warptile callsets --all` lists the labels"
        )));
    }
    let mut out = Vec::new();
    for ((subject, ..), callsets) in by_slot {
        match callsets.as_slice() {
            [(_, CallsetStatus::Active)] => {}
            [(id, _)] => out.push(*id),
            several => {
                let ids: Vec<String> = several.iter().map(|(id, _)| id.0.to_string()).collect();
                return Err(CoreError::Storage(format!(
                    "subject {} has several callsets with label {label:?} ({}); choose one with \
                     --use; nothing was changed",
                    subject.0,
                    ids.join(", ")
                )));
            }
        }
    }
    Ok(out)
}
