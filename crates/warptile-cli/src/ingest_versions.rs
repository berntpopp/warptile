//! `warptile ingest --keep-current` and `--make-current`: further callsets of persons who have one of
//! the same technology already.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};
use warptile_catalog::{CallsetDescriptor, CallsetStatus, INGEST_RULES_VERSION, WarptileEngine};
use warptile_core::{CallsetId, CoreError, EnvelopeCryptor, GlobalSubjectId, SexKaryotype};
use warptile_io::{
    CohortVariantSite, SpooledCallsets, VcfIngestOptions, into_callset_submission,
    spool_vcf_or_bcf_path,
};

use crate::args::{IngestArgs, IngestFormatArg};
use crate::bed_qc::apply_modality_scope_and_qc;
use crate::cmd_ingest::{Input, ResolvedIngestParams, commit_scope_first};
use crate::cmd_versions::plan_index_change;
use crate::cmd_write::{
    finish_sites_after_commit, has_callset_of, prepare_sites_for_commit,
    refresh_summaries_after_adding, stripes_of, sync_contig_ploidy_kinds,
};
use crate::dosage_import::{self, Source, prepare};
use crate::erasure::{PendingErasure, Switch};
use crate::import_log::ImportRecord;
use crate::ingest_plan::{
    PlannedCallset, SampleMap, check_empty_genotypes, check_identifiers, register_samples,
};
use crate::named_sites::{AsidePlan, plan_aside};
use crate::sample_columns::Sample;
use crate::selection::persist_sv_metrics;
use crate::slot_capsule::{Lists, SlotCapsule, encode_list};
use crate::store_meta::StoreMeta;
use crate::store_meta_bin::sort_and_dedup_sites;
use crate::store_prune::is_set_aside;
use crate::versions::{ChangeBatch, with_beside};

/// Checks what does not depend on the content of the input.
///
/// # Errors
/// Returns [`CoreError::Codec`] for input that is not `VCF`/`BCF`.
pub fn check_possible(format: IngestFormatArg) -> Result<(), CoreError> {
    if matches!(format, IngestFormatArg::Rgfa | IngestFormatArg::Gaf) {
        return Err(CoreError::Codec(
            "--keep-current and --make-current apply to VCF and BCF input only".to_owned(),
        ));
    }
    Ok(())
}

/// What happens to the callset of one sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Step {
    /// The person has the same file already, as this callset.
    Stored(CallsetId),
    /// Stored beside the current one.
    Keep,
    /// Becomes the current one; there was none.
    First,
    /// Becomes the current one in place of this callset.
    Replace(CallsetId),
}

/// Stores the callsets of a file as further ones. Every person is changed atomically, and a repeated
/// command goes on where an interrupted one stopped.
///
/// # Errors
/// Returns [`CoreError::Codec`] for samples that cannot be matched with a person, and otherwise the
/// errors of an ingest.
pub async fn ingest(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    (options, map, (input, file, values)): (&VcfIngestOptions, Option<&SampleMap>, Input<'_>),
) -> Result<Value, CoreError> {
    let input_path = args.input_path()?;
    let (headers, contigs) = (&mut meta.headers, &mut meta.contigs);
    let callsets =
        spool_vcf_or_bcf_path(input_path, options, args.collapse_hom_ref, headers, contigs)?;
    let samples = callsets
        .planned()
        .filter(|(name, ..)| !name.is_empty())
        .count();
    check_empty_genotypes(
        input_path,
        samples,
        params.partition,
        &options.notes,
        args.allow_empty_genotypes,
    )?;
    let mut callsets = callsets.without_info_in_rows();
    let subjects = resolve_subjects(meta, &callsets, map, args.subject_id.is_some())?;
    callsets.assign_subjects(|name| subjects.get(name).copied());
    let import = input.finish()?;
    let planned = planned(&callsets);
    let steps = steps(engine, meta, args, params, &planned, &import)?;
    let is_new =
        |p: &&PlannedCallset| !matches!(steps.get(&p.callset), Some(Step::Stored(_)) | None);
    let new: Vec<PlannedCallset> = planned.iter().filter(is_new).cloned().collect();
    check_identifiers(engine, &new)?;
    let people = with_stored_callsets(&planned, &steps);
    if let Some(values) = values {
        values.plan(&meta.samples, &people)?.save(meta)?;
    }
    let source = file.map(|(file, options)| Source {
        file,
        options,
        people: people.iter().map(PlannedCallset::person).collect(),
    });
    let dosages = prepare(meta, new.iter().map(|p| p.callset), source)?;

    let mut report = Vec::new();
    if !new.is_empty() {
        apply_modality_scope_and_qc(
            engine,
            &mut meta.contigs,
            params.modality,
            args.assay_scope.as_deref(),
            &args.site_qc_fail,
            &args.resolution_pass,
        )?;
        sync_contig_ploidy_kinds(engine, meta);
        let is_known = has_callset_of(engine, new.iter().map(|p| p.subject));
        let touched = stripes_of(new.iter().map(|p| p.subject));
        let (erasure, mut tiles) = if engine.storage_profile().is_locus_only() {
            let source = import.source();
            let file = source.as_deref();
            let (erasure, tiles) =
                plan_tiles(engine, meta, &mut callsets, (&new, file), &steps).await?;
            (erasure, Some(tiles))
        } else {
            let erasure = plan_switch(engine, meta, &mut callsets, &new, &steps).await?;
            (erasure, None)
        };
        let state_root = args.access.local_state_root()?;
        if let Some(erasure) = &erasure {
            erasure.save(&state_root)?;
        }
        register_keeping_names(engine, meta, map, params.karyotype, &new)?;
        meta.import_log()
            .add(engine, import, new.iter().map(|p| p.callset))?;
        meta.save_without_sites()?;
        commit_scope_first(engine, args).await?;
        persist_sv_metrics(engine, meta, options.notes.take_sv_metrics(), &[])?;
        prepare_sites_for_commit(&args.access, engine, meta)?;
        let out = store(
            engine,
            meta,
            &mut callsets,
            &steps,
            (options.effective_min_witness_ad(), params.domain),
            (cryptor, tiles.as_mut()),
        );
        report = out.await?;
        engine.flush().await?;
        finish_sites_after_commit(&args.access, meta)?;
        if let Some(erasure) = erasure {
            erasure.finish(&args.access, engine, meta).await?;
        }
        refresh_summaries_after_adding(engine, meta, is_known, Some(&touched)).await;
    }
    let report = json!({
        "status": if new.is_empty() { "unchanged" } else { "ingested" },
        "storage_profile": params.storage_profile.as_str(),
        "encrypted": cryptor.is_some(),
        "committed_seq": engine.current_snapshot().seq.0,
        "callsets": report,
        "already_stored": already_stored(&planned, &steps),
    });
    Ok(dosage_import::state(report, dosages))
}

fn resolve_subjects(
    meta: &mut StoreMeta,
    callsets: &SpooledCallsets,
    map: Option<&SampleMap>,
    has_subject_id: bool,
) -> Result<BTreeMap<String, GlobalSubjectId>, CoreError> {
    if let Some(map) = map {
        map.check_matches(&planned(callsets))?;
        return Ok(map.subjects());
    }
    if has_subject_id {
        let subjects = callsets.planned().map(|(_, _, subject)| subject.0);
        meta.samples.load_subjects(subjects)?;
        return numbered(meta, callsets);
    }
    let names = callsets.planned().map(|(name, ..)| name).collect();
    meta.samples.load_names(&names)?;
    named(meta, callsets)
}

/// Persons for whom the same file is stored get its dosages and values too, with the stored callset.
fn with_stored_callsets(
    planned: &[PlannedCallset],
    steps: &BTreeMap<CallsetId, Step>,
) -> Vec<PlannedCallset> {
    let stored = |p: &PlannedCallset| match steps.get(&p.callset) {
        Some(Step::Stored(callset)) => PlannedCallset {
            callset: *callset,
            ..p.clone()
        },
        _ => p.clone(),
    };
    planned.iter().map(stored).collect()
}

fn already_stored(planned: &[PlannedCallset], steps: &BTreeMap<CallsetId, Step>) -> Vec<Value> {
    let stored = planned.iter().filter_map(|p| match steps.get(&p.callset) {
        Some(Step::Stored(id)) => Some(json!({
            "sample_name": p.sample, "subject_id": p.subject.0, "callset_id": id.0,
        })),
        _ => None,
    });
    stored.collect()
}

fn planned(callsets: &SpooledCallsets) -> Vec<PlannedCallset> {
    let planned = callsets.planned();
    planned
        .map(|(sample, callset, subject)| PlannedCallset {
            sample: sample.to_owned(),
            callset,
            subject,
        })
        .collect()
}

/// Subjects with the names of the samples.
fn named(
    meta: &StoreMeta,
    callsets: &SpooledCallsets,
) -> Result<BTreeMap<String, GlobalSubjectId>, CoreError> {
    let mut known: BTreeMap<&str, Vec<u64>> = BTreeMap::new();
    for (subject, sample) in meta.samples.iter() {
        known.entry(sample.name()).or_default().push(subject);
    }
    let mut out = BTreeMap::new();
    let (mut unknown, mut ambiguous) = (Vec::new(), Vec::new());
    for (name, ..) in callsets.planned() {
        match known.get(name).map(Vec::as_slice) {
            Some([subject]) => {
                out.insert(name.to_owned(), GlobalSubjectId(*subject));
            }
            None => unknown.push(name),
            Some(_) => ambiguous.push(name),
        }
    }
    for (what, names) in [
        ("the store has no person with the name", unknown),
        ("the store has several persons with the name", ambiguous),
    ] {
        if !names.is_empty() {
            return Err(CoreError::Codec(format!(
                "{what} of these samples: {}; tell the subject of every sample with --samples; \
                 nothing was ingested",
                names.join(", ")
            )));
        }
    }
    Ok(out)
}

/// Subjects as numbered from `--subject-id`, if the store does not have other names for them.
fn numbered(
    meta: &StoreMeta,
    callsets: &SpooledCallsets,
) -> Result<BTreeMap<String, GlobalSubjectId>, CoreError> {
    let mut out = BTreeMap::new();
    for (name, _, subject) in callsets.planned() {
        if let Some(known) = meta.samples.get(subject.0)
            && known.name() != name
        {
            return Err(CoreError::Codec(format!(
                "subject {} is {:?} in the store, but {name:?} in the input; if this is the same \
                 person, say so with --samples; nothing was ingested",
                subject.0,
                known.name()
            )));
        }
        out.insert(name.to_owned(), subject);
    }
    Ok(out)
}

fn steps(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    args: &IngestArgs,
    params: ResolvedIngestParams,
    planned: &[PlannedCallset],
    import: &ImportRecord,
) -> Result<BTreeMap<CallsetId, Step>, CoreError> {
    let stored = planned.iter().map(|p| p.subject).collect::<BTreeSet<_>>();
    let stored = stored.into_iter();
    let stored = stored.flat_map(|subject| engine.callsets_for_subject(subject));
    let mut stored: Vec<CallsetId> = stored.collect();
    stored.sort_unstable();
    let imports = meta.import_log().of(&stored)?;
    let source = import.source();
    let same_file = |id: &CallsetId, c: &CallsetDescriptor| {
        source.is_some()
            && imports.get(id).is_some_and(|i| i.source() == source)
            && c.ingest_rules == INGEST_RULES_VERSION
    };
    let mut current = BTreeMap::new();
    let mut same: BTreeMap<GlobalSubjectId, (CallsetId, bool)> = BTreeMap::new();
    for (id, c) in stored
        .iter()
        .filter_map(|id| Some((*id, engine.callset(*id)?)))
    {
        let is_current = c.status == CallsetStatus::Active;
        if (c.modality, c.partition, c.domain) != (params.modality, params.partition, params.domain)
            || !(is_current || is_set_aside(c.status, c.location.is_some()))
        {
            continue;
        }
        if is_current {
            current.insert(c.subject, id);
        }
        // The current one goes first.
        if same_file(&id, &c) && (is_current || !same.contains_key(&c.subject)) {
            same.insert(c.subject, (id, is_current));
        }
    }
    let mut out = BTreeMap::new();
    for p in planned {
        let step = match (same.get(&p.subject), current.get(&p.subject)) {
            (Some((id, false)), _) if args.make_current => {
                return Err(CoreError::Storage(format!(
                    "this file is stored already for sample {}, as callset {}, which is not \
                     current; use `warptile callsets --use {}`; nothing was ingested",
                    p.sample, id.0, id.0
                )));
            }
            (Some((id, _)), _) => Step::Stored(*id),
            (None, Some(id)) if args.make_current => {
                // Fails now if it cannot be replaced.
                engine.callsets_beside(*id)?;
                Step::Replace(*id)
            }
            (None, Some(_)) => Step::Keep,
            (None, None) => Step::First,
        };
        out.insert(p.callset, step);
    }
    Ok(out)
}

/// Plans what the site index lists afterwards, and adds the alleles of new current callsets to it.
/// `None` if all callsets are only stored, which changes nothing that readers see.
async fn plan_switch(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    callsets: &mut SpooledCallsets,
    new: &[PlannedCallset],
    steps: &BTreeMap<CallsetId, Step>,
) -> Result<Option<PendingErasure>, CoreError> {
    let becomes_current = |p: &&PlannedCallset| steps.get(&p.callset) != Some(&Step::Keep);
    let current: Vec<&PlannedCallset> = new.iter().filter(becomes_current).collect();
    if current.is_empty() {
        return Ok(None);
    }
    let subjects = current.iter().map(|p| p.subject).collect();
    let mut erasure = PendingErasure::plan(engine, meta, subjects, None, BTreeSet::new())?;
    let former = steps.values().filter_map(|step| match step {
        Step::Replace(old) => Some(*old),
        _ => None,
    });
    let former: Vec<CallsetId> = former.collect();
    erasure.add_named_by(engine, meta, &former).await?;
    let sites = callsets.take_sites();
    let in_file: BTreeSet<_> = sites.iter().map(|s| s.allele_uid).collect();
    let mut added = in_file.clone();
    for listed in meta.listed_among(&in_file)? {
        added.remove(&listed);
    }
    erasure.switch = Some(Switch {
        targets: current.iter().map(|p| p.callset).collect(),
        wanted: in_file,
        added,
        former: BTreeSet::new(),
    });
    meta.index_sites(sites);
    Ok(Some(erasure))
}

/// What the capsules of a store need that keeps only the tiles of current callsets.
struct TilesPlan {
    /// For the callsets that are replaced.
    aside: AsidePlan,
    /// The sorted sites of the file.
    in_file: Vec<CohortVariantSite>,
    /// Site list of the file, if it has several callsets.
    list: Option<u64>,
}

/// Like [`plan_switch`] for a store that keeps only the tiles of current callsets.
async fn plan_tiles(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    callsets: &mut SpooledCallsets,
    (new, sha256): (&[PlannedCallset], Option<&str>),
    steps: &BTreeMap<CallsetId, Step>,
) -> Result<(Option<PendingErasure>, TilesPlan), CoreError> {
    let mut in_file = callsets.take_sites();
    sort_and_dedup_sites(&mut in_file);
    let former = steps.values().filter_map(|step| match step {
        Step::Replace(old) => Some(*old),
        _ => None,
    });
    let former = former.collect();
    let file = sha256.map(|sha256| (sha256, in_file.as_slice()));
    let aside = plan_aside(engine, meta, &former, file).await?;
    aside.save_lists(meta)?;
    let kept = |p: &&PlannedCallset| steps.get(&p.callset) == Some(&Step::Keep);
    // A list is worth it, and found again, only if a capsule refers to it.
    let list = if new.len() > 1 && new.iter().any(|p| kept(&p)) {
        let id = meta.name_lists().next_id()?;
        let ids = new.iter().map(|p| p.callset).collect();
        let bytes = encode_list(id, &in_file, &ids)?;
        meta.name_lists().save(Some(&bytes))?;
        Some(id)
    } else {
        None
    };
    let current = new.iter().filter(|p| !kept(p));
    let current: Vec<&PlannedCallset> = current.collect();
    let plan = || {
        let targets: Vec<CallsetId> = current.iter().map(|p| p.callset).collect();
        let sites = in_file.clone();
        let mut erasure = plan_index_change(engine, meta, &targets, &former, &aside, sites)?;
        erasure.subjects.extend(current.iter().map(|p| p.subject));
        Ok::<_, CoreError>(erasure)
    };
    let erasure = (!current.is_empty()).then(plan).transpose()?;
    Ok((
        erasure,
        TilesPlan {
            aside,
            in_file,
            list,
        },
    ))
}

/// Registers names and karyotypes. Persons whom the store knows keep their name.
fn register_keeping_names(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    map: Option<&SampleMap>,
    karyotype: SexKaryotype,
    new: &[PlannedCallset],
) -> Result<(), CoreError> {
    meta.samples
        .load_subjects(new.iter().map(|p| p.subject.0))?;
    let mut fresh = Vec::new();
    let karyotypes = map.map(SampleMap::karyotypes).unwrap_or_default();
    for p in new {
        if let Some(existing) = meta.samples.get(p.subject.0).map(|s| s.name().to_owned()) {
            let given = karyotypes.get(&p.sample).copied().unwrap_or(karyotype);
            let known = engine.subject_karyotype(p.subject)?;
            let settled = if given == SexKaryotype::Unknown {
                known
            } else {
                given
            };
            if settled != known {
                engine.register_subject_karyotype(p.subject, settled)?;
            }
            meta.register_sample(p.subject.0, &existing, settled)?;
        } else {
            fresh.push(p.clone());
        }
    }
    register_samples(engine, meta, map, karyotype, &fresh)
}

async fn store(
    engine: &mut WarptileEngine,
    meta: &StoreMeta,
    callsets: &mut SpooledCallsets,
    steps: &BTreeMap<CallsetId, Step>,
    (min_witness_ad, domain): (u16, warptile_core::CallsetDomain),
    (cryptor, mut tiles): (Option<&dyn EnvelopeCryptor>, Option<&mut TilesPlan>),
) -> Result<Vec<Value>, CoreError> {
    let mut out = Vec::new();
    let mut lists = Lists::new(engine, meta.name_lists());
    let mut batch = ChangeBatch::default();
    let mut replaced = BTreeMap::new();
    while let Some(callset) = callsets.next_callset(cryptor.filter(|_| tiles.is_none()))? {
        let (id, subject) = (callset.data.callset_id, callset.data.subject);
        let step = steps.get(&id).copied();
        let records = callset.data.records.len();
        let (status, before, events) = match step {
            None | Some(Step::Stored(_)) => continue,
            Some(step) => {
                let mut sub = into_callset_submission(callset);
                sub.min_witness_ad = min_witness_ad;
                sub.domain = domain;
                if tiles.is_some() {
                    sub.capsule_bytes = Vec::new();
                }
                match step {
                    Step::Replace(old) => {
                        let aside = match &mut tiles {
                            Some(tiles) => tiles.aside.capsule(engine, meta, &mut lists, old)?,
                            None => None,
                        };
                        let change = engine.plan_replacement(old, sub, aside)?;
                        let change = with_beside(engine, meta, change).await?;
                        batch.push(engine, change).await?;
                        replaced.insert(id, out.len());
                        ("current", Some(old.0), (0, 0))
                    }
                    Step::Keep => {
                        if let Some(plan) = tiles.as_deref() {
                            let capsule = SlotCapsule::of_submission(
                                engine,
                                &mut lists,
                                &sub,
                                &plan.in_file,
                                plan.list,
                            )?;
                            sub.capsule_bytes = capsule.encode()?;
                        }
                        let receipt = engine.keep_callset(&sub).await?;
                        let events = (receipt.added_events, receipt.retracted_events);
                        ("kept", None, events)
                    }
                    _ => {
                        let receipt = engine.ingest_callset(sub).await?;
                        let events = (receipt.added_events, receipt.retracted_events);
                        ("current", None, events)
                    }
                }
            }
        };
        let name = meta.samples.get(subject.0).map(Sample::name);
        out.push(json!({
            "callset_id": id.0,
            "subject_id": subject.0,
            "sample_name": name,
            "stored_as": status,
            "replaces": before,
            "records": records,
            "added_events": events.0,
            "retracted_events": events.1,
        }));
    }
    for receipt in batch.finish(engine).await? {
        let row = replaced.get(&receipt.callset_id);
        if let Some(Value::Object(row)) = row.and_then(|&i| out.get_mut(i)) {
            row.insert("added_events".to_owned(), json!(receipt.added_events));
            let retracted = json!(receipt.retracted_events);
            row.insert("retracted_events".to_owned(), retracted);
        }
    }
    Ok(out)
}
