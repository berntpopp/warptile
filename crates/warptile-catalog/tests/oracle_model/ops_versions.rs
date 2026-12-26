//! Operations on several stored callsets of one slot, mixed with those of [`super::ops`].

use std::collections::{BTreeMap, BTreeSet};

use proptest::prelude::*;
use warptile_catalog::{
    AlleleNumbers, BandFact, CallsetStatus, CallsetSubmission, CleanupScope, CompactionOptions,
    Fact, FactOwner, QueryPolicy, SlotKind, WarptileEngine, WindowFact, decode_stored_facts,
    encode_stored_facts,
};
use warptile_core::{AlleleUid, CallsetId, CoreError, PartitionKind};

use super::ops::{GermlinePayloadGen, Op, SomaticCallGen, arb_op};
use super::ops_exec::{
    alloc_callset_id, apply_op, build_germline_submission, build_somatic_submission,
};
use super::oracle::{OracleCallsetMeta, ReferenceOracle};
use super::{Universe, modality_from_idx};

/// Subjects and technologies are few, so that a slot often has several callsets.
const SUBJECTS: usize = 3;
const MODALITIES: usize = 2;

/// Genotypes of a new callset.
#[derive(Debug, Clone)]
pub enum Payload {
    Germline(GermlinePayloadGen),
    Somatic(Vec<SomaticCallGen>),
}

/// Which outdated files to delete.
#[derive(Debug, Clone, Copy)]
pub enum Cleaning {
    /// Those of this engine.
    Own,
    /// All of them.
    Everything,
    /// All that no snapshot of the last day needs.
    WithReaders,
}

/// One step. `pick` chooses among the callsets to which the step applies.
#[derive(Debug, Clone)]
pub enum VersionOp {
    Other(Op),
    /// Ingests, or replaces the current callset.
    Current(usize, usize, Payload),
    Keep(usize, usize, Payload),
    Use(usize),
    SetAside(usize),
    /// Changes the current callsets of several slots at once: a payload
    /// replaces the current one, without one a stored callset is used.
    Batch(Vec<(usize, Option<Payload>)>),
    Purge(usize),
    /// Erases a subject from every object.
    Erase(usize),
    /// Drops the engine without a flush and opens the store again.
    Crash,
    /// Deletes outdated files.
    CleanUp(Cleaning),
}

fn arb_payload() -> impl Strategy<Value = Payload> {
    // The strategies of the payloads are part of those of the operations.
    arb_op().prop_filter_map("an ingest", |op| match op {
        Op::IngestOrReplaceGermline { payload, .. } => Some(Payload::Germline(payload)),
        Op::IngestOrReplaceSomatic { calls, .. } => Some(Payload::Somatic(calls)),
        _ => None,
    })
}

fn arb_other() -> impl Strategy<Value = Op> {
    arb_op().prop_filter("no ingest", |op| {
        !matches!(
            op,
            Op::IngestOrReplaceGermline { .. }
                | Op::IngestOrReplaceSomatic { .. }
                // An opaque column cannot be erased.
                | Op::SwapDetachedColumn { .. }
        )
    })
}

fn arb_version_op() -> impl Strategy<Value = VersionOp> {
    let slot = || (0..SUBJECTS, 0..MODALITIES, arb_payload());
    prop_oneof![
        5 => slot().prop_map(|(s, m, p)| VersionOp::Current(s, m, p)),
        6 => slot().prop_map(|(s, m, p)| VersionOp::Keep(s, m, p)),
        8 => any::<usize>().prop_map(VersionOp::Use),
        3 => any::<usize>().prop_map(VersionOp::SetAside),
        6 => prop::collection::vec((any::<usize>(), prop::option::of(arb_payload())), 1..=4)
            .prop_map(VersionOp::Batch),
        3 => any::<usize>().prop_map(VersionOp::Purge),
        1 => (0..SUBJECTS).prop_map(VersionOp::Erase),
        4 => Just(VersionOp::Crash),
        5 => prop_oneof![
            Just(Cleaning::Own),
            Just(Cleaning::Everything),
            Just(Cleaning::WithReaders),
        ]
        .prop_map(VersionOp::CleanUp),
        8 => arb_other().prop_map(VersionOp::Other),
    ]
}

/// Strategy producing a sequence of steps.
pub fn arb_version_ops(min: usize, max: usize) -> impl Strategy<Value = Vec<VersionOp>> {
    prop::collection::vec(arb_version_op(), min..=max)
}

fn submission(
    next: &mut u64,
    universe: &Universe,
    (subject, modality): (usize, usize),
    payload: &Payload,
) -> CallsetSubmission {
    let (id, subject) = (alloc_callset_id(next), universe.subjects[subject]);
    let modality = modality_from_idx(modality);
    match payload {
        Payload::Germline(p) => build_germline_submission(id, subject, modality, p, universe),
        Payload::Somatic(c) => build_somatic_submission(id, subject, modality, c, false, universe),
    }
}

/// A capsule for profiles that store tiles only.
fn fact_capsule(facts: &BTreeSet<WindowFact>) -> Vec<u8> {
    let mut numbers = AlleleNumbers::default();
    let bytes = encode_stored_facts(facts, &mut numbers).unwrap();
    serde_json::to_vec(&(numbers.alleles(), bytes)).unwrap()
}

/// The facts in the capsule of a stored callset.
async fn facts_in_capsule(engine: &WarptileEngine, id: CallsetId) -> BTreeSet<WindowFact> {
    let capsule = engine.read_callset_capsule(id).await.unwrap();
    let (alleles, bytes): (Vec<AlleleUid>, Vec<u8>) = serde_json::from_slice(&capsule).unwrap();
    let desc = engine.partitions().callsets.get(&id).unwrap();
    let owner = FactOwner {
        subject: desc.subject,
        modality: desc.modality,
        slot: SlotKind::of(desc.partition),
    };
    decode_stored_facts(&bytes, owner, &alleles).unwrap()
}

/// `facts` of one callset with the reference bands as a tile has them: one band per position, the
/// highest of those that cover it, whether or not the submitted blocks overlapped.
fn bands_by_position(facts: &BTreeSet<WindowFact>) -> BTreeSet<WindowFact> {
    let (mut out, mut blocks) = (BTreeSet::new(), BTreeMap::<_, Vec<BandFact>>::new());
    for &(window, fact) in facts {
        if let Fact::Band(band) = fact {
            blocks.entry(window).or_default().push(band);
        } else {
            out.insert((window, fact));
        }
    }
    for (window, blocks) in blocks {
        let ends = blocks
            .iter()
            .flat_map(|b| [b.start_0based, b.end_0based_excl]);
        let ends: Vec<u32> = ends.collect::<BTreeSet<_>>().into_iter().collect();
        let mut merged: Vec<BandFact> = Vec::new();
        for pair in ends.windows(2) {
            let covers = |b: &&BandFact| b.start_0based <= pair[0] && pair[0] < b.end_0based_excl;
            let Some(&highest) = blocks.iter().filter(covers).max_by_key(|b| b.band) else {
                continue;
            };
            match merged.last_mut() {
                Some(l) if l.end_0based_excl == pair[0] && l.band == highest.band => {
                    l.end_0based_excl = pair[1];
                }
                _ => merged.push(BandFact {
                    start_0based: pair[0],
                    end_0based_excl: pair[1],
                    ..highest
                }),
            }
        }
        out.extend(merged.into_iter().map(|b| (window, Fact::Band(b))));
    }
    out
}

/// The capsule that the callset `id` needs before it is set aside, if it has none.
fn capsule_for(engine: &WarptileEngine, id: CallsetId) -> Option<Vec<u8>> {
    let has = engine
        .partitions()
        .callsets
        .get(&id)
        .unwrap()
        .location
        .is_some();
    (!has).then(|| fact_capsule(&engine.facts_of_current(id).unwrap()))
}

impl ReferenceOracle {
    fn note_capsule(&mut self, id: CallsetId, capsule: Option<&Vec<u8>>) {
        if let Some(capsule) = capsule {
            let meta = self.callsets.get_mut(&id).unwrap();
            meta.capsule_bytes.clone_from(capsule);
        }
    }

    fn picked(
        &self,
        pick: usize,
        wanted: impl Fn(&OracleCallsetMeta) -> bool,
    ) -> Option<CallsetId> {
        let ids: Vec<CallsetId> = self
            .callsets
            .iter()
            .filter(|(_, c)| wanted(c))
            .map(|(id, _)| *id)
            .collect();
        (!ids.is_empty()).then(|| ids[pick % ids.len()])
    }

    fn keep_callset(&mut self, sub: &CallsetSubmission) {
        self.stripes
            .entry(sub.subject.stripe_id().unwrap())
            .or_default();
        self.callsets.insert(
            sub.callset_id,
            OracleCallsetMeta {
                subject: sub.subject,
                modality: sub.modality,
                partition: sub.partition,
                capsule_bytes: sub.capsule_bytes.clone(),
                status: CallsetStatus::Kept,
                submission: sub.clone(),
                min_dp: self.policy.min_dp,
                purged: false,
            },
        );
    }

    /// A `.warp` capsule is read by the present policy. One of facts has those of the ingest, as the
    /// tiles had before (`has_facts`).
    fn use_callset(&mut self, id: CallsetId, has_facts: bool) -> Option<CallsetId> {
        let sub = self.callsets[&id].submission.clone();
        let old = self.active_callset_id(sub.subject, sub.modality, sub.partition);
        if let Some(old) = old {
            self.callsets.get_mut(&old).unwrap().status = CallsetStatus::Kept;
        }
        let capsule = self.callsets[&id].capsule_bytes.clone();
        let (present, first) = (self.policy.min_dp, self.callsets[&id].min_dp);
        if has_facts {
            self.policy.min_dp = first;
        }
        self.install_callset(&sub);
        self.policy.min_dp = present;
        self.note_capsule(id, Some(&capsule));
        old
    }
}

/// Makes a stored callset the current one.
async fn use_stored(engine: &mut WarptileEngine, oracle: &mut ReferenceOracle, pick: usize) {
    let tiles_only = engine.storage_profile().is_locus_only();
    // Callsets that are not set aside are refused.
    let Some(id) = oracle.picked(pick, |_| true) else {
        return;
    };
    let meta = oracle.callsets[&id].clone();
    let mut content = meta.submission.clone();
    content.capsule_bytes.clear();
    let usable = meta.status.is_set_aside() && !meta.capsule_bytes.is_empty();
    let result = if tiles_only && usable {
        let facts = facts_in_capsule(engine, id).await;
        let present = oracle.policy;
        engine.set_query_policy(QueryPolicy {
            min_dp: meta.min_dp,
            ..present
        });
        let submitted = engine.facts_of_submission(&content).unwrap();
        engine.set_query_policy(present);
        assert_eq!(bands_by_position(&facts), bands_by_position(&submitted));
        let old = oracle.active_callset_id(content.subject, content.modality, content.partition);
        let aside = old.and_then(|old| capsule_for(engine, old));
        if let (Some(old), true) = (old, aside.is_some()) {
            // Without a capsule its genotypes would be lost.
            engine
                .use_callset_facts(id, &facts, None)
                .await
                .unwrap_err();
            oracle.note_capsule(old, aside.as_ref());
        }
        engine.use_callset_facts(id, &facts, aside.as_deref()).await
    } else {
        engine.use_callset(&content).await
    };
    if usable {
        assert_eq!(
            result.unwrap().set_aside,
            oracle.use_callset(id, tiles_only)
        );
    } else {
        result.unwrap_err();
    }
}

/// Changes several slots at once, in the log or in one compaction depending on the configuration.
async fn apply_batch(
    engine: &mut WarptileEngine,
    oracle: &mut ReferenceOracle,
    batch: &[(usize, Option<Payload>)],
    universe: &Universe,
    next: &mut u64,
) {
    let tiles_only = engine.storage_profile().is_locus_only();
    let mut slots = BTreeSet::new();
    let (mut plans, mut expected) = (Vec::new(), Vec::new());
    for (pick, payload) in batch {
        let wanted = |c: &OracleCallsetMeta| match payload {
            Some(_) => c.status == CallsetStatus::Active,
            None => c.status.is_set_aside() && !c.purged && !c.capsule_bytes.is_empty(),
        };
        let Some(id) = oracle.picked(*pick, wanted) else {
            continue;
        };
        let old = oracle.callsets[&id].submission.clone();
        if !slots.insert((old.subject, old.modality, SlotKind::of(old.partition))) {
            continue;
        }
        let new = payload.as_ref().map(|payload| {
            let id = alloc_callset_id(next);
            let (subject, modality) = (old.subject, old.modality);
            match (payload, old.partition) {
                (Payload::Germline(p), PartitionKind::GermlineDiploid) => {
                    build_germline_submission(id, subject, modality, p, universe)
                }
                (Payload::Somatic(c), PartitionKind::SomaticDisjoint) => {
                    build_somatic_submission(id, subject, modality, c, false, universe)
                }
                _ => {
                    let mut same = old.clone();
                    same.callset_id = id;
                    same
                }
            }
        });
        if let Some(mut new) = new {
            let mut aside = None;
            if tiles_only {
                new.capsule_bytes.clear();
                aside = new.callset_id.0.is_multiple_of(2).then_some(id);
            }
            let aside = aside.and_then(|old| capsule_for(engine, old));
            oracle.note_capsule(id, aside.as_ref());
            plans.push(engine.plan_replacement(id, new.clone(), aside).unwrap());
            expected.push((id, Some(new)));
        } else if tiles_only {
            let facts = facts_in_capsule(engine, id).await;
            let former = oracle.active_callset_id(old.subject, old.modality, old.partition);
            let aside = former.and_then(|former| capsule_for(engine, former));
            if let (Some(former), true) = (former, aside.is_some()) {
                let lossy = engine.plan_use_facts(id, facts.clone(), None);
                assert!(lossy.is_err());
                oracle.note_capsule(former, aside.as_ref());
            }
            plans.push(engine.plan_use_facts(id, facts, aside).unwrap());
            expected.push((id, None));
        } else {
            let mut content = old;
            content.capsule_bytes.clear();
            plans.push(engine.plan_use(content).unwrap());
            expected.push((id, None));
        }
    }
    let stripes: BTreeSet<_> = slots.iter().map(|s| s.0.stripe_id().unwrap()).collect();
    let generation = |e: &WarptileEngine| -> Vec<_> {
        let of = stripes.iter().map(|s| (*s, e.stripe_generation(*s)));
        of.collect()
    };
    let before = generation(engine);
    let receipts = engine.change_callsets(plans).await.unwrap();
    assert_eq!(receipts.len(), expected.len());
    for (receipt, (id, new)) in receipts.iter().zip(expected) {
        if let Some(new) = new {
            assert_eq!(
                (receipt.callset_id, receipt.former),
                (new.callset_id, Some(id))
            );
            oracle.replace_callset(id, &new);
        } else {
            let former = oracle.use_callset(id, tiles_only);
            assert_eq!((receipt.callset_id, receipt.former), (id, former));
        }
    }
    for ((stripe, old), (_, new)) in before.into_iter().zip(generation(engine)) {
        if old != new {
            oracle.compact_stripe(stripe, CompactionOptions { force: true });
        }
    }
}

/// Deletes all outdated files, which a second cleanup must find gone.
async fn clean_up(engine: &WarptileEngine, exclusive: bool) {
    let mut scope = CleanupScope {
        exclusive,
        dry_run: true,
    };
    let planned = engine.clean_up(scope).await.unwrap();
    scope.dry_run = false;
    assert_eq!(engine.clean_up(scope).await.unwrap(), planned);
    let after = engine.clean_up(scope).await.unwrap();
    assert_eq!((after.total().files, after.waiting), (0, planned.waiting));
    if exclusive {
        assert_eq!(after.waiting.files, 0);
    }
}

/// Executes one step on both sides. Crashes are left to the caller.
pub async fn apply_version_op(
    engine: &mut WarptileEngine,
    oracle: &mut ReferenceOracle,
    op: &VersionOp,
    universe: &Universe,
    next: &mut u64,
) {
    let tiles_only = engine.storage_profile().is_locus_only();
    match op {
        VersionOp::Other(op) => {
            apply_op(engine, oracle, op, universe, next).await;
            // These are durable with the next commit only.
            engine.flush().await.unwrap();
        }
        VersionOp::Current(s, m, payload) => {
            let mut sub = submission(next, universe, (*s, *m), payload);
            if tiles_only {
                sub.capsule_bytes.clear();
            }
            if oracle.shredded.contains(&sub.subject) {
                engine.ingest_callset(sub).await.unwrap_err();
            } else if let Some(old) =
                oracle.active_callset_id(sub.subject, sub.modality, sub.partition)
            {
                // Without a capsule the old genotypes are lost, as they are when a file is corrected.
                let keep = tiles_only && sub.callset_id.0.is_multiple_of(2);
                let aside = keep.then(|| capsule_for(engine, old)).flatten();
                oracle.note_capsule(old, aside.as_ref());
                let result = engine.replace_with_capsule(old, sub.clone(), aside).await;
                result.unwrap();
                oracle.replace_callset(old, &sub);
            } else {
                engine.ingest_callset(sub.clone()).await.unwrap();
                oracle.ingest_callset(&sub);
            }
        }
        VersionOp::Keep(s, m, payload) => {
            let mut sub = submission(next, universe, (*s, *m), payload);
            if tiles_only {
                sub.capsule_bytes = fact_capsule(&engine.facts_of_submission(&sub).unwrap());
            }
            let result = engine.keep_callset(&sub).await;
            if oracle.shredded.contains(&sub.subject) {
                assert!(matches!(result, Err(CoreError::CryptoShredded(_))));
            } else {
                let receipt = result.unwrap();
                assert_eq!((receipt.added_events, receipt.retracted_events), (0, 0));
                oracle.keep_callset(&sub);
            }
        }
        VersionOp::Use(pick) => {
            use_stored(engine, oracle, *pick).await;
        }
        VersionOp::SetAside(pick) => {
            if let Some(id) = oracle.picked(*pick, |c| c.status == CallsetStatus::Active) {
                let capsule = capsule_for(engine, id);
                let result = engine.set_aside_with_capsule(id, capsule.as_deref()).await;
                result.unwrap();
                oracle.note_capsule(id, capsule.as_ref());
                oracle.retire_callset(id, CallsetStatus::Kept);
                engine.set_aside_callset(id).await.unwrap_err();
            }
        }
        VersionOp::Batch(batch) => apply_batch(engine, oracle, batch, universe, next).await,
        VersionOp::Purge(pick) => {
            let Some(id) = oracle.picked(*pick, |c| c.status != CallsetStatus::Shredded) else {
                return;
            };
            let meta = &oracle.callsets[&id];
            let stripe = meta.subject.stripe_id().unwrap();
            let before = engine.stripe_generation(stripe);
            let result = engine.purge_callset(id).await;
            if !meta.status.is_set_aside() {
                // Repeating it is allowed, because an error may have interrupted it.
                let erased = meta.purged || meta.capsule_bytes.is_empty();
                let repeated = meta.status == CallsetStatus::Deleted && erased;
                assert_eq!(result.is_ok(), repeated);
                return;
            }
            result.unwrap();
            if engine.stripe_generation(stripe) != before {
                oracle.compact_stripe(stripe, CompactionOptions { force: true });
            }
            let meta = oracle.callsets.get_mut(&id).unwrap();
            (meta.status, meta.purged) = (CallsetStatus::Deleted, true);
        }
        VersionOp::Erase(s) => {
            let subject = universe.subjects[*s];
            let stripe = subject.stripe_id().unwrap();
            let before = engine.stripe_generation(stripe);
            engine.shred_and_scrub_subject(subject).await.unwrap();
            oracle.shred_subject(subject);
            if engine.stripe_generation(stripe) != before {
                oracle.compact_stripe(stripe, CompactionOptions { force: true });
            }
        }
        VersionOp::CleanUp(Cleaning::Own) => {
            engine.clean_up_superseded().await.unwrap();
        }
        VersionOp::CleanUp(cleaning) => {
            clean_up(engine, matches!(cleaning, Cleaning::Everything)).await;
        }
        VersionOp::Crash => {}
    }
}
