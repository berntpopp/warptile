//! Operations on several stored callsets of one slot, mixed with those of [`super::ops`].

use std::collections::BTreeSet;

use proptest::prelude::*;
use warptile_catalog::{
    CallsetStatus, CallsetSubmission, CleanupScope, CompactionOptions, SlotKind, WarptileEngine,
};
use warptile_core::{CallsetId, CoreError, PartitionKind};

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

impl ReferenceOracle {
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
                purged: false,
            },
        );
    }

    fn use_callset(&mut self, id: CallsetId) -> Option<CallsetId> {
        let sub = self.callsets[&id].submission.clone();
        let old = self.active_callset_id(sub.subject, sub.modality, sub.partition);
        if let Some(old) = old {
            self.callsets.get_mut(&old).unwrap().status = CallsetStatus::Kept;
        }
        self.install_callset(&sub);
        old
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
    let mut slots = BTreeSet::new();
    let (mut plans, mut expected) = (Vec::new(), Vec::new());
    for (pick, payload) in batch {
        let wanted = |c: &OracleCallsetMeta| match payload {
            Some(_) => c.status == CallsetStatus::Active,
            None => c.status.is_set_aside() && !c.purged,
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
        if let Some(new) = new {
            plans.push(engine.plan_replacement(id, new.clone()).unwrap());
            expected.push((id, Some(new)));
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
            let former = oracle.use_callset(id);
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
    match op {
        VersionOp::Other(op) => {
            apply_op(engine, oracle, op, universe, next).await;
            // These are durable with the next commit only.
            engine.flush().await.unwrap();
        }
        VersionOp::Current(s, m, payload) => {
            let sub = submission(next, universe, (*s, *m), payload);
            if oracle.shredded.contains(&sub.subject) {
                engine.ingest_callset(sub).await.unwrap_err();
            } else if let Some(old) =
                oracle.active_callset_id(sub.subject, sub.modality, sub.partition)
            {
                engine.replace_callset(old, sub.clone()).await.unwrap();
                oracle.replace_callset(old, &sub);
            } else {
                engine.ingest_callset(sub.clone()).await.unwrap();
                oracle.ingest_callset(&sub);
            }
        }
        VersionOp::Keep(s, m, payload) => {
            let sub = submission(next, universe, (*s, *m), payload);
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
            // Callsets that are not set aside are refused.
            let Some(id) = oracle.picked(*pick, |_| true) else {
                return;
            };
            let meta = oracle.callsets[&id].clone();
            let mut content = meta.submission.clone();
            content.capsule_bytes.clear();
            let result = engine.use_callset(&content).await;
            if meta.status.is_set_aside() {
                assert_eq!(result.unwrap().set_aside, oracle.use_callset(id));
            } else {
                result.unwrap_err();
            }
        }
        VersionOp::SetAside(pick) => {
            if let Some(id) = oracle.picked(*pick, |c| c.status == CallsetStatus::Active) {
                engine.set_aside_callset(id).await.unwrap();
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
                assert_eq!(result.is_ok(), meta.purged);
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
