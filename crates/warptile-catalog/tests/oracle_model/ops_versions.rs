//! Operations on several stored callsets of one slot, mixed with those of [`super::ops`].

use proptest::prelude::*;
use std::collections::BTreeSet;

use warptile_catalog::{
    AlleleNumbers, CallsetStatus, CallsetSubmission, CompactionOptions, FactOwner, SlotKind,
    WarptileEngine, WindowFact, decode_stored_facts, encode_stored_facts,
};
use warptile_core::{AlleleUid, CallsetId, CoreError};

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

/// One step. `pick` chooses among the callsets to which the step applies.
#[derive(Debug, Clone)]
pub enum VersionOp {
    Other(Op),
    /// Ingests, or replaces the current callset.
    Current(usize, usize, Payload),
    Keep(usize, usize, Payload),
    Use(usize),
    SetAside(usize),
    Purge(usize),
    /// Erases a subject from every object.
    Erase(usize),
    /// Drops the engine without a flush and opens the store again.
    Crash,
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
        3 => any::<usize>().prop_map(VersionOp::Purge),
        1 => (0..SUBJECTS).prop_map(VersionOp::Erase),
        4 => Just(VersionOp::Crash),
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
    let desc = &engine.partitions().callsets[&id];
    let owner = FactOwner {
        subject: desc.subject,
        modality: desc.modality,
        slot: SlotKind::of(desc.partition),
    };
    decode_stored_facts(&bytes, owner, &alleles).unwrap()
}

/// The capsule that the callset `id` needs before it is set aside, if it has none.
fn capsule_for(engine: &WarptileEngine, id: CallsetId) -> Option<Vec<u8>> {
    let has = engine.partitions().callsets[&id].location.is_some();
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
        let capsule = self.callsets[&id].capsule_bytes.clone();
        self.install_callset(&sub);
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
        assert_eq!(facts, engine.facts_of_submission(&content).unwrap());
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
        assert_eq!(result.unwrap().set_aside, oracle.use_callset(id));
    } else {
        result.unwrap_err();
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
        VersionOp::Crash => {}
    }
}
