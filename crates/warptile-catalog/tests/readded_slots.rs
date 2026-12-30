//! Deleting a germline callset only hides its facts. These tests check that no read shows them, and
//! that a new callset in the same slot does not bring them back, whichever way it is ingested. Every
//! store is compared with one that never held the deleted callset.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use crate::durability;

use std::collections::BTreeMap;

use durability::{CHR1, open, sub, subj};
use tempfile::TempDir;
use warptile_catalog::facts::{Fact, derive_callset_facts};
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, LocusQuery, RegionSiteSummary, WarptileEngine,
};
use warptile_core::{
    AlleleUid, CallabilityBand, CallsetId, CoordSystemDigest, GenotypeCall, LocusAnchor,
    ModalitySlot, PartitionKind, RefBlockAttrs, ReferenceBlockInterval, SexKaryotype,
    SubjectStripeId, VariantClass, WindowId,
};

const FORCE: CompactionOptions = CompactionOptions { force: true };
/// The first site is that of every other callset; the last lies in a window of its own.
const SITES: [u32; 5] = [10_000, 10_500, 30_000, 70_000, 300_000];

#[derive(Debug, Clone, Copy, PartialEq)]
enum Way {
    Single,
    Bulk,
    Stream,
}

/// Heterozygous calls of `subject` at `sites`, and reference blocks over the first `covered` bases.
fn callset(
    id: u64,
    local: u16,
    modality: ModalitySlot,
    sites: &[u32],
    covered: u32,
) -> CallsetSubmission {
    let mut out = sub(id, subj(0, local));
    out.modality = modality;
    let template = out.records.pop().unwrap();
    for &pos in sites {
        let mut record = template.clone();
        record.anchor = LocusAnchor::Linear {
            contig: CHR1,
            pos_0based: pos,
            ref_len: 1,
        };
        let coords = CoordSystemDigest::from_descriptor("GRCh38-durability");
        record.allele_uid = AlleleUid::compute(coords, &record.anchor, &record.payload);
        record.gt = GenotypeCall::diploid(Some(1), Some(0), true);
        out.records.push(record);
    }
    out.ref_blocks.push(ReferenceBlockInterval {
        contig: CHR1,
        start_0based: 0,
        end_0based_excl: covered,
        band: CallabilityBand::Band3HighPass,
        min_gq: 40,
        min_dp: 30,
        attrs: RefBlockAttrs::default(),
    });
    out
}

fn first(id: u64) -> CallsetSubmission {
    callset(id, 1, ModalitySlot::SrsWgs, &SITES, 400_000)
}

/// Shares one site with [`first`], drops the others and covers less.
fn second(id: u64) -> CallsetSubmission {
    callset(id, 1, ModalitySlot::SrsWgs, &[10_500, 31_000], 40_000)
}

fn others() -> Vec<CallsetSubmission> {
    vec![
        callset(10, 2, ModalitySlot::SrsWgs, &SITES, 400_000),
        callset(11, 3, ModalitySlot::HiFiWgs, &SITES[..3], 80_000),
    ]
}

async fn add(e: &mut WarptileEngine, way: Way, new: CallsetSubmission) {
    match way {
        Way::Single => {
            e.ingest_callset(new).await.unwrap();
        }
        Way::Bulk => {
            e.ingest_bulk_and_compact(vec![new], SexKaryotype::Unknown)
                .await
                .unwrap();
        }
        Way::Stream => {
            let stripe = new.subject.stripe_id().unwrap();
            let mut chunks: Vec<BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>> = Vec::new();
            let min_dp = e.current_snapshot().policy.min_dp;
            for (window, fact) in derive_callset_facts(&new, min_dp).unwrap() {
                // Two chunks per window, so that the second one meets the tile of the first.
                for _ in chunks.len()..2 {
                    chunks.push(BTreeMap::new());
                }
                let chunk = usize::from(matches!(fact, Fact::Call(_)));
                let slot = chunks.get_mut(chunk).unwrap();
                slot.entry((stripe, window)).or_default().push(fact);
            }
            let meta = (
                new.callset_id,
                new.subject,
                new.modality,
                PartitionKind::GermlineDiploid,
                None,
            );
            let capsule = (new.callset_id, new.subject, new.capsule_bytes);
            e.ingest_bulk_window_stream([meta], SexKaryotype::Unknown, chunks, [capsule])
                .await
                .unwrap();
        }
    }
}

type Seen = (Vec<RegionSiteSummary>, Vec<String>);

/// Everything that queries show, without alleles that nobody carries.
fn seen(e: &WarptileEngine) -> Seen {
    let rows = e
        .query_region_summary(CHR1, 0, 500_000, VariantClass::Snv)
        .unwrap();
    let rows: Vec<_> = rows.into_iter().filter(|r| r.ac > 0).collect();
    let mut loci = Vec::new();
    for pos in SITES.into_iter().chain([5, 31_000, 60_000, 200_000]) {
        let query = LocusQuery::at(CHR1, pos, VariantClass::Snv);
        loci.push(format!("{pos} {:?}", e.query_locus_an(&query).unwrap()));
        for row in rows.iter().filter(|r| r.pos_0based == pos) {
            let query = query.clone().with_allele(row.allele_uid);
            loci.push(format!("{:?}", e.query_locus_an(&query).unwrap()));
            loci.push(format!("{:?}", e.query_carriers(&query).unwrap()));
        }
    }
    (rows, loci)
}

async fn compact(e: &mut WarptileEngine) {
    e.compact_stripe(SubjectStripeId(0), FORCE).await.unwrap();
}

/// What a store shows that got only `callsets`.
async fn expected(callsets: Vec<CallsetSubmission>) -> Seen {
    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), true).await;
    for new in callsets {
        e.ingest_callset(new).await.unwrap();
    }
    compact(&mut e).await;
    seen(&e)
}

/// Deletes [`first`] and puts [`second`] in its slot. `compacted`: the first is in a tile rather
/// than in the log. `sibling`: the subject keeps a callset of another modality.
async fn check(way: Way, compacted: bool, sibling: bool) {
    let label = format!("{way:?} compacted {compacted} sibling {sibling}");
    let mut kept = others();
    if sibling {
        kept.push(callset(12, 1, ModalitySlot::OntWgs, &SITES[1..4], 90_000));
    }
    let mut after = kept.clone();
    after.push(second(2));
    let (without, with_second) = (expected(kept.clone()).await, expected(after).await);
    assert_ne!(without, with_second);

    let dir = TempDir::new().unwrap();
    let mut e = open(dir.path(), true).await;
    e.ingest_callset(first(1)).await.unwrap();
    for new in kept {
        e.ingest_callset(new).await.unwrap();
    }
    if compacted {
        compact(&mut e).await;
    }
    assert_ne!(seen(&e), without, "{label}");
    e.delete_callset(CallsetId(1)).unwrap();
    assert_eq!(seen(&e), without, "{label}: deleted");
    e.flush().await.unwrap();
    drop(e);
    let mut e = open(dir.path(), true).await;
    assert_eq!(seen(&e), without, "{label}: deleted, reopened");

    add(&mut e, way, second(2)).await;
    assert_eq!(seen(&e), with_second, "{label}: added again");
    drop(e);
    let mut e = open(dir.path(), true).await;
    assert_eq!(seen(&e), with_second, "{label}: added again, reopened");

    e.delete_callset(CallsetId(2)).unwrap();
    assert_eq!(seen(&e), without, "{label}: deleted twice");
    add(&mut e, way, second(3)).await;
    compact(&mut e).await;
    assert_eq!(seen(&e), with_second, "{label}: compacted");
}

#[tokio::test]
async fn deleted_facts_stay_hidden_after_a_single_ingest() {
    for (compacted, sibling) in [(false, false), (false, true), (true, false), (true, true)] {
        Box::pin(check(Way::Single, compacted, sibling)).await;
    }
}

#[tokio::test]
async fn deleted_facts_stay_hidden_after_a_bulk_ingest() {
    for (compacted, sibling) in [(false, false), (false, true), (true, false), (true, true)] {
        Box::pin(check(Way::Bulk, compacted, sibling)).await;
    }
}

#[tokio::test]
async fn deleted_facts_stay_hidden_after_a_streamed_ingest() {
    for (compacted, sibling) in [(false, false), (false, true), (true, false), (true, true)] {
        Box::pin(check(Way::Stream, compacted, sibling)).await;
    }
}
