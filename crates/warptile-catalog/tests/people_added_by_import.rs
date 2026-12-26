//! After an import that only added people, their counts are added to the stored window summaries.
//! Whatever else changes before the summaries are written must have them built again. Equality with
//! the genotypes after random operations is checked by `differential_oracle.rs`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod durability;

use std::path::Path;

use durability::{CHR1, open, sub, subj};
use tempfile::TempDir;
use warptile_catalog::facts::derive_callset_facts;
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, RegionSiteSummary, SiteCounts, WarptileEngine,
    allele_list_digest,
};
use warptile_core::{
    AlleleUid, AssayScope, CallsetId, ContigPloidyKind, ModalitySlot, SexKaryotype,
    SubjectStripeId, VariantClass, WindowId,
};

const SNV: VariantClass = VariantClass::Snv;
const FORCE: CompactionOptions = CompactionOptions { force: true };

async fn import(e: &mut WarptileEngine, callsets: Vec<CallsetSubmission>) {
    let mut chunks = std::collections::BTreeMap::new();
    for sub in &callsets {
        let stripe = sub.subject.stripe_id().unwrap();
        for (window, fact) in derive_callset_facts(sub, 1).unwrap() {
            let facts: &mut Vec<_> = chunks.entry((stripe, window)).or_default();
            facts.push(fact);
        }
    }
    let meta = callsets
        .iter()
        .map(|s| (s.callset_id, s.subject, s.modality, s.partition, None));
    let meta: Vec<_> = meta.collect();
    let capsules = callsets
        .iter()
        .map(|s| (s.callset_id, s.subject, s.capsule_bytes.clone()));
    e.ingest_bulk_window_stream(meta, SexKaryotype::XX, [chunks], capsules)
        .await
        .unwrap();
}

/// Two people in each of the stripes 0 and 1 with a summary, then one more in stripe 0 and the
/// first one of stripe 2 without a new summary.
async fn with_added_people(dir: &Path) -> WarptileEngine {
    let mut e = open(dir, true).await;
    e.set_contig_ploidy_kind(CHR1, ContigPloidyKind::ChrX);
    let first = [(0, 0, 0), (1, 1, 1), (2, 0, 2), (3, 1, 3)];
    let first = first.map(|(id, stripe, local)| sub(id, subj(stripe, local)));
    import(&mut e, first.into()).await;
    refresh(&mut e).await;
    assert_eq!(e.window_summaries_added_to(), 0, "there was none before");
    import(&mut e, vec![sub(20, subj(0, 20)), sub(21, subj(2, 0))]).await;
    e
}

async fn refresh(e: &mut WarptileEngine) {
    e.refresh_window_summaries(&|_| Vec::new()).await.unwrap();
}

/// Compares the summary with the genotypes. Returns the number of callable people.
fn check(e: &WarptileEngine, name: &str) -> u64 {
    let window: WindowId = e.region_windows(CHR1, &(0..u32::MAX))[0];
    let rows = e.query_window_summary(window, &(0..u32::MAX), SNV, &[]);
    let rows = rows.unwrap();
    let alleles: Vec<AlleleUid> = rows.iter().map(|r| r.allele_uid).collect();
    let digest = allele_list_digest(&alleles);
    let summary = e.window_summary_of(window, SNV, &digest, || Ok(alleles));
    let summary = summary.unwrap().expect(name);
    let found = summary.rows().iter();
    let found: Vec<SiteCounts> = found.map(|&i| summary.distinct()[i as usize]).collect();
    let counted: Vec<SiteCounts> = rows.iter().map(RegionSiteSummary::site_counts).collect();
    assert_eq!(found, counted, "{name}");
    counted[0].callable_subjects
}

fn without_calls(id: u64, stripe: u32, local: u16) -> CallsetSubmission {
    let mut out = sub(id, subj(stripe, local));
    out.records.clear();
    out
}

#[tokio::test]
async fn people_are_added_only_if_nothing_else_changed() {
    let changes = [
        ("nothing", 6, true),
        ("reopened", 6, false),
        ("deleted", 5, false),
        ("erased", 5, false),
        ("replaced", 5, false),
        ("switched", 5, false),
        ("karyotype", 6, false),
        ("scope", 0, false),
        ("compacted", 6, false),
        ("imported again", 7, false),
        ("known person imported", 6, false),
        ("added by log to the same stripe", 7, false),
        // Their counts are added when the summary is read.
        ("added by log to another stripe", 7, true),
    ];
    for (name, people, is_added) in changes {
        let dir = TempDir::new().unwrap();
        let mut e = with_added_people(dir.path()).await;
        match name {
            "reopened" => {
                drop(e);
                e = open(dir.path(), true).await;
                e.set_contig_ploidy_kind(CHR1, ContigPloidyKind::ChrX);
            }
            "deleted" => {
                e.delete_callset(CallsetId(1)).unwrap();
            }
            "erased" => {
                e.shred_and_scrub_subject(subj(1, 1)).await.unwrap();
            }
            "replaced" => {
                let new = without_calls(30, 0, 0);
                e.replace_callset(CallsetId(0), new).await.unwrap();
            }
            "switched" => {
                // The current version of the first person now has no calls.
                let other = without_calls(30, 0, 0);
                e.keep_callset(&other).await.unwrap();
                e.use_callset(&other).await.unwrap();
            }
            "karyotype" => {
                let person = subj(1, 3);
                e.register_subject_karyotype(person, SexKaryotype::XY)
                    .unwrap();
            }
            "scope" => {
                for modality in ModalitySlot::ALL {
                    e.set_assay_scope(modality, AssayScope::Empty);
                }
            }
            "compacted" => {
                e.compact_stripe(SubjectStripeId(0), FORCE).await.unwrap();
            }
            "imported again" => import(&mut e, vec![sub(30, subj(0, 30))]).await,
            "known person imported" => {
                let mut other = sub(30, subj(1, 1));
                other.modality = ModalitySlot::SrsWgs;
                import(&mut e, vec![other]).await;
            }
            "added by log to the same stripe" => {
                e.ingest_callset(sub(30, subj(0, 30))).await.unwrap();
            }
            "added by log to another stripe" => {
                e.ingest_callset(sub(30, subj(1, 30))).await.unwrap();
            }
            _ => {}
        }
        refresh(&mut e).await;
        assert_eq!(e.window_summaries_added_to() > 0, is_added, "{name}");
        assert_eq!(check(&e, name), people, "{name}");
        // The next import finds a summary that it can add to.
        if name != "scope" {
            import(&mut e, vec![sub(40, subj(2, 40))]).await;
            refresh(&mut e).await;
            assert!(e.window_summaries_added_to() > 0, "{name}");
            assert_eq!(check(&e, name), people + 1, "{name}");
        }
    }
}
