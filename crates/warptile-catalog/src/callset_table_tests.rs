#![allow(clippy::unwrap_used)]

use std::collections::BTreeMap;

use warptile_core::{BlobPackId, ModalitySlot, PackSlot, PartitionKind};

use super::*;
use crate::blob_pack::CapsuleLocation;
use crate::model::CallsetStatus;

fn desc(id: u64, subject: u64, status: CallsetStatus, place: Option<u64>) -> CallsetDescriptor {
    CallsetDescriptor {
        callset_id: CallsetId(id),
        subject: GlobalSubjectId(subject),
        modality: ModalitySlot::SrsWgs,
        partition: PartitionKind::GermlineDiploid,
        location: place.map(|n| CapsuleLocation {
            pack: BlobPackId(n / 64),
            slot: PackSlot(u8::try_from(n % 64).unwrap()),
        }),
        status,
        header_template_sha256: Some([7; 32]),
        ingest_rules: 1,
        domain: warptile_core::CallsetDomain::All,
    }
}

#[test]
fn a_cohort_is_one_run_per_page() {
    for place in [None, Some(60)] {
        let mut table = CallsetTable::default();
        for n in 0..200_000 {
            let place = place.map(|p| p + n);
            table.insert(desc(n + 1, n + 5, CallsetStatus::Active, place));
        }
        assert_eq!(table.len(), 200_000);
        assert_eq!(table.runs().count(), 4);
        assert_eq!(table.last_id(), Some(CallsetId(200_000)));
        let ids = table.of_subject(GlobalSubjectId(100_005));
        assert_eq!(ids.as_slice(), [CallsetId(100_001)]);
    }
}

/// Random changes, compared with a plain map after each of them.
#[test]
fn behaves_like_a_map() {
    let mut rng = fastrand::Rng::with_seed(5);
    for _ in 0..30 {
        let mut table = CallsetTable::default();
        let mut plain: BTreeMap<CallsetId, CallsetDescriptor> = BTreeMap::new();
        let base = u64::from(CALLSETS_PER_PAGE) - 20;
        let mut before = (table.clone(), plain.clone());
        for step in 0..400 {
            let id = base + rng.u64(0..40);
            if rng.u8(0..4) == 0 {
                let id = CallsetId(id);
                assert_eq!(table.remove(&id), plain.remove(&id));
            } else {
                let status = match rng.u8(0..8) {
                    0 => CallsetStatus::Deleted,
                    1 => CallsetStatus::Replaced {
                        by: CallsetId(id + 100),
                    },
                    _ => CallsetStatus::Active,
                };
                let subject = if rng.u8(0..5) == 0 {
                    rng.u64(base..base + 40)
                } else {
                    id
                };
                let place = (rng.u8(0..5) > 0).then_some(id);
                let new = desc(id, subject, status, place);
                table.insert(new.clone());
                plain.insert(new.callset_id, new);
            }
            assert!(table.values().eq(plain.values().cloned()), "step {step}");
            assert_eq!(table.is_empty(), plain.is_empty());
            assert_eq!(table.last_id(), plain.keys().next_back().copied());
            for n in base..base + 41 {
                assert_eq!(table.get(&CallsetId(n)).as_ref(), plain.get(&CallsetId(n)));
                let of = plain.values().filter(|c| c.subject.0 == n);
                let of: Vec<CallsetId> = of.map(|c| c.callset_id).collect();
                assert_eq!(table.of_subject(GlobalSubjectId(n)).as_slice(), of);
            }
            if step % 50 == 0 {
                let mut fresh = CallsetTable::default();
                for c in plain.values() {
                    fresh.insert(c.clone());
                }
                assert_eq!(fresh, table);
                let changed = plain.iter().filter(|(id, c)| before.1.get(id) != Some(c));
                let changed: Vec<_> = changed.map(|(_, c)| c.clone()).collect();
                assert_eq!(table.changed_since(&before.0), changed);
                before = (table.clone(), plain.clone());
            }
        }
    }
}
