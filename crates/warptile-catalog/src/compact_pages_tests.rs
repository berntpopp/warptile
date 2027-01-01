use warptile_core::LocalSubjectId;

use super::*;
use crate::callset_table::CallsetTable;
use crate::manifest::INGEST_RULES_VERSION;

fn callset(rng: &mut fastrand::Rng, id: u64) -> CallsetDescriptor {
    let by = CallsetId(rng.u64(..));
    CallsetDescriptor {
        callset_id: CallsetId(id),
        subject: GlobalSubjectId(rng.u64(..) >> rng.u32(0..64)),
        modality: ModalitySlot::from_u8(rng.u8(0..8)).unwrap(),
        partition: *rng
            .choice(&[
                PartitionKind::GermlineDiploid,
                PartitionKind::SomaticDisjoint,
            ])
            .unwrap(),
        location: rng.bool().then(|| CapsuleLocation {
            pack: BlobPackId(rng.u64(0..1 << 40)),
            slot: PackSlot(rng.u8(0..64)),
        }),
        status: *rng
            .choice(&[
                CallsetStatus::Active,
                CallsetStatus::Replaced { by },
                CallsetStatus::Kept,
                CallsetStatus::Deleted,
                CallsetStatus::Shredded,
            ])
            .unwrap(),
        header_template_sha256: rng.bool().then(|| [rng.u8(0..3); 32]),
        ingest_rules: rng.u16(0..=INGEST_RULES_VERSION),
        domain: *rng
            .choice(&[
                CallsetDomain::All,
                CallsetDomain::SvReadDepth,
                CallsetDomain::SvSplitRead,
            ])
            .unwrap(),
    }
}

fn roundtrip(table: &CallsetTable) -> (CallsetTable, usize) {
    let (mut out, mut size) = (CallsetTable::default(), 0);
    for id in table.page_ids() {
        let page = encode_callsets(id, table.page(id).unwrap()).unwrap();
        size += page.len();
        out.add_page(id, CallsetPage::decode(id, &page).unwrap());
    }
    (out, size)
}

#[test]
fn callsets_of_any_kind_come_back() {
    let mut rng = fastrand::Rng::with_seed(3);
    for _ in 0..50 {
        let mut table = CallsetTable::default();
        for _ in 0..rng.u32(1..60) {
            let id = rng.u64(..) >> rng.u32(0..64);
            table.insert(callset(&mut rng, id));
        }
        let (back, _) = roundtrip(&table);
        assert_eq!(back, table);
        for desc in table.values() {
            assert_eq!(
                back.of_subject(desc.subject),
                table.of_subject(desc.subject)
            );
        }
    }
}

#[test]
fn a_cohort_takes_next_to_nothing() {
    let mut table = CallsetTable::default();
    let mut desc = callset(&mut fastrand::Rng::with_seed(1), 0);
    for id in 0..200_000 {
        desc.callset_id = CallsetId(id);
        desc.subject = GlobalSubjectId(id + 7);
        desc.status = CallsetStatus::Active;
        desc.location = None;
        table.insert(desc.clone());
    }
    let (back, size) = roundtrip(&table);
    assert_eq!(back, table);
    assert!(size < 1_000, "{size} bytes");
}

#[test]
fn a_page_of_other_callsets_or_a_damaged_one_is_refused() {
    let mut table = CallsetTable::default();
    table.insert(callset(&mut fastrand::Rng::with_seed(1), 5));
    let page = encode_callsets(0, table.page(0).unwrap()).unwrap();
    assert!(CallsetPage::decode(1, &page).is_err());
    assert!(decode_karyotypes(&page).is_err());
    let mut damaged = page;
    if let Some(byte) = damaged.get_mut(20) {
        *byte ^= 1;
    }
    assert!(matches!(
        CallsetPage::decode(0, &damaged),
        Err(CoreError::ChecksumMismatch { .. })
    ));
}

#[test]
fn karyotypes_come_back() {
    let mut rng = fastrand::Rng::with_seed(4);
    for locals in [0, 1, 100, 65_536_u32] {
        let mut known = KaryotypeBlock::default();
        for local in 0..locals {
            if rng.u8(0..3) > 0 || local == 65_535 {
                let karyotype = *rng.choice(&KARYOTYPES).unwrap();
                known.set(LocalSubjectId(u16::try_from(local).unwrap()), karyotype);
            }
        }
        let page = encode_karyotypes(&known).unwrap();
        assert_eq!(decode_karyotypes(&page).unwrap(), known);
    }
}

#[test]
fn packs_come_back() {
    let mut rng = fastrand::Rng::with_seed(6);
    let packs: Vec<BlobPackDescriptor> = (0..20)
        .map(|n| {
            let mut offset = 1_560;
            let slots = (0..rng.u64(0..=64)).map(|slot| {
                let length = rng.u32(1..100_000);
                let entry = BlobSlotEntry {
                    callset_id: CallsetId(n * 64 + slot),
                    offset: ByteOffset(offset),
                    length: ByteLen(length),
                    crc32: rng.u32(..),
                };
                offset += u64::from(length) + u64::from(slot % 7 == 0);
                entry
            });
            let slots = slots.collect();
            BlobPackDescriptor {
                pack_id: BlobPackId(n * 3),
                object_key: format!("data/packs/{n}.blob"),
                byte_len: offset,
                slots,
            }
        })
        .collect();
    let refs: Vec<&BlobPackDescriptor> = packs.iter().collect();
    let page = encode_packs(&refs).unwrap();
    assert_eq!(decode_packs(&page).unwrap(), packs);
}

/// 100 KB that would unpack to more than 1 GiB, with a valid checksum.
#[test]
fn a_page_that_would_fill_the_memory_is_refused() {
    let zeros = std::io::Read::take(std::io::repeat(0), (1 << 30) + 1);
    let packed = zstd::stream::encode_all(zeros, 1).unwrap();
    assert!(packed.len() < 1 << 20);
    let page = encode_frame(MAGIC_KV_PARTITION_V2, &packed).unwrap();
    let error = open(&page).err().unwrap().to_string();
    assert!(error.contains("exceeds"), "{error}");
}
