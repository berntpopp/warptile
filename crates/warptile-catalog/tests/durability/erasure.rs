//! Proof that no stored object holds a shredded subject's data. `.blob` slots, `.wal` segments, and
//! `.wtl` tiles are decoded before they are searched; every other object is searched as stored.

use warptile_catalog::memwal::decode_segment;
use warptile_catalog::{BlobPackReader, WalRecord};
use warptile_core::{GlobalSubjectId, PackSlot};
use warptile_stripe::SuperTile;

fn contains(haystack: &[u8], needle: &[u8]) -> bool {
    haystack.windows(needle.len()).any(|w| w == needle)
}

fn has_suffix(key: &str, suffix: &str) -> bool {
    key.ends_with(suffix)
}

/// Asserts that no object mentions callset `id` of `subject` except as "this subject is shredded".
/// `karyotype` must be a value that no other subject has.
pub fn assert_erased(
    objects: &[(String, Vec<u8>)],
    subject: GlobalSubjectId,
    id: u64,
    karyotype: &str,
) {
    assert_ne!(objects.len(), 0, "nothing to search");
    let capsule = super::durability::capsule(id);
    let registration = format!("\"callset_id\":{id},\"subject\":{}", subject.0);
    let own_tiles = format!("s{:010}_", subject.stripe_id().unwrap().0);
    let local = u32::from(subject.local_id().0);
    for (name, raw) in objects {
        let mut bodies = vec![raw.clone()];
        if has_suffix(name, ".blob") {
            let reader = BlobPackReader::open(raw).unwrap();
            for slot in 0..reader.entries().len() {
                bodies.push(reader.read_capsule(PackSlot(slot as u8)).unwrap());
            }
        }
        for bytes in bodies {
            assert!(!contains(&bytes, &capsule), "capsule in {name}");
            assert!(
                !contains(&bytes, karyotype.as_bytes()),
                "karyotype in {name}"
            );
            let text = String::from_utf8_lossy(&bytes);
            for (at, _) in text.match_indices(&registration) {
                let record = text[at..].split('}').next().unwrap();
                assert!(record.contains("\"Shredded\""), "{record} in {name}");
                assert!(record.contains("\"location\":null"), "{record} in {name}");
            }
        }
        if has_suffix(name, ".wal") {
            for e in decode_segment(raw).unwrap().1 {
                assert!(
                    e.record.subject() != Some(subject)
                        || matches!(e.record, WalRecord::TombstoneSubject { shredded: true, .. }),
                    "{:?} in {name}",
                    e.record
                );
            }
        }
        if has_suffix(name, ".wtl") && name.contains(&own_tiles) {
            for section in SuperTile::decode_wire(raw).unwrap().sections() {
                let active = section.callability.active().contains(local);
                assert!(!active, "active in {name}");
            }
        }
    }
}
