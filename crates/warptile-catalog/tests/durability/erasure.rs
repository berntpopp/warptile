//! Proof that no stored object holds a shredded subject's data. `.blob` slots, `.wal` segments, and
//! `.wtl` tiles are decoded before they are searched; every other object is searched as stored.

use std::io::Read as _;

use warptile_catalog::memwal::decode_segment;
use warptile_catalog::{BlobPackReader, WalRecord};
use warptile_core::{GlobalSubjectId, PackSlot};
use warptile_stripe::SuperTile;

#[path = "../../../warptile-core/tests/support/pieces.rs"]
pub mod pieces;

fn contains(haystack: &[u8], needle: &[u8]) -> bool {
    haystack.windows(needle.len()).any(|w| w == needle)
}

fn has_suffix(key: &str, suffix: &str) -> bool {
    key.ends_with(suffix)
}

/// The object with every `zstd` frame decompressed: compressed bytes say nothing, and may look like a
/// short text by chance.
fn plain(raw: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut rest = raw;
    while let Some(byte) = rest.first() {
        if rest.starts_with(&[0x28, 0xb5, 0x2f, 0xfd]) {
            let mut frame = zstd::stream::read::Decoder::with_buffer(rest).unwrap();
            frame = frame.single_frame();
            let mut text = Vec::new();
            if frame.read_to_end(&mut text).is_ok() {
                out.extend(text);
                rest = frame.finish();
                continue;
            }
        }
        out.push(*byte);
        rest = &rest[1..];
    }
    out
}

/// An object, and the capsules of a `.blob`.
fn bodies(name: &str, raw: &[u8]) -> Vec<Vec<u8>> {
    let mut bodies = vec![plain(raw)];
    if has_suffix(name, ".blob") {
        let reader = BlobPackReader::open(raw).unwrap();
        for slot in 0..reader.entries().len() {
            bodies.push(reader.read_capsule(PackSlot(slot as u8)).unwrap());
        }
    }
    bodies
}

/// Asserts that no object holds the capsule of callset `id`.
#[allow(dead_code)]
pub fn assert_capsule_erased(objects: &[(String, Vec<u8>)], id: u64) {
    let capsule = super::durability::capsule(id);
    for (name, raw) in objects {
        for bytes in bodies(name, raw) {
            assert!(!contains(&bytes, &capsule), "capsule in {name}");
        }
        if has_suffix(name, ".wal") {
            for e in decode_segment(raw).unwrap().1 {
                let registers =
                    matches!(&e.record, WalRecord::RegisterCallset(r) if r.callset_id.0 == id);
                assert!(!registers, "{:?} in {name}", e.record);
            }
        }
    }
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
    let own_stripe = subject.stripe_id().unwrap();
    let local = u32::from(subject.local_id().0);
    for (name, raw) in objects {
        for bytes in bodies(name, raw) {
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
        for (name, raw) in pieces::pieces_of(name, raw) {
            if !has_suffix(&name, ".wtl") {
                continue;
            }
            for section in SuperTile::decode_wire(&raw).unwrap().sections() {
                let active = section.callability.active().contains(local);
                assert!(!active || section.stripe != own_stripe, "active in {name}");
            }
        }
    }
}
