//! Tests of the record of unfinished erasures.

use super::*;

#[test]
fn records_survive_a_round_trip_and_damage_is_noticed() {
    let mut bytes = [7_u8; AlleleUid::WIRE_LEN];
    bytes[0] = 1;
    let record = PendingErasure {
        shred: Some(GlobalSubjectId(9)),
        subjects: [GlobalSubjectId(9), GlobalSubjectId(1 << 40)].into(),
        alleles: [AlleleUid::from_bytes(bytes).unwrap()].into(),
        stars: [(ContigId(3), 77)].into(),
        replacement: Some(Replacement {
            callset: CallsetId(12),
            subject: GlobalSubjectId(9),
            sample_name: "Zoë".to_owned(),
            renames: true,
            added: [AlleleUid::from_bytes(bytes).unwrap()].into(),
        }),
        ..PendingErasure::default()
    };
    assert!(record.encode().unwrap().starts_with(&MAGIC));
    let switched = PendingErasure {
        switch: Some(Switch {
            targets: [CallsetId(3), CallsetId(1)].into(),
            wanted: [AlleleUid::from_bytes(bytes).unwrap()].into(),
            added: BTreeSet::new(),
            former: BTreeSet::new(),
        }),
        purge: Some(CallsetId(4)),
        ..record.clone()
    };
    let encoded = switched.encode().unwrap();
    assert!(encoded.starts_with(&MAGIC_VERSIONS));
    assert_eq!(PendingErasure::decode(&encoded).unwrap(), switched);
    let mut tiles_only = switched;
    tiles_only.switch.as_mut().unwrap().former = [CallsetId(8), CallsetId(5)].into();
    let encoded = tiles_only.encode().unwrap();
    assert!(encoded.starts_with(&MAGIC_FORMER));
    assert_eq!(PendingErasure::decode(&encoded).unwrap(), tiles_only);
    let dir = tempfile::tempdir().unwrap();
    assert_eq!(PendingErasure::load(dir.path()).unwrap(), None);
    record.save(dir.path()).unwrap();
    assert_eq!(PendingErasure::load(dir.path()).unwrap(), Some(record));

    let mut raw = fs::read(file(dir.path())).unwrap();
    *raw.last_mut().unwrap() ^= 1;
    fs::write(file(dir.path()), raw).unwrap();
    assert!(PendingErasure::load(dir.path()).is_err());
    clear(dir.path()).unwrap();
    clear(dir.path()).unwrap();
    assert_eq!(PendingErasure::load(dir.path()).unwrap(), None);
}

#[test]
fn partial_files_are_recognized() {
    for name in [".tmpAb3dE9", "seg_1.wal#1", "v00001#12"] {
        assert!(is_partial_file(name), "{name}");
    }
    for name in ["alleles.wmeta", ".write.lock", ".tmp", "a#b", "a#"] {
        assert!(!is_partial_file(name), "{name}");
    }
}
