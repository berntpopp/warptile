use super::*;

#[test]
fn manifest_binary_crc_and_json_roundtrip() {
    let mut snap = ManifestSnapshot::empty(CatalogEpochId(2), 1_700_000_000_000);
    snap.seq = SnapshotSeq(5);
    snap.parent_seq = Some(SnapshotSeq(4));
    snap.header_templates.insert(
        [0xAB; 32],
        HeaderTemplateEntry {
            first_callset: CallsetId(1),
            ref_count: 3,
        },
    );

    let raw = snap.encode().unwrap();
    assert_eq!(ManifestSnapshot::decode(&raw).unwrap(), snap);

    let mut bad = raw;
    let mid = bad.len() / 2;
    bad[mid] ^= 0x55;
    assert!(matches!(
        ManifestSnapshot::decode(&bad),
        Err(CoreError::ChecksumMismatch { .. })
    ));

    let json = snap.to_json_pretty().unwrap();
    assert_eq!(ManifestSnapshot::from_json(&json).unwrap(), snap);
}

#[test]
fn legacy_manifest_and_callset_descriptor_serde_compat() {
    let snap = ManifestSnapshot::empty(CatalogEpochId(1), 1_700_000_000_000);
    let mut val: serde_json::Value = serde_json::to_value(&snap).unwrap();
    val.as_object_mut().unwrap().remove("storage_profile");
    let legacy_snap: ManifestSnapshot = serde_json::from_value(val).unwrap();
    assert_eq!(legacy_snap.storage_profile, StorageProfile::ClinicalDual);

    let bare_desc_json = r#"{
        "callset_id": 7,
        "subject": 42,
        "modality": "SrsWgs",
        "partition": "GermlineDiploid",
        "location": { "pack": 3, "slot": 11 },
        "status": "Active",
        "header_template_sha256": null
    }"#;
    let desc: CallsetDescriptor = serde_json::from_str(bare_desc_json).unwrap();
    assert_eq!(
        desc.location,
        Some(CapsuleLocation {
            pack: warptile_core::BlobPackId(3),
            slot: warptile_core::PackSlot(11),
        })
    );

    let locus_only_json = r#"{
        "callset_id": 8,
        "subject": 43,
        "modality": "SrsWgs",
        "partition": "GermlineDiploid",
        "location": null,
        "status": "Active",
        "header_template_sha256": null
    }"#;
    let locus_desc: CallsetDescriptor = serde_json::from_str(locus_only_json).unwrap();
    assert_eq!(locus_desc.location, None);

    let omitted_json = r#"{
        "callset_id": 9,
        "subject": 44,
        "modality": "SrsWgs",
        "partition": "GermlineDiploid",
        "status": "Active",
        "header_template_sha256": null
    }"#;
    let omitted_desc: CallsetDescriptor = serde_json::from_str(omitted_json).unwrap();
    assert_eq!(omitted_desc.location, None);
}
