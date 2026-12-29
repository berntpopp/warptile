#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use super::*;
use crate::pgen::encode::encode_difflist_record;
use crate::pgen::parse_pgen_header;

#[test]
fn pgen_vrtype_0x20_sparse_difflist_multi_group_and_0x40_dense_roundtrip() {
    // 600 samples, 70 sparse dosage overrides (<= 600/8 = 75) -> spans 2 difflist groups (64 + 6).
    let n = 600_u32;
    let mut sparse_row = vec![Some(0.0_f64); n as usize];
    for i in (0..70_usize).map(|k| k * 8 + 3) {
        sparse_row[i] = Some(0.25 + f64::from(u32::try_from(i % 7).unwrap()) * 0.2);
    }
    // Dense row where almost every sample differs from its hardcall.
    let dense_row: Vec<Option<f64>> = (0..n)
        .map(|i| {
            if i % 19 == 0 {
                None
            } else {
                Some(0.15 + f64::from(i % 15) * 0.12)
            }
        })
        .collect();

    let mut bytes = Vec::new();
    write_pgen_dosage_0x10(&mut bytes, n, &[sparse_row.clone(), dense_row.clone()]).unwrap();
    let header = parse_pgen_header(&bytes).unwrap();
    // Verify upstream pgen_spec.tex flags: 0x20 = sparse difflist, 0x40 = dense!
    assert_eq!(header.variant_types[0] & 0x60, PGEN_VRTYPE_DOSAGE_SPARSE);
    assert_eq!(PGEN_VRTYPE_DOSAGE_SPARSE, 0x20);
    assert_eq!(header.variant_types[1] & 0x60, PGEN_VRTYPE_DOSAGE_DENSE);
    assert_eq!(PGEN_VRTYPE_DOSAGE_DENSE, 0x40);

    let dec0 = decode_pgen_variant_imputed_dosages(&bytes, &header, 0).unwrap();
    let dec1 = decode_pgen_variant_imputed_dosages(&bytes, &header, 1).unwrap();
    for (want, got) in sparse_row.iter().zip(&dec0) {
        assert!((want.unwrap() - got.unwrap()).abs() < 1e-4);
    }
    for (want, got) in dense_row.iter().zip(&dec1) {
        match (want, got) {
            (None, None) => {}
            (Some(a), Some(b)) => assert!((a - b).abs() < 1e-4),
            other => panic!("mismatch: {other:?}"),
        }
    }
}

#[test]
fn pgen_main_tracks_vrtype_1_ld_2_3_phase_0x10_and_rejects_0x08_0x80() {
    let n = 12_u32;
    // Variant 0: vrtype 1 with category byte 1 = (HomRef=0, Het=1) + difflist for HomAlt & Missing
    // + partial phase 0x10 + present dosage 0x60.
    let v0_genos = vec![
        PgenGenotype::HomRef,
        PgenGenotype::Het,
        PgenGenotype::Het,
        PgenGenotype::Missing,
        PgenGenotype::HomRef,
        PgenGenotype::HomAlt,
        PgenGenotype::Het,
        PgenGenotype::HomRef,
        PgenGenotype::HomRef,
        PgenGenotype::HomAlt,
        PgenGenotype::HomRef,
        PgenGenotype::HomRef,
    ];
    let mut v0_rec = Vec::new();
    // Leading category byte 1 => clear bit = HomRef (0), set bit = Het (1).
    v0_rec.push(1_u8);
    // 1-bit hardcall bitmap (2 bytes for 12 samples): set at 1, 2, 6.
    let mut bits = [0_u8; 2];
    for idx in [1_usize, 2, 6] {
        bits[idx / 8] |= 1 << (idx % 8);
    }
    v0_rec.extend_from_slice(&bits);
    // Difflist overriding 3->Missing, 5->HomAlt, 9->HomAlt.
    let excs0 = vec![
        (3, PgenGenotype::Missing),
        (5, PgenGenotype::HomAlt),
        (9, PgenGenotype::HomAlt),
    ];
    v0_rec.extend_from_slice(&encode_difflist_record(n, &excs0).unwrap());
    // Phase track (0x10) with explicit=1, het_ct=3 (indices 1, 2, 6):
    // bit 0 = explicit(1), bit 1 = het0 phased(1), bit 2 = het1 phased(0), bit 3 = het2 phased(1)
    // -> 2 phased hets -> 1 second byte.
    v0_rec.push(0b0000_1011);
    v0_rec.push(0b0000_0010);
    // Dosage present track (0x60): sample 2 has dosage 1.25.
    v0_rec.extend_from_slice(&[0b0000_0100, 0x00]);
    v0_rec.extend_from_slice(&encode_pgen_dosage_u16(Some(1.25)).to_le_bytes());

    // Variant 1: vrtype 2 (LD delta relative to v0: sample 0 -> Het).
    let v1_rec = encode_difflist_record(n, &[(0, PgenGenotype::Het)]).unwrap();

    // Variant 2: vrtype 3 (patch difflist onto v0 FIRST, THEN invert 0<->2!).
    // Patch sample 4 (was HomRef) -> HomAlt (2) => after invert becomes HomRef (0)!
    // Patch sample 5 (was HomAlt) -> HomRef (0) => after invert becomes HomAlt (2)!
    // Patch sample 7 (was HomRef) -> Missing (3) => after invert stays Missing (3)!
    let v2_rec = encode_difflist_record(
        n,
        &[
            (4, PgenGenotype::HomAlt),
            (5, PgenGenotype::HomRef),
            (7, PgenGenotype::Missing),
        ],
    )
    .unwrap();

    // Variant 3: vrtype 5 (valid 0-byte all-HomRef main track).
    let v3_rec: Vec<u8> = Vec::new();
    // Variant 4: vrtype 0 | 0x08 (multiallelic patch -> must reject).
    let v4_rec = vec![0_u8; 3];
    // Variant 5: vrtype 0 | 0x80 (phased dosage -> must reject).
    let v5_rec = vec![0_u8; 3];

    let mut index = PgenIndex::new(n).unwrap();
    index
        .push(1 | 0x10 | PGEN_VRTYPE_DOSAGE_PRESENT, v0_rec.len())
        .unwrap();
    index.push(2, v1_rec.len()).unwrap();
    index.push(3, v2_rec.len()).unwrap();
    index.push(5, v3_rec.len()).unwrap();
    index.push(0x08, v4_rec.len()).unwrap();
    index.push(0x80, v5_rec.len()).unwrap();

    let mut bytes = index.header().unwrap();
    bytes.extend_from_slice(&v0_rec);
    bytes.extend_from_slice(&v1_rec);
    bytes.extend_from_slice(&v2_rec);
    bytes.extend_from_slice(&v3_rec);
    bytes.extend_from_slice(&v4_rec);
    bytes.extend_from_slice(&v5_rec);

    let header = parse_pgen_header(&bytes).unwrap();
    let (hc0, ds0) = decode_pgen_variant_with_state(&bytes, &header, 0, None).unwrap();
    assert_eq!(hc0, v0_genos);
    assert!((ds0[2].unwrap() - 1.25).abs() < 1e-4);
    assert_eq!(ds0[3], None);

    let ds1 = decode_pgen_variant_imputed_dosages(&bytes, &header, 1).unwrap();
    assert_eq!(ds1[0], Some(1.0));
    assert_eq!(ds1[5], Some(2.0));
    assert_eq!(ds1[3], None);

    let ds2 = decode_pgen_variant_imputed_dosages(&bytes, &header, 2).unwrap();
    // Unpatched sample 0 (HomRef->HomAlt=2), unpatched sample 9 (HomAlt->HomRef=0),
    // unpatched sample 1 (Het->Het=1), patched sample 4 (2->invert->0),
    // patched sample 5 (0->invert->2), patched sample 7 (Missing->None).
    assert_eq!(ds2[0], Some(2.0));
    assert_eq!(ds2[1], Some(1.0));
    assert_eq!(ds2[4], Some(0.0));
    assert_eq!(ds2[5], Some(2.0));
    assert_eq!(ds2[7], None);
    assert_eq!(ds2[9], Some(0.0));

    let ds3 = decode_pgen_variant_imputed_dosages(&bytes, &header, 3).unwrap();
    assert_eq!(ds3, vec![Some(0.0); n as usize]);

    assert!(decode_pgen_variant_imputed_dosages(&bytes, &header, 4).is_err());
    assert!(decode_pgen_variant_imputed_dosages(&bytes, &header, 5).is_err());
}
