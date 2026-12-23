//! Integration and property tests for detached byte-shuffled [`DosageColumn`] (`WDSG`),
//! including legacy unshuffled v1 backward-compatibility verification.

use proptest::prelude::*;
use warptile_core::wire::WireWriter;
use warptile_core::{ContigId, CoreError, FieldId, LocalSubjectId, SubjectStripeId, WindowId};
use warptile_stripe::{
    DOSAGE_MAX_Q100, DOSAGE_MISSING, DosageColumn, DosageEntry, MAGIC_DOSAGE_COL_V1, decode_gp,
    encode_gp,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

type DenseLegacyInput = (u32, Vec<u8>, Option<Vec<[u8; 3]>>);

fn encode_legacy_unshuffled(
    window: WindowId,
    stripe: SubjectStripeId,
    field_id: FieldId,
    generation: u64,
    sparse_entries: &[(u32, Vec<DosageEntry>)],
    dense_entries: &[DenseLegacyInput],
) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut raw = WireWriter::new();
    raw.write_u16(window.contig.0);
    raw.write_u32(window.window_idx);
    raw.write_u32(stripe.0);
    raw.write_u32(field_id.0);
    raw.write_u64(generation);
    raw.write_u32(u32::try_from(sparse_entries.len() + dense_entries.len()).unwrap_or(0));

    for (allele_idx, entries) in sparse_entries {
        raw.write_u32(*allele_idx);
        let has_gp = entries.iter().any(|e| e.gp_q255.is_some());
        raw.write_u8(0); // Legacy MODE_SPARSE (no shuffle flag).
        raw.write_u8(u8::from(has_gp));
        raw.write_u32(u32::try_from(entries.len()).unwrap_or(0));
        for e in entries {
            raw.write_u16(e.local.0);
            raw.write_u8(e.ds_q100);
            if has_gp {
                match e.gp_q255 {
                    Some(gp) => {
                        raw.write_u8(1);
                        raw.write_raw(&gp);
                    }
                    None => raw.write_u8(0),
                }
            }
        }
    }
    for (allele_idx, ds, gps) in dense_entries {
        raw.write_u32(*allele_idx);
        raw.write_u8(1); // Legacy MODE_DENSE (no shuffle flag).
        raw.write_u8(u8::from(gps.is_some()));
        raw.write_u32(u32::try_from(ds.len()).unwrap_or(0));
        raw.write_raw(ds);
        if let Some(g) = gps {
            for triple in g {
                raw.write_raw(triple);
            }
        }
    }

    let plain = raw.into_bytes();
    let compressed = zstd::bulk::compress(&plain, 3)?;
    let mut frame = WireWriter::new();
    frame.write_raw(&MAGIC_DOSAGE_COL_V1);
    frame.write_u32(u32::try_from(plain.len()).unwrap_or(0));
    frame.write_raw(&compressed);
    let crc = frame.crc32();
    frame.write_u32(crc);
    Ok(frame.into_bytes())
}

#[test]
fn encode_decode_ds_precision_and_missing_sentinel() {
    assert_eq!(DosageColumn::encode_ds(f64::NAN), DOSAGE_MISSING);
    assert_eq!(DosageColumn::encode_ds(f64::INFINITY), DOSAGE_MISSING);
    assert_eq!(DosageColumn::encode_ds(f64::NEG_INFINITY), DOSAGE_MISSING);
    assert_eq!(DosageColumn::decode_ds(DOSAGE_MISSING), None);
    assert_eq!(DosageColumn::decode_ds(201), None);
    assert_eq!(DosageColumn::encode_ds(-0.5), 0);
    assert_eq!(DosageColumn::encode_ds(2.5), 200);

    for step in 0u32..=2000 {
        let x = f64::from(step) / 1000.0;
        let q = DosageColumn::encode_ds(x);
        let Some(decoded) = DosageColumn::decode_ds(q) else {
            assert!(q <= DOSAGE_MAX_Q100, "unexpected missing sentinel for {x}");
            continue;
        };
        assert!(
            (decoded - x).abs() <= 0.005 + 1e-12,
            "precision bound violated for {x}: decoded={decoded}"
        );
    }
}

#[test]
fn encode_decode_gp_sums_to_255() -> TestResult {
    let gp = encode_gp([0.333_333, 0.333_333, 0.333_334]).ok_or("gp encode failed")?;
    assert_eq!(u16::from(gp[0]) + u16::from(gp[1]) + u16::from(gp[2]), 255);
    let dec = decode_gp(gp);
    assert!((dec[0] + dec[1] + dec[2] - 1.0).abs() < 1e-12);
    assert!(encode_gp([-0.1, 0.5, 0.6]).is_none());
    assert!(encode_gp([0.0, 0.0, 0.0]).is_none());
    assert!(encode_gp([f64::NAN, 0.5, 0.5]).is_none());
    Ok(())
}

#[test]
fn sparse_and_dense_dosage_column_roundtrip_and_crc_rejection() -> TestResult {
    let window = WindowId {
        contig: ContigId(1),
        window_idx: 3,
    };
    let stripe = SubjectStripeId(0);
    let field_id = FieldId(11);
    let mut col = DosageColumn::new(window, stripe, field_id, 42);

    let gp_het = encode_gp([0.05, 0.90, 0.05]).ok_or("gp encode failed")?;
    col.insert_sparse(
        7,
        vec![
            DosageEntry {
                local: LocalSubjectId(10),
                ds_q100: DosageColumn::encode_ds(1.0),
                gp_q255: Some(gp_het),
            },
            DosageEntry {
                local: LocalSubjectId(25),
                ds_q100: DOSAGE_MISSING,
                gp_q255: None,
            },
        ],
    )?;

    let gp_hom_ref = [255, 0, 0];
    let gp_hom_alt = [0, 0, 255];
    col.insert_dense(
        9,
        vec![
            DosageColumn::encode_ds(0.02),
            DOSAGE_MISSING,
            DosageColumn::encode_ds(1.98),
        ],
        Some(vec![gp_hom_ref, [0, 0, 0], gp_hom_alt]),
    )?;

    let encoded = col.encode()?;
    assert!(encoded.starts_with(&MAGIC_DOSAGE_COL_V1));
    let decoded = DosageColumn::decode(&encoded)?;
    assert_eq!(decoded, col);

    let ds10 = decoded
        .dosage_of(7, LocalSubjectId(10))
        .ok_or("missing ds10")?;
    assert!((ds10 - 1.0).abs() < 1e-12);
    let gp10 = decoded.gp_of(7, LocalSubjectId(10)).ok_or("missing gp10")?;
    assert!((gp10[1] - 0.90).abs() <= 1.0 / 255.0 + 1e-12);
    assert_eq!(decoded.dosage_of(7, LocalSubjectId(25)), None);
    assert_eq!(decoded.gp_of(7, LocalSubjectId(25)), None);
    assert_eq!(decoded.dosage_of(7, LocalSubjectId(99)), None);

    let ds_d0 = decoded
        .dosage_of(9, LocalSubjectId(0))
        .ok_or("missing dense 0")?;
    assert!((ds_d0 - 0.02).abs() < 1e-12);
    assert_eq!(decoded.dosage_of(9, LocalSubjectId(1)), None);
    assert_eq!(decoded.gp_of(9, LocalSubjectId(1)), None);
    let ds_d2 = decoded
        .dosage_of(9, LocalSubjectId(2))
        .ok_or("missing dense 2")?;
    assert!((ds_d2 - 1.98).abs() < 1e-12);
    let gp_d2 = decoded.gp_of(9, LocalSubjectId(2)).ok_or("missing gp d2")?;
    assert!((gp_d2[2] - 1.0).abs() < 1e-12);

    let mut corrupted = encoded;
    if let Some(byte) = corrupted.get_mut(10) {
        *byte ^= 0xFF;
    }
    let err = DosageColumn::decode(&corrupted);
    assert!(matches!(err, Err(CoreError::ChecksumMismatch { .. })));
    Ok(())
}

#[test]
fn legacy_unshuffled_v1_decodes_identically_and_shuffled_compresses_tighter() -> TestResult {
    let window = WindowId {
        contig: ContigId(2),
        window_idx: 5,
    };
    let stripe = SubjectStripeId(1);
    let field_id = FieldId(21);
    let generation = 99;

    let mut sparse = Vec::new();
    for i in 0u16..2_000 {
        let subj = i * 17;
        let gp = if i % 5 == 0 { None } else { Some([240, 14, 1]) };
        sparse.push(DosageEntry {
            local: LocalSubjectId(subj),
            ds_q100: u8::try_from((i % 200) + 1).unwrap_or(1),
            gp_q255: gp,
        });
    }
    let dense_ds: Vec<u8> = (0..4_000)
        .map(|i| u8::try_from(i % 201).unwrap_or(0))
        .collect();
    let dense_gp: Vec<[u8; 3]> = (0..4_000)
        .map(|i| {
            let p0 = u8::try_from(200 + (i % 50)).unwrap_or(200);
            let p1 = 255 - p0;
            [p0, p1, 0]
        })
        .collect();

    let mut col = DosageColumn::new(window, stripe, field_id, generation);
    col.insert_sparse(3, sparse.clone())?;
    col.insert_dense(8, dense_ds.clone(), Some(dense_gp.clone()))?;

    let legacy_bytes = encode_legacy_unshuffled(
        window,
        stripe,
        field_id,
        generation,
        &[(3, sparse)],
        &[(8, dense_ds, Some(dense_gp))],
    )?;
    let from_legacy = DosageColumn::decode(&legacy_bytes)?;
    assert_eq!(from_legacy, col);

    let shuffled_bytes = col.encode()?;
    let from_shuffled = DosageColumn::decode(&shuffled_bytes)?;
    assert_eq!(from_shuffled, col);
    assert!(
        shuffled_bytes.len() < legacy_bytes.len(),
        "expected byte-shuffled dosage column ({} B) to compress tighter than legacy ({} B)",
        shuffled_bytes.len(),
        legacy_bytes.len()
    );
    Ok(())
}

proptest! {
    #[test]
    fn prop_dosage_column_shuffled_roundtrip(
        n_sparse in 0usize..64,
        n_dense in 0usize..64,
        seed in any::<u64>(),
    ) {
        let window = WindowId { contig: ContigId(1), window_idx: 0 };
        let mut col = DosageColumn::new(window, SubjectStripeId(0), FieldId(10), 1);
        let mut s = seed.wrapping_add(1);
        let mut next = || {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            s
        };
        let mut entries = Vec::with_capacity(n_sparse);
        for _ in 0..n_sparse {
            let local = LocalSubjectId(u16::try_from(next() % 500).unwrap_or(0));
            let r = u8::try_from(next() % 202).unwrap_or(0);
            let ds_q100 = if r == 201 { DOSAGE_MISSING } else { r };
            let gp_q255 = if next() % 3 == 0 {
                None
            } else {
                let p0 = u8::try_from(next() % 256).unwrap_or(0);
                let rem = 255 - p0;
                let p1 = u8::try_from(next() % (u64::from(rem) + 1)).unwrap_or(0);
                Some([p0, p1, rem - p1])
            };
            entries.push(DosageEntry { local, ds_q100, gp_q255 });
        }
        col.insert_sparse(0, entries)
            .map_err(|e| TestCaseError::fail(e.to_string()))?;

        let mut ds = Vec::with_capacity(n_dense);
        let mut gps = Vec::with_capacity(n_dense);
        for _ in 0..n_dense {
            let r = u8::try_from(next() % 202).unwrap_or(0);
            let d = if r == 201 { DOSAGE_MISSING } else { r };
            ds.push(d);
            if d == DOSAGE_MISSING {
                gps.push([0, 0, 0]);
            } else {
                let p0 = u8::try_from(next() % 256).unwrap_or(0);
                let rem = 255 - p0;
                let p1 = u8::try_from(next() % (u64::from(rem) + 1)).unwrap_or(0);
                gps.push([p0, p1, rem - p1]);
            }
        }
        col.insert_dense(1, ds, Some(gps))
            .map_err(|e| TestCaseError::fail(e.to_string()))?;

        let wire = col
            .encode()
            .map_err(|e| TestCaseError::fail(e.to_string()))?;
        let back = DosageColumn::decode(&wire)
            .map_err(|e| TestCaseError::fail(e.to_string()))?;
        prop_assert_eq!(back, col);
    }
}
