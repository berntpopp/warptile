use super::*;
use warptile_core::ContigId;

fn sample_tile(wtl: &[u8], aux: Option<&[u8]>) -> EncodedStripeTile {
    EncodedStripeTile {
        wtl_bytes: wtl.to_vec(),
        aux_col_bytes: aux.map(<[u8]>::to_vec),
        aux_data: None,
        planes: BTreeMap::new(),
    }
}

#[test]
fn encrypted_spool_writes_zero_plaintext_and_rejects_tamper() {
    let sentinel_wtl = b"PATIENT_GENOTYPE_WTL_SECRET_SENTINEL_1234567890";
    let sentinel_aux = b"PATIENT_GENOTYPE_AUX_SECRET_SENTINEL_0987654321";
    let dir = tempfile::tempdir().unwrap();
    let mut spool = TilePartSpool::default();
    spool.enable(Some(dir.path().to_path_buf()));
    let stripe = SubjectStripeId(0);
    let win = WindowId::from_linear_pos(ContigId(1), 0).0;
    let tile = sample_tile(sentinel_wtl, Some(sentinel_aux));
    spool.append(stripe, win, &tile, true).unwrap();

    // Inspect raw bytes inside the anonymous spool file: zero plaintext sentinel may appear.
    let file = spool.file.as_mut().unwrap();
    let mut raw_disk = Vec::new();
    file.seek(SeekFrom::Start(0)).unwrap();
    file.read_to_end(&mut raw_disk).unwrap();
    assert!(
        !raw_disk
            .windows(sentinel_wtl.len())
            .any(|w| w == sentinel_wtl)
    );
    assert!(
        !raw_disk
            .windows(sentinel_aux.len())
            .any(|w| w == sentinel_aux)
    );

    // Roundtrip decrypt succeeds when untampered.
    let mut groups = spool
        .take_next_group(GROUP_BYTES, GROUP_WINDOWS, |_, _| 0)
        .unwrap();
    assert_eq!(groups.len(), 1);
    let (_, _, parts) = groups.pop().unwrap();
    assert_eq!(parts[0].wtl.as_ref(), sentinel_wtl);
    assert_eq!(parts[0].sidecar.as_deref(), Some(sentinel_aux.as_slice()));
    assert!(spool.file.is_none() && spool.cryptor.is_none());

    // Flip 1 byte on disk and assert AEAD authentication fails closed.
    spool.append(stripe, win, &tile, true).unwrap();
    let file = spool.file.as_mut().unwrap();
    file.seek(SeekFrom::Start(24)).unwrap();
    let mut byte = [0_u8; 1];
    file.read_exact(&mut byte).unwrap();
    byte[0] ^= 0xFF;
    file.seek(SeekFrom::Start(24)).unwrap();
    file.write_all(&byte).unwrap();
    let err = spool.take_next_group(GROUP_BYTES, GROUP_WINDOWS, |_, _| 0);
    assert!(err.is_err(), "tampered encrypted spool must fail closed");
}

#[test]
fn take_next_group_budgets_existing_stored_tile_bytes() {
    let mut spool = TilePartSpool::default();
    spool.enable(None);
    let s = SubjectStripeId(0);
    let w0 = WindowId::from_linear_pos(ContigId(1), 0).0;
    let w1 = WindowId::from_linear_pos(ContigId(1), 65_536).0;
    let tiny = sample_tile(b"tiny", None);
    spool.append(s, w0, &tiny, false).unwrap();
    spool.append(s, w1, &tiny, false).unwrap();

    // Each window has 100 existing bytes; cap at 120 forces 1 window per group.
    let g1 = spool.take_next_group(120, 10, |_, _| 100).unwrap();
    assert_eq!(g1.len(), 1);
    let g2 = spool.take_next_group(120, 10, |_, _| 100).unwrap();
    assert_eq!(g2.len(), 1);
}
