//! Spec-compliance and round-trip tests for open-standard `BGEN v1.2` (`Layout = 2`, Zstd,
//! 8-bit probability storage) in [`warptile_io::bgen`].

use warptile_core::CoreError;
use warptile_io::bgen::{
    BGEN_FLAG_LAYOUT_2, BGEN_FLAG_SAMPLE_IDS, BGEN_FLAG_ZSTD, BGEN_HEADER_LEN, BGEN_MAGIC,
    BGEN_MAX_SAMPLES, BGEN_V12_ZSTD_FLAGS, BgenGenotypeProb, BgenVariantRecord, read_bgen_v12,
    write_bgen_v12,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn read_le_u32(bytes: &[u8], start: usize) -> Result<u32, Box<dyn std::error::Error>> {
    let slice = bytes
        .get(start..start + 4)
        .ok_or("out-of-bounds u32 read")?;
    Ok(u32::from_le_bytes(<[u8; 4]>::try_from(slice)?))
}

#[test]
fn bgen_v12_header_flags_offsets_and_sample_block_layout() -> TestResult {
    let samples = vec![
        "HG00096".to_owned(),
        "HG00097".to_owned(),
        "NA12878".to_owned(),
    ];
    let variants = vec![BgenVariantRecord {
        variant_id: "1:10050:A:G".to_owned(),
        rsid: "rs10050".to_owned(),
        chrom: "chr1".to_owned(),
        pos_1based: 10_050,
        alleles: vec!["A".to_owned(), "G".to_owned()],
        calls: vec![
            BgenGenotypeProb::from_hardcall(0, 2),
            BgenGenotypeProb::from_hardcall(1, 2),
            BgenGenotypeProb::from_hardcall(2, 2),
        ],
    }];

    let mut buf = Vec::new();
    write_bgen_v12(&mut buf, &samples, &variants)?;

    // Verify exact BGEN v1.2 binary header fields.
    let expected_l_si: u32 = 8 + 3 * (2 + 7); // 8 + 27 = 35
    let offset = read_le_u32(&buf, 0)?;
    let l_h = read_le_u32(&buf, 4)?;
    let n_variants = read_le_u32(&buf, 8)?;
    let n_samples = read_le_u32(&buf, 12)?;
    let magic = buf.get(16..20).ok_or("missing magic")?;
    let flags = read_le_u32(&buf, 20)?;

    assert_eq!(l_h, BGEN_HEADER_LEN);
    assert_eq!(offset, BGEN_HEADER_LEN + expected_l_si);
    assert_eq!(n_variants, 1);
    assert_eq!(n_samples, 3);
    assert_eq!(magic, &BGEN_MAGIC);
    assert_eq!(flags, BGEN_V12_ZSTD_FLAGS);
    assert_eq!(flags & 0x03, BGEN_FLAG_ZSTD);
    assert_eq!(flags & (0x0F << 2), BGEN_FLAG_LAYOUT_2);
    assert_ne!(flags & BGEN_FLAG_SAMPLE_IDS, 0);

    // Verify sample identifier block prefix right at byte 24.
    let l_si = read_le_u32(&buf, 24)?;
    let si_n = read_le_u32(&buf, 28)?;
    assert_eq!(l_si, expected_l_si);
    assert_eq!(si_n, 3);

    let parsed = read_bgen_v12(&buf)?;
    assert_eq!(parsed.header.offset, offset);
    assert_eq!(parsed.header.header_len, 20);
    assert_eq!(parsed.header.compression_mode(), 2);
    assert_eq!(parsed.header.layout(), 2);
    assert!(parsed.header.has_sample_ids());
    assert_eq!(parsed.samples, samples);
    assert_eq!(parsed.variants.len(), 1);
    Ok(())
}

fn assert_autosome_roundtrip(
    orig_calls: &[BgenGenotypeProb],
    decoded_calls: &[BgenGenotypeProb],
    eps: f64,
) -> TestResult {
    for (orig, rec) in orig_calls.iter().zip(decoded_calls.iter()) {
        match (*orig, *rec) {
            (
                BgenGenotypeProb::Diploid {
                    p_hom_ref: a0,
                    p_het: a1,
                    p_hom_alt: a2,
                },
                BgenGenotypeProb::Diploid {
                    p_hom_ref: b0,
                    p_het: b1,
                    p_hom_alt: b2,
                },
            ) => {
                assert!((a0 - b0).abs() <= eps);
                assert!((a1 - b1).abs() <= eps);
                assert!((a2 - b2).abs() <= eps);
                assert!((b0 + b1 + b2 - 1.0).abs() < 1e-12);
            }
            (
                BgenGenotypeProb::Missing { ploidy: pa },
                BgenGenotypeProb::Missing { ploidy: pb },
            ) => {
                assert_eq!(pa, pb);
            }
            (o, r) => return Err(format!("autosome call mismatch: orig={o:?}, rec={r:?}").into()),
        }
    }
    Ok(())
}

#[test]
fn bgen_v12_diploid_haploid_missing_and_imputed_gp_roundtrip() -> TestResult {
    let samples: Vec<String> = (0..7).map(|i| format!("S{i:03}")).collect();
    let v_autosome = BgenVariantRecord {
        variant_id: "chr1:55516888:G:T".to_owned(),
        rsid: "rs11591147".to_owned(),
        chrom: "chr1".to_owned(),
        pos_1based: 55_516_888,
        alleles: vec!["G".to_owned(), "T".to_owned()],
        calls: vec![
            BgenGenotypeProb::from_hardcall(0, 2),
            BgenGenotypeProb::from_hardcall(1, 2),
            BgenGenotypeProb::from_hardcall(2, 2),
            BgenGenotypeProb::from_gp([0.10, 0.70, 0.20]),
            BgenGenotypeProb::from_gp([0.85, 0.14, 0.01]),
            BgenGenotypeProb::Missing { ploidy: 2 },
            BgenGenotypeProb::from_gp([0.02, 0.18, 0.80]),
        ],
    };
    let v_chrx = BgenVariantRecord {
        variant_id: "chrX:154000000:C:A".to_owned(),
        rsid: "rs999999".to_owned(),
        chrom: "chrX".to_owned(),
        pos_1based: 154_000_000,
        alleles: vec!["C".to_owned(), "A".to_owned()],
        calls: vec![
            BgenGenotypeProb::from_hardcall(0, 1), // XY ref
            BgenGenotypeProb::from_hardcall(1, 1), // XY alt
            BgenGenotypeProb::Haploid {
                p_ref: 0.25,
                p_alt: 0.75,
            },
            BgenGenotypeProb::from_hardcall(1, 2), // XX het
            BgenGenotypeProb::Missing { ploidy: 1 },
            BgenGenotypeProb::Missing { ploidy: 0 }, // 0-ploidy
            BgenGenotypeProb::from_hardcall(2, 2),   // XX hom-alt
        ],
    };

    let mut bytes = Vec::new();
    write_bgen_v12(&mut bytes, &samples, &[v_autosome.clone(), v_chrx.clone()])?;
    let decoded = read_bgen_v12(&bytes)?;

    assert_eq!(decoded.samples, samples);
    assert_eq!(decoded.variants.len(), 2);

    let d0 = decoded.variants.first().ok_or("missing variant 0")?;
    assert_eq!(d0.variant_id, v_autosome.variant_id);
    assert_eq!(d0.rsid, v_autosome.rsid);
    assert_eq!(d0.chrom, v_autosome.chrom);
    assert_eq!(d0.pos_1based, v_autosome.pos_1based);
    assert_eq!(d0.alleles, v_autosome.alleles);

    let eps = 1.0 / 255.0 + 1e-12;
    assert_autosome_roundtrip(&v_autosome.calls, &d0.calls, eps)?;

    let ds3 = d0
        .calls
        .get(3)
        .and_then(|c| c.expected_dosage())
        .ok_or("missing ds3")?;
    assert!((ds3 - 1.10).abs() <= 2.0 / 255.0 + 1e-12);

    let d1 = decoded.variants.get(1).ok_or("missing variant 1")?;
    assert_eq!(
        d1.calls.first().copied(),
        Some(BgenGenotypeProb::Haploid {
            p_ref: 1.0,
            p_alt: 0.0
        })
    );
    assert_eq!(
        d1.calls.get(1).copied(),
        Some(BgenGenotypeProb::Haploid {
            p_ref: 0.0,
            p_alt: 1.0
        })
    );
    match d1.calls.get(2).copied() {
        Some(BgenGenotypeProb::Haploid { p_ref, p_alt }) => {
            assert!((p_ref - 0.25).abs() <= eps);
            assert!((p_alt - 0.75).abs() <= eps);
        }
        other => return Err(format!("expected haploid imputed prob, got {other:?}").into()),
    }
    assert_eq!(
        d1.calls.get(4).copied(),
        Some(BgenGenotypeProb::Missing { ploidy: 1 })
    );
    assert_eq!(
        d1.calls.get(5).copied(),
        Some(BgenGenotypeProb::Missing { ploidy: 0 })
    );
    assert_eq!(d1.calls.get(6).and_then(|c| c.expected_dosage()), Some(2.0));
    Ok(())
}

#[test]
fn bgen_v12_empty_variants_and_malformed_inputs_rejected() -> TestResult {
    let samples = vec!["A".to_owned(), "B".to_owned()];
    let mut empty_buf = Vec::new();
    write_bgen_v12(&mut empty_buf, &samples, &[])?;
    let decoded = read_bgen_v12(&empty_buf)?;
    assert_eq!(decoded.samples, samples);
    assert_eq!(decoded.variants.len(), 0);

    // Corrupt magic.
    let mut bad_magic = empty_buf.clone();
    if let Some(m) = bad_magic.get_mut(16) {
        *m = b'X';
    }
    assert!(matches!(
        read_bgen_v12(&bad_magic),
        Err(CoreError::Codec(_))
    ));

    // Truncated stream.
    let trunc = empty_buf.get(..12).ok_or("slice failed")?;
    assert!(matches!(
        read_bgen_v12(trunc),
        Err(CoreError::WireEof { .. })
    ));

    // Forged sample count above OOM cap.
    let mut forged = empty_buf;
    if let Some(n_bytes) = forged.get_mut(12..16) {
        n_bytes.copy_from_slice(&(BGEN_MAX_SAMPLES + 1).to_le_bytes());
    }
    assert!(matches!(read_bgen_v12(&forged), Err(CoreError::Codec(_))));
    Ok(())
}
