//! C++ `plink2` (`pgenlib` / `pgen_spec.tex`) wire-exact conformance, haploid & 0-ploidy hardcall
//! encoding, `.pvar`/`.psam` sanitization, and OOM/capacity-overflow bomb rejection tests.

use std::collections::BTreeMap;

use warptile_catalog::CarrierCall;
use warptile_core::{CoreError, GenotypeCall, GlobalSubjectId, ModalitySlot, SexKaryotype};
use warptile_io::{
    PGEN_MAGIC, PGEN_MODE_VARIABLE, PgenGenotype, PgenSample, PgenSiteMeta, PgenVariantRecord,
    decode_pgen_variant_dosages, decode_pgen_variant_sparse, parse_pgen_header,
    sanitize_plink_token, write_pgen, write_plink2_fileset,
};

#[test]
fn pgen_vrtype_0_dense_genovec_and_no_illegal_vrtype_5() {
    // Het can never be a sparse difflist majority (`vrtype = 5` is reserved in PLINK 2 for 0-byte all-HomRef).
    assert_eq!(PgenGenotype::HomRef.difflist_vrtype(), Some(4));
    assert_eq!(PgenGenotype::Het.difflist_vrtype(), None);
    assert_eq!(PgenGenotype::HomAlt.difflist_vrtype(), Some(6));
    assert_eq!(PgenGenotype::Missing.difflist_vrtype(), Some(7));

    // 1. `sample_ct < 8` (e.g., N = 5) MUST emit `vrtype = 0` dense 2-bit genovec (2 bytes, zeroed trailing bits).
    let small_var = PgenVariantRecord::new(
        PgenSiteMeta::new("chr1", 100, "rs_n5", "A", "G"),
        vec![1],
        vec![3],
        vec![4],
    );
    let mut small_bytes = Vec::new();
    write_pgen(&mut small_bytes, 5, &[small_var]).unwrap();
    let small_hdr = parse_pgen_header(&small_bytes).unwrap();
    assert_eq!(small_hdr.variant_types, vec![0]);
    assert_eq!(small_hdr.variant_lengths, vec![2]);
    // Sample 4 is in byte 1 bits 0..1 (`11` = 0x03), and unused bits 2..7 MUST be 0!
    assert_eq!(small_bytes.last().copied(), Some(0x03));
    assert_eq!(
        decode_pgen_variant_dosages(&small_bytes, &small_hdr, 0).unwrap(),
        vec![Some(0), Some(1), Some(0), Some(2), None]
    );

    // 2. Common variant (`L > sample_ct / 8`, MAF > 6.5%) across N = 64 samples -> `vrtype = 0` (16 bytes).
    let hets: Vec<u32> = (0..18).collect(); // 18 > 64 / 8 = 8
    let mut common_het_majority = PgenVariantRecord::new(
        PgenSiteMeta::new("chr1", 200, "rs_common", "C", "T"),
        hets,
        vec![20, 21, 22],
        vec![63],
    );
    // Even if a caller manually sets `majority_genotype = Het`, `vrtype = 5` is NEVER emitted!
    common_het_majority.majority_genotype = PgenGenotype::Het;
    common_het_majority.hom_ref_carriers = (23..63).collect();

    let mut common_bytes = Vec::new();
    write_pgen(&mut common_bytes, 64, &[common_het_majority]).unwrap();
    let common_hdr = parse_pgen_header(&common_bytes).unwrap();
    assert_eq!(common_hdr.variant_types, vec![0]);
    assert_eq!(common_hdr.variant_lengths, vec![16]);
    let dosages = decode_pgen_variant_dosages(&common_bytes, &common_hdr, 0).unwrap();
    assert_eq!(dosages[0], Some(1));
    assert_eq!(dosages[20], Some(2));
    assert_eq!(dosages[25], Some(0));
    assert_eq!(dosages[63], None);
}

#[test]
fn pgen_spec_tex_worked_ldifflist_hex_vector_and_vrtype_4_6_7() {
    // Exact worked example from Christopher Chang's official `plink-ng/pgen_spec/pgen_spec.tex`:
    // N = 488_377 (`uint24` group first IDs), L = 79 (`<= 488_377 / 8 = 61_047`),
    // sample IDs = 5000, 10000, 15000, ..., 395000 (79 entries = 2 groups: 64 + 15).
    let sample_ct: u32 = 488_377;
    let mut hets = Vec::new();
    let mut homs = Vec::new();
    let mut miss = Vec::new();
    for k in 1_u32..=79 {
        let sid = k * 5_000;
        match k % 3 {
            1 => hets.push(sid),
            2 => homs.push(sid),
            _ => miss.push(sid),
        }
    }
    let var_4 = PgenVariantRecord::new(
        PgenSiteMeta::new("chr1", 1000, "rs_spec", "A", "G"),
        hets,
        homs,
        miss,
    );
    let var_6 = PgenVariantRecord::hom_alt_majority(
        PgenSiteMeta::new("chr1", 2000, "rs_homalt", "A", "G"),
        vec![10, 256],
        vec![512],
        vec![1024],
    );
    let var_7 = PgenVariantRecord::missing_majority(
        PgenSiteMeta::new("chrY", 3000, "rs_miss_maj", "C", "T"),
        vec![3, 99],
        Vec::new(),
        vec![777],
    );

    let mut bytes = Vec::new();
    write_pgen(&mut bytes, sample_ct, &[var_4, var_6, var_7]).unwrap();
    let hdr = parse_pgen_header(&bytes).unwrap();
    assert_eq!(hdr.variant_types, vec![4, 6, 7]);

    // Inspect raw record #0 bytes verbatim against `pgen_spec.tex`:
    let off0 = hdr.variant_offsets[0] as usize;
    let len0 = hdr.variant_lengths[0] as usize;
    let rec0 = &bytes[off0..off0 + len0];
    // 1. `vint(79)` = `0x4f`
    assert_eq!(rec0[0], 0x4f);
    // 2. First IDs of group 0 (5000 = 0x001388) and group 1 (325000 = 0x04f588) as `uint24`:
    assert_eq!(&rec0[1..7], &[0x88, 0x13, 0x00, 0x88, 0xf5, 0x04]);
    // 3. `u8(group0_delta_bytes - 63)` = `126 - 63 = 63 = 0x3f`:
    assert_eq!(rec0[7], 0x3f);
    // 4. 20 bytes (`ceil(79 / 4)`) of packed 2-bit genotypes at `rec0[8..28]`, trailing bits zeroed:
    assert_eq!(rec0[27] >> 6, 0);
    // 5. 77 varints of `5000` (`[0x88, 0x27]`) = 154 bytes at `rec0[28..182]`:
    assert_eq!(rec0.len(), 182);
    let (pairs, rem) = rec0[28..].as_chunks::<2>();
    assert_eq!(rem.len(), 0);
    for pair in pairs {
        assert_eq!(pair, &[0x88, 0x27]);
    }

    // Verify sparse decode of all 3 records (`vrtype = 4, 6, 7`) AND power-of-256 boundary `N = 256`!
    let (maj0, excs0) = decode_pgen_variant_sparse(&bytes, &hdr, 0).unwrap();
    assert_eq!(maj0, PgenGenotype::HomRef);
    assert_eq!(excs0.len(), 79);
    assert_eq!(excs0[0].0, 5_000);
    assert_eq!(excs0[64].0, 325_000);
    assert_eq!(excs0[78].0, 395_000);

    let (maj2, excs2) = decode_pgen_variant_sparse(&bytes, &hdr, 2).unwrap();
    assert_eq!(maj2, PgenGenotype::Missing);
    assert_eq!(
        excs2,
        vec![
            (3, PgenGenotype::HomRef),
            (99, PgenGenotype::HomRef),
            (777, PgenGenotype::HomAlt),
        ]
    );

    // Boundary check: `sample_ct = 256` requires 2-byte `uint16` group first IDs per `BytesToRepresentNzU32(256)`.
    let v256 = PgenVariantRecord::new(
        PgenSiteMeta::new("chr1", 10, ".", "A", "T"),
        vec![255],
        Vec::new(),
        Vec::new(),
    );
    let mut b256 = Vec::new();
    write_pgen(&mut b256, 256, &[v256]).unwrap();
    let h256 = parse_pgen_header(&b256).unwrap();
    assert_eq!(h256.variant_types, vec![4]);
    // Payload = `vint(1)` (1B) + `u16(255)` (2B) + `packed_geno` (1B) = 4 bytes!
    assert_eq!(h256.variant_lengths, vec![4]);
    assert_eq!(
        decode_pgen_variant_sparse(&b256, &h256, 0).unwrap().1,
        vec![(255, PgenGenotype::Het)]
    );
}

#[test]
fn pgen_haploid_hom_alt_zero_ploidy_missing_and_token_sanitization() {
    // 1. Direct `GenotypeCall` mapping: haploid `GT=1` -> `HomAlt (10)`, 0-ploidy -> `Missing (11)`.
    assert_eq!(
        PgenGenotype::from_genotype_call(&GenotypeCall::haploid(Some(1)), 1, Some(1)),
        PgenGenotype::HomAlt
    );
    assert_eq!(
        PgenGenotype::from_genotype_call(&GenotypeCall::haploid(Some(0)), 1, Some(1)),
        PgenGenotype::HomRef
    );
    assert_eq!(
        PgenGenotype::from_genotype_call(&GenotypeCall::haploid(None), 1, Some(1)),
        PgenGenotype::Missing
    );
    assert_eq!(
        PgenGenotype::from_genotype_call(&GenotypeCall::hom_ref(false), 1, Some(0)),
        PgenGenotype::Missing
    );

    // 2. `CarrierCall` + `write_plink2_fileset` on `chrY`:
    // Male `XY` haploid ALT (`ploidy = 1, dosage = 1, hom = false`) -> `HomAlt (10)` (dosage `Some(2)`),
    // Female `XX` samples (`ploidy = 0`) -> `Missing (11)` (`None`, NEVER `0/0`)!
    let samples = vec![
        PgenSample::new("male_ref", SexKaryotype::XY),
        PgenSample::new("male_alt\twith\nnewline", SexKaryotype::XY),
        PgenSample::new("female_xx_1", SexKaryotype::XX),
        PgenSample::new("female_xx_2", SexKaryotype::XX),
        PgenSample::new("female_xo", SexKaryotype::XO),
        PgenSample::new("male_star", SexKaryotype::XY),
        PgenSample::new("male_ref_2", SexKaryotype::XY),
        PgenSample::new("male_ref_3", SexKaryotype::XY),
    ];
    let mut subject_to_idx = BTreeMap::new();
    for i in 0..8_u32 {
        subject_to_idx.insert(GlobalSubjectId(u64::from(i + 1)), i);
    }
    let carriers = vec![
        // Haploid ALT on male (#1) where `hom == false` and `dosage == 1`: MUST become HomAlt (10)!
        CarrierCall {
            subject: GlobalSubjectId(2),
            modality: ModalitySlot::HiFiWgs,
            dosage: 1,
            hom: false,
            phased: false,
            pass: true,
            gq: 99,
            ploidy: 1,
            star_dosage: 0,
        },
        // Haploid spanning-deletion masked male (#5): `star_dosage == ploidy == 1` -> Missing (11)!
        CarrierCall {
            subject: GlobalSubjectId(6),
            modality: ModalitySlot::HiFiWgs,
            dosage: 0,
            hom: false,
            phased: false,
            pass: true,
            gq: 60,
            ploidy: 1,
            star_dosage: 1,
        },
    ];
    let rec = PgenVariantRecord::from_warptile_carriers(
        PgenSiteMeta::new("chrY\t\r\n", 5_000_000, "rs\r\ninject", "A", "G"),
        &carriers,
        Vec::new(),
        &subject_to_idx,
    );
    assert!(
        rec.het_carriers.is_empty(),
        "haploid ALT must never encode as Het (01)"
    );
    assert_eq!(rec.hom_alt_carriers, vec![1]);
    assert_eq!(rec.missing_or_uncallable, vec![5]);

    let dir = tempfile::tempdir().unwrap();
    let prefix = dir.path().join("chrY_test");
    write_plink2_fileset(&prefix, &samples, &[rec]).unwrap();

    let pgen_bytes = std::fs::read(dir.path().join("chrY_test.pgen")).unwrap();
    let hdr = parse_pgen_header(&pgen_bytes).unwrap();
    let dosages = decode_pgen_variant_dosages(&pgen_bytes, &hdr, 0).unwrap();
    // Samples: 0=XY ref (0), 1=XY alt (2 = HomAlt 10!), 2=XX (None), 3=XX (None), 4=XO (None),
    //          5=XY star-masked (None), 6=XY ref (0), 7=XY ref (0).
    assert_eq!(
        dosages,
        vec![Some(0), Some(2), None, None, None, None, Some(0), Some(0)]
    );

    // Verify `.psam` and `.pvar` token sanitization prevented any embedded tab/newline injection!
    let psam = std::fs::read_to_string(dir.path().join("chrY_test.psam")).unwrap();
    assert_eq!(psam.lines().count(), 9);
    assert!(psam.contains("male_alt_with_newline\t1\n"));
    let pvar = std::fs::read_to_string(dir.path().join("chrY_test.pvar")).unwrap();
    assert_eq!(pvar.lines().count(), 2);
    assert!(pvar.contains("chrY\t5000000\trs_inject\tA\tG\n"));
    assert_eq!(
        sanitize_plink_token("chrY\tbad\nline", "chrUn"),
        "chrY_bad_line"
    );
    assert_eq!(sanitize_plink_token("  \t\r\n ", "."), ".");
}

#[test]
fn pgen_reader_rejects_forged_exc_len_and_sample_ct_oom_bombs() {
    // 1. Forged 25-byte `.pgen` with `sample_ct = u32::MAX` (`0xFFFF_FFFF`).
    let mut bomb_sample_ct = Vec::with_capacity(25);
    bomb_sample_ct.extend_from_slice(&PGEN_MAGIC);
    bomb_sample_ct.push(PGEN_MODE_VARIABLE);
    bomb_sample_ct.extend_from_slice(&1_u32.to_le_bytes()); // variant_ct = 1
    bomb_sample_ct.extend_from_slice(&u32::MAX.to_le_bytes()); // sample_ct = u32::MAX!
    bomb_sample_ct.push(0x40); // header_flags: 4-bit vrtype, 1-byte length
    bomb_sample_ct.extend_from_slice(&22_u64.to_le_bytes()); // block_offset = 22
    bomb_sample_ct.push(0x04); // vrtype = 4
    bomb_sample_ct.push(0x03); // vrec_len = 3
    bomb_sample_ct.extend_from_slice(&[0x00, 0x00, 0x00]); // 3 payload bytes -> 25 bytes total!
    assert_eq!(bomb_sample_ct.len(), 25);
    let err_sample = parse_pgen_header(&bomb_sample_ct).unwrap_err();
    assert!(matches!(err_sample, CoreError::Codec(_)));

    // 2. Forged 25-byte `.pgen` with `variant_ct = u32::MAX` (`0xFFFF_FFFF`).
    let mut bomb_variant_ct = bomb_sample_ct.clone();
    bomb_variant_ct[3..7].copy_from_slice(&u32::MAX.to_le_bytes());
    bomb_variant_ct[7..11].copy_from_slice(&100_u32.to_le_bytes());
    let err_variant = parse_pgen_header(&bomb_variant_ct).unwrap_err();
    assert!(matches!(err_variant, CoreError::Codec(_)));

    // 3. Forged 25-byte `.pgen` with `variant_ct = 100_000_000` (valid `< kPglMaxVariantCt` but truncated body).
    let mut bomb_trunc_hdr = bomb_sample_ct.clone();
    bomb_trunc_hdr[3..7].copy_from_slice(&100_000_000_u32.to_le_bytes());
    bomb_trunc_hdr[7..11].copy_from_slice(&100_u32.to_le_bytes());
    let err_trunc = parse_pgen_header(&bomb_trunc_hdr).unwrap_err();
    assert!(matches!(err_trunc, CoreError::WireEof { .. }));

    // 4. Forged 32-byte `.pgen` (and 25-byte compact variant) with `exc_len = u64::MAX` (`[0xFF; 9, 0x01]`).
    let mut bomb_exc_len = Vec::with_capacity(32);
    bomb_exc_len.extend_from_slice(&PGEN_MAGIC);
    bomb_exc_len.push(PGEN_MODE_VARIABLE);
    bomb_exc_len.extend_from_slice(&1_u32.to_le_bytes()); // variant_ct = 1
    bomb_exc_len.extend_from_slice(&1_000_u32.to_le_bytes()); // sample_ct = 1000
    bomb_exc_len.push(0x40); // 1-byte vrec_len
    bomb_exc_len.extend_from_slice(&22_u64.to_le_bytes()); // block_offset = 22
    bomb_exc_len.push(0x04); // vrtype = 4
    bomb_exc_len.push(10); // vrec_len = 10 bytes (total file = 32 bytes)
    bomb_exc_len.extend_from_slice(&[0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0x01]); // u64::MAX!
    let hdr_exc = parse_pgen_header(&bomb_exc_len).unwrap();
    let err_exc = decode_pgen_variant_sparse(&bomb_exc_len, &hdr_exc, 0).unwrap_err();
    assert!(matches!(err_exc, CoreError::Codec(_)));
    let err_dos = decode_pgen_variant_dosages(&bomb_exc_len, &hdr_exc, 0).unwrap_err();
    assert!(matches!(err_dos, CoreError::Codec(_)));

    // 5. Forged 25-byte `.pgen` with non-empty illegal `vrtype = 5` record.
    let mut bomb_vrtype5 = Vec::with_capacity(25);
    bomb_vrtype5.extend_from_slice(&PGEN_MAGIC);
    bomb_vrtype5.push(PGEN_MODE_VARIABLE);
    bomb_vrtype5.extend_from_slice(&1_u32.to_le_bytes());
    bomb_vrtype5.extend_from_slice(&100_u32.to_le_bytes());
    bomb_vrtype5.push(0x40);
    bomb_vrtype5.extend_from_slice(&22_u64.to_le_bytes());
    bomb_vrtype5.push(0x05); // illegal non-empty vrtype = 5!
    bomb_vrtype5.push(0x03);
    bomb_vrtype5.extend_from_slice(&[0x01, 0x05, 0x00]);
    assert_eq!(bomb_vrtype5.len(), 25);
    let hdr_v5 = parse_pgen_header(&bomb_vrtype5).unwrap();
    assert!(matches!(
        decode_pgen_variant_sparse(&bomb_vrtype5, &hdr_v5, 0),
        Err(CoreError::Codec(_))
    ));
}
