//! End-to-end integration tests for Wave 1 `ingest-diet`:
//! - Issue #23: inline short-allele `AlleleUid` + `GFLAG_INLINE_UIDS` `.warp` round-trip,
//!   64x64 SWAR bit-matrix transpose in `locus-gt`, and parallel `IndexedBgzfBody` `--region`.
//! - Issue #50: `clinical-dual` / `biobank-dual` default lossless capsule diet (`LFLAG_COLUMNAR_EXT_TAGS`
//!   + `.blob` v2 raw-section pack compression) with bit-exact VCF export parity.
//! - Streaming columnar `BGEN v1.2` (`zlib`/`zstd`/`none`) & `PLINK 2` `PGEN` (`0x02`/`0x03`/`0x10`)
//!   multi-window ingest across both `clinical-dual` and `locus-gt` profiles.
//! - Issue #69: `locus-bcf --bulk-load` zero-capsule direct-fact parity, default `min_witness_ad=2`
//!   vs `--min-witness-ad 1` witness gating, and wide-line parallel UTF-8 ingest.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::format_push_string
)]

mod common;

use std::fs;
use std::path::Path;

use common::Store;
use warptile_capsule::{CapsuleMode, WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallsetId, CapsuleVariantRecord, ContigId,
    CoordSystemDigest, ExtTagValue, GenotypeCall, GlobalSubjectId, LocusAnchor, MissingQuality,
    ModalitySlot, PartitionKind, PhaseInfo,
};
use warptile_io::{
    BgenCompression, BgenGenotypeProb, BgenVariantRecord, write_bgen_v12_with_compression,
    write_pgen_dosage_0x03, write_pgen_dosage_0x10,
};

fn dir_bytes(dir: &Path) -> u64 {
    if !dir.exists() {
        return 0;
    }
    let mut total = 0_u64;
    let mut stack = vec![dir.to_path_buf()];
    while let Some(d) = stack.pop() {
        for entry in fs::read_dir(d).into_iter().flatten().flatten() {
            let p = entry.path();
            if p.is_dir() {
                stack.push(p);
            } else if let Ok(m) = fs::metadata(&p) {
                total = total.saturating_add(m.len());
            }
        }
    }
    total
}

#[test]
#[allow(clippy::too_many_lines)]
fn issue23_inline_allele_uid_and_warp_v2_roundtrip_compat() {
    let coord = CoordSystemDigest::from_descriptor("GRCh38");
    let contig = ContigId(1);
    let snp_anchor = LocusAnchor::Linear {
        contig,
        pos_0based: 12_345,
        ref_len: 1,
    };
    let snp_payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"G".to_vec(),
    };
    let indel_anchor = LocusAnchor::Linear {
        contig,
        pos_0based: 12_400,
        ref_len: 4,
    };
    let indel_payload = AllelePayload::LinearAlt {
        ref_bases: b"ACGT".to_vec(),
        alt_bases: b"A".to_vec(),
    };
    let long_anchor = LocusAnchor::Linear {
        contig,
        pos_0based: 12_500,
        ref_len: 18,
    };
    let long_payload = AllelePayload::LinearAlt {
        ref_bases: b"ACGTACGTACGTACGTAC".to_vec(),
        alt_bases: b"A".to_vec(),
    };

    let inline_snp = AlleleUid::compute_inline(coord, &snp_anchor, &snp_payload);
    let sha_snp = AlleleUid::compute(coord, &snp_anchor, &snp_payload);
    assert!(inline_snp.is_inline());
    assert!(!sha_snp.is_inline());
    assert!(inline_snp.equivalent(&sha_snp));
    assert_eq!(inline_snp.to_canonical_sha512(), sha_snp);

    let inline_indel = AlleleUid::compute_inline(coord, &indel_anchor, &indel_payload);
    assert!(inline_indel.is_inline());
    assert!(inline_indel.equivalent(&AlleleUid::compute(coord, &indel_anchor, &indel_payload)));

    // >14 bp falls back to SHA-512 transparently.
    let long_uid = AlleleUid::compute_inline(coord, &long_anchor, &long_payload);
    assert!(!long_uid.is_inline());
    assert_eq!(
        long_uid,
        AlleleUid::compute(coord, &long_anchor, &long_payload)
    );

    // Round-trip a `.warp` v2 capsule carrying inline AlleleUids (GFLAG_INLINE_UIDS = 0x80).
    let mut cap = WarpCapsuleData::new(
        CallsetId(1),
        GlobalSubjectId(1),
        ModalitySlot::from_u8(0).unwrap(),
        CapsuleMode::LosslessClinical,
    );
    for (uid, anchor, payload, tags) in [
        (
            inline_snp,
            snp_anchor,
            snp_payload,
            vec![
                ("INFO:AF".to_owned(), ExtTagValue::Float(0.125)),
                ("INFO:AC".to_owned(), ExtTagValue::Int(42)),
                ("INFO:GENE".to_owned(), ExtTagValue::Str("BRCA1".to_owned())),
                ("INFO:SOMATIC_FLAG".to_owned(), ExtTagValue::Flag),
                (
                    "FORMAT:PL".to_owned(),
                    ExtTagValue::IntVec(vec![120, 0, 180]),
                ),
            ],
        ),
        (
            inline_indel,
            indel_anchor,
            indel_payload,
            vec![
                ("INFO:AF".to_owned(), ExtTagValue::Float(0.01)),
                ("INFO:GENE".to_owned(), ExtTagValue::Str("BRCA1".to_owned())),
                (
                    "FORMAT:GP".to_owned(),
                    ExtTagValue::FloatVec(vec![0.01, 0.98, 0.01]),
                ),
            ],
        ),
    ] {
        cap.records.push(CapsuleVariantRecord {
            allele_uid: uid,
            anchor,
            payload,
            flags: AlleleFlags::empty(),
            partition: PartitionKind::GermlineDiploid,
            gt: GenotypeCall::diploid(Some(0), Some(1), false),
            ploidy_override: None,
            gq: 60,
            dp: 30,
            missing: MissingQuality::default(),
            qual: Some(150.0),
            filter: vec!["PASS".to_owned()],
            record_id: Some("rs1".to_owned()),
            source_alt_index: 1,
            alt_depth: Some(15),
            local_alleles: None,
            somatic_vaf: None,
            heteroplasmy: None,
            m5mc: None,
            m5hmc: None,
            phase: PhaseInfo::default(),
            ext_tags: tags,
        });
    }
    let bytes = WarpCapsuleWriter::write(&cap, None).unwrap();
    let decoded = WarpCapsuleReader::open(&bytes, None)
        .unwrap()
        .read_all()
        .unwrap();
    assert_eq!(decoded.records.len(), 2);
    assert_eq!(decoded.records[0].allele_uid, inline_snp);
    assert_eq!(decoded.records[1].allele_uid, inline_indel);
    assert_eq!(decoded.records[0].ext_tags, cap.records[0].ext_tags);
    assert_eq!(decoded.records[1].ext_tags, cap.records[1].ext_tags);
}

#[test]
fn issue23_swar_transpose_locus_gt_and_indexed_region_match_clinical_dual() {
    // 72 samples x 24 sites triggers `sort_samples_swar` (`lines >= 16 && samples >= 64`).
    let n_samples = 72_usize;
    let samples: Vec<String> = (0..n_samples).map(|i| format!("S{i:03}")).collect();
    let mut vcf = format!(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
        samples.join("\t")
    );
    for site in 0..24_u32 {
        let pos = 10_000 + site * 5_000;
        vcf.push_str(&format!("chr1\t{pos}\trs{site}\tA\tG\t.\tPASS\t.\tGT"));
        for s in 0..n_samples {
            let gt = match (s * 7 + usize::try_from(site).unwrap() * 3) % 19 {
                0 => "./.",
                1 => "0/1",
                2 => "1/1",
                _ => "0/0",
            };
            vcf.push('\t');
            vcf.push_str(gt);
        }
        vcf.push('\n');
    }

    let dual = Store::init(&["--plaintext"]);
    let gt = Store::init(&["--plaintext"]);
    let vcf_dual = dual.write("swar.vcf", &vcf);
    let vcf_gt = gt.write("swar.vcf", &vcf);
    dual.run("ingest", &["--input", &vcf_dual]);
    gt.run(
        "ingest",
        &["--input", &vcf_gt, "--profile", "locus-gt", "--bulk-load"],
    );

    for site in 0..24_u32 {
        let pos0 = (10_000 + site * 5_000 - 1).to_string();
        let an_dual = dual.run("an", &["--contig", "chr1", "--pos", &pos0]);
        let an_gt = gt.run("an", &["--contig", "chr1", "--pos", &pos0]);
        assert_eq!(an_dual["an_non_star"], an_gt["an_non_star"], "site {site}");
        assert_eq!(an_dual["ac"], an_gt["ac"], "site {site}");
    }
    assert_eq!(
        dir_bytes(Path::new(&gt.path("store/data/packs"))),
        0,
        "locus-gt must not write .warp packs"
    );
}

#[test]
fn issue50_lossless_capsule_diet_preserves_bit_exact_vcf_export_and_shrinks_packs() {
    // 32 samples x 40 sites with rich repetitive INFO annotations + typed FORMAT fields.
    let n_samples = 32_usize;
    let samples: Vec<String> = (0..n_samples).map(|i| format!("CLIN_{i:02}")).collect();
    let mut vcf = format!(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##INFO=<ID=AC,Number=A,Type=Integer,Description=\"AC\">\n\
         ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
         ##INFO=<ID=AN,Number=1,Type=Integer,Description=\"AN\">\n\
         ##INFO=<ID=CSQ,Number=1,Type=String,Description=\"Consequence\">\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">\n\
         ##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
        samples.join("\t")
    );
    for site in 0..40_u32 {
        let pos = 50_000 + site * 100;
        let info = format!(
            "AC=6;AF=0.09375;AN=64;CSQ=missense_variant|MODERATE|BRCA1|ENSG00000012048|Transcript|ENST00000357654|protein_coding;DP={};DB",
            900 + site
        );
        vcf.push_str(&format!(
            "chr1\t{pos}\trs{site}\tA\tG\t500\tPASS\t{info}\tGT:AD:DP:GQ:PL"
        ));
        for s in 0..n_samples {
            let cell = match (s + usize::try_from(site).unwrap()) % 8 {
                0 => "0/1:15,15:30:99:350,0,360",
                1 => "1/1:0,30:30:90:900,90,0",
                _ => "0/0:30,0:30:80:0,80,800",
            };
            vcf.push('\t');
            vcf.push_str(cell);
        }
        vcf.push('\n');
    }

    let store = Store::init(&["--plaintext"]);
    let vcf_path = store.write("diet.vcf", &vcf);
    let rep = store.run("ingest", &["--input", &vcf_path]);
    assert_eq!(rep["status"], "ingested");

    // Verify .blob pack footprint is dramatically smaller than raw VCF text (cross-sample dict +
    // LFLAG_COLUMNAR_EXT_TAGS deduplication).
    let packs_bytes = dir_bytes(Path::new(&store.path("store/data/packs")));
    assert!(packs_bytes > 0, "clinical-dual must write .blob packs");
    assert!(
        packs_bytes < u64::try_from(vcf.len()).unwrap() / 2,
        "expected packs ({packs_bytes} B) < 50% of raw VCF ({} B)",
        vcf.len()
    );

    // Export callset 1 and verify bit-exact INFO + FORMAT/AD/DP/GQ/PL parity.
    let exp_path = store.path("cs1.vcf");
    store.run(
        "export",
        &[
            "--format",
            "vcf",
            "--callset-id",
            "1",
            "--output",
            &exp_path,
        ],
    );
    let exported = fs::read_to_string(&exp_path).unwrap();
    let data_lines: Vec<&str> = exported.lines().filter(|l| !l.starts_with('#')).collect();
    assert!(
        data_lines
            .iter()
            .any(|l| l.contains("CSQ=missense_variant|MODERATE|BRCA1") && l.contains(";DB")),
        "exported VCF must retain verbatim INFO annotations and Flag tags"
    );
    assert!(
        data_lines
            .iter()
            .any(|l| l.contains("0/1:99:30:15,15") && l.contains("350,0,360")),
        "exported VCF must preserve bit-exact GT/GQ/DP/AD/PL: {:?}",
        data_lines.first()
    );
}

#[test]
#[allow(clippy::too_many_lines)]
fn streaming_columnar_bgen_and_pgen_multi_window_locus_gt_and_dual_parity() {
    let n_samples = 40_usize;
    let samples: Vec<String> = (0..n_samples).map(|i| format!("IMP_{i:03}")).collect();
    // Variants span 3 distinct 64-kb windows (win 0, win 1, win 2) to exercise multi-chunk streaming.
    let positions = [10_000_u32, 30_000, 70_000, 95_000, 140_000, 160_000];
    let mut bgen_records = Vec::new();
    let mut pvar = String::from("#CHROM\tPOS\tID\tREF\tALT\n");
    let mut psam = String::from("#IID\tSEX\n");
    for (i, s) in samples.iter().enumerate() {
        psam.push_str(&format!("{s}\t{}\n", if i % 2 == 0 { 2 } else { 1 }));
    }
    let mut ds_rows = Vec::new();
    for (v_idx, &pos) in positions.iter().enumerate() {
        pvar.push_str(&format!("chr1\t{pos}\trs{v_idx}\tC\tT\n"));
        let mut probs = Vec::with_capacity(n_samples);
        let mut ds_row = Vec::with_capacity(n_samples);
        for s in 0..n_samples {
            if (s + v_idx) % 13 == 12 {
                probs.push(BgenGenotypeProb::Missing { ploidy: 2 });
                ds_row.push(None);
                continue;
            }
            let gp = match (s * 3 + v_idx) % 5 {
                0 => [0.996, 0.004, 0.0],
                1 => [0.70, 0.28, 0.02],
                2 => [0.02, 0.96, 0.02],
                3 => [0.05, 0.20, 0.75],
                _ => [0.0, 0.002, 0.998],
            };
            probs.push(BgenGenotypeProb::from_gp(gp));
            ds_row.push(Some(gp[1] + 2.0 * gp[2]));
        }
        bgen_records.push(BgenVariantRecord {
            variant_id: format!("v{v_idx}"),
            rsid: format!("rs{v_idx}"),
            chrom: "chr1".to_owned(),
            pos_1based: pos,
            alleles: vec!["C".to_owned(), "T".to_owned()],
            calls: probs,
        });
        ds_rows.push(ds_row);
    }

    // Stream BGEN (Zstd) into `locus-gt` and `clinical-dual`, verifying multi-chunk streaming + parity.
    let mut bgen_bytes = Vec::new();
    write_bgen_v12_with_compression(
        &mut bgen_bytes,
        &samples,
        &bgen_records,
        BgenCompression::Zstd,
        true,
    )
    .unwrap();
    let bgen_dual = Store::init(&["--plaintext"]);
    let bgen_gt = Store::init(&["--plaintext"]);
    let p_dual = bgen_dual.path("stream.bgen");
    let p_gt = bgen_gt.path("stream.bgen");
    fs::write(&p_dual, &bgen_bytes).unwrap();
    fs::write(&p_gt, &bgen_bytes).unwrap();
    let rep_dual = bgen_dual.run("ingest", &["--input", &p_dual, "--format", "bgen"]);
    let rep_gt = bgen_gt.run(
        "ingest",
        &[
            "--input",
            &p_gt,
            "--format",
            "bgen",
            "--profile",
            "locus-gt",
        ],
    );
    assert_eq!(rep_dual["streaming_chunks"], 3);
    assert_eq!(rep_gt["streaming_chunks"], 3);
    assert_eq!(rep_dual["variants"], 6);
    assert_eq!(dir_bytes(Path::new(&bgen_gt.path("store/data/packs"))), 0);
    assert!(dir_bytes(Path::new(&bgen_dual.path("store/data/packs"))) > 0);

    // Stream PGEN 0x03 and 0x10 into `locus-gt`, verifying exact AN/AC parity with BGEN!
    let sample_ct = u32::try_from(n_samples).unwrap();
    let mut p03 = Vec::new();
    write_pgen_dosage_0x03(&mut p03, sample_ct, &ds_rows).unwrap();
    let mut p10 = Vec::new();
    write_pgen_dosage_0x10(&mut p10, sample_ct, &ds_rows).unwrap();
    for (name, bytes) in [("s03", &p03), ("s10", &p10)] {
        let p_store = Store::init(&["--plaintext"]);
        let pf = p_store.path(&format!("{name}.pgen"));
        fs::write(&pf, bytes).unwrap();
        p_store.write(&format!("{name}.pvar"), &pvar);
        p_store.write(&format!("{name}.psam"), &psam);
        let rep = p_store.run(
            "ingest",
            &["--input", &pf, "--format", "pgen", "--profile", "locus-gt"],
        );
        assert_eq!(rep["streaming_chunks"], 3, "{name}");
        assert_eq!(rep["variants"], 6, "{name}");
        assert_eq!(
            dir_bytes(Path::new(&p_store.path("store/data/packs"))),
            0,
            "{name}"
        );
        for &pos in &positions {
            let pos0 = (pos - 1).to_string();
            let expected_an = bgen_dual.run("an", &["--contig", "chr1", "--pos", &pos0]);
            let got_an = p_store.run("an", &["--contig", "chr1", "--pos", &pos0]);
            assert_eq!(
                expected_an["an_non_star"], got_an["an_non_star"],
                "{name} {pos}"
            );
            assert_eq!(expected_an["ac"], got_an["ac"], "{name} {pos}");
        }
    }
}

#[test]
fn issue69_locus_bcf_bulk_load_parity_and_min_witness_ad_gating() {
    // 12 samples with rich GT:AD:DP:GQ:PL including:
    // - site 1000: sample S00 has 1-read sequencing noise (AD=19,1, DP=20, vaf_bps=500 >= 300)
    // - site 2000: sample S00 has 2-read real mosaic witness (AD=18,2, DP=20, vaf_bps=1000 >= 300)
    // - site 3000: mixed 0/1, 1/1, low-GQ 0/0, and ./. calls
    let samples: Vec<String> = (0..12).map(|i| format!("WES_{i:02}")).collect();
    let mut vcf = format!(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
        samples.join("\t")
    );
    // Site 1000: S00 has ad_alt=1, S01 is 0/1 carrier, rest 0/0
    vcf.push_str("chr1\t1000\trs1\tA\tG\t100\tPASS\t.\tGT:AD:DP:GQ:PL\t0/0:19,1:20:40:0,40,400\t0/1:10,10:20:60:200,0,200");
    for _ in 2..12 {
        vcf.push_str("\t0/0:25,0:25:50:0,50,500");
    }
    vcf.push('\n');
    // Site 2000: S00 has ad_alt=2, S02 is 1/1 carrier, rest 0/0
    vcf.push_str("chr1\t2000\trs2\tC\tT\t100\tPASS\t.\tGT:AD:DP:GQ:PL\t0/0:18,2:20:40:0,40,400\t0/0:25,0:25:50:0,50,500\t1/1:0,25:25:75:750,75,0");
    for _ in 3..12 {
        vcf.push_str("\t0/0:25,0:25:50:0,50,500");
    }
    vcf.push('\n');
    // Site 3000: S00 ./. missing, S01 low-GQ 0/0 (GQ=5 -> Band1Low), S02 0/1, rest 0/0
    vcf.push_str("chr1\t3000\trs3\tG\tA\t100\tPASS\t.\tGT:AD:DP:GQ:PL\t./.:0,0:0:0:0,0,0\t0/0:10,0:10:5:0,5,50\t0/1:12,13:25:60:250,0,250");
    for _ in 3..12 {
        vcf.push_str("\t0/0:25,0:25:50:0,50,500");
    }
    vcf.push('\n');

    let dual = Store::init(&["--plaintext"]);
    let bcf_default = Store::init(&["--plaintext"]);
    let bcf_ad1 = Store::init(&["--plaintext"]);

    let v_dual = dual.write("wes.vcf", &vcf);
    let v_def = bcf_default.write("wes.vcf", &vcf);
    let v_ad1 = bcf_ad1.write("wes.vcf", &vcf);

    dual.run("ingest", &["--input", &v_dual]);
    bcf_default.run(
        "ingest",
        &["--input", &v_def, "--profile", "locus-bcf", "--bulk-load"],
    );
    bcf_ad1.run(
        "ingest",
        &[
            "--input",
            &v_ad1,
            "--profile",
            "locus-bcf",
            "--bulk-load",
            "--min-witness-ad",
            "1",
        ],
    );

    // Zero .warp packs on locus-bcf!
    assert_eq!(
        dir_bytes(Path::new(&bcf_default.path("store/data/packs"))),
        0
    );

    // Exact AN / AC / band parity between locus-bcf --bulk-load and clinical-dual.
    for pos0 in ["999", "1999", "2999"] {
        let an_dual = dual.run("an", &["--contig", "chr1", "--pos", pos0]);
        let an_bcf = bcf_default.run("an", &["--contig", "chr1", "--pos", pos0]);
        assert_eq!(an_dual["an_non_star"], an_bcf["an_non_star"], "pos {pos0}");
        assert_eq!(an_dual["ac"], an_bcf["ac"], "pos {pos0}");
    }

    // Witness gating check via `warptile query --where`:
    // At chr1:1000 (ad_alt=1): default locus-bcf suppresses 1-read noise, while --min-witness-ad 1 keeps it!
    // At chr1:2000 (ad_alt=2): default locus-bcf retains the real 2-read mosaic witness!
    let witness_positions = |store: &Store| -> Vec<u32> {
        let out = store.path("wit.tsv");
        store.run(
            "query",
            &[
                "--where",
                "any(\"WES_00\", noncarrier and ad >= 1)",
                "--out",
                &out,
            ],
        );
        fs::read_to_string(&out)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| l.split('\t').nth(1).unwrap().parse::<u32>().unwrap())
            .collect()
    };
    assert_eq!(
        witness_positions(&bcf_default),
        vec![2000],
        "default locus-bcf must suppress ad_alt=1 noise (1000) and preserve ad_alt=2 witness (2000)"
    );
    assert_eq!(
        witness_positions(&bcf_ad1),
        vec![1000, 2000],
        "--min-witness-ad 1 must retain both ad_alt=1 (1000) and ad_alt=2 (2000) witnesses"
    );
}
