//! Targeted verification tests for `adversarial-verifier` Wave 1 audit findings (H1–H8, M1–M7):
//! - H1: BGEN ploidy-1 call on autosome `chr1` + 16-bit BGEN probabilities exact `AN`/`AC`/dosage.
//! - H2: `--partition somatic` rejected cleanly on `--format bgen` and `--format pgen`.
//! - H3: `locus-bcf --bulk-load` with local-allele fields (`LAA`/`LAD`) matches `clinical-dual`.
//! - H4: Duplicate normalized alleles (`A>G` + `AT>GT` + `ATC>GTC`) in both file orders on
//!   `locus-bcf --bulk-load` match `clinical-dual` exactly.
//! - H8: Truncated BGEN & PGEN with `--assay-scope` fail cleanly with zero manifest mutation.
//! - M7: Encrypted dual-axis BGEN & PGEN streaming ingest parity with plaintext reference store.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::format_push_string,
    clippy::similar_names
)]

mod common;

use std::fs;
use std::path::Path;

use common::Store;
use warptile_io::{
    BgenCompression, BgenGenotypeProb, BgenVariantRecord, write_bgen_v12_with_compression,
    write_pgen_dosage_0x10,
};

/// Builds a valid uncompressed `BGEN v1.2` (`Layout = 2`, `B = 16` bits/prob, `SampleIdentifiers = 1`)
/// file with 1 autosome `chr1` variant where sample 0 is haploid (`ploidy=1`, `p_alt=0.95`) and
/// samples 1..N are diploid (`ploidy=2`).
fn build_16bit_haploid_autosome_bgen(samples: &[String]) -> Vec<u8> {
    let n_samples = u32::try_from(samples.len()).unwrap();
    let mut sample_block = Vec::new();
    sample_block.extend_from_slice(&0_u32.to_le_bytes()); // placeholder L_si
    sample_block.extend_from_slice(&n_samples.to_le_bytes());
    for s in samples {
        sample_block.extend_from_slice(&u16::try_from(s.len()).unwrap().to_le_bytes());
        sample_block.extend_from_slice(s.as_bytes());
    }
    let l_si = u32::try_from(sample_block.len()).unwrap();
    sample_block[0..4].copy_from_slice(&l_si.to_le_bytes());

    let header_len = 20_u32;
    let offset = header_len + l_si;
    // Layout = 2 (2 << 2 = 0x08), compression = 0 (None), SampleIdentifiers = 1 (1 << 31)
    let flags = (2_u32 << 2) | (1_u32 << 31);

    let mut out = Vec::new();
    out.extend_from_slice(&offset.to_le_bytes());
    out.extend_from_slice(&header_len.to_le_bytes());
    out.extend_from_slice(&1_u32.to_le_bytes()); // M = 1
    out.extend_from_slice(&n_samples.to_le_bytes());
    out.extend_from_slice(b"bgen");
    out.extend_from_slice(&flags.to_le_bytes());
    out.extend_from_slice(&sample_block);

    // Variant ID block: vid, rsid, chrom="chr1", pos=10000, K=2, REF="A", ALT="G"
    for s in ["v1", "rs16bit", "chr1"] {
        out.extend_from_slice(&u16::try_from(s.len()).unwrap().to_le_bytes());
        out.extend_from_slice(s.as_bytes());
    }
    out.extend_from_slice(&10_000_u32.to_le_bytes());
    out.extend_from_slice(&2_u16.to_le_bytes());
    for a in ["A", "G"] {
        out.extend_from_slice(&u32::try_from(a.len()).unwrap().to_le_bytes());
        out.extend_from_slice(a.as_bytes());
    }

    // Layout 2 uncompressed probability block with B = 16 bits/prob
    let mut prob = Vec::new();
    prob.extend_from_slice(&n_samples.to_le_bytes());
    prob.extend_from_slice(&2_u16.to_le_bytes()); // K = 2
    prob.push(1); // p_min = 1
    prob.push(2); // p_max = 2
    prob.push(1); // sample 0: haploid, called
    prob.extend(std::iter::repeat_n(2, samples.len() - 1)); // samples 1..N: diploid, called
    prob.push(0); // phased = 0
    prob.push(16); // B = 16 bits/prob

    // Sample 0 (haploid): p_ref = 0.05 -> p_alt = 0.95 (alt carrier, 1 copy)
    prob.extend_from_slice(&3277_u16.to_le_bytes());
    // Sample 1 (diploid): het (0.01, 0.98, 0.01) -> 1 alt copy
    prob.extend_from_slice(&655_u16.to_le_bytes());
    prob.extend_from_slice(&64_224_u16.to_le_bytes());
    // Sample 2 (diploid): hom-alt (0.0, 0.02, 0.98) -> 2 alt copies
    prob.extend_from_slice(&0_u16.to_le_bytes());
    prob.extend_from_slice(&1311_u16.to_le_bytes());
    // Remaining samples: hom-ref (0.99, 0.01, 0.0) -> 0 alt copies
    for _ in 3..samples.len() {
        prob.extend_from_slice(&64_880_u16.to_le_bytes());
        prob.extend_from_slice(&655_u16.to_le_bytes());
    }

    // CompressedSNPBlocks = 0: write C = prob.len() only (no D field)
    out.extend_from_slice(&u32::try_from(prob.len()).unwrap().to_le_bytes());
    out.extend_from_slice(&prob);
    out
}

#[test]
fn h1_bgen_16bit_and_autosome_haploid_ploidy_exact_an_and_ac() {
    let samples: Vec<String> = (0..5).map(|i| format!("HAP_{i:02}")).collect();
    let bgen = build_16bit_haploid_autosome_bgen(&samples);

    let store = Store::init(&["--plaintext"]);
    let bgen_path = store.path("hap16.bgen");
    fs::write(&bgen_path, &bgen).unwrap();
    store.run(
        "ingest",
        &[
            "--input",
            &bgen_path,
            "--format",
            "bgen",
            "--profile",
            "locus-gt",
        ],
    );

    // Expected AN = 1 (sample 0 haploid on chr1!) + 4 * 2 (samples 1..=4 diploid) = 9
    // Expected AC = 1 (sample 0 haploid alt) + 1 (sample 1 het) + 2 (sample 2 hom-alt) = 4
    let an = store.run("an", &["--contig", "chr1", "--pos", "9999"]);
    assert_eq!(
        an["an_non_star"], 9,
        "autosome haploid sample must contribute AN=1 (got {an})"
    );
    assert_eq!(an["ac"], 4, "expected AC=4 across haploid+het+hom-alt");
}

#[test]
fn h2_imputed_bgen_and_pgen_reject_somatic_partition() {
    let samples = vec!["S0".to_owned(), "S1".to_owned()];
    let rec = BgenVariantRecord {
        variant_id: "v0".to_owned(),
        rsid: "rs0".to_owned(),
        chrom: "chr1".to_owned(),
        pos_1based: 5000,
        alleles: vec!["A".to_owned(), "G".to_owned()],
        calls: vec![
            BgenGenotypeProb::from_gp([0.99, 0.01, 0.0]),
            BgenGenotypeProb::from_gp([0.0, 0.99, 0.01]),
        ],
    };
    let mut bgen_bytes = Vec::new();
    write_bgen_v12_with_compression(
        &mut bgen_bytes,
        &samples,
        &[rec],
        BgenCompression::Zlib,
        true,
    )
    .unwrap();

    let mut pgen_bytes = Vec::new();
    write_pgen_dosage_0x10(&mut pgen_bytes, 2, &[vec![Some(0.01), Some(0.99)]]).unwrap();

    let store = Store::init(&["--plaintext"]);
    let bgen_path = store.path("somatic.bgen");
    fs::write(&bgen_path, &bgen_bytes).unwrap();
    let bgen_err = store.fail(
        "ingest",
        &[
            "--input",
            &bgen_path,
            "--format",
            "bgen",
            "--partition",
            "somatic",
        ],
    );
    assert!(
        bgen_err.contains("somatic"),
        "expected somatic rejection error, got: {bgen_err}"
    );

    let pgen_path = store.path("somatic.pgen");
    fs::write(&pgen_path, &pgen_bytes).unwrap();
    store.write(
        "somatic.pvar",
        "#CHROM\tPOS\tID\tREF\tALT\nchr1\t5000\trs0\tA\tG\n",
    );
    store.write("somatic.psam", "#IID\tSEX\nS0\t2\nS1\t1\n");
    let pgen_err = store.fail(
        "ingest",
        &[
            "--input",
            &pgen_path,
            "--format",
            "pgen",
            "--partition",
            "somatic",
        ],
    );
    assert!(
        pgen_err.contains("somatic"),
        "expected somatic rejection error, got: {pgen_err}"
    );
}

#[test]
fn h3_locus_bcf_local_alleles_lad_witness_matches_clinical_dual() {
    let vcf = "\
##fileformat=VCFv4.3
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=LAA,Number=.,Type=Integer,Description=\"Local alt alleles\">
##FORMAT=<ID=LAD,Number=.,Type=Integer,Description=\"Local allelic depths\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1\tS2
chr1\t1000\trs_laa1\tA\tG,T\t50\tPASS\t.\tGT:DP:LAA:LAD\t0/0:20:1:19,1\t0/1:20:1:10,10\t0/0:20:.:20
chr1\t2000\trs_laa2\tC\tT,G\t50\tPASS\t.\tGT:DP:LAA:LAD\t0/0:20:1:18,2\t0/2:20:2:10,10\t0/0:20:.:20
";
    let dual = Store::init(&["--plaintext"]);
    let bcf_def = Store::init(&["--plaintext"]);
    let bcf_ad1 = Store::init(&["--plaintext"]);

    let p_dual = dual.write("lad.vcf", vcf);
    let p_def = bcf_def.write("lad.vcf", vcf);
    let p_ad1 = bcf_ad1.write("lad.vcf", vcf);

    dual.run("ingest", &["--input", &p_dual]);
    bcf_def.run(
        "ingest",
        &["--input", &p_def, "--profile", "locus-bcf", "--bulk-load"],
    );
    bcf_ad1.run(
        "ingest",
        &[
            "--input",
            &p_ad1,
            "--profile",
            "locus-bcf",
            "--bulk-load",
            "--min-witness-ad",
            "1",
        ],
    );

    let wit_pos = |store: &Store, expr: &str| -> Vec<u32> {
        let out = store.path("wit.tsv");
        store.run("query", &["--where", expr, "--out", &out]);
        fs::read_to_string(&out)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| l.split('\t').nth(1).unwrap().parse::<u32>().unwrap())
            .collect()
    };

    assert_eq!(
        wit_pos(&dual, "any(\"S0\", noncarrier and ad >= 2)"),
        vec![2000]
    );
    assert_eq!(
        wit_pos(&bcf_def, "any(\"S0\", noncarrier and ad >= 2)"),
        vec![2000],
        "LAA/LAD witness at ad=2 must match clinical-dual on locus-bcf --bulk-load"
    );
    assert_eq!(
        wit_pos(&bcf_def, "any(\"S0\", noncarrier and ad >= 1)"),
        vec![2000],
        "default min_witness_ad=2 suppresses 1-read LAD noise"
    );
    assert_eq!(
        wit_pos(&bcf_ad1, "any(\"S0\", noncarrier and ad >= 1)"),
        wit_pos(&dual, "any(\"S0\", noncarrier and ad >= 1)"),
        "--min-witness-ad 1 must match clinical-dual across all LAD witnesses"
    );
}

#[test]
fn h4_locus_bcf_duplicate_normalized_alleles_match_both_orders_and_triplicates() {
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=LowQual,Description=\"LowQual\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1\tS2
";
    // Order A: PASS/GQ=60 before LowQual/GQ=10 (plus 3-duplicate site at pos 2000)
    let vcf_a = format!(
        "{header}\
         chr1\t1000\t.\tA\tG\t60\tPASS\t.\tGT:GQ:DP\t0/1:60:30\t0/0:50:30\t0/0:50:30\n\
         chr1\t1000\t.\tAT\tGT\t10\tLowQual\t.\tGT:GQ:DP\t0/1:10:15\t0/0:40:20\t0/1:12:15\n\
         chr1\t2000\t.\tC\tT\t15\tLowQual\t.\tGT:GQ:DP\t0/1:15:20\t0/0:50:30\t0/0:50:30\n\
         chr1\t2000\t.\tCA\tTA\t70\tPASS\t.\tGT:GQ:DP\t0/1:70:35\t0/1:65:30\t0/0:50:30\n\
         chr1\t2000\t.\tCAG\tTAG\t5\tLowQual\t.\tGT:GQ:DP\t0/1:5:10\t0/1:8:12\t0/0:50:30\n"
    );
    // Order B: LowQual/GQ=10 before PASS/GQ=60
    let vcf_b = format!(
        "{header}\
         chr1\t1000\t.\tAT\tGT\t10\tLowQual\t.\tGT:GQ:DP\t0/1:10:15\t0/0:40:20\t0/1:12:15\n\
         chr1\t1000\t.\tA\tG\t60\tPASS\t.\tGT:GQ:DP\t0/1:60:30\t0/0:50:30\t0/0:50:30\n"
    );

    for (label, vcf, positions) in [
        ("order_a_and_triplicate", &vcf_a, &[999_u32, 1999][..]),
        ("order_b", &vcf_b, &[999_u32][..]),
    ] {
        let dual = Store::init(&["--plaintext"]);
        let bcf = Store::init(&["--plaintext"]);
        let p_dual = dual.write("dup.vcf", vcf);
        let p_bcf = bcf.write("dup.vcf", vcf);

        dual.run("ingest", &["--input", &p_dual]);
        bcf.run(
            "ingest",
            &["--input", &p_bcf, "--profile", "locus-bcf", "--bulk-load"],
        );

        for &pos0 in positions {
            let pos_s = pos0.to_string();
            let an_dual = dual.run("an", &["--contig", "chr1", "--pos", &pos_s]);
            let an_bcf = bcf.run("an", &["--contig", "chr1", "--pos", &pos_s]);
            assert_eq!(
                an_dual["an_non_star"], an_bcf["an_non_star"],
                "{label} {pos0}"
            );
            assert_eq!(an_dual["ac"], an_bcf["ac"], "{label} {pos0}");
        }
        // Check GQ & PASS filtering parity on S0 across both file orders and triplicates.
        for expr in [
            "any(\"S0\", carrier and gq >= 50)",
            "any(\"S0\", carrier and pass)",
        ] {
            let q_dual = dual.path("q_dual.tsv");
            let q_bcf = bcf.path("q_bcf.tsv");
            dual.run("query", &["--where", expr, "--out", &q_dual]);
            bcf.run("query", &["--where", expr, "--out", &q_bcf]);
            assert_eq!(
                fs::read_to_string(&q_dual).unwrap(),
                fs::read_to_string(&q_bcf).unwrap(),
                "{label} ({expr}): query must match clinical-dual exactly"
            );
        }
    }
}

#[test]
fn h8_truncated_bgen_and_pgen_with_assay_scope_never_mutate_manifest() {
    let samples = vec!["S0".to_owned(), "S1".to_owned()];
    let rec = BgenVariantRecord {
        variant_id: "v0".to_owned(),
        rsid: "rs0".to_owned(),
        chrom: "chr1".to_owned(),
        pos_1based: 5000,
        alleles: vec!["A".to_owned(), "G".to_owned()],
        calls: vec![
            BgenGenotypeProb::from_gp([0.99, 0.01, 0.0]),
            BgenGenotypeProb::from_gp([0.0, 0.99, 0.01]),
        ],
    };
    let mut bgen = Vec::new();
    write_bgen_v12_with_compression(&mut bgen, &samples, &[rec], BgenCompression::Zlib, true)
        .unwrap();
    bgen.truncate(bgen.len().saturating_sub(8));

    let mut pgen = Vec::new();
    write_pgen_dosage_0x10(&mut pgen, 2, &[vec![Some(0.01), Some(0.99)]]).unwrap();
    pgen.truncate(pgen.len().saturating_sub(4));

    let store_snapshot = |store: &Store| {
        let p = store.path("store");
        common::files_below(Path::new(&p))
    };

    // 1. Truncated BGEN with --assay-scope
    let s_bgen = Store::init(&["--plaintext"]);
    let before_bgen = store_snapshot(&s_bgen);
    let bed = s_bgen.write("scope.bed", "chr1\t0\t100000\n");
    let bgen_path = s_bgen.path("trunc.bgen");
    fs::write(&bgen_path, &bgen).unwrap();
    let _ = s_bgen.fail(
        "ingest",
        &[
            "--input",
            &bgen_path,
            "--format",
            "bgen",
            "--assay-scope",
            &bed,
        ],
    );
    assert_eq!(
        store_snapshot(&s_bgen),
        before_bgen,
        "truncated BGEN must not mutate any store files via --assay-scope"
    );

    // 2. Truncated PGEN with --assay-scope
    let s_pgen = Store::init(&["--plaintext"]);
    let before_pgen = store_snapshot(&s_pgen);
    let bed2 = s_pgen.write("scope.bed", "chr1\t0\t100000\n");
    let pgen_path = s_pgen.path("trunc.pgen");
    fs::write(&pgen_path, &pgen).unwrap();
    s_pgen.write(
        "trunc.pvar",
        "#CHROM\tPOS\tID\tREF\tALT\nchr1\t5000\trs0\tA\tG\n",
    );
    s_pgen.write("trunc.psam", "#IID\tSEX\nS0\t2\nS1\t1\n");
    let _ = s_pgen.fail(
        "ingest",
        &[
            "--input",
            &pgen_path,
            "--format",
            "pgen",
            "--assay-scope",
            &bed2,
        ],
    );
    assert_eq!(
        store_snapshot(&s_pgen),
        before_pgen,
        "truncated PGEN must not mutate any store files via --assay-scope"
    );
}

#[test]
fn m7_encrypted_dual_axis_bgen_and_pgen_streaming_parity() {
    let samples: Vec<String> = (0..8).map(|i| format!("ENC_{i:02}")).collect();
    let positions = [10_000_u32, 75_000, 145_000];
    let mut bgen_records = Vec::new();
    let mut ds_rows = Vec::new();
    let mut pvar = String::from("#CHROM\tPOS\tID\tREF\tALT\n");
    let mut psam = String::from("#IID\tSEX\n");
    for (i, s) in samples.iter().enumerate() {
        psam.push_str(&format!("{s}\t{}\n", if i % 2 == 0 { 2 } else { 1 }));
    }
    for (v_idx, &pos) in positions.iter().enumerate() {
        pvar.push_str(&format!("chr1\t{pos}\trs{v_idx}\tA\tG\n"));
        let mut probs = Vec::new();
        let mut ds_row = Vec::new();
        for s_idx in 0..samples.len() {
            let gp = match (s_idx + v_idx) % 4 {
                0 => [0.99, 0.01, 0.0],
                1 => [0.20, 0.65, 0.15],
                2 => [0.01, 0.04, 0.95],
                _ => [0.95, 0.05, 0.0],
            };
            probs.push(BgenGenotypeProb::from_gp(gp));
            ds_row.push(Some(gp[1] + 2.0 * gp[2]));
        }
        bgen_records.push(BgenVariantRecord {
            variant_id: format!("v{v_idx}"),
            rsid: format!("rs{v_idx}"),
            chrom: "chr1".to_owned(),
            pos_1based: pos,
            alleles: vec!["A".to_owned(), "G".to_owned()],
            calls: probs,
        });
        ds_rows.push(ds_row);
    }

    let mut bgen_bytes = Vec::new();
    write_bgen_v12_with_compression(
        &mut bgen_bytes,
        &samples,
        &bgen_records,
        BgenCompression::Zlib,
        true,
    )
    .unwrap();
    let mut pgen_bytes = Vec::new();
    write_pgen_dosage_0x10(
        &mut pgen_bytes,
        u32::try_from(samples.len()).unwrap(),
        &ds_rows,
    )
    .unwrap();

    // Encrypted stores (default Store::init(&[]) — NO --plaintext) in clinical-dual profile!
    let plain_ref = Store::init(&["--plaintext"]);
    let enc_bgen = Store::init(&[]);
    let enc_pgen = Store::init(&[]);

    let p_ref = plain_ref.path("ref.bgen");
    let p_eb = enc_bgen.path("enc.bgen");
    let p_ep = enc_pgen.path("enc.pgen");
    fs::write(&p_ref, &bgen_bytes).unwrap();
    fs::write(&p_eb, &bgen_bytes).unwrap();
    fs::write(&p_ep, &pgen_bytes).unwrap();
    enc_pgen.write("enc.pvar", &pvar);
    enc_pgen.write("enc.psam", &psam);

    plain_ref.run("ingest", &["--input", &p_ref, "--format", "bgen"]);
    let rep_eb = enc_bgen.run("ingest", &["--input", &p_eb, "--format", "bgen"]);
    let rep_ep = enc_pgen.run("ingest", &["--input", &p_ep, "--format", "pgen"]);
    assert_eq!(rep_eb["streaming_chunks"], 3);
    assert_eq!(rep_ep["streaming_chunks"], 3);
    assert!(rep_eb["total_added_events"].as_u64().unwrap() > 0);
    assert!(rep_ep["total_added_events"].as_u64().unwrap() > 0);

    for &pos in &positions {
        let pos0 = (pos - 1).to_string();
        let an_ref = plain_ref.run("an", &["--contig", "chr1", "--pos", &pos0]);
        let an_eb = enc_bgen.run("an", &["--contig", "chr1", "--pos", &pos0]);
        let an_ep = enc_pgen.run("an", &["--contig", "chr1", "--pos", &pos0]);
        assert_eq!(an_ref["an_non_star"], an_eb["an_non_star"]);
        assert_eq!(an_ref["ac"], an_eb["ac"]);
        assert_eq!(an_ref["an_non_star"], an_ep["an_non_star"]);
        assert_eq!(an_ref["ac"], an_ep["ac"]);
    }
}
