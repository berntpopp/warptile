//! Targeted verification tests (part 2) for ingest-diet edge cases and invariants:
//! - M-2: `--assay-scope` BED validation fails fast before BGEN/PGEN streaming with zero store
//!   mutation, and valid `--assay-scope` commits scope + callsets atomically in one commit.
//! - M-4: `--min-witness-ad` honored across non-bulk `clinical-dual`, non-bulk `locus-bcf`, and
//!   `warptile replace`.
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
use warptile_io::{
    BgenCompression, BgenGenotypeProb, BgenVariantRecord, write_bgen_v12_with_compression,
};

#[test]
fn m2_imputed_assay_scope_invalid_bed_unchanged_and_valid_bed_commits_atomically() {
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

    // 1. Invalid --assay-scope BED fails fast before streaming, leaving store byte-for-byte unchanged.
    let s_bad = Store::init(&["--plaintext"]);
    let before = common::files_below(Path::new(&s_bad.path("store")));
    let bad_bed = s_bad.write("bad.bed", "chr1\t500\t100\n");
    let bgen_bad = s_bad.path("ok.bgen");
    fs::write(&bgen_bad, &bgen).unwrap();
    let _ = s_bad.fail(
        "ingest",
        &[
            "--input",
            &bgen_bad,
            "--format",
            "bgen",
            "--assay-scope",
            &bad_bed,
        ],
    );
    assert_eq!(
        common::files_below(Path::new(&s_bad.path("store"))),
        before,
        "invalid --assay-scope BED must fail fast without mutating the store"
    );

    // 2. Valid --assay-scope BED commits scope + callsets in the exact same single atomic commit
    //    as an unscoped BGEN ingest (no extra pre-commit from `commit_scope_first`, M-2).
    let s_plain = Store::init(&["--plaintext"]);
    let bgen_plain = s_plain.path("ok.bgen");
    fs::write(&bgen_plain, &bgen).unwrap();
    let rep_plain = s_plain.run("ingest", &["--input", &bgen_plain, "--format", "bgen"]);

    let s_ok = Store::init(&["--plaintext"]);
    let good_bed = s_ok.write("good.bed", "chr1\t0\t100000\n");
    let bgen_ok = s_ok.path("ok.bgen");
    fs::write(&bgen_ok, &bgen).unwrap();
    let rep_ok = s_ok.run(
        "ingest",
        &[
            "--input",
            &bgen_ok,
            "--format",
            "bgen",
            "--assay-scope",
            &good_bed,
        ],
    );
    assert_eq!(
        rep_ok["committed_seq"], rep_plain["committed_seq"],
        "scope + callsets must commit atomically without an extra pre-commit"
    );
    let an = s_ok.run("an", &["--contig", "chr1", "--pos", "4999"]);
    assert_eq!(an["an_non_star"], 4);
    assert_eq!(an["ac"], 1);
}

#[test]
#[allow(clippy::too_many_lines)]
fn m4_min_witness_ad_honored_on_non_bulk_dual_non_bulk_locus_bcf_and_replace() {
    let vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1
chr1\t1000\trs1\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:19,1:20:40\t0/1:10,10:20:60
chr1\t2000\trs2\tC\tT\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:18,2:20:40\t1/1:0,20:20:70
";
    let wit_pos = |store: &Store| -> Vec<u32> {
        let out = store.path("wit.tsv");
        store.run(
            "query",
            &[
                "--where",
                "any(\"S0\", noncarrier and ad >= 1)",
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

    // 1. Non-bulk clinical-dual (2 samples, NO --bulk-load):
    //    - Uncollapsed: `--min-witness-ad 2` suppresses the Axis-2 `WitnessFact` for ad_alt=1
    //      (`added_events` drops by 1 vs default `min_witness_ad=1`) while lossless capsule stays exact.
    //    - With `--collapse-hom-ref`: `ad_alt=1` collapses into a ref-block so `query` returns [2000].
    let dual_ad1 = Store::init(&["--plaintext"]);
    let p1 = dual_ad1.write("w.vcf", vcf);
    let r_d1 = dual_ad1.run("ingest", &["--input", &p1]);
    let dual_ad2 = Store::init(&["--plaintext"]);
    let p2 = dual_ad2.write("w.vcf", vcf);
    let r_d2 = dual_ad2.run("ingest", &["--input", &p2, "--min-witness-ad", "2"]);
    let ev_d1 = r_d1["callsets"][0]["added_events"].as_u64().unwrap();
    let ev_d2 = r_d2["callsets"][0]["added_events"].as_u64().unwrap();
    assert_eq!(
        ev_d2 + 1,
        ev_d1,
        "non-bulk clinical-dual --min-witness-ad 2 must suppress 1 WitnessFact (ad_alt=1)"
    );

    let dual_col = Store::init(&["--plaintext"]);
    let pc = dual_col.write("w.vcf", vcf);
    dual_col.run(
        "ingest",
        &[
            "--input",
            &pc,
            "--collapse-hom-ref",
            "--min-witness-ad",
            "2",
        ],
    );
    assert_eq!(wit_pos(&dual_col), vec![2000]);

    // 2. Non-bulk locus-bcf (2 samples, NO --bulk-load): default suppresses ad=1; --min-witness-ad 1 keeps it.
    let bcf_def = Store::init(&["--plaintext"]);
    let p3 = bcf_def.write("w.vcf", vcf);
    bcf_def.run("ingest", &["--input", &p3, "--profile", "locus-bcf"]);
    assert_eq!(
        wit_pos(&bcf_def),
        vec![2000],
        "non-bulk locus-bcf default must suppress ad_alt=1"
    );

    let bcf_ad1 = Store::init(&["--plaintext"]);
    let p4 = bcf_ad1.write("w.vcf", vcf);
    bcf_ad1.run(
        "ingest",
        &[
            "--input",
            &p4,
            "--profile",
            "locus-bcf",
            "--min-witness-ad",
            "1",
        ],
    );
    assert_eq!(wit_pos(&bcf_ad1), vec![1000, 2000]);

    // 3. `warptile replace --min-witness-ad 2` on locus-bcf suppresses ad=1 (and on clinical-dual
    //    emits 1 fewer WitnessFact than `--min-witness-ad 1`).
    let single_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0
chr1\t1000\trs1\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:19,1:20:40
chr1\t2000\trs2\tC\tT\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:18,2:20:40
";
    let rep_bcf = Store::init(&["--plaintext"]);
    let v_init = rep_bcf.write("init.vcf", vcf);
    let rep_in = rep_bcf.run(
        "ingest",
        &[
            "--input",
            &v_init,
            "--profile",
            "locus-bcf",
            "--min-witness-ad",
            "1",
        ],
    );
    let old_cid = rep_in["callsets"][0]["callset_id"]
        .as_u64()
        .unwrap()
        .to_string();
    assert_eq!(wit_pos(&rep_bcf), vec![1000, 2000]);
    let v_rep = rep_bcf.write("rep.vcf", single_vcf);
    rep_bcf.run(
        "replace",
        &[
            "--old-callset-id",
            &old_cid,
            "--new-callset-id",
            "100",
            "--input",
            &v_rep,
            "--min-witness-ad",
            "2",
        ],
    );
    assert_eq!(
        wit_pos(&rep_bcf),
        vec![2000],
        "replace --min-witness-ad 2 on locus-bcf must suppress ad_alt=1"
    );
}

#[test]
#[allow(clippy::too_many_lines)]
fn m1_make_current_multi_file_and_sequential_chrom_append_respect_min_witness_ad() {
    let header_chr1 = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1
";
    let header_chr2 = "\
##fileformat=VCFv4.2
##contig=<ID=chr2,length=242193529>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1
";
    let chr1_vcf = format!(
        "{header_chr1}\
         chr1\t1000\trs1\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:19,1:20:40\t0/1:10,10:20:60\n\
         chr1\t2000\trs2\tC\tT\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:18,2:20:40\t1/1:0,20:20:70\n"
    );
    let chr1_v2_vcf = format!(
        "{header_chr1}\
         chr1\t1000\trs1\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:19,1:20:40\t0/1:10,10:20:60\n\
         chr1\t2000\trs2\tC\tT\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:18,2:20:40\t1/1:0,20:20:70\n\
         chr1\t3000\trs3\tG\tA\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:20,0:20:40\t0/1:10,10:20:60\n"
    );
    let chr2_vcf = format!(
        "{header_chr2}\
         chr2\t1000\trs4\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:19,1:20:40\t0/1:10,10:20:60\n\
         chr2\t2000\trs5\tC\tT\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:18,2:20:40\t1/1:0,20:20:70\n"
    );
    let wit_pos = |store: &Store| -> Vec<String> {
        let out = store.path("wit.tsv");
        store.run(
            "query",
            &[
                "--where",
                "any(\"S0\", noncarrier and ad >= 1)",
                "--out",
                &out,
            ],
        );
        fs::read_to_string(&out)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| {
                let mut cols = l.split('\t');
                let chr = cols.next().unwrap();
                let pos = cols.next().unwrap();
                format!("{chr}:{pos}")
            })
            .collect()
    };

    // 1. `locus-bcf --make-current`: ingest v1 with `--min-witness-ad 1` (keeps chr1:1000 & 2000),
    //    then `--make-current` v2 with default `locus-bcf` threshold (2) -> suppresses chr1:1000!
    let s_ver = Store::init(&["--plaintext"]);
    let p_v1 = s_ver.write("v1.vcf", &chr1_vcf);
    let p_v2 = s_ver.write("v2.vcf", &chr1_v2_vcf);
    s_ver.run(
        "ingest",
        &[
            "--input",
            &p_v1,
            "--profile",
            "locus-bcf",
            "--min-witness-ad",
            "1",
        ],
    );
    assert_eq!(wit_pos(&s_ver), vec!["chr1:1000", "chr1:2000"]);
    s_ver.run(
        "ingest",
        &["--input", &p_v2, "--profile", "locus-bcf", "--make-current"],
    );
    assert_eq!(
        wit_pos(&s_ver),
        vec!["chr1:2000"],
        "locus-bcf --make-current must apply default min_witness_ad=2"
    );

    // 2. Per-chromosome multi-file `clinical-dual` with `--min-witness-ad 2` suppresses 2
    //    WitnessFacts (one per chromosome) vs default `min_witness_ad=1`.
    let mf_ad1 = Store::init(&["--plaintext"]);
    let a1 = mf_ad1.write("c1.vcf", &chr1_vcf);
    let a2 = mf_ad1.write("c2.vcf", &chr2_vcf);
    let r_mf1 = mf_ad1.run("ingest", &["--input", &a1, "--input", &a2]);
    let mf_ad2 = Store::init(&["--plaintext"]);
    let b1 = mf_ad2.write("c1.vcf", &chr1_vcf);
    let b2 = mf_ad2.write("c2.vcf", &chr2_vcf);
    let r_mf2 = mf_ad2.run(
        "ingest",
        &["--input", &b1, "--input", &b2, "--min-witness-ad", "2"],
    );
    let ev_mf1 = r_mf1["callsets"][0]["added_events"].as_u64().unwrap();
    let ev_mf2 = r_mf2["callsets"][0]["added_events"].as_u64().unwrap();
    assert_eq!(
        ev_mf2 + 2,
        ev_mf1,
        "clinical-dual multi-file --min-witness-ad 2 must suppress ad_alt=1 on both chromosomes"
    );

    // 3. Sequential chromosome append on `clinical-dual` (`--collapse-hom-ref --min-witness-ad 2`)
    //    suppresses `ad_alt=1` on both chr1 and chr2 while retaining `ad_alt=2` on both.
    let seq_ad2 = Store::init(&["--plaintext"]);
    let s1 = seq_ad2.write("c1.vcf", &chr1_vcf);
    let s2 = seq_ad2.write("c2.vcf", &chr2_vcf);
    seq_ad2.run(
        "ingest",
        &[
            "--input",
            &s1,
            "--collapse-hom-ref",
            "--min-witness-ad",
            "2",
        ],
    );
    let app = seq_ad2.run(
        "ingest",
        &[
            "--input",
            &s2,
            "--collapse-hom-ref",
            "--min-witness-ad",
            "2",
        ],
    );
    assert_eq!(app["appended_chromosomes"], true);
    assert_eq!(
        wit_pos(&seq_ad2),
        vec!["chr1:2000", "chr2:2000"],
        "sequential chromosome append with --min-witness-ad 2 must suppress ad_alt=1 on both contigs"
    );
}

#[test]
fn bgen_import_warns_that_the_first_allele_is_ref() {
    let record = BgenVariantRecord {
        variant_id: "v0".to_owned(),
        rsid: "rs0".to_owned(),
        chrom: "chr1".to_owned(),
        pos_1based: 5000,
        alleles: vec!["A".to_owned(), "G".to_owned()],
        calls: vec![BgenGenotypeProb::from_gp([0.0, 1.0, 0.0])],
    };
    let samples = ["S0".to_owned()];
    let mut bgen = Vec::new();
    write_bgen_v12_with_compression(&mut bgen, &samples, &[record], BgenCompression::Zlib, true)
        .unwrap();
    for format in [&[][..], &["--format", "bgen"]] {
        let store = Store::init(&["--plaintext"]);
        let input = store.path("plink.bgen");
        fs::write(&input, &bgen).unwrap();
        let out = store.output("ingest", &[&["--input", &input], format].concat());
        assert!(out.status.success());
        let stderr = String::from_utf8(out.stderr).unwrap();
        assert_eq!(stderr.matches("ref-first").count(), 1, "{stderr}");
        // The report on stdout stays valid.
        let report: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(report["format"], "bgen");
    }
}

/// `fixtures/bgen_order` was made with `plink2 --vcf genotypes.vcf dosage=DS --split-par hg38
/// --update-sex ... --export bgen-1.2`, without (`ref_last`) and with `ref-first`.
#[test]
fn bgen_files_of_plink2_in_both_allele_orders_equal_the_vcf() {
    let fixture = |name: &str| {
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/bgen_order");
        format!("{dir}/{name}")
    };
    // The exported genotypes, and a score per person that depends on the dosages.
    let read = |args: &[&str]| {
        let store = Store::init(&["--plaintext"]);
        let map =
            "sample\tsubject_id\tsex\nS1\t1\tM\nS2\t2\tM\nS3\t3\tM\nS4\t4\tF\nS5\t5\tF\nS6\t6\tF\n";
        let map = store.write("map.tsv", map);
        let out = store.output("ingest", &[&["--samples", &map], args].concat());
        let stderr = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{stderr}");
        assert!(!stderr.contains("which allele is REF"), "{stderr}");
        let vcf = store.path("out.vcf");
        store.run("export", &["--format", "vcf", "--output", &vcf]);
        let weights = "P\tchr1\t1000\tA\tG\t1\nP\tchr1\t3000\tGAA\tG\t10\n";
        let weights = store.write("weights.tsv", weights);
        let scores = store.path("scores.tsv");
        store.run("prs", &["--weights", &weights, "--out", &scores]);
        let scores = fs::read_to_string(&scores).unwrap();
        let mut rows = scores.lines().map(|l| l.split('\t'));
        let column = rows.next().unwrap().position(|c| c == "P").unwrap();
        let scores: Vec<f64> = rows
            .map(|mut row| row.nth(column).unwrap().parse().unwrap())
            .collect();
        assert_eq!(scores.len(), 6);
        // Only the VCF has a header that confirms the contig lengths.
        let vcf = fs::read_to_string(&vcf).unwrap();
        let rows = vcf.lines().filter(|l| !l.starts_with("##"));
        (rows.map(str::to_owned).collect::<Vec<_>>(), scores)
    };
    let (genotypes, scores) = read(&["--input", &fixture("genotypes.vcf"), "--dosages"]);
    for order in ["ref-first", "ref-last"] {
        let file = fixture(&format!("{}.bgen", order.replace('-', "_")));
        let (found, sums) = read(&["--input", &file, "--bgen-alleles", order]);
        assert_eq!(found, genotypes, "{order}");
        for (sum, expected) in sums.iter().zip(&scores) {
            // Probabilities have 8 bits.
            assert!(
                (sum - expected).abs() < 0.06,
                "{order}: {sums:?} {scores:?}"
            );
        }
    }
    let store = Store::init(&["--plaintext"]);
    let vcf = fixture("genotypes.vcf");
    let refused = store.fail("ingest", &["--input", &vcf, "--bgen-alleles", "ref-last"]);
    assert!(
        refused.contains("--bgen-alleles applies to BGEN input only"),
        "{refused}"
    );
}
