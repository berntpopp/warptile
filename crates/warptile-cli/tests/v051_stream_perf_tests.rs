//! Regression tests for streaming performance (`v0.5.1`):
//! - Issue #80: already-decided (`is_final`) alleles in `selection/reads.rs` must not push to
//!   `Work::alleles` or trip `WARPTILE_TEST_OPEN_CALLS_MAX_ROWS`, keeping cross-contig capsule
//!   decrypts to a single flush with bit-identical TSV output.
//! - Issue #81 (`pca`): `--alleles` filters in-place without full site-index materialization,
//!   default primary-autosome restriction uses `SitePlan::restrict_contigs`, and `--bed` uses
//!   span-aware `covers_span` via `allele_linear_locus` preserving boundary-crossing deletions.
//! - Issue #81 (`qc`): streaming per-window `RegionFilter` when `--where` is absent (both
//!   autosomal/main and neutral-karyotype chrX/chrY sex-check passes), preserving boundary-crossing
//!   deletions and matching `--where` upfront allowlist parity.
//! - Issue #81 (`stats`): skips windows outside `--regions`/`--bed` (while preserving
//!   window-boundary-crossing deletions), binary-searches `SiteBatch::window`, and folds chunked
//!   batches (`threads * 16`) into one running `WindowAcc` with exact `--by-sample` / `.wsum` parity.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::too_many_lines
)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::Store;
use serde_json::Value;

const READS_CONTIGS: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##contig=<ID=chr3,length=198295559>
##contig=<ID=chr4,length=190214555>
##contig=<ID=chr5,length=181538259>
##contig=<ID=chr6,length=170805979>
##contig=<ID=chr7,length=159345973>
##contig=<ID=chr8,length=145138636>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
";

fn strip_ansi(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut chars = text.chars();
    while let Some(ch) = chars.next() {
        if ch == '\x1b' {
            if chars.next() == Some('[') {
                for esc in chars.by_ref() {
                    if esc.is_ascii_alphabetic() {
                        break;
                    }
                }
            }
        } else {
            out.push(ch);
        }
    }
    out
}

fn parse_field(line: &str, key: &str) -> Option<u64> {
    let rest = line.split(key).nth(1)?;
    let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
    digits.parse().ok()
}

fn parse_flushes_and_reads(stderr: &str) -> (u64, u64) {
    let clean = strip_ansi(stderr);
    let (mut flushes, mut reads) = (0_u64, 0_u64);
    for line in clean.lines() {
        if line.contains("settled open genotype reads from capsules") {
            flushes += 1;
            reads += parse_field(line, "capsule_reads=").unwrap();
        }
    }
    (flushes, reads)
}

#[test]
#[cfg_attr(not(debug_assertions), ignore = "requires debug test-limit hook")]
fn issue80_is_final_alleles_do_not_trigger_redundant_capsule_flushes() {
    let store = Store::init(&[]);
    let mut vcf = format!(
        "{READS_CONTIGS}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n"
    );
    // 2 open alleles (chr1:1000 and chr8:1000, both carried by S1 with GQ>=20) surrounded by
    // 18 already-decided (`is_final`) alleles across chr1..chr8 whose carriers all have GQ<20.
    // With `WARPTILE_TEST_OPEN_CALLS_MAX_ROWS=2`, pre-fix code pushed all 20 alleles into
    // `Work::alleles` and triggered ~10 flushes; post-fix code must settle in 1 single flush.
    vcf.push_str(
        "chr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP:AD\t0/1:50:20:10,10\t0/0:50:30:30,0\t0/0:50:30:30,0\t0/0:50:30:30,0\n",
    );
    for chr_idx in 1..=8_u32 {
        for slot in 0..3_u32 {
            if (chr_idx == 1 && slot == 0) || (chr_idx == 8 && slot == 2) {
                continue;
            }
            let pos = 2_000 + slot * 1_000;
            // Carrier S2 has GQ=10 (< 20), so tiles decide this allele (`is_final = true`)
            // without queuing any open capsule reads.
            let _ = writeln!(
                vcf,
                "chr{chr_idx}\t{pos}\t.\tC\tT\t.\tPASS\t.\tGT:GQ:DP:AD\t0/0:50:30:30,0\t0/1:10:20:10,10\t0/0:50:30:30,0\t0/0:50:30:30,0"
            );
        }
    }
    vcf.push_str(
        "chr8\t5000\t.\tG\tA\t.\tPASS\t.\tGT:GQ:DP:AD\t0/1:50:24:12,12\t0/0:50:30:30,0\t0/0:50:30:30,0\t0/0:50:30:30,0\n",
    );
    let input = store.write("issue80.vcf", &vcf);
    store.run("ingest", &["--input", &input, "--profile", "clinical-dual"]);

    let expr = "any(everyone, carrier and gq >= 20 and dp >= 10 and (hom or 0.25 <= ab <= 0.75))";
    let run_q = |out_name: &str, max_rows: Option<&str>| {
        let out = store.path(out_name);
        let mut cmd = store.command("query", &["--where", expr, "--out", &out]);
        cmd.env("RUST_LOG", "warptile=debug");
        if let Some(val) = max_rows {
            cmd.env("WARPTILE_TEST_OPEN_CALLS_MAX_ROWS", val);
        }
        let output = cmd.output().unwrap();
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "query failed: {stderr}");
        let status: Value = serde_json::from_slice(&output.stdout).unwrap();
        let tsv = fs::read_to_string(out).unwrap();
        let io = parse_flushes_and_reads(&stderr);
        (tsv, status, stderr, io)
    };

    let (default_tsv, default_status, _, default_io) = run_q("default.tsv", None);
    let (bounded_tsv, bounded_status, bounded_err, bounded_io) = run_q("bounded.tsv", Some("2"));

    assert_eq!(default_status["selected"], 2);
    assert_eq!(bounded_status["selected"], 2);
    assert_eq!(default_tsv, bounded_tsv, "TSV output must be bit-identical");
    assert_eq!(default_io, (1, 1), "default expected 1 flush, 1 capsule");
    assert_eq!(
        bounded_io,
        (1, 1),
        "is_final alleles must not trip MAX_ROWS=2: {bounded_io:?}\n{bounded_err}"
    );
}

#[test]
fn issue81_pca_alleles_in_place_and_boundary_crossing_deletion_bed() {
    let store = Store::init(&["--plaintext"]);
    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=2000000>\n\
         ##contig=<ID=chr2,length=2000000>\n\
         ##contig=<ID=GL000220.1,length=500000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..12_usize {
        let _ = write!(vcf, "\tS{i}");
    }
    vcf.push('\n');

    let mut all_alleles = String::from("CHROM\tPOS\tREF\tALT\n");
    let mut primary_alleles = String::from("CHROM\tPOS\tREF\tALT\n");

    let gts = |i: usize| -> String {
        let mut s = String::new();
        for p in 0..12_usize {
            let g = match (p < 6, (p + i) % 3) {
                (true, 0) => "0/0:40",
                (true, _) | (false, 1) => "0/1:40",
                (false, 0) => "1/1:40",
                (false, _) => "0/0:40",
            };
            let _ = write!(s, "\t{g}");
        }
        s
    };

    // Off-BED SNV at chr1:990 (0-based 989, span [989, 990) < 1000).
    let _ = writeln!(vcf, "chr1\t990\t.\tA\tG\t50\tPASS\t.\tGT:GQ{}", gts(0));
    all_alleles.push_str("chr1\t990\tA\tG\n");
    primary_alleles.push_str("chr1\t990\tA\tG\n");

    // Boundary-crossing 10-bp deletion at chr1:995 (0-based 994, span [994, 1004) crosses BED start 1000!).
    let _ = writeln!(
        vcf,
        "chr1\t995\t.\tACGTACGTAC\tA\t50\tPASS\t.\tGT:GQ{}",
        gts(1)
    );
    all_alleles.push_str("chr1\t995\tACGTACGTAC\tA\n");
    primary_alleles.push_str("chr1\t995\tACGTACGTAC\tA\n");

    // 10 in-BED chr1 sites + 10 chr2 sites + 8 decoy GL000220.1 sites.
    for i in 0..10_u32 {
        let pos = 10_000 + i * 15_000;
        let _ = writeln!(
            vcf,
            "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ{}",
            gts(usize::try_from(i).unwrap() + 2)
        );
        let _ = writeln!(all_alleles, "chr1\t{pos}\tA\tG");
        let _ = writeln!(primary_alleles, "chr1\t{pos}\tA\tG");
    }
    for i in 0..10_u32 {
        let pos = 10_000 + i * 15_000;
        let _ = writeln!(
            vcf,
            "chr2\t{pos}\t.\tC\tT\t50\tPASS\t.\tGT:GQ{}",
            gts(usize::try_from(i).unwrap() + 1)
        );
        let _ = writeln!(all_alleles, "chr2\t{pos}\tC\tT");
        let _ = writeln!(primary_alleles, "chr2\t{pos}\tC\tT");
    }
    for i in 0..8_u32 {
        let pos = 10_000 + i * 15_000;
        let _ = writeln!(
            vcf,
            "GL000220.1\t{pos}\t.\tG\tA\t50\tPASS\t.\tGT:GQ{}",
            gts(usize::try_from(i).unwrap() + 3)
        );
        let _ = writeln!(all_alleles, "GL000220.1\t{pos}\tG\tA");
    }

    let vcf_path = store.write("pca.vcf", &vcf);
    let all_path = store.write("all_alleles.tsv", &all_alleles);
    let prim_path = store.write("prim_alleles.tsv", &primary_alleles);
    let bed_path = store.write("target.bed", "chr1\t1000\t200000\n");
    store.run("ingest", &["--input", &vcf_path]);

    // 1. `--alleles` excludes GL000220.1 by default (bit-identical to primary-only list),
    //    and `--all-contigs` includes GL000220.1.
    let out_def = store.path("pca_def.tsv");
    let out_prim = store.path("pca_prim.tsv");
    let out_all = store.path("pca_all.tsv");
    let st_def = store.run(
        "pca",
        &[
            "--components",
            "2",
            "--alleles",
            &all_path,
            "--out",
            &out_def,
        ],
    );
    let st_prim = store.run(
        "pca",
        &[
            "--components",
            "2",
            "--alleles",
            &prim_path,
            "--out",
            &out_prim,
        ],
    );
    let st_all = store.run(
        "pca",
        &[
            "--components",
            "2",
            "--alleles",
            &all_path,
            "--all-contigs",
            "--out",
            &out_all,
        ],
    );
    assert_eq!(st_def["alleles"], 22);
    assert_eq!(st_prim["alleles"], 22);
    assert_eq!(st_all["alleles"], 30);
    assert_eq!(
        fs::read_to_string(&out_def).unwrap(),
        fs::read_to_string(&out_prim).unwrap(),
        "--alleles default primary-autosome filter must match pre-filtered list bit-for-bit"
    );

    // 2. `--bed` WITHOUT `--alleles` or `--where` (streaming `SitePlan::restrict_intervals`) MUST
    //    preserve the boundary-crossing deletion at chr1:995 and drop chr1:990 + chr2 + GL000220.1!
    let out_bed = store.path("pca_bed.tsv");
    let loadings_bed = store.path("loadings_bed.tsv");
    let out_bed_where = store.path("pca_bed_where.tsv");
    let out_alleles_bed = store.path("pca_alleles_bed.tsv");
    let st_bed = store.run(
        "pca",
        &[
            "--components",
            "2",
            "--bed",
            &bed_path,
            "--indep-pairwise",
            "1kb",
            "1",
            "0.99",
            "--min-maf",
            "0.05",
            "--loadings",
            &loadings_bed,
            "--out",
            &out_bed,
        ],
    );
    let st_bed_where = store.run(
        "pca",
        &[
            "--components",
            "2",
            "--bed",
            &bed_path,
            "--where",
            "af >= 0.0",
            "--indep-pairwise",
            "1kb",
            "1",
            "0.99",
            "--min-maf",
            "0.05",
            "--out",
            &out_bed_where,
        ],
    );
    let st_alleles_bed = store.run(
        "pca",
        &[
            "--components",
            "2",
            "--alleles",
            &all_path,
            "--bed",
            &bed_path,
            "--out",
            &out_alleles_bed,
        ],
    );
    assert_eq!(st_bed["usable_sites"], 11);
    assert_eq!(st_bed_where["usable_sites"], 11);
    assert_eq!(st_alleles_bed["alleles"], 11);
    let loadings_text = fs::read_to_string(&loadings_bed).unwrap();
    assert!(
        loadings_text.contains("chr1\t995\tACGTACGTAC\tA\t"),
        "boundary-crossing deletion must be preserved in BED-filtered PCA loadings:\n{loadings_text}"
    );
    assert!(
        !loadings_text.contains("chr1\t990\t"),
        "off-BED SNV must be excluded:\n{loadings_text}"
    );
    assert_eq!(
        fs::read_to_string(&out_bed).unwrap(),
        fs::read_to_string(&out_bed_where).unwrap(),
        "streaming --bed PCA must match --bed --where bit-for-bit"
    );
}

#[test]
fn issue81_streaming_qc_bed_matches_where_on_autosome_and_sex_passes() {
    let store = Store::init(&["--plaintext"]);
    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=2000000>\n\
         ##contig=<ID=chrX,length=156000000>\n\
         ##contig=<ID=chrY,length=57000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tM1\tF1\tF2\n",
    );
    // chr1: off-BED SNV (990), boundary-crossing 10bp DEL (995), in-BED SNVs (10k..50k), far off-BED (500k).
    vcf.push_str("chr1\t990\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:40\t0/0:40\t0/1:40\n");
    vcf.push_str("chr1\t995\t.\tACGTACGTAC\tA\t50\tPASS\t.\tGT:GQ\t0/1:40\t0/1:40\t0/0:40\n");
    for i in 0..5_u32 {
        let pos = 10_000 + i * 10_000;
        let _ = writeln!(
            vcf,
            "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:40\t0/0:40\t1/1:40"
        );
    }
    vcf.push_str("chr1\t500000\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t1/1:40\t0/1:40\t0/0:40\n");

    // chrX non-PAR: 6 in-BED (10_000_000..10_060_000) + 4 off-BED (20_000_000..20_040_000).
    for i in 0..6_u32 {
        let pos = 10_000_000 + i * 10_000;
        let _ = writeln!(
            vcf,
            "chrX\t{pos}\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t1:40\t0/1:40\t0/1:40"
        );
    }
    for i in 0..4_u32 {
        let pos = 20_000_000 + i * 10_000;
        let _ = writeln!(
            vcf,
            "chrX\t{pos}\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0:40\t0/1:40\t0/1:40"
        );
    }

    // chrY non-PAR: 5 in-BED (5_000_000..5_050_000) + 3 off-BED (15_000_000..15_030_000).
    for i in 0..5_u32 {
        let pos = 5_000_000 + i * 10_000;
        let _ = writeln!(
            vcf,
            "chrY\t{pos}\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t1:40\t./.:0\t./.:0"
        );
    }
    for i in 0..3_u32 {
        let pos = 15_000_000 + i * 10_000;
        let _ = writeln!(
            vcf,
            "chrY\t{pos}\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t1:40\t./.:0\t./.:0"
        );
    }

    let vcf_path = store.write("qc.vcf", &vcf);
    let samples_path = store.write(
        "samples.tsv",
        "sample\tsubject_id\tsex\nM1\t1\tM\nF1\t2\tF\nF2\t3\tF\n",
    );
    let bed_path = store.write(
        "qc.bed",
        "chr1\t1000\t100000\nchrX\t9999000\t10100000\nchrY\t4999000\t5100000\n",
    );
    store.run(
        "ingest",
        &["--input", &vcf_path, "--samples", &samples_path],
    );

    let streaming = store.run("qc", &["--bed", &bed_path, "--format", "json"]);
    let with_where = store.run(
        "qc",
        &[
            "--bed",
            &bed_path,
            "--where",
            "af >= 0.0",
            "--format",
            "json",
        ],
    );

    assert_eq!(streaming["summary"]["autosomal_sites"], 6);
    assert_eq!(streaming["summary"]["x_sites"], 6);
    assert_eq!(streaming["summary"]["y_sites"], 5);
    assert_eq!(streaming["summary"], with_where["summary"]);
    assert_eq!(streaming["samples"], with_where["samples"]);
    assert_eq!(streaming["sites"], with_where["sites"]);

    // Boundary-crossing deletion at chr1:995 must appear in site table; chr1:990 must not.
    let sites = streaming["sites"].as_array().unwrap();
    assert!(
        sites
            .iter()
            .any(|s| s["chrom"] == "chr1" && s["pos"] == 995 && s["ref"] == "ACGTACGTAC"),
        "boundary-crossing deletion missing from streaming qc: {sites:?}"
    );
    assert!(
        !sites
            .iter()
            .any(|s| s["chrom"] == "chr1" && s["pos"] == 990)
    );
}

#[test]
fn issue81_stats_region_window_skip_and_chunked_by_sample_parity() {
    let store = Store::init(&["--plaintext"]);
    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=5000000>\n\
         ##contig=<ID=chr2,length=5000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n",
    );
    // 24 distinct 64-kb windows on chr1 + 20 on chr2 (44 windows total -> 3 chunks at --threads 1).
    // Include a 64-kb window-boundary-crossing deletion at chr1:65531 (0-based 65530, span [65530, 65540))
    // right across the start of window 1 (65536)!
    for w in 0..24_u32 {
        let pos = w * 65_536 + 1_000;
        let (r, a) = match w % 4 {
            0 => ("A", "G"),
            1 => ("C", "A"),
            2 => ("A", "AT"),
            _ => ("ATG", "A"),
        };
        let (g1, g2, g3, g4) = match w % 3 {
            0 => ("0/1:40", "0/0:40", "0/0:40", "0/0:40"),
            1 => ("0/1:40", "0/1:40", "0/0:40", "0/0:40"),
            _ => ("0/0:40", "1/1:40", "0/1:40", "0/0:40"),
        };
        let _ = writeln!(
            vcf,
            "chr1\t{pos}\t.\t{r}\t{a}\t50\tPASS\t.\tGT:GQ\t{g1}\t{g2}\t{g3}\t{g4}"
        );
        if w == 0 {
            vcf.push_str(
                "chr1\t65531\t.\tACGTACGTAC\tA\t50\tPASS\t.\tGT:GQ\t0/1:40\t0/0:40\t0/0:40\t0/0:40\n",
            );
        }
    }
    for w in 0..20_u32 {
        let pos = w * 65_536 + 2_000;
        let _ = writeln!(
            vcf,
            "chr2\t{pos}\t.\tG\tT\t50\tPASS\t.\tGT:GQ\t0/0:40\t0/0:40\t0/1:40\t1/1:40"
        );
    }

    let vcf_path = store.write("stats44.vcf", &vcf);
    let attrs_path = store.write(
        "attrs.tsv",
        "sample\tancestry\nS1\tEUR\nS2\tEUR\nS3\tAFR\nS4\tAFR\n",
    );
    store.run("ingest", &["--input", &vcf_path]);
    store.run("samples", &["--input", &attrs_path]);
    store.run("compact", &["--force"]);

    let run_stats = |args: &[&str], threads: &str| -> Value {
        let mut full = vec!["--format", "json"];
        full.extend_from_slice(args);
        let mut cmd = store.command("stats", &full);
        cmd.env("RAYON_NUM_THREADS", threads);
        let out = cmd.output().unwrap();
        assert!(
            out.status.success(),
            "stats failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        serde_json::from_slice(&out.stdout).unwrap()
    };

    // 1. Multi-chunk (`threads=1`, 3 chunks of 16+16+12 windows) vs multi-thread (`threads=4`)
    //    exact parity for BOTH `.wsum` fast path AND `.wtl` `--by-sample --group-by` path!
    let wsum_t1 = run_stats(&["--by-contig"], "1");
    let wsum_t4 = run_stats(&["--by-contig"], "4");
    assert_eq!(wsum_t1["cohort"]["records"], 45);
    assert_eq!(wsum_t1["wsum_windows_used"], 44);
    assert_eq!(wsum_t1["cohort"], wsum_t4["cohort"]);
    assert_eq!(wsum_t1["by_contig"], wsum_t4["by_contig"]);

    let wtl_t1 = run_stats(
        &["--by-contig", "--by-sample", "--group-by", "ancestry"],
        "1",
    );
    let wtl_t4 = run_stats(
        &["--by-contig", "--by-sample", "--group-by", "ancestry"],
        "4",
    );
    assert_eq!(wtl_t1["wtl_windows_scanned"], 44);
    assert_eq!(wtl_t1["cohort"]["records"], wsum_t1["cohort"]["records"]);
    assert_eq!(wtl_t1["cohort"]["total_ac"], wsum_t1["cohort"]["total_ac"]);
    assert_eq!(wtl_t1["cohort"]["total_an"], wsum_t1["cohort"]["total_an"]);
    assert_eq!(wtl_t1["cohort"]["ts"], wsum_t1["cohort"]["ts"]);
    assert_eq!(wtl_t1["cohort"]["tv"], wsum_t1["cohort"]["tv"]);
    assert_eq!(wtl_t1["by_sample"], wtl_t4["by_sample"]);
    assert_eq!(wtl_t1["by_group"], wtl_t4["by_group"]);
    assert_eq!(wtl_t1["by_contig"], wtl_t4["by_contig"]);

    // 2. `--regions` on window 1 (`chr1:65537-70000`, 0-based `[65536, 70000)`) must skip almost all
    //    24 windows on chr1 AND preserve the 64-kb window-boundary-crossing deletion at chr1:65531!
    let reg = run_stats(&["--regions", "chr1:65537-70000"], "1");
    assert_eq!(
        reg["cohort"]["records"], 2,
        "expected chr1:65531 boundary DEL + chr1:66536 site: {reg}"
    );
    assert_eq!(reg["cohort"]["deletions"], 1);
    assert!(
        reg["wsum_windows_used"].as_u64().unwrap() <= 2,
        "must skip windows outside --regions: {reg}"
    );
}

#[test]
fn issue81_bed_keeps_alleles_reaching_into_targets_from_an_earlier_window_or_start() {
    let store = Store::init(&["--plaintext"]);
    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=2000000>\n\
         ##ALT=<ID=DEL,Description=\"Deletion\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..12_usize {
        let _ = write!(vcf, "\tS{i}");
    }
    vcf.push('\n');
    let row = |pos: u32, r: &str, a: &str, info: &str, nth: usize| {
        let mut line = format!("chr1\t{pos}\t.\t{r}\t{a}\t50\tPASS\t{info}\tGT:GQ");
        for p in 0..12_usize {
            let g = ["0/0:40", "0/1:40", "1/1:40", "0/1:40"][(p * 7 + nth) % 4];
            let _ = write!(line, "\t{g}");
        }
        line + "\n"
    };
    vcf.push_str(&row(1_000, "A", "G", ".", 0));
    // 10 bp deletion at 0-based 65530, window 0, reaching into window 1 where the target starts.
    vcf.push_str(&row(65_531, "ACGTACGTAC", "A", ".", 1));
    vcf.push_str(&row(70_000, "A", "G", ".", 2));
    vcf.push_str(&row(75_000, "A", "G", ".", 3));
    // Symbolic deletion that starts before the second target in the same window.
    vcf.push_str(&row(80_000, "N", "<DEL>", "END=90000", 4));
    for (nth, pos) in [95_000_u32, 100_000, 105_000].into_iter().enumerate() {
        vcf.push_str(&row(pos, "A", "G", ".", nth + 5));
    }
    let input = store.write("reach.vcf", &vcf);
    let bed = store.write("reach.bed", "chr1\t65536\t200000\n");
    let sv_bed = store.write("sv.bed", "chr1\t85000\t86000\n");
    store.run("ingest", &["--input", &input]);

    let qc = |bed: &str, extra: &[&str]| {
        let mut args = vec!["--bed", bed, "--format", "json"];
        args.extend_from_slice(extra);
        store.run("qc", &args)
    };
    for (target, expected) in [(&bed, 7), (&sv_bed, 1)] {
        let streamed = qc(target, &[]);
        let allowlist = qc(target, &["--where", "af >= 0.0"]);
        assert_eq!(streamed["summary"]["autosomal_sites"], expected);
        assert_eq!(streamed["sites"], allowlist["sites"], "{target}");
        assert_eq!(streamed["samples"], allowlist["samples"], "{target}");
    }
    let sites = qc(&sv_bed, &[])["sites"].clone();
    assert_eq!(sites[0]["alt"], "<DEL>", "labels come from the same filter");
    let sv_stats = store.run("stats", &["--bed", &sv_bed, "--format", "json"]);
    assert_eq!(sv_stats["cohort"]["records"], 1);
    assert_eq!(sv_stats["cohort"]["svs"], 1);

    let pca = |extra: &[&str]| {
        let out = store.path("pca.tsv");
        let mut args = vec!["--components", "2", "--bed", &bed, "--out", &out];
        args.extend_from_slice(&["--indep-pairwise", "1kb", "1", "0.99", "--min-maf", "0.05"]);
        args.extend_from_slice(extra);
        let status = store.run("pca", &args);
        (
            status["usable_sites"].clone(),
            fs::read_to_string(out).unwrap(),
        )
    };
    let streamed = pca(&[]);
    assert_eq!(streamed.0, 7, "the deletion of the earlier window is used");
    assert_eq!(streamed, pca(&["--where", "af >= 0.0"]));
}
