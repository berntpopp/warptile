//! Integration tests for #40 (per-chromosome multi-file ingest of the same subjects, stdin pipe
//! `--input -` for VCF/BGZF/BCF, and `--region` slicing with `<NON_REF>` reference-block clipping)
//! plus #65.1 on-the-fly raw-file SHA-256 verification.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::format_push_string
)]

mod common;

use std::fs;
use std::io::Write as _;
use std::process::Stdio;

use aws_lc_rs::digest::{Context, SHA256};
use common::Store;
use flate2::Compression;
use flate2::write::GzEncoder;
use warptile_io::ParallelBgzf;

const CHROM_HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##contig=<ID=chr3,length=198295559>
##contig=<ID=chr10,length=133797422>
##contig=<ID=chr22,length=50818468>
##contig=<ID=chrX,length=156040895>
##ALT=<ID=NON_REF,Description=\"Non-ref\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##INFO=<ID=CUSTOM_TAG,Number=1,Type=String,Description=\"Custom info tag\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE\tBOB\tCAROL
";

const CHROM_RECORDS: &[(&str, &str)] = &[
    (
        "chr1",
        "chr1\t100\trs1\tA\tG\t50\tPASS\tCUSTOM_TAG=keep_chr1\tGT:GQ:DP\t0/1:50:30\t0/0:45:28\t1/1:60:32\n\
         chr1\t70000\trs1b\tC\tT\t55\tPASS\t.\tGT:GQ:DP\t0/0:40:25\t0/1:50:30\t./.:.:.\n",
    ),
    (
        "chr2",
        "chr2\t200\trs2\tG\tA\t50\tPASS\tCUSTOM_TAG=keep_chr2\tGT:GQ:DP\t1/1:55:29\t0/1:45:24\t0/0:40:21\n",
    ),
    (
        "chr3",
        "chr3\t300\trs3\tT\tC\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:30\t0/0:50:30\t0/1:48:26\n",
    ),
    (
        "chr10",
        "chr10\t400\trs10\tA\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t1/1:60:31\t0/0:45:27\n",
    ),
    (
        "chr22",
        "chr22\t500\trs22\tC\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t0/0:45:28\t0/1:42:22\n",
    ),
    (
        "chrX",
        "chrX\t50000000\trsX\tT\tA\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t1:50:15\t0/0:45:26\n",
    ),
];

const SAMPLES_MAP: &str = "sample\tsubject_id\tsex\nALICE\t1\tF\nBOB\t2\tM\nCAROL\t3\tF\n";

fn summary_and_cohort_vcf(store: &Store) -> (String, String) {
    let summary_path = store.path("summary.tsv");
    let vcf_path = store.path("cohort.vcf");
    store.run("query", &["--mode", "summary", "--out", &summary_path]);
    store.run("export", &["--format", "vcf", "--output", &vcf_path]);
    (
        fs::read_to_string(summary_path).unwrap(),
        fs::read_to_string(vcf_path).unwrap(),
    )
}

fn sha256_hex(bytes: &[u8]) -> String {
    use std::fmt::Write as _;
    let mut ctx = Context::new(&SHA256);
    ctx.update(bytes);
    let digest = ctx.finish();
    let mut out = String::with_capacity(64);
    for b in digest.as_ref() {
        let _ = write!(out, "{b:02x}");
    }
    out
}

#[test]
#[allow(clippy::too_many_lines)]
fn per_chromosome_ingest_matches_single_joined_file_and_rejects_overlap() {
    // Baseline: single joined VCF containing all 6 chromosomes.
    let joined_store = Store::init(&["--plaintext"]);
    let mut joined_text = CHROM_HEADER.to_owned();
    for (_, body) in CHROM_RECORDS {
        joined_text.push_str(body);
    }
    let joined_vcf = joined_store.write("joined.vcf", &joined_text);
    let joined_map = joined_store.write("samples.tsv", SAMPLES_MAP);
    joined_store.run(
        "ingest",
        &["--input", &joined_vcf, "--samples", &joined_map],
    );
    let (want_summary, want_vcf) = summary_and_cohort_vcf(&joined_store);

    // Scrambled chromosome order: chr22, chr2, chrX, chr1, chr10, chr3.
    let order = [4_usize, 1, 5, 0, 3, 2];

    // Mode A: `--input-list` with all 6 per-chromosome files in one call.
    let list_store = Store::init(&["--plaintext"]);
    let list_map = list_store.write("samples.tsv", SAMPLES_MAP);
    let mut list_paths = Vec::new();
    for &idx in &order {
        let (chrom, body) = CHROM_RECORDS[idx];
        let p = list_store.write(&format!("{chrom}.vcf"), &format!("{CHROM_HEADER}{body}"));
        list_paths.push(p);
    }
    let list_file = list_store.write("files.txt", &format!("{}\n", list_paths.join("\n")));
    let rep_a = list_store.run(
        "ingest",
        &["--input-list", &list_file, "--samples", &list_map],
    );
    assert_eq!(rep_a["status"], "ingested");
    assert_eq!(
        summary_and_cohort_vcf(&list_store),
        (want_summary.clone(), want_vcf.clone())
    );
    // B-B4: verify INFO tags survive single-command per-chromosome merge in per-callset export.
    let list_cs1 = list_store.path("list_cs1.vcf");
    list_store.run(
        "export",
        &[
            "--format",
            "vcf",
            "--callset-id",
            "1",
            "--output",
            &list_cs1,
        ],
    );
    let list_cs1_text = fs::read_to_string(&list_cs1).unwrap();
    assert!(list_cs1_text.contains("##INFO=<ID=CUSTOM_TAG,"));
    assert!(list_cs1_text.contains("CUSTOM_TAG=keep_chr1"));
    assert!(list_cs1_text.contains("CUSTOM_TAG=keep_chr2"));

    // Per-chromosome ingest with `--region chr1:50-200` validates against union of headers
    // (does not fail on chr2.vcf which lacks chr1!).
    let reg_chrom_store = Store::init(&["--plaintext"]);
    let rc_map = reg_chrom_store.write("samples.tsv", SAMPLES_MAP);
    let rc_chr1 = reg_chrom_store.write(
        "only_chr1.vcf",
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE\tBOB\tCAROL\n\
         chr1\t100\trs1\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t1/1\n",
    );
    let rc_chr2 = reg_chrom_store.write(
        "only_chr2.vcf",
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr2,length=242193529>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE\tBOB\tCAROL\n\
         chr2\t200\trs2\tG\tA\t50\tPASS\t.\tGT\t1/1\t0/1\t0/0\n",
    );
    reg_chrom_store.run(
        "ingest",
        &[
            "--input",
            &rc_chr1,
            "--input",
            &rc_chr2,
            "--samples",
            &rc_map,
            "--region",
            "chr1:50-200",
        ],
    );
    assert_eq!(
        reg_chrom_store.run("an", &["--contig", "chr1", "--pos", "99"])["an_non_star"],
        6
    );
    assert_eq!(
        reg_chrom_store.run("an", &["--contig", "chr2", "--pos", "199"])["an_non_star"],
        0
    );

    // H1: Differing INFO Descriptions across per-chrom files deduplicate cleanly by (kind, ID)
    // so per-callset VCF export succeeds; conflicting INFO Types fail cleanly before commit.
    let hdr_store = Store::init(&["--plaintext"]);
    let hdr_map = hdr_store.write("samples.tsv", SAMPLES_MAP);
    let h1 = hdr_store.write(
        "h1.vcf",
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##INFO=<ID=TAGX,Number=1,Type=String,Description=\"Desc A\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE\tBOB\tCAROL\n\
         chr1\t100\trs1\tA\tG\t50\tPASS\tTAGX=v1\tGT\t0/1\t0/0\t1/1\n",
    );
    let h2_same_type = hdr_store.write(
        "h2.vcf",
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr2,length=242193529>\n\
         ##INFO=<ID=TAGX,Number=1,Type=String,Description=\"Desc B\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE\tBOB\tCAROL\n\
         chr2\t200\trs2\tG\tA\t50\tPASS\tTAGX=v2\tGT\t1/1\t0/1\t0/0\n",
    );
    hdr_store.run(
        "ingest",
        &[
            "--input",
            &h1,
            "--input",
            &h2_same_type,
            "--samples",
            &hdr_map,
        ],
    );
    let hdr_cs1 = hdr_store.path("hdr_cs1.vcf");
    hdr_store.run(
        "export",
        &["--format", "vcf", "--callset-id", "1", "--output", &hdr_cs1],
    );
    let hdr_cs1_text = fs::read_to_string(&hdr_cs1).unwrap();
    assert_eq!(hdr_cs1_text.matches("##INFO=<ID=TAGX,").count(), 1);
    assert!(hdr_cs1_text.contains("TAGX=v1") && hdr_cs1_text.contains("TAGX=v2"));

    let bad_hdr_store = Store::init(&["--plaintext"]);
    let bad_hdr_map = bad_hdr_store.write("samples.tsv", SAMPLES_MAP);
    let h2_conflict = bad_hdr_store.write(
        "h2_bad.vcf",
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr2,length=242193529>\n\
         ##INFO=<ID=TAGX,Number=1,Type=Integer,Description=\"Wrong type\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE\tBOB\tCAROL\n\
         chr2\t200\trs2\tG\tA\t50\tPASS\tTAGX=7\tGT\t1/1\t0/1\t0/0\n",
    );
    let conflict_err = bad_hdr_store.fail(
        "ingest",
        &[
            "--input",
            &h1,
            "--input",
            &h2_conflict,
            "--samples",
            &bad_hdr_map,
        ],
    );
    assert!(
        conflict_err.contains("TAGX") && conflict_err.to_lowercase().contains("conflict"),
        "expected conflicting INFO type error, got: {conflict_err}"
    );

    // Mode B: repeated `--input` flags in one call.
    let multi_store = Store::init(&["--plaintext"]);
    let multi_map = multi_store.write("samples.tsv", SAMPLES_MAP);
    let mut multi_args: Vec<String> = Vec::new();
    for &idx in &order {
        let (chrom, body) = CHROM_RECORDS[idx];
        let p = multi_store.write(&format!("{chrom}.vcf"), &format!("{CHROM_HEADER}{body}"));
        multi_args.push("--input".to_owned());
        multi_args.push(p);
    }
    multi_args.push("--samples".to_owned());
    multi_args.push(multi_map);
    let multi_refs: Vec<&str> = multi_args.iter().map(String::as_str).collect();
    multi_store.run("ingest", &multi_refs);
    assert_eq!(
        summary_and_cohort_vcf(&multi_store),
        (want_summary.clone(), want_vcf.clone())
    );

    // Mode C: sequential per-chromosome `warptile ingest` calls of the exact same subjects.
    let seq_store = Store::init(&["--plaintext"]);
    let seq_map = seq_store.write("samples.tsv", SAMPLES_MAP);
    for &idx in &order {
        let (chrom, body) = CHROM_RECORDS[idx];
        let p = seq_store.write(&format!("{chrom}.vcf"), &format!("{CHROM_HEADER}{body}"));
        seq_store.run("ingest", &["--input", &p, "--samples", &seq_map]);
    }
    assert_eq!(summary_and_cohort_vcf(&seq_store), (want_summary, want_vcf));

    // B-B4: verify INFO tags survive sequential per-chromosome append in per-callset export.
    let seq_callsets = seq_store.run("callsets", &["--json"]);
    let alice_cid = seq_callsets["callsets"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["sample"] == "ALICE" && c["status"] == "active")
        .unwrap()["callset_id"]
        .as_str()
        .unwrap()
        .to_owned();
    let seq_alice_vcf = seq_store.path("seq_alice.vcf");
    seq_store.run(
        "export",
        &[
            "--format",
            "vcf",
            "--callset-id",
            &alice_cid,
            "--output",
            &seq_alice_vcf,
        ],
    );
    let seq_alice_text = fs::read_to_string(&seq_alice_vcf).unwrap();
    assert!(seq_alice_text.contains("CUSTOM_TAG=keep_chr1"));
    assert!(seq_alice_text.contains("CUSTOM_TAG=keep_chr2"));

    // B-H2: cross-person append onto an existing subject_id with a different sample name MUST fail.
    let impostor_vcf = seq_store.write(
        "impostor_chr19.vcf",
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr19,length=58617616>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tIMPOSTOR\n\
         chr19\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
    );
    let imp_err = seq_store.fail("ingest", &["--input", &impostor_vcf, "--subject-id", "1"]);
    assert!(
        imp_err.contains("ALICE") && imp_err.contains("IMPOSTOR"),
        "expected cross-person rejection, got: {imp_err}"
    );

    // Overlapping chromosome re-ingest of the same subject must be rejected cleanly.
    let dup_chr1 = seq_store.write(
        "dup_chr1.vcf",
        &format!("{CHROM_HEADER}{}", CHROM_RECORDS[0].1),
    );
    let err = seq_store.fail("ingest", &["--input", &dup_chr1, "--samples", &seq_map]);
    assert!(
        err.to_lowercase().contains("overlap")
            || err.to_lowercase().contains("already")
            || err.to_lowercase().contains("duplicate")
            || err.to_lowercase().contains("chr1"),
        "expected overlap error, got: {err}"
    );

    // Shredding subject 2 (BOB) removes BOB across all 6 chromosomes cleanly.
    seq_store.run("delete", &["--shred-subject", "2"]);
    let autosome_an = seq_store.run("an", &["--contig", "chr1", "--pos", "99"]);
    let sex_chr_an = seq_store.run("an", &["--contig", "chrX", "--pos", "49999999"]);
    // ALICE (F, 2) + CAROL (F, 2) = 4 on chr1 and chrX (BOB removed on both!).
    assert_eq!(autosome_an["an_non_star"], 4);
    assert_eq!(sex_chr_an["an_non_star"], 4);
}

#[test]
fn stdin_pipe_supports_plain_vcf_bgzf_and_bcf() {
    let mut joined_text = CHROM_HEADER.to_owned();
    joined_text.push_str(CHROM_RECORDS[0].1);
    joined_text.push_str(CHROM_RECORDS[1].1);

    // Baseline file ingest.
    let file_store = Store::init(&["--plaintext"]);
    let vcf_path = file_store.write("base.vcf", &joined_text);
    let map_path = file_store.write("samples.tsv", SAMPLES_MAP);
    file_store.run("ingest", &["--input", &vcf_path, "--samples", &map_path]);
    let want = summary_and_cohort_vcf(&file_store);

    // Also export a real BGZF BCF for testing BCF-over-stdin.
    let bcf_path = file_store.path("base.bcf");
    file_store.run("export", &["--format", "bcf", "--output", &bcf_path]);
    let bcf_bytes = fs::read(&bcf_path).unwrap();

    // Compress plain VCF with gzip for testing `.vcf.gz`-over-stdin.
    let mut gz = GzEncoder::new(Vec::new(), Compression::default());
    gz.write_all(joined_text.as_bytes()).unwrap();
    let gz_bytes = gz.finish().unwrap();

    for (label, payload) in [
        ("plain-vcf", joined_text.as_bytes()),
        ("gz-vcf", gz_bytes.as_slice()),
        ("bcf", bcf_bytes.as_slice()),
    ] {
        let pipe_store = Store::init(&["--plaintext"]);
        let pipe_map = pipe_store.write("samples.tsv", SAMPLES_MAP);
        let mut child = pipe_store
            .command("ingest", &["--input", "-", "--samples", &pipe_map])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        child.stdin.take().unwrap().write_all(payload).unwrap();
        let out = child.wait_with_output().unwrap();
        assert!(
            out.status.success(),
            "stdin ingest ({label}) failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(
            summary_and_cohort_vcf(&pipe_store).0,
            want.0,
            "summary mismatch for stdin ({label})"
        );
    }

    // B-H6: truncated BGZF stream on stdin (missing 28-byte BGZF EOF marker) MUST fail cleanly.
    let mut bgzf_writer = ParallelBgzf::new(Vec::new());
    bgzf_writer.write_all(joined_text.as_bytes()).unwrap();
    let bgzf_full = bgzf_writer.finish().unwrap();
    let bgzf_truncated = &bgzf_full[..bgzf_full.len() - 28];
    let trunc_store = Store::init(&["--plaintext"]);
    let trunc_map = trunc_store.write("samples.tsv", SAMPLES_MAP);
    let mut child = trunc_store
        .command("ingest", &["--input", "-", "--samples", &trunc_map])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(bgzf_truncated)
        .unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(
        !out.status.success(),
        "truncated BGZF on stdin should have failed"
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.to_lowercase().contains("bgzf") || stderr.to_lowercase().contains("truncat"),
        "expected BGZF truncation error, got: {stderr}"
    );
}

#[test]
#[allow(clippy::too_many_lines)]
fn region_slicing_filters_variants_and_clips_non_ref_blocks() {
    let gvcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##ALT=<ID=NON_REF,Description=\"Non-ref\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=99\tGT:GQ:DP\t0/0:40:30
chr1\t100\trs_before\tA\tG,<NON_REF>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30
chr1\t101\t.\tC\t<NON_REF>\t.\t.\tEND=400\tGT:GQ:DP\t0/0:40:30
chr1\t250\trs_in\tG\tA,<NON_REF>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30
chr1\t401\t.\tT\t<NON_REF>\t.\t.\tEND=600\tGT:GQ:DP\t0/0:40:30
chr1\t550\trs_after\tC\tT,<NON_REF>\t50\tPASS\t.\tGT:GQ:DP\t1/1:50:30
chr2\t50\trs_chr2_in\tA\tC,<NON_REF>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30
chr2\t500\trs_chr2_out\tG\tT,<NON_REF>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30
";
    let store = Store::init(&["--plaintext"]);
    let path = store.write("sample.g.vcf", gvcf);
    store.run(
        "ingest",
        &[
            "--input",
            &path,
            "--region",
            "chr1:200-350",
            "--region",
            "chr2:1-100",
        ],
    );

    // Inside clipped region: chr1:250 (0-based 249) and ref-block chr1:200..=350 (0-based 199..350).
    assert_eq!(
        store.run("an", &["--contig", "chr1", "--pos", "249"])["an_non_star"],
        2
    );
    assert_eq!(
        store.run("an", &["--contig", "chr1", "--pos", "210"])["an_non_star"],
        2
    );
    assert_eq!(
        store.run("an", &["--contig", "chr1", "--pos", "349"])["an_non_star"],
        2
    );
    // Clipped outside region: chr1:150 (0-based 149) and chr1:380 (0-based 379) MUST have AN == 0.
    assert_eq!(
        store.run("an", &["--contig", "chr1", "--pos", "149"])["an_non_star"],
        0
    );
    assert_eq!(
        store.run("an", &["--contig", "chr1", "--pos", "379"])["an_non_star"],
        0
    );
    // Variant summary contains ONLY chr1:250 and chr2:50.
    let summary_tsv = store.path("region_summary.tsv");
    store.run("query", &["--mode", "summary", "--out", &summary_tsv]);
    let lines: Vec<String> = fs::read_to_string(&summary_tsv)
        .unwrap()
        .lines()
        .skip(1)
        .map(str::to_owned)
        .collect();
    assert_eq!(lines.len(), 2, "expected 2 sites in region, got {lines:?}");
    assert!(lines[0].contains("chr1\t250") || lines[0].contains("chr1\t249"));
    assert!(lines[1].contains("chr2\t50") || lines[1].contains("chr2\t49"));

    // B-B3: Two disjoint regions on the same contig spanning one `<NON_REF>` block MUST NOT
    // call the gap between them.
    let gap_store = Store::init(&["--plaintext"]);
    let gap_path = gap_store.write("sample.g.vcf", gvcf);
    gap_store.run(
        "ingest",
        &[
            "--input",
            &gap_path,
            "--region",
            "chr1:120-200",
            "--region",
            "chr1:300-380",
        ],
    );
    assert_eq!(
        gap_store.run("an", &["--contig", "chr1", "--pos", "149"])["an_non_star"],
        2
    );
    assert_eq!(
        gap_store.run("an", &["--contig", "chr1", "--pos", "349"])["an_non_star"],
        2
    );
    assert_eq!(
        gap_store.run("an", &["--contig", "chr1", "--pos", "249"])["an_non_star"],
        0,
        "gap between two disjoint --region flags must remain uncalled"
    );

    // B-M3: Unknown `--region` contig absent from VCF `##contig` headers must fail cleanly.
    let bad_reg_store = Store::init(&["--plaintext"]);
    let bad_reg_path = bad_reg_store.write("sample.g.vcf", gvcf);
    let reg_err = bad_reg_store.fail(
        "ingest",
        &["--input", &bad_reg_path, "--region", "chr99:1-100"],
    );
    assert!(
        reg_err.contains("chr99"),
        "expected unknown contig error, got: {reg_err}"
    );

    // B-B1: Clipping a BCF reference block preserves all sample columns and clips END bounds.
    let bcf_src_store = Store::init(&["--plaintext"]);
    let gvcf_src = bcf_src_store.write("src.g.vcf", gvcf);
    bcf_src_store.run("ingest", &["--input", &gvcf_src]);
    let exported_bcf = bcf_src_store.path("src.g.bcf");
    bcf_src_store.run(
        "export",
        &[
            "--format",
            "bcf",
            "--callset-id",
            "1",
            "--output",
            &exported_bcf,
        ],
    );
    let bcf_clip_store = Store::init(&["--plaintext"]);
    bcf_clip_store.run(
        "ingest",
        &["--input", &exported_bcf, "--region", "chr1:200-350"],
    );
    assert_eq!(
        bcf_clip_store.run("an", &["--contig", "chr1", "--pos", "249"])["an_non_star"],
        2
    );
    assert_eq!(
        bcf_clip_store.run("an", &["--contig", "chr1", "--pos", "210"])["an_non_star"],
        2
    );
    assert_eq!(
        bcf_clip_store.run("an", &["--contig", "chr1", "--pos", "149"])["an_non_star"],
        0
    );
}

#[test]
fn multi_file_input_list_records_exact_on_the_fly_sha256_for_plain_and_gz() {
    let store = Store::init(&["--plaintext"]);
    let make_vcf = |sample: &str, pos: u32| {
        format!(
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=chr1,length=248956422>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n\
             chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
        )
    };
    let s1_text = make_vcf("S1", 100);
    let s2_text = make_vcf("S2", 200);
    let p1 = store.write("s1.vcf", &s1_text);
    let mut bgzf = ParallelBgzf::new(Vec::new());
    bgzf.write_all(s2_text.as_bytes()).unwrap();
    let s2_gz_bytes = bgzf.finish().unwrap();
    let p2 = store.path("s2.vcf.gz");
    fs::write(&p2, &s2_gz_bytes).unwrap();

    let want_sha1 = sha256_hex(s1_text.as_bytes());
    let want_sha2 = sha256_hex(&s2_gz_bytes);

    let list = store.write("inputs.txt", &format!("{p1}\n{p2}\n"));
    let rep = store.run("ingest", &["--input-list", &list]);
    assert_eq!(rep["status"], "ingested");

    let callsets = store.run("callsets", &["--json"]);
    let rows = callsets["callsets"].as_array().unwrap();
    assert_eq!(rows.len(), 2);
    let by_sample: std::collections::BTreeMap<&str, &str> = rows
        .iter()
        .map(|r| (r["sample"].as_str().unwrap(), r["sha256"].as_str().unwrap()))
        .collect();
    assert_eq!(by_sample["S1"], want_sha1);
    assert_eq!(by_sample["S2"], want_sha2);
}

#[test]
fn per_chromosome_files_become_tiles_and_no_log() {
    let store = Store::init(&["--plaintext", "--profile", "locus-bcf"]);
    let files = ["chr1", "chr2"].map(|chrom| {
        let (_, body) = CHROM_RECORDS.iter().find(|r| r.0 == chrom).unwrap();
        store.write(&format!("{chrom}.vcf"), &format!("{CHROM_HEADER}{body}"))
    });
    store.run(
        "ingest",
        &["--input", &files[0], "--input", &files[1], "--bulk-load"],
    );
    let files = common::files_below(std::path::Path::new(&store.path("store")));
    let logs: Vec<_> = files.keys().filter(|f| f.contains("data/wal/")).collect();
    assert!(logs.is_empty(), "{logs:?}");
}
