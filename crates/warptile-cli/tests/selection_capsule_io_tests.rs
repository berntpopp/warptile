//! Regression and capsule I/O-count parity tests for cross-contig `OpenCalls` accumulation
//! (issue #74): verifies that multi-chromosome queries with `dp`/`ad`/`ab` predicates read and
//! open each carrier's capsule at most once per flush, decode only requested contig groups, and
//! produce bit-exact results across single-flush and forced multi-flush (`MAX_BYTES`) boundaries.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use common::Store;

const CONTIGS: &str = "\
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

const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";

/// Eight-chromosome, six-sample cohort:
/// - S1 carries across chr1, chr2, chr3, chr4, chr6 (plus chr7, chr8 outside the 6-gene panel)
/// - S2 carries across chr1, chr2, chr3, chr4, chr5 (plus chr7, chr8 outside panel)
/// - S3 carries across chr2, chr3, chr5, chr6 (plus chr7, chr8 outside panel)
/// - S4 carries ONLY on chr7 and chr8 (outside panel -> 0 capsule reads)
/// - S5 is hom-ref everywhere (0 capsule reads)
/// - S6 has GQ < 20 on chr1, chr2, chr6 (ruled out by tiles -> 0 capsule reads)
const MULTI_CHROM_LINES: &str = "\
chr1 1000 . A G . PASS . GT:GQ:DP:AD 0/1:50:20:10,10 0/0:50:30:30,0 0/0:50:30:30,0 0/0:50:30:30,0 0/0:50:30:30,0 0/1:15:30:15,15
chr1 2000 . A G . PASS . GT:GQ:DP:AD 0/1:50:20:18,2 0/1:50:8:4,4 0/0:50:30:30,0 0/0:50:30:30,0 0/0:50:30:30,0 0/0:50:30:30,0
chr2 1000 . C T . PASS . GT:GQ:DP:AD 1/1:40:12:1,11 0/0:50:30:30,0 0/1:50:20:18,2 0/0:50:30:30,0 0/0:50:30:30,0 0/0:50:30:30,0
chr2 2000 . C T . PASS . GT:GQ:DP:AD 0/0:50:30:30,0 0/1:50:20:15,5 0/0:50:30:30,0 0/0:50:30:30,0 0/0:50:30:30,0 0/1:10:25:12,13
chr3 1000 . G A . PASS . GT:GQ:DP:AD 0/1:50:20:5,15 0/0:50:30:30,0 0/1:50:15:12,3 0/0:50:30:30,0 0/0:50:30:30,0 0/0:50:30:30,0
chr3 2000 . G A . PASS . GT:GQ:DP:AD 0/1:50:20:4,16 0/1:50:20:. 0/1:50:.:10,10 0/0:50:30:30,0 0/0:50:30:30,0 0/0:50:30:30,0
chr4 1000 . T C,G . PASS . GT:GQ:DP:AD 1/2:50:40:0,10,30 0/2:50:20:18,0,2 0/0:50:30:30,0,0 0/0:50:30:30,0,0 0/0:50:30:30,0,0 0/0:50:30:30,0,0
chr5 1000 . A T . PASS . GT:GQ:DP:AD 0/0:50:30:30,0 1/1:30:10:0,10 0/1:50:20:10,10 0/0:50:30:30,0 0/0:50:30:30,0 0/0:50:30:30,0
chr5 2000 . A T . PASS . GT:GQ:DP:AD 0/0:50:30:30,0 1/1:30:9:0,9 0/0:50:30:30,0 0/0:50:30:30,0 0/0:50:30:30,0 0/0:50:30:30,0
chr6 1000 . C G . PASS . GT:GQ:DP:AD 0/1:50:24:12,12 0/0:50:30:30,0 0/1:20:10:6,4 0/0:50:30:30,0 0/0:50:30:30,0 0/1:19:30:15,15
chr7 1000 . G C . PASS . GT:GQ:DP:AD 0/1:50:20:10,10 0/1:50:20:10,10 0/1:50:20:10,10 0/1:50:20:10,10 0/0:50:30:30,0 0/0:50:30:30,0
chr8 1000 . T A . PASS . GT:GQ:DP:AD 0/1:50:20:10,10 0/1:50:20:10,10 0/1:50:20:10,10 0/1:50:20:10,10 0/0:50:30:30,0 0/0:50:30:30,0
";

const ANNOTATION_VCF: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t1000\t.\tA\tG\t.\t.\tCSQ=G|missense_variant|MODERATE|GENE1|E1
chr1\t2000\t.\tA\tG\t.\t.\tCSQ=G|missense_variant|MODERATE|GENE1|E1
chr2\t1000\t.\tC\tT\t.\t.\tCSQ=T|stop_gained|HIGH|GENE2|E2
chr2\t2000\t.\tC\tT\t.\t.\tCSQ=T|missense_variant|MODERATE|GENE2|E2
chr3\t1000\t.\tG\tA\t.\t.\tCSQ=A|missense_variant|MODERATE|GENE3|E3
chr3\t2000\t.\tG\tA\t.\t.\tCSQ=A|missense_variant|MODERATE|GENE3|E3
chr4\t1000\t.\tT\tC,G\t.\t.\tCSQ=C|missense_variant|MODERATE|GENE4|E4,G|stop_gained|HIGH|GENE4|E4
chr5\t1000\t.\tA\tT\t.\t.\tCSQ=T|missense_variant|MODERATE|GENE5|E5
chr5\t2000\t.\tA\tT\t.\t.\tCSQ=T|missense_variant|MODERATE|GENE5|E5
chr6\t1000\t.\tC\tG\t.\t.\tCSQ=G|missense_variant|MODERATE|GENE6|E6
chr7\t1000\t.\tG\tC\t.\t.\tCSQ=C|missense_variant|MODERATE|GENE7|E7
chr8\t1000\t.\tT\tA\t.\t.\tCSQ=A|missense_variant|MODERATE|GENE8|E8
";

const ACMG_EXPR: &str = "gene in (GENE1, GENE2, GENE3, GENE4, GENE5, GENE6) and \
    any(everyone, carrier and gq >= 20 and dp >= 10 and (hom or 0.25 <= ab <= 0.75))";

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct SettleTelemetry {
    flushes: u64,
    capsule_reads: u64,
    contig_reads: u64,
    groups_decoded: u64,
}

fn build_store(init_flags: &[&str], profile: &str) -> Store {
    let store = Store::init(init_flags);
    let vcf = format!(
        "{CONTIGS}{COLUMNS}\tS1\tS2\tS3\tS4\tS5\tS6\n{}",
        MULTI_CHROM_LINES.replace(' ', "\t")
    );
    let input = store.write("cohort.vcf", &vcf);
    store.run("ingest", &["--input", &input, "--profile", profile]);
    let ann = store.write("annotation.vcf", ANNOTATION_VCF);
    store.run("annotate", &["--input", &ann]);
    store
}

/// Removes ANSI CSI escape sequences so structured `tracing_subscriber` fields parse cleanly.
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

/// Parses `tracing::debug!` settle telemetry lines emitted by `OpenCalls::decide_all`.
fn parse_settle_telemetry(stderr: &str) -> SettleTelemetry {
    let clean = strip_ansi(stderr);
    let mut totals = SettleTelemetry::default();
    for line in clean.lines() {
        if !line.contains("settled open genotype reads from capsules") {
            continue;
        }
        totals.flushes += 1;
        totals.capsule_reads += parse_field(line, "capsule_reads=").unwrap_or_else(|| {
            panic!("missing capsule_reads= in line: {line}");
        });
        totals.contig_reads += parse_field(line, "contig_reads=").unwrap_or_else(|| {
            panic!("missing contig_reads= in line: {line}");
        });
        totals.groups_decoded += parse_field(line, "groups_decoded=").unwrap_or_else(|| {
            panic!("missing groups_decoded= in line: {line}");
        });
    }
    totals
}

fn parse_field(line: &str, key: &str) -> Option<u64> {
    let rest = line.split(key).nth(1)?;
    let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
    digits.parse().ok()
}

fn run_query_with_envs(
    store: &Store,
    expr: &str,
    out_name: &str,
    extra_envs: &[(&str, &str)],
) -> (String, serde_json::Value, String, SettleTelemetry) {
    let out = store.path(out_name);
    let mut cmd = store.command("query", &["--where", expr, "--out", &out]);
    cmd.env("RUST_LOG", "warptile=debug");
    for &(key, val) in extra_envs {
        cmd.env(key, val);
    }
    let output = cmd.output().unwrap();
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{expr}: {stderr}");
    let status: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    let tsv = std::fs::read_to_string(out).unwrap();
    let telemetry = parse_settle_telemetry(&stderr);
    (tsv, status, stderr, telemetry)
}

fn allele_keys(tsv: &str) -> Vec<String> {
    let mut keys: Vec<String> = tsv
        .lines()
        .skip(1)
        .map(|line| {
            let cols: Vec<&str> = line.split('\t').collect();
            format!("{}:{}:{}:{}", cols[0], cols[1], cols[2], cols[3])
        })
        .collect();
    keys.sort_unstable();
    keys
}

#[test]
fn multi_chrom_encrypted_clinical_dual_reads_each_carrier_capsule_once() {
    // Encrypted clinical-dual store (default init flags = encrypted).
    let store = build_store(&[], "clinical-dual");

    let (tsv, status, stderr, telemetry) = run_query_with_envs(&store, ACMG_EXPR, "acmg.tsv", &[]);
    let expected = vec![
        "chr1:1000:A:G",
        "chr2:1000:C:T",
        "chr2:2000:C:T",
        "chr3:1000:G:A",
        "chr4:1000:T:C",
        "chr4:1000:T:G",
        "chr5:1000:A:T",
        "chr6:1000:C:G",
    ];
    assert_eq!(allele_keys(&tsv), expected);
    assert_eq!(status["selected"], expected.len());
    assert_eq!(status["unknown"], 0);
    // S2 (missing AD) and S3 (missing DP) at chr3:2000 produce the exact 2-genotype warning.
    assert!(stderr.contains("2 genotypes"), "{stderr}");

    // Issue #74 regression gate:
    // - 1 cross-contig flush instead of 6 per-chromosome flushes.
    // - Only S1, S2, S3 capsules are read (3 opens total, vs 14 with per-contig settle).
    // - S4 (out-of-panel), S5 (noncarrier), S6 (GQ<20 filtered by tiles) cause 0 capsule reads.
    // - Exactly 14 contig groups decoded (5 for S1 + 5 for S2 + 4 for S3), proving chr7/chr8
    //   and unqueried per-sample contigs inside the capsules are never decrypted/decompressed.
    assert_eq!(telemetry.flushes, 1, "{telemetry:?}\n{stderr}");
    assert_eq!(telemetry.capsule_reads, 3, "{telemetry:?}\n{stderr}");
    assert_eq!(telemetry.contig_reads, 14, "{telemetry:?}\n{stderr}");
    assert_eq!(telemetry.groups_decoded, 14, "{telemetry:?}\n{stderr}");
}

#[test]
#[cfg_attr(not(debug_assertions), ignore = "requires debug test-limit hook")]
fn multi_flush_max_bytes_and_max_rows_boundaries_match_single_flush_bit_exact() {
    let expressions = [
        ACMG_EXPR,
        "any(everyone, carrier and gq >= 20 and dp >= 10 and (hom or 0.25 <= ab <= 0.75))",
        "count(everyone, carrier and dp >= 10 and ab >= 0.25) >= 2",
        "all(everyone, noncarrier or carrier and dp >= 10)",
        "any(everyone, carrier and (missing(dp) or missing(ab)))",
        "any(\"S1\", carrier and dp >= 10) and none(\"S2\", ad >= 2)",
        "frac(everyone, carrier and dp >= 10 and ab >= 0.25) > 0.2",
    ];

    for (flags, profile) in [
        (&[][..], "clinical-dual"),
        (&["--plaintext"][..], "biobank-dual"),
    ] {
        let store = build_store(flags, profile);
        for (idx, expr) in expressions.iter().enumerate() {
            let (single_tsv, single_status, single_err, single_io) =
                run_query_with_envs(&store, expr, &format!("single_{idx}.tsv"), &[]);
            assert_eq!(
                single_io.flushes, 1,
                "expected single flush for {profile} expr #{idx}: {single_io:?}"
            );
            assert!(
                single_io.capsule_reads <= 6,
                "each callset must be read at most once in a single flush: {single_io:?}"
            );
            let warn_line = |s: &str| {
                s.lines().find(|l| l.contains("dp, ad or ab of")).map(|l| {
                    l.split("dp, ad or ab of")
                        .nth(1)
                        .unwrap_or_default()
                        .to_owned()
                })
            };

            for (label, env_key, env_val) in [
                ("bytes", "WARPTILE_TEST_OPEN_CALLS_MAX_BYTES", "1"),
                ("rows", "WARPTILE_TEST_OPEN_CALLS_MAX_ROWS", "2"),
            ] {
                let (multi_tsv, multi_status, multi_err, multi_io) = run_query_with_envs(
                    &store,
                    expr,
                    &format!("multi_{label}_{idx}.tsv"),
                    &[(env_key, env_val)],
                );
                assert_eq!(
                    single_tsv, multi_tsv,
                    "bit-exact TSV mismatch ({label}) for {profile} expr #{idx}: {expr}"
                );
                assert_eq!(
                    single_status["selected"], multi_status["selected"],
                    "selected mismatch ({label}) for {profile} expr #{idx}: {expr}"
                );
                assert_eq!(
                    single_status["unknown"], multi_status["unknown"],
                    "unknown mismatch ({label}) for {profile} expr #{idx}: {expr}"
                );
                assert!(
                    multi_io.flushes > 1,
                    "expected forced multi-flush ({label}) for {profile} expr #{idx}: {multi_io:?}"
                );
                assert_eq!(
                    warn_line(&single_err),
                    warn_line(&multi_err),
                    "warning mismatch ({label}) for {profile} expr #{idx}: {expr}"
                );
            }
        }
    }
}

#[test]
fn multi_chrom_genotypes_call_filter_reads_each_carrier_capsule_once() {
    let store = build_store(&[], "clinical-dual");
    let pheno = store.write(
        "samples.tsv",
        "sample\ttrait\nS1\t1.0\nS2\t2.0\nS3\t1.5\nS4\t0.5\nS5\t0.2\nS6\t1.8\n",
    );
    store.run("samples", &["--input", &pheno]);

    let run_gwas = |out_name: &str, extra_envs: &[(&str, &str)]| {
        let out = store.path(out_name);
        let mut cmd = store.command(
            "gwas",
            &[
                "--traits",
                "trait",
                "--genotypes",
                "dp >= 10 and (hom or 0.25 <= ab <= 0.75)",
                "--out",
                &out,
            ],
        );
        cmd.env("RUST_LOG", "warptile=debug");
        for &(key, val) in extra_envs {
            cmd.env(key, val);
        }
        let output = cmd.output().unwrap();
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "gwas failed: {stderr}");
        let status: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
        let tsv = std::fs::read_to_string(out).unwrap();
        let telemetry = parse_settle_telemetry(&stderr);
        (tsv, status, telemetry)
    };

    let (single_tsv, single_status, single_io) = run_gwas("gwas_single.tsv", &[]);
    assert_ne!(single_tsv, "");
    assert!(single_status["calls_set_missing"].as_u64().unwrap() > 0);
    // Across all 8 chromosomes, S1..S4 and S6 carry variants (S5 is hom-ref everywhere -> 5 carriers).
    assert_eq!(single_io.flushes, 1, "{single_io:?}");
    assert_eq!(single_io.capsule_reads, 5, "{single_io:?}");

    #[cfg(debug_assertions)]
    for (label, env_key, env_val) in [
        ("bytes", "WARPTILE_TEST_OPEN_CALLS_MAX_BYTES", "1"),
        ("rows", "WARPTILE_TEST_OPEN_CALLS_MAX_ROWS", "2"),
    ] {
        let (multi_tsv, multi_status, multi_io) =
            run_gwas(&format!("gwas_multi_{label}.tsv"), &[(env_key, env_val)]);
        assert_eq!(
            single_tsv, multi_tsv,
            "gwas --genotypes output must match across flushes ({label})"
        );
        assert_eq!(
            single_status["calls_set_missing"],
            multi_status["calls_set_missing"]
        );
        assert!(multi_io.flushes > 1, "{label}: {multi_io:?}");
    }
}
