//! Integration tests for gVCF cohort ingestion:
//! - #56: GATK4-style adjacent `<NON_REF>` ref-block coalescing and multi-window batching
//! - #57: Native streaming multi-gVCF cohort ingest via `--input-list` with exact sequential parity
//! - #58: All-missing `./.` (`CombineGVCFs`-style) empty-genotype guard & somatic exemption
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::Store;
use serde_json::Value;

const GVCF_HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele at this location\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods\">
";

const SOMATIC_VCF: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description=\"Somatic event\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR
chr1\t100\t.\tA\tG\t.\tPASS\tSOMATIC\tGT:DP\t./.:45
chr1\t200\t.\tC\tT\t.\tPASS\tSOMATIC\tGT:DP\t./.:52
";

fn gvcf_header_for(sample: &str) -> String {
    format!("{GVCF_HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n")
}

/// Issue #56: GATK4-style gVCF with hundreds of adjacent same-band `<NON_REF>` lines across
/// 24 `64 kb` windows coalesces aggressively and batches windows under `--bulk-load` while
/// preserving exact `an` parity across all GQ thresholds.
#[test]
fn gvcf_ref_block_coalescing_and_chunk_batching() {
    let mut text = gvcf_header_for("GATK_SAMPLE");
    let variant_positions: [u32; 4] = [100, 70_000, 500_000, 1_400_000];
    let mut pos: u32 = 1;
    let max_pos: u32 = 24 * 65_536;
    let gqs: [u8; 3] = [39, 36, 33];
    let mut idx = 0_usize;
    let mut input_ref_lines = 0_usize;

    while pos <= max_pos {
        if let Some(&vpos) = variant_positions.iter().find(|&&v| v == pos) {
            writeln!(
                text,
                "chr1\t{vpos}\t.\tA\tG,<NON_REF>\t99\tPASS\tDP=32\tGT:DP:GQ:PL\t0/1:32:99:120,0,150,180,200,250"
            )
            .unwrap();
            pos += 1;
            continue;
        }
        let next_var = variant_positions
            .iter()
            .copied()
            .find(|&v| v > pos)
            .unwrap_or(max_pos + 1);
        let end = (pos + 2_999).min(next_var - 1).min(max_pos);
        let gq = gqs[idx % gqs.len()];
        let dp = 25 + (idx % 10);
        writeln!(
            text,
            "chr1\t{pos}\t.\tA\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL\t0/0:{dp}:{gq}:{dp}:0,{gq},600"
        )
        .unwrap();
        input_ref_lines += 1;
        idx += 1;
        pos = end + 1;
    }
    assert!(
        input_ref_lines >= 450,
        "expected >=450 ref lines, got {input_ref_lines}"
    );

    let bulk_store = Store::init(&["--plaintext"]);
    let seq_store = Store::init(&["--plaintext"]);
    let bulk_in = bulk_store.write("gatk.g.vcf", &text);
    let seq_in = seq_store.write("gatk.g.vcf", &text);

    let bulk_report = bulk_store.run("ingest", &["--input", &bulk_in, "--bulk-load"]);
    seq_store.run("ingest", &["--input", &seq_in]);

    let chunks = bulk_report["streaming_chunks"].as_u64().unwrap();
    let ref_blocks = bulk_report["total_ref_blocks"].as_u64().unwrap();
    assert!(
        chunks <= 5,
        "expected <= 5 batched chunks across 24 windows, got {chunks}: {bulk_report}"
    );
    assert!(
        ref_blocks < 50,
        "expected coalesced ref_blocks << {input_ref_lines}, got {ref_blocks}: {bulk_report}"
    );

    // Exact `an` parity at variant sites and ref-block positions across min-gq thresholds.
    let check_positions = [50_u32, 99, 69_999, 250_000, 499_999, 1_399_999, 1_500_000];
    for check_pos in check_positions {
        let pos_s = check_pos.to_string();
        for gq in ["0", "20", "30"] {
            let args = ["--contig", "chr1", "--pos", &pos_s, "--min-gq", gq];
            assert_eq!(
                bulk_store.run("an", &args),
                seq_store.run("an", &args),
                "an mismatch at chr1:{check_pos} min-gq={gq}"
            );
        }
    }
}

/// Issue #58: GATK4 `CombineGVCFs`-style all-`./.` gVCFs fail fast with a clear diagnostic and
/// zero committed callsets unless `--allow-empty-genotypes` is passed; somatic VCFs are exempt.
#[test]
fn empty_genotypes_guard_and_somatic_exemption() {
    let mut combined = gvcf_header_for("EMPTY_GVCF");
    for i in 0..20_u32 {
        let start = 1 + i * 500;
        let end = start + 499;
        writeln!(
            combined,
            "chr1\t{start}\t.\tA\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL\t./.:30:40:28:0,40,600"
        )
        .unwrap();
    }

    // 1. Default ingest rejects and leaves 0 callsets committed.
    let store_seq = Store::init(&["--plaintext"]);
    let path_seq = store_seq.write("combine_gvcf.g.vcf", &combined);
    let err_seq = store_seq.fail("ingest", &["--input", &path_seq]);
    assert!(
        err_seq.contains("CombineGVCFs") && err_seq.contains("--allow-empty-genotypes"),
        "default ingest error must mention CombineGVCFs and --allow-empty-genotypes: {err_seq}"
    );
    let listed = store_seq.run("callsets", &["--all", "--json"]);
    assert_eq!(listed["callsets"].as_array().unwrap().len(), 0);

    // 2. --bulk-load also rejects and leaves 0 callsets committed.
    let store_bulk = Store::init(&["--plaintext"]);
    let path_bulk = store_bulk.write("combine_gvcf.g.vcf", &combined);
    let err_bulk = store_bulk.fail("ingest", &["--input", &path_bulk, "--bulk-load"]);
    assert!(
        err_bulk.contains("CombineGVCFs") && err_bulk.contains("--allow-empty-genotypes"),
        "bulk ingest error must mention CombineGVCFs and --allow-empty-genotypes: {err_bulk}"
    );
    let listed = store_bulk.run("callsets", &["--all", "--json"]);
    assert_eq!(listed["callsets"].as_array().unwrap().len(), 0);

    // 3. --input-list with an all-missing gVCF also rejects and commits nothing.
    let store_list = Store::init(&["--plaintext"]);
    let valid_path = store_list.write(
        "ok.g.vcf",
        &format!(
            "{}chr1\t100\t.\tA\tG,<NON_REF>\t99\tPASS\t.\tGT:DP:GQ\t0/1:30:99\n",
            gvcf_header_for("OK_SAMPLE")
        ),
    );
    let bad_path = store_list.write("combine_gvcf.g.vcf", &combined);
    let list_file = store_list.write("list.txt", &format!("{valid_path}\n{bad_path}\n"));
    let err_list = store_list.fail("ingest", &["--input-list", &list_file]);
    assert!(
        err_list.contains("CombineGVCFs") && err_list.contains("--allow-empty-genotypes"),
        "--input-list error must mention CombineGVCFs and --allow-empty-genotypes: {err_list}"
    );
    let listed = store_list.run("callsets", &["--all", "--json"]);
    assert_eq!(listed["callsets"].as_array().unwrap().len(), 0);

    // 4. Passing --allow-empty-genotypes succeeds with warning + all_genotypes_missing: true.
    for extra in [&[][..], &["--bulk-load"][..]] {
        let store_ok = Store::init(&["--plaintext"]);
        let p = store_ok.write("combine_gvcf.g.vcf", &combined);
        let mut args = vec!["--input", p.as_str(), "--allow-empty-genotypes"];
        args.extend_from_slice(extra);
        let output = store_ok.output("ingest", &args);
        assert!(
            output.status.success(),
            "ingest with --allow-empty-genotypes failed: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.to_ascii_lowercase().contains("warning"),
            "expected warning on stderr: {stderr}"
        );
        let report: Value = serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(
            report["all_genotypes_missing"],
            Value::Bool(true),
            "{report}"
        );
    }

    // 5. All-`./.` Strelka2-style somatic VCF is NOT rejected when --partition somatic.
    let store_somatic = Store::init(&["--plaintext"]);
    let som_path = store_somatic.write("strelka_somatic.vcf", SOMATIC_VCF);
    let report = store_somatic.run("ingest", &["--input", &som_path, "--partition", "somatic"]);
    assert_eq!(report["status"], "ingested");
}

fn build_five_cohort_gvcfs() -> Vec<(&'static str, String)> {
    let mk = |s, body| format!("{}{body}", gvcf_header_for(s));
    vec![
        (
            "s1.g.vcf",
            mk(
                "S1",
                "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=99\tGT:DP:GQ:MIN_DP\t0/0:30:40:28
chr1\t100\t.\tA\tG,<NON_REF>\t99\tPASS\t.\tGT:DP:GQ\t0/1:32:99
chr1\t101\t.\tC\t<NON_REF>\t.\t.\tEND=65599\tGT:DP:GQ:MIN_DP\t0/0:30:40:25
chr1\t65600\t.\tC\t<NON_REF>\t.\t.\tEND=135500\tGT:DP:GQ:MIN_DP\t0/0:28:35:24
chr2\t1\t.\tG\t<NON_REF>\t.\t.\tEND=499\tGT:DP:GQ:MIN_DP\t0/0:30:40:28
chr2\t500\t.\tG\tA,<NON_REF>\t95\tPASS\t.\tGT:DP:GQ\t1/1:34:99
chr2\t501\t.\tT\t<NON_REF>\t.\t.\tEND=71000\tGT:DP:GQ:MIN_DP\t0/0:26:32:22\n",
            ),
        ),
        (
            "s2.g.vcf",
            mk(
                "S2",
                "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=99\tGT:DP:GQ:MIN_DP\t0/0:25:38:22
chr1\t100\t.\tA\tG,<NON_REF>\t99\tPASS\t.\tGT:DP:GQ\t1/1:35:99
chr1\t101\t.\tC\t<NON_REF>\t.\t.\tEND=65599\tGT:DP:GQ:MIN_DP\t0/0:18:24:15
chr1\t65600\t.\tC\tT,<NON_REF>\t90\tPASS\t.\tGT:DP:GQ\t0/1:30:90
chr1\t65601\t.\tG\t<NON_REF>\t.\t.\tEND=135500\tGT:DP:GQ:MIN_DP\t0/0:24:36:20
chr2\t1\t.\tG\t<NON_REF>\t.\t.\tEND=71000\tGT:DP:GQ:MIN_DP\t0/0:22:34:19\n",
            ),
        ),
        (
            "s3.g.vcf",
            mk(
                "S3",
                "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=1999\tGT:DP:GQ:MIN_DP\t0/0:30:42:26
chr1\t2000\t.\tT\tA,<NON_REF>\t85\tPASS\t.\tGT:DP:GQ\t0/1:29:85
chr1\t2001\t.\tG\t<NON_REF>\t.\t.\tEND=65599\tGT:DP:GQ:MIN_DP\t0/0:12:15:10
chr1\t65600\t.\tC\tT,<NON_REF>\t92\tPASS\t.\tGT:DP:GQ\t1/1:31:92
chr1\t65601\t.\tG\t<NON_REF>\t.\t.\tEND=135500\tGT:DP:GQ:MIN_DP\t0/0:29:40:25
chr2\t1\t.\tG\t<NON_REF>\t.\t.\tEND=71000\tGT:DP:GQ:MIN_DP\t0/0:27:38:24\n",
            ),
        ),
        (
            "s4.g.vcf",
            mk(
                "S4",
                "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=134999\tGT:DP:GQ:MIN_DP\t0/0:30:40:28
chr1\t135000\t.\tGA\tG,<NON_REF>\t88\tPASS\t.\tGT:DP:GQ\t0/1:28:88
chr1\t135002\t.\tT\t<NON_REF>\t.\t.\tEND=135500\tGT:DP:GQ:MIN_DP\t0/0:28:39:26
chr2\t1\t.\tG\t<NON_REF>\t.\t.\tEND=499\tGT:DP:GQ:MIN_DP\t0/0:25:35:22
chr2\t500\t.\tG\tA,<NON_REF>\t91\tPASS\t.\tGT:DP:GQ\t0/1:30:91
chr2\t501\t.\tT\t<NON_REF>\t.\t.\tEND=71000\tGT:DP:GQ:MIN_DP\t0/0:28:37:25\n",
            ),
        ),
        (
            "s5.g.vcf",
            mk(
                "S5",
                "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=65599\tGT:DP:GQ:MIN_DP\t0/0:20:25:18
chr1\t65600\t.\tC\tT,<NON_REF>\t94\tPASS\t.\tGT:DP:GQ\t0/1:33:94
chr1\t65601\t.\tG\t<NON_REF>\t.\t.\tEND=135500\tGT:DP:GQ:MIN_DP\t0/0:26:38:22
chr2\t1\t.\tG\t<NON_REF>\t.\t.\tEND=69999\tGT:DP:GQ:MIN_DP\t0/0:29:40:27
chr2\t70000\t.\tC\tCG,<NON_REF>\t87\tPASS\t.\tGT:DP:GQ\t0/1:27:87
chr2\t70001\t.\tA\t<NON_REF>\t.\t.\tEND=71000\tGT:DP:GQ:MIN_DP\t0/0:26:36:23\n",
            ),
        ),
    ]
}

fn normalized_callsets(store: &Store) -> Vec<Value> {
    let mut listed = store.run("callsets", &["--json"]);
    let rows = listed["callsets"].as_array_mut().unwrap();
    for row in rows.iter_mut() {
        if let Some(obj) = row.as_object_mut() {
            obj.remove("imported");
        }
    }
    rows.clone()
}

fn ingest_seq_and_list(
    files: &[(&str, String)],
    extra_args: &[&str],
) -> (Store, Store, Vec<Value>, Value) {
    let seq_store = Store::init(&["--plaintext"]);
    let list_store = Store::init(&["--plaintext"]);
    let mut list_body = String::from("# cohort input list\n\n");
    let mut seq_reports = Vec::with_capacity(files.len());
    for (idx, (filename, content)) in files.iter().enumerate() {
        let seq_path = seq_store.write(filename, content);
        let list_path = list_store.write(filename, content);
        let sid = (idx + 1).to_string();
        let mut args = vec!["--input", seq_path.as_str(), "--subject-id", sid.as_str()];
        args.extend_from_slice(extra_args);
        seq_reports.push(seq_store.run("ingest", &args));
        writeln!(list_body, "  {list_path}  ").unwrap();
    }
    let list_file = list_store.write("cohort.list", &list_body);
    let mut list_args = vec!["--input-list", list_file.as_str()];
    list_args.extend_from_slice(extra_args);
    let list_report = list_store.run("ingest", &list_args);
    (seq_store, list_store, seq_reports, list_report)
}

fn assert_an_and_cohort_vcf_parity(
    seq_store: &Store,
    list_store: &Store,
    loci: &[(&str, u32)],
    label: &str,
) {
    for &(contig, pos) in loci {
        let pos_s = pos.to_string();
        for gq in ["0", "20", "30"] {
            let args = ["--contig", contig, "--pos", &pos_s, "--min-gq", gq];
            assert_eq!(
                list_store.run("an", &args),
                seq_store.run("an", &args),
                "{label}: an mismatch at {contig}:{pos} min-gq={gq}"
            );
        }
    }
    let seq_vcf = seq_store.path("cohort_seq.vcf");
    let list_vcf = list_store.path("cohort_list.vcf");
    seq_store.run("export", &["--format", "vcf", "--output", &seq_vcf]);
    list_store.run("export", &["--format", "vcf", "--output", &list_vcf]);
    assert_eq!(
        fs::read_to_string(&list_vcf).unwrap(),
        fs::read_to_string(&seq_vcf).unwrap(),
        "{label}: cohort VCF export mismatch"
    );
}

/// Issue #57: Multi-gVCF cohort ingest via `--input-list` matches sequential 1-by-1 ingest
/// identically across `clinical-dual`, `biobank-dual`, and `locus-bcf` for `an`, cohort VCF
/// export, and callset catalog metadata (filenames & SHA-256).
#[test]
fn input_list_multi_gvcf_exact_parity_across_profiles() {
    let cohort = build_five_cohort_gvcfs();
    let loci = [
        ("chr1", 99_u32),
        ("chr1", 1_999),
        ("chr1", 50_000),
        ("chr1", 65_599),
        ("chr1", 134_999),
        ("chr2", 499),
        ("chr2", 69_999),
    ];

    for profile in ["clinical-dual", "biobank-dual", "locus-bcf"] {
        let (seq_store, list_store, _, report) =
            ingest_seq_and_list(&cohort, &["--profile", profile]);
        assert_eq!(report["status"], "ingested", "{profile}: {report}");
        assert_eq!(report["files_ingested"], 5, "{profile}: {report}");
        assert_eq!(report["waves"], 1, "{profile}: {report}");
        assert_eq!(report["callset_count"], 5, "{profile}: {report}");
        assert!(
            report["streaming_chunks"].as_u64().unwrap() >= 1,
            "{profile}: {report}"
        );

        assert_an_and_cohort_vcf_parity(&seq_store, &list_store, &loci, profile);
        assert_eq!(
            normalized_callsets(&list_store),
            normalized_callsets(&seq_store),
            "{profile}: callsets catalog mismatch"
        );
    }
}

/// Regression (`Fact::Own` parity): co-located `0/1` + `./.` on two ALT lines at the same locus
/// and a `./.` ALT line inside a `0/0` ref block must match sequential 1-by-1 ingest on `an`
/// (especially `an_non_star`) and cohort VCF export.
#[test]
fn input_list_fact_own_colocated_and_ref_block_parity() {
    let s1 = format!(
        "{}\
chr1\t100\t.\tA\tG\t99\tPASS\t.\tGT:DP:GQ\t0/1:30:99
chr1\t100\t.\tA\tT\t99\tPASS\t.\tGT:DP:GQ\t./.:30:99
chr1\t200\t.\tC\t<NON_REF>\t.\t.\tEND=299\tGT:DP:GQ:MIN_DP\t0/0:30:40:28
chr1\t250\t.\tG\tA\t99\tPASS\t.\tGT:DP:GQ\t./.:30:99
",
        gvcf_header_for("OWN_S1")
    );
    let s2 = format!(
        "{}\
chr1\t100\t.\tA\tT,<NON_REF>\t99\tPASS\t.\tGT:DP:GQ\t0/1:30:99
chr1\t200\t.\tC\t<NON_REF>\t.\t.\tEND=249\tGT:DP:GQ:MIN_DP\t0/0:30:40:28
chr1\t250\t.\tG\tA,<NON_REF>\t99\tPASS\t.\tGT:DP:GQ\t0/1:30:99
chr1\t251\t.\tT\t<NON_REF>\t.\t.\tEND=299\tGT:DP:GQ:MIN_DP\t0/0:30:40:28
",
        gvcf_header_for("OWN_S2")
    );
    let files = [("own_s1.g.vcf", s1), ("own_s2.g.vcf", s2)];
    let (seq_store, list_store, _, _) = ingest_seq_and_list(&files, &[]);
    assert_an_and_cohort_vcf_parity(
        &seq_store,
        &list_store,
        &[("chr1", 99), ("chr1", 219), ("chr1", 249)],
        "fact_own",
    );

    // At 1-based 100 (0-based 99): A>T has OWN_S1=./. so an_non_star=2, while A>G has 4.
    let at_colocated = list_store.run("an", &["--contig", "chr1", "--pos", "99", "--min-gq", "0"]);
    assert_eq!(at_colocated["allele_count"], 2, "{at_colocated}");
    let mut ans: Vec<u64> = at_colocated["alleles"]
        .as_array()
        .unwrap()
        .iter()
        .map(|row| row["an_non_star"].as_u64().unwrap())
        .collect();
    ans.sort_unstable();
    assert_eq!(ans, [2, 4], "expected A>T an=2, A>G=4: {at_colocated}");

    // At 1-based 250 (0-based 249): OWN_S1's ./. overrides its [200, 300) 0/0 block -> an=2.
    let at_missing_alt =
        list_store.run("an", &["--contig", "chr1", "--pos", "249", "--min-gq", "0"]);
    assert_eq!(at_missing_alt["an_non_star"], 2, "{at_missing_alt}");
    let at_ref_block = list_store.run("an", &["--contig", "chr1", "--pos", "219", "--min-gq", "0"]);
    assert_eq!(at_ref_block["an_non_star"], 4, "{at_ref_block}");
}

/// Regression: lexicographic contigs (`chr19` before `chr2` in header & data) with a spanning
/// `<DEL>` crossing both a `64 kb` window boundary and the `256`-window chunk cutoff plus a `./.`
/// site inside it must match sequential 1-by-1 ingest on `an` and cohort VCF export.
#[test]
fn input_list_lexicographic_contigs_and_spanning_del_across_cutoff() {
    let lex = |sample: &str, body: &str| {
        format!(
            "\
##fileformat=VCFv4.2
##contig=<ID=chr19,length=58617616>
##contig=<ID=chr2,length=242193529>
##ALT=<ID=DEL,Description=\"Deletion\">
##ALT=<ID=NON_REF,Description=\"Any non-ref allele\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SV len\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"MIN_DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}
{body}"
        )
    };
    // 256 * 65_536 = 16_777_216; deletion [16_750_000, 16_850_000] crosses window 255 -> 257.
    let f1 = lex(
        "LEX_S1",
        "chr19\t100\t.\tA\tG,<NON_REF>\t99\tPASS\t.\tGT:DP:GQ\t0/1:30:99
chr19\t16750000\t.\tA\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=16850000;SVLEN=-100000\tGT:DP:GQ\t0/1:30:99
chr19\t16800000\t.\tC\tT\t99\tPASS\t.\tGT:DP:GQ\t./.:30:99
chr19\t16860000\t.\tG\tA,<NON_REF>\t99\tPASS\t.\tGT:DP:GQ\t0/1:30:99
chr2\t1\t.\tA\t<NON_REF>\t.\t.\tEND=499\tGT:DP:GQ:MIN_DP\t0/0:30:40:28
chr2\t500\t.\tG\tT,<NON_REF>\t95\tPASS\t.\tGT:DP:GQ\t0/1:30:95
chr2\t70000\t.\tC\tA,<NON_REF>\t92\tPASS\t.\tGT:DP:GQ\t1/1:32:92\n",
    );
    let f2 = lex(
        "LEX_S2",
        "chr19\t100\t.\tA\t<NON_REF>\t.\t.\tEND=200\tGT:DP:GQ:MIN_DP\t0/0:30:40:28
chr19\t16740000\t.\tA\t<NON_REF>\t.\t.\tEND=16799999\tGT:DP:GQ:MIN_DP\t0/0:30:40:28
chr19\t16800000\t.\tC\tT,<NON_REF>\t99\tPASS\t.\tGT:DP:GQ\t0/1:30:99
chr19\t16800001\t.\tG\t<NON_REF>\t.\t.\tEND=16865000\tGT:DP:GQ:MIN_DP\t0/0:30:40:28
chr2\t1\t.\tA\t<NON_REF>\t.\t.\tEND=75000\tGT:DP:GQ:MIN_DP\t0/0:28:38:24\n",
    );
    let files = [("lex_s1.g.vcf", f1), ("lex_s2.g.vcf", f2)];
    let (seq_store, list_store, _, _) = ingest_seq_and_list(&files, &[]);
    let loci = [
        ("chr19", 99),
        ("chr19", 16_749_999),
        ("chr19", 16_789_999),
        ("chr19", 16_799_999),
        ("chr19", 16_859_999),
        ("chr2", 499),
        ("chr2", 69_999),
    ];
    assert_an_and_cohort_vcf_parity(&seq_store, &list_store, &loci, "lex_spanning_del");

    let inside_del = list_store.run(
        "an",
        &["--contig", "chr19", "--pos", "16789999", "--min-gq", "0"],
    );
    assert_eq!(inside_del["star_ac"], 1, "{inside_del}");
}

fn build_standard_clinical_vcfs() -> Vec<(&'static str, String)> {
    let mk = |sample: &str, body: &str| {
        format!(
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=40>
##FILTER=<ID=LowQual,Description=\"Low quality\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##INFO=<ID=MQ,Number=1,Type=Float,Description=\"MQ\">
##INFO=<ID=CALLER,Number=1,Type=String,Description=\"Caller\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}
{body}"
        )
    };
    vec![
        (
            "c1.vcf",
            mk(
                "C1",
                "chr1\t2\t.\tGCA\tG\t90\tPASS\tDP=35;MQ=60.0;CALLER=dv\tGT:DP:GQ\t0/1:35:90
chr1\t16\t.\tG\tT\t42\tLowQual\tDP=14;MQ=41.5;CALLER=dv\tGT:DP:GQ\t0/1:14:42
chr1\t38\t.\tG\tC\t80\tPASS\tDP=30;MQ=59.0;CALLER=dv\tGT:DP:GQ\t0/0:30:80\n",
            ),
        ),
        (
            "c2.vcf",
            mk(
                "C2",
                "chr1\t6\t.\tACA\tA\t95\tPASS\tDP=40;MQ=60.0;CALLER=gatk\tGT:DP:GQ\t1/1:40:95
chr1\t16\t.\tG\tT\t88\tPASS\tDP=33;MQ=58.5;CALLER=gatk\tGT:DP:GQ\t0/0:33:88
chr1\t34\t.\tA\tAA\t75\tLowQual\tDP=18;MQ=45.0;CALLER=gatk\tGT:DP:GQ\t0/1:18:75\n",
            ),
        ),
        (
            "c3.vcf",
            mk(
                "C3",
                "chr1\t16\t.\tG\tT\t99\tPASS\tDP=42;MQ=60.0;CALLER=strelka\tGT:DP:GQ\t1/1:42:99
chr1\t25\t.\tT\tTA\t85\tPASS\tDP=31;MQ=59.5;CALLER=strelka\tGT:DP:GQ\t0/1:31:85
chr1\t38\t.\tG\tC\t35\tLowQual\tDP=12;MQ=38.0;CALLER=strelka\tGT:DP:GQ\t0/1:12:35\n",
            ),
        ),
        (
            "c4.vcf",
            mk(
                "C4",
                "chr1\t2\t.\tGCA\tG\t70\tPASS\tDP=28;MQ=57.0;CALLER=dv\tGT:DP:GQ\t0/0:28:70
chr1\t16\t.\tG\tT\t91\tPASS\tDP=36;MQ=60.0;CALLER=dv\tGT:DP:GQ\t0/1:36:91
chr1\t34\t.\tA\tAA\t82\tPASS\tDP=29;MQ=58.0;CALLER=dv\tGT:DP:GQ\t0/0:29:82
chr1\t38\t.\tG\tC\t92\tPASS\tDP=37;MQ=60.0;CALLER=dv\tGT:DP:GQ\t0/1:37:92\n",
            ),
        ),
    ]
}

/// Issue #59: Standard (non-gVCF) single-sample VCFs with per-sample `FILTER` (`PASS` vs
/// `LowQual`), custom `INFO` tags, explicit `0/0` calls, and unnormalized indels ingested via
/// `--input-list` (without `--bulk-load`) + `--reference` match 1-by-1 `clinical-dual` ingest
/// identically on `an`, cohort VCF, single-callset VCF (preserving `FILTER`/`INFO`/`0/0`), and
/// `callsets --json`.
#[test]
fn input_list_standard_vcf_lossless_clinical_parity() {
    let ref_dir = tempfile::tempdir().unwrap();
    let ref_fa = ref_dir.path().join("ref.fa");
    fs::write(&ref_fa, ">chr1\nGGCACACATTTTTTTGCACGTACGTAAAAAAAAAACCGTT\n").unwrap();
    fs::write(ref_dir.path().join("ref.fa.fai"), "chr1\t40\t6\t40\t41\n").unwrap();
    let ref_path = ref_fa.to_str().unwrap();

    let files = build_standard_clinical_vcfs();
    let extra = ["--profile", "clinical-dual", "--reference", ref_path];
    let (seq_store, list_store, seq_reports, list_report) = ingest_seq_and_list(&files, &extra);
    assert_eq!(list_report["bulk_load"], Value::Bool(false));
    let seq_aligned: u64 = seq_reports
        .iter()
        .map(|r| r["left_aligned_records"].as_u64().unwrap())
        .sum();
    assert!(seq_aligned >= 3, "expected >=3 aligned indels");
    assert_eq!(list_report["left_aligned_records"], seq_aligned);

    let loci = [("chr1", 1), ("chr1", 15), ("chr1", 24), ("chr1", 37)];
    assert_an_and_cohort_vcf_parity(&seq_store, &list_store, &loci, "std_vcf_clinical");
    assert_eq!(
        normalized_callsets(&list_store),
        normalized_callsets(&seq_store),
        "std_vcf_clinical: callsets catalog mismatch"
    );

    let checks = [
        ("1", "LowQual", "CALLER=dv", "0/0:80:30"),
        ("2", "LowQual", "CALLER=gatk", "0/0:88:33"),
        ("3", "LowQual", "CALLER=strelka", "PASS"),
        ("4", "PASS", "CALLER=dv", "0/0:70:28"),
    ];
    for (cid, flt, info, gt) in checks {
        let seq_out = seq_store.path(&format!("cs_{cid}_seq.vcf"));
        let list_out = list_store.path(&format!("cs_{cid}_list.vcf"));
        seq_store.run(
            "export",
            &["--format", "vcf", "--callset-id", cid, "--output", &seq_out],
        );
        list_store.run(
            "export",
            &[
                "--format",
                "vcf",
                "--callset-id",
                cid,
                "--output",
                &list_out,
            ],
        );
        let list_text = fs::read_to_string(&list_out).unwrap();
        assert_eq!(
            list_text,
            fs::read_to_string(&seq_out).unwrap(),
            "callset {cid}"
        );
        assert!(
            list_text.contains(flt) && list_text.contains(info) && list_text.contains(gt),
            "{list_text}"
        );
    }
}

/// Issue #58: All-`./.` Strelka2-style VCF carrying `INFO/SOMATIC` must succeed under the default
/// `--partition germline` WITHOUT `--partition somatic` and WITHOUT `--allow-empty-genotypes`.
#[test]
fn info_somatic_uncalled_vcf_succeeds_under_default_germline_partition() {
    for extra in [&[][..], &["--bulk-load"][..]] {
        let store = Store::init(&["--plaintext"]);
        let path = store.write("strelka_info_somatic.vcf", SOMATIC_VCF);
        let mut args = vec!["--input", path.as_str()];
        args.extend_from_slice(extra);
        let report = store.run("ingest", &args);
        assert_eq!(report["status"], "ingested", "{extra:?}: {report}");
        assert_ne!(
            report.get("all_genotypes_missing"),
            Some(&Value::Bool(true))
        );
    }

    let list_store = Store::init(&["--plaintext"]);
    let path = list_store.write("strelka_info_somatic.vcf", SOMATIC_VCF);
    let list_file = list_store.write("somatic.list", &format!("{path}\n"));
    let report = list_store.run("ingest", &["--input-list", &list_file]);
    assert_eq!(report["status"], "ingested", "{report}");
    assert_ne!(
        report.get("all_genotypes_missing"),
        Some(&Value::Bool(true))
    );
}
