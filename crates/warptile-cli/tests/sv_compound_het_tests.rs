//! Regression tests for structural-variant compound-het analysis (`v0.6.0`):
//! - All 5 `SV × SNV` `compound-het` / `in_bed` / `transcript_amplification` fixes
//! - Multi-sample `.gbz` fail-loud on `warptile ingest`
//! - VRS 2.0 SV export (`--precise-symbolic` `<DEL>` and `--format vrs-jsonl` paired `BND` `Adjacency`)
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::fs;
use std::path::Path;
use std::process::{Command, Output};

use serde_json::Value;
use warptile_core::vrs::{VrsAdjacency, VrsAllele, refget_accession};

fn warptile(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args(args)
        .output()
        .unwrap()
}

fn run_json(args: &[&str]) -> Value {
    let out = warptile(args);
    assert!(
        out.status.success(),
        "warptile {:?} failed:\nstdout: {}\nstderr: {}",
        args,
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

fn init_store(store: &Path) {
    let out = warptile(&["init", "--store", store.to_str().unwrap(), "--plaintext"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn sv_snv_compound_het_five_rules_and_in_bed_symbolic_span() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("store");
    init_store(&store);
    let store_s = store.to_str().unwrap();

    // 6 samples testing all SV x SNV cases in gene G1 (chr1:1000-5000):
    // - S_STAR:  het <DEL> 1000-5000 + 1/* SNV at 2000 -> trans (genotype), 0 contradictions
    // - S_HOM:   het <DEL> 1000-5000 + 1/1 SNV at 2000 -> trans (genotype), SNV+DEL pair cleanly
    // - S_CONTR: het <DEL> 1000-5000 + 0/1 SNV at 2000 -> contradiction flagged (not trans)
    // - S_DUP:   two unphased overlapping het <DEL>s (>=80% reciprocal overlap) -> deduplicated to 1 hit
    // - S_DIFF:  het <DEL> 1000-5000 + het <DUP> 1000-5000 (different types) -> NOT deduplicated
    // - S_TRANS: two overlapping het <DEL>s proven in trans by phase (1|0 + 0|1) -> NOT deduplicated!
    let vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SV length\">
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_STAR\tS_HOM\tS_CONTR\tS_DUP\tS_DIFF\tS_TRANS
chr1\t1000\t.\tA\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=5000;SVLEN=-4000;CSQ=deletion|transcript_ablation|HIGH|G1|ENSG1\tGT:GQ\t0/1:90\t0/1:90\t0/1:90\t0/1:90\t0/1:90\t1|0:90
chr1\t1000\t.\tA\t<DUP>\t99\tPASS\tSVTYPE=DUP;END=5000;SVLEN=4000;CSQ=duplication|transcript_amplification|HIGH|G1|ENSG1\tGT:GQ\t0/0:90\t0/0:90\t0/0:90\t0/0:90\t0/1:90\t0/0:90
chr1\t1050\t.\tC\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=4950;SVLEN=-3900;CSQ=deletion|transcript_ablation|HIGH|G1|ENSG1\tGT:GQ\t0/0:90\t0/0:90\t0/0:90\t0/1:90\t0/0:90\t0|1:90
chr1\t2000\t.\tG\tT,*\t99\tPASS\tCSQ=T|stop_gained|HIGH|G1|ENSG1\tGT:GQ\t1/2:90\t1/1:90\t0/1:90\t0/0:90\t0/0:90\t0/0:90
";
    let vcf_path = dir.path().join("sv_snv.vcf");
    fs::write(&vcf_path, vcf).unwrap();
    let vcf_s = vcf_path.to_str().unwrap();

    run_json(&[
        "ingest",
        "--store",
        store_s,
        "--input",
        vcf_s,
        "--bulk-load",
        "--plaintext",
    ]);
    run_json(&[
        "annotate",
        "--store",
        store_s,
        "--input",
        vcf_s,
        "--plaintext",
    ]);

    // 1. `compound-het` verifies 1/*, 1/1 under <DEL>, 0/1 inside <DEL> contradiction, and SV dedup.
    let out_tsv = dir.path().join("comp_het.tsv");
    let pairs_tsv = dir.path().join("comp_het_pairs.tsv");
    let status = run_json(&[
        "compound-het",
        "--store",
        store_s,
        "--where",
        "impact >= HIGH",
        "--out",
        out_tsv.to_str().unwrap(),
        "--pairs",
        pairs_tsv.to_str().unwrap(),
        "--plaintext",
    ]);
    assert_eq!(status["pairs_where_parents_and_phase_disagree"], 1);

    let persons_text = fs::read_to_string(&out_tsv).unwrap();
    let mut by_sample = std::collections::BTreeMap::new();
    for line in persons_text.lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        by_sample.insert(cols[0].to_owned(), cols);
    }
    // S_STAR: 1/* under het <DEL> -> trans by genotype.
    assert_eq!(by_sample["S_STAR"][6], "trans");
    assert_eq!(by_sample["S_STAR"][7], "genotype");
    // S_HOM: 1/1 under het <DEL> -> trans by genotype (not hidden as hom).
    assert_eq!(by_sample["S_HOM"][6], "trans");
    assert_eq!(by_sample["S_HOM"][7], "genotype");
    assert_eq!(by_sample["S_HOM"][8], "0"); // HOM=0
    assert_eq!(by_sample["S_HOM"][11], "1"); // TRANS=1
    // S_CONTR: 0/1 inside het <DEL> -> NOT trans (stays possible, contradiction counted above).
    assert_eq!(by_sample["S_CONTR"][6], "possible");
    // S_DUP: two duplicate <DEL>s with >=80% reciprocal overlap -> deduplicated to 1 hit (absent!).
    assert!(
        !by_sample.contains_key("S_DUP"),
        "duplicate >=80% overlapping <DEL>s must not produce a compound-het hit: {persons_text}"
    );
    // S_DIFF: <DEL> + <DUP> (different SV types) -> NOT deduplicated.
    assert_eq!(by_sample["S_DIFF"][6], "possible");
    // S_TRANS: two overlapping <DEL>s proven in trans by phase (1|0 + 0|1) -> NOT deduplicated!
    assert_eq!(by_sample["S_TRANS"][6], "trans");
    assert_eq!(by_sample["S_TRANS"][7], "phase");

    let pairs_text = fs::read_to_string(&pairs_tsv).unwrap();
    assert!(
        pairs_text.lines().any(|l| l.starts_with("S_HOM\t")
            && l.contains("<DEL>")
            && l.contains("\t2000\tG\tT\t")
            && l.ends_with("\ttrans\tgenotype")),
        "expected clean S_HOM SNV+DEL trans pair in:\n{pairs_text}"
    );
    assert!(
        pairs_text.lines().any(|l| l.starts_with("S_STAR\t")
            && l.contains("<DEL>")
            && l.contains("\t2000\tG\tT\t")
            && l.ends_with("\ttrans\tgenotype")),
        "expected clean S_STAR 1/* SNV+DEL trans pair in:\n{pairs_text}"
    );

    // 2. `in_bed` uses `symbolic_span()` rather than 1-bp REF for `<DEL>` / `<DUP>`.
    let inside_bed = dir.path().join("inside.bed");
    fs::write(&inside_bed, "chr1\t2500\t3000\n").unwrap();
    let q_in = dir.path().join("q_in.tsv");
    let q_in_expr = format!("in_bed(@{}) and type == symbolic", inside_bed.display());
    run_json(&[
        "query",
        "--store",
        store_s,
        "--where",
        &q_in_expr,
        "--out",
        q_in.to_str().unwrap(),
        "--plaintext",
    ]);
    let q_in_text = fs::read_to_string(&q_in).unwrap();
    assert!(
        q_in_text.contains("<DEL>") && q_in_text.contains("<DUP>"),
        "expected in_bed to match spanning symbolic SVs via symbolic_span:\n{q_in_text}"
    );

    let outside_bed = dir.path().join("outside.bed");
    fs::write(&outside_bed, "chr1\t6000\t7000\n").unwrap();
    let q_out = dir.path().join("q_out.tsv");
    let q_out_expr = format!("in_bed(@{}) and type == symbolic", outside_bed.display());
    run_json(&[
        "query",
        "--store",
        store_s,
        "--where",
        &q_out_expr,
        "--out",
        q_out.to_str().unwrap(),
        "--plaintext",
    ]);
    let q_out_text = fs::read_to_string(&q_out).unwrap();
    assert_eq!(
        q_out_text.lines().count(),
        1,
        "outside BED must match 0 symbolic SVs:\n{q_out_text}"
    );

    // 3. `transcript_amplification` (whole-gene `<DUP>`) MUST NOT be mapped to LoF in `diagnose`.
    let diag_out = dir.path().join("diag.tsv");
    run_json(&[
        "diagnose",
        "--store",
        store_s,
        "--proband",
        "S_DIFF",
        "--annotation",
        "default",
        "--out",
        diag_out.to_str().unwrap(),
        "--plaintext",
    ]);
    let diag_tsv = fs::read_to_string(&diag_out).unwrap();
    for line in diag_tsv.lines().skip(1) {
        if line.contains("<DUP>") {
            assert!(
                !line.contains("loss_of_function") && !line.contains("LossOfFunction"),
                "whole-gene <DUP> transcript_amplification must not be LoF:\n{diag_tsv}"
            );
        }
    }
}

#[test]
fn multi_sample_gbz_ingest_fails_loudly() {
    let dir = tempfile::tempdir().unwrap();
    let gfa = "\
H\tVN:Z:1.1\tRS:Z:GRCh38
S\t1\tACGTACGT
S\t2\tTTTTTTTT
S\t3\tCCCCCCCC
S\t4\tGGGGGGGG
L\t1\t+\t2\t+\t0M
L\t1\t+\t3\t+\t0M
L\t2\t+\t4\t+\t0M
L\t3\t+\t4\t+\t0M
W\tGRCh38\t0\tchr1\t0\t24\t>1>2>4
W\tHG002\t1\tchr1\t0\t24\t>1>3>4
W\tHG003\t1\tchr1\t0\t24\t>1>3>4
";
    let gfa_path = dir.path().join("multi.gfa");
    let gbz_path = dir.path().join("multi.gbz");
    fs::write(&gfa_path, gfa).unwrap();
    run_json(&[
        "gbz",
        "encode",
        "--input",
        gfa_path.to_str().unwrap(),
        "--output",
        gbz_path.to_str().unwrap(),
    ]);

    let store = dir.path().join("store");
    init_store(&store);
    let out = warptile(&[
        "ingest",
        "--store",
        store.to_str().unwrap(),
        "--input",
        gbz_path.to_str().unwrap(),
        "--plaintext",
    ]);
    assert!(!out.status.success(), "multi-sample GBZ ingest must fail");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("multi-sample GBZ ingest is not supported")
            && stderr.contains("HG002")
            && stderr.contains("HG003"),
        "expected clear multi-sample GBZ error, got: {stderr}"
    );
}

#[test]
fn vrs2_export_precise_symbolic_del_and_bnd_adjacency_jsonl() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("store");
    init_store(&store);
    let store_s = store.to_str().unwrap();

    let chr1_seq = b"GGACGTACGTACGTACGTACGTACGTACGT";
    let chr2_seq = b"TTGCATGCATGCATGCATGCATGCATGCAT";
    let fasta_path = dir.path().join("ref.fa");
    fs::write(
        &fasta_path,
        format!(
            ">chr1\n{}\n>chr2\n{}\n",
            String::from_utf8_lossy(chr1_seq),
            String::from_utf8_lossy(chr2_seq)
        ),
    )
    .unwrap();

    // Sites:
    // 1. chr1:2 G>A (SNV)
    // 2. chr1:3 A -> <DEL> END=7 (deletes bases 4..=7, i.e. 0-based [3, 7) = "CGTA")
    // 3. Paired cross-contig BND: chr1:10 T[chr2:15[ and reciprocal chr2:15 ]chr1:10]G
    let vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=30>
##contig=<ID=chr2,length=30>
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SV length\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t2\t.\tG\tA\t99\tPASS\t.\tGT\t0/1
chr1\t3\t.\tA\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=7;SVLEN=-4\tGT\t0/1
chr1\t10\t.\tT\tT[chr2:15[\t99\tPASS\tSVTYPE=BND\tGT\t0/1
chr1\t12\t.\tA\tAACT]chr1:20]\t99\tPASS\tSVTYPE=BND\tGT\t0/1
chr1\t20\t.\tA\tAAGT]chr1:12]\t99\tPASS\tSVTYPE=BND\tGT\t0/1
chr2\t15\t.\tG\t]chr1:10]G\t99\tPASS\tSVTYPE=BND\tGT\t0/1
";
    let vcf_path = dir.path().join("vrs_sv.vcf");
    fs::write(&vcf_path, vcf).unwrap();
    run_json(&[
        "ingest",
        "--store",
        store_s,
        "--input",
        vcf_path.to_str().unwrap(),
        "--bulk-load",
        "--plaintext",
    ]);

    let acc1 = refget_accession(chr1_seq);
    let acc2 = refget_accession(chr2_seq);
    let expected_del_id = VrsAllele::new(chr1_seq, 2, &chr1_seq[2..7], b"A")
        .unwrap()
        .identifier(&acc1);
    let expected_aj_id = VrsAdjacency::from_vcf_bnd(&acc1, 9, b"T", b"T[chr2:15[", |c| {
        (c == "chr2").then(|| acc2.clone())
    })
    .unwrap()
    .identifier();

    // 1. Default `--format vrs` (without `--precise-symbolic`): `<DEL>` stays NA.
    let tsv_default = dir.path().join("default.vrs.tsv");
    run_json(&[
        "export",
        "--store",
        store_s,
        "--format",
        "vrs",
        "--reference",
        fasta_path.to_str().unwrap(),
        "--output",
        tsv_default.to_str().unwrap(),
        "--plaintext",
    ]);
    let default_text = fs::read_to_string(&tsv_default).unwrap();
    let del_row_default = default_text.lines().find(|l| l.contains("<DEL>")).unwrap();
    assert_eq!(del_row_default.split('\t').nth(5), Some("NA"));

    // 2. `--format vrs --precise-symbolic`: `<DEL>` resolves to exact `ga4gh:VA.*`.
    let tsv_precise = dir.path().join("precise.vrs.tsv");
    run_json(&[
        "export",
        "--store",
        store_s,
        "--format",
        "vrs",
        "--precise-symbolic",
        "--reference",
        fasta_path.to_str().unwrap(),
        "--output",
        tsv_precise.to_str().unwrap(),
        "--plaintext",
    ]);
    let precise_text = fs::read_to_string(&tsv_precise).unwrap();
    let del_row_precise = precise_text.lines().find(|l| l.contains("<DEL>")).unwrap();
    assert_eq!(
        del_row_precise.split('\t').nth(5),
        Some(expected_del_id.as_str())
    );

    // 3. `--format vrs-jsonl --precise-symbolic`: emits SNV + <DEL> Alleles + 1 deduplicated BND Adjacency.
    let jsonl_path = dir.path().join("sv.vrs.jsonl");
    let jsonl_status = run_json(&[
        "export",
        "--store",
        store_s,
        "--format",
        "vrs-jsonl",
        "--precise-symbolic",
        "--reference",
        fasta_path.to_str().unwrap(),
        "--output",
        jsonl_path.to_str().unwrap(),
        "--plaintext",
    ]);
    assert_eq!(jsonl_status["format"], "vrs-jsonl");
    assert_eq!(jsonl_status["adjacencies"], 2);
    assert_eq!(jsonl_status["precise_symbolic_del"], 1);

    let objs: Vec<Value> = fs::read_to_string(&jsonl_path)
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(
        objs.len(),
        4,
        "expected SNV + <DEL> + 1 translocation BND + 1 deduplicated inversion BND: {objs:?}"
    );
    assert!(
        objs.iter()
            .any(|v| v["type"] == "Allele" && v["id"] == expected_del_id)
    );
    let adjacencies: Vec<&Value> = objs.iter().filter(|v| v["type"] == "Adjacency").collect();
    assert_eq!(adjacencies.len(), 2);
    let trans_adj = adjacencies
        .iter()
        .find(|a| a["id"] == expected_aj_id)
        .unwrap();
    assert_eq!(
        trans_adj["adjoinedSequences"][0]["sequenceReference"]["refgetAccession"],
        acc1
    );
    assert_eq!(
        trans_adj["adjoinedSequences"][1]["sequenceReference"]["refgetAccession"],
        acc2
    );
    // Explicitly verify NO CopyNumberCount is ever emitted.
    assert!(
        !objs.iter().any(|v| v["type"] == "CopyNumberCount"),
        "CopyNumberCount must never be emitted"
    );
}
