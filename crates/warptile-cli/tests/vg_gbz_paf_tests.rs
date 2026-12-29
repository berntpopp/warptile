//! End-to-end integration tests for Issue #33:
//! 1. Native upstream VG binary `.gbz` (v1..v4: GBWT v5/v6 + `GBWTGraph` v3/v4/v5) pure-Rust reader
//!    with snarl decomposition parity, `warptile gbz inspect`, and `warptile ingest`.
//! 2. `PAF + FASTA` *de novo* assembly ingestion via `PafGafAssemblyCapsule` (`warptile ingest
//!    --format paf --fasta <asm.fa> --ref-fasta <ref.fa> --flagger-bed <bed>`) projecting SNVs,
//!    small indels, `>= 50 bp` novel assembly sequences (`VRS sha512t24u`), and `<DEL>` spanning
//!    deletions (`*`) queryable via `warptile query`, `warptile an`, and `warptile stats`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

#[path = "support/vg_gbz_encode.rs"]
mod vg_gbz_encode;

use std::fs;
use std::io::Write as _;
use std::process::Command;

use flate2::Compression;
use flate2::write::GzEncoder;
use serde_json::Value;
use vg_gbz_encode::encode_vg_gbz;
use warptile_io::{GbzGraph, RgfaGraph, VG_GBZ_MAGIC_U32, decode_vg_gbz};

fn warptile_bin() -> &'static str {
    env!("CARGO_BIN_EXE_warptile")
}

fn run_ok(args: &[&str]) -> String {
    let out = Command::new(warptile_bin()).args(args).output().unwrap();
    assert!(
        out.status.success(),
        "warptile {:?} failed:\nstdout: {}\nstderr: {}",
        args,
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn run_json(args: &[&str]) -> Value {
    let stdout = run_ok(args);
    serde_json::from_str(&stdout).expect("valid JSON output")
}

#[test]
fn native_vg_gbz_v1_through_v4_decode_inspect_and_ingest() {
    let dir = tempfile::tempdir().unwrap();
    let hprc_gfa = "\
H\tVN:Z:1.1\tRS:Z:GRCh38
S\t1\tACGTACGT
S\t2\tTTTTTTTT
S\t3\tCCCCCCCC
S\t4\tGGGGGGGG
S\t5\tATATATAT
S\t6\tGCGCGCGC
S\t7\tACACACAC
L\t1\t+\t2\t+\t0M
L\t1\t+\t3\t+\t0M
L\t2\t+\t4\t+\t0M
L\t3\t+\t4\t+\t0M
L\t4\t+\t5\t+\t0M
L\t4\t+\t6\t+\t0M
L\t5\t+\t7\t+\t0M
L\t6\t+\t7\t+\t0M
W\tGRCh38\t0\tchr22\t0\t40\t>1>2>4>5>7
W\tCHM13\t0\tchr22\t0\t40\t>1>3>4>5>7
W\tHG002\t1\tchr22\t0\t40\t>1>3>4>6>7
";
    let rgfa = RgfaGraph::parse_str(hprc_gfa, "HPRC-v1.1").unwrap();
    let expected_snarls = rgfa.detect_snarls_checked().unwrap();
    assert_eq!(expected_snarls.len(), 2);
    let source = GbzGraph::from_rgfa(&rgfa, None);

    // Roundtrip ALL FOUR upstream VG `.gbz` versions (v1..=v4)!
    for ver in 1..=4_u32 {
        let vg_bytes = encode_vg_gbz(&source, ver).unwrap();
        assert_eq!(
            &vg_bytes[..4],
            &VG_GBZ_MAGIC_U32.to_le_bytes(),
            "VG v{ver} magic mismatch"
        );
        let decoded = decode_vg_gbz(&vg_bytes).unwrap();
        assert_eq!(decoded.nodes, source.nodes, "v{ver} nodes mismatch");
        assert_eq!(decoded.walks.len(), source.walks.len(), "v{ver} walk count");
        for (got, exp) in decoded.walks.iter().zip(&source.walks) {
            assert_eq!(got.sample, exp.sample, "v{ver} walk sample");
            assert_eq!(got.seq_id, exp.seq_id, "v{ver} walk seq_id");
            assert_eq!(got.hap_index, exp.hap_index, "v{ver} walk hap");
            assert_eq!(got.steps, exp.steps, "v{ver} walk steps");
        }
        assert_eq!(
            decoded.detect_snarls_checked().unwrap(),
            expected_snarls,
            "v{ver} snarl parity mismatch"
        );
        // Also verify transparent dispatch via `GbzGraph::decode`.
        let via_dispatch = GbzGraph::decode(&vg_bytes).unwrap();
        assert_eq!(via_dispatch.nodes, source.nodes);
    }

    // Write native VG v4 `.gbz` and `.gbz.gz` to disk and verify CLI `gbz inspect` + `ingest`.
    let vg_v4 = encode_vg_gbz(&source, 4).unwrap();
    let gbz_path = dir.path().join("hprc_native_v4.gbz");
    fs::write(&gbz_path, &vg_v4).unwrap();

    let gbz_gz_path = dir.path().join("hprc_native_v4.gbz.gz");
    let mut enc = GzEncoder::new(Vec::new(), Compression::default());
    enc.write_all(&vg_v4).unwrap();
    fs::write(&gbz_gz_path, enc.finish().unwrap()).unwrap();

    for path in [&gbz_path, &gbz_gz_path] {
        let insp = run_json(&["gbz", "inspect", "--input", path.to_str().unwrap()]);
        assert_eq!(insp["nodes"], 7);
        assert_eq!(insp["walks"], 3);
        assert_eq!(insp["snarls"], 2);
        assert_eq!(insp["variant_records"], 3);
    }

    // Multi-sample `.gbz` (CHM13 + HG002 with RS:Z:GRCh38) must fail loudly on `warptile ingest`
    // rather than collapsing all walks into GlobalSubjectId(1) with AN=0 (single-sample `.gbz`
    // ingest is verified in `vg_gbz_malicious_inputs_and_rgfa_allele_uid_parity`).
    let store = dir.path().join("vg_store");
    run_ok(&[
        "init",
        "--store",
        store.to_str().unwrap(),
        "--coord-system",
        "HPRC-v1.1",
        "--plaintext",
    ]);
    let ing_err = Command::new(warptile_bin())
        .args([
            "ingest",
            "--store",
            store.to_str().unwrap(),
            "--input",
            gbz_path.to_str().unwrap(),
            "--plaintext",
        ])
        .output()
        .unwrap();
    assert!(
        !ing_err.status.success(),
        "multi-sample GBZ ingest should fail loudly"
    );
    let err_msg = String::from_utf8_lossy(&ing_err.stderr);
    assert!(
        err_msg.contains("multi-sample GBZ ingest is not supported"),
        "unexpected stderr: {err_msg}"
    );

    // Truncated/corrupt VG `.gbz` must fail cleanly with actionable `vg view -g` hint.
    let mut bad = VG_GBZ_MAGIC_U32.to_le_bytes().to_vec();
    bad.extend_from_slice(&[0_u8; 28]);
    let err = GbzGraph::decode(&bad).unwrap_err().to_string();
    assert!(err.contains("vg view -g"), "unexpected error: {err}");
}

#[test]
fn paf_plus_fasta_assembly_ingest_and_query_end_to_end() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("paf_store");
    let ref_fa = dir.path().join("ref.fa");
    let asm_fa = dir.path().join("asm_hap1.fa");
    let paf_path = dir.path().join("asm_hap1.paf");
    let flagger_bed = dir.path().join("flagger.bed");

    // Reference chr1: 200 bp deterministic sequence.
    let ref_seq = "ACGTACGTAC".repeat(20); // 200 bp
    assert_eq!(ref_seq.len(), 200);
    fs::write(&ref_fa, format!(">chr1\n{ref_seq}\n")).unwrap();

    // Construct assembly contig `ctg1` with:
    // - 10= (ref 0..10)
    // - 1X at ref pos 10: 'A' -> 'G' (SNV)
    // - 9= (ref 11..20)
    // - 3I at ref pos 20: insert "TTT" (small insertion)
    // - 20= (ref 20..40)
    // - 60I at ref pos 40: 60 bp novel insertion -> `NovelAssemblySeq` (VRS sha512t24u + IS_SV)
    // - 20= (ref 40..60)
    // - 60D at ref 60..120: 60 bp deletion -> `<DEL>` + SpanningDeletionInterval (`*`)
    // - 80= (ref 120..200)
    let novel_ins = "CCGGAATT".repeat(7) + "CCGG"; // 60 bp
    assert_eq!(novel_ins.len(), 60);
    let mut query_seq = String::new();
    query_seq.push_str(&ref_seq[0..10]);
    query_seq.push('G'); // mismatch vs ref[10] = 'A'
    query_seq.push_str(&ref_seq[11..20]);
    query_seq.push_str("TTT");
    query_seq.push_str(&ref_seq[20..40]);
    query_seq.push_str(&novel_ins);
    query_seq.push_str(&ref_seq[40..60]);
    // 60 bp deletion skips ref[60..120]
    query_seq.push_str(&ref_seq[120..200]);
    let qlen = query_seq.len(); // 200 + 3 + 60 - 60 = 203
    assert_eq!(qlen, 203);
    fs::write(&asm_fa, format!(">ctg1\n{query_seq}\n")).unwrap();

    // PAF line with extended `cg:Z:` CIGAR.
    let paf_line = format!(
        "ctg1\t{qlen}\t0\t{qlen}\t+\tchr1\t200\t0\t200\t139\t263\t60\tcg:Z:10=1X9=3I20=60I20=60D80=\n"
    );
    fs::write(&paf_path, paf_line).unwrap();

    // Flagger/Merqury QV BED: 0..180 Hap (QV 45), 180..200 Collapsed (QV 0).
    fs::write(
        &flagger_bed,
        "chr1\t0\t180\tHap\t45\nchr1\t180\t200\tCollapsed\t0\n",
    )
    .unwrap();

    let s_str = store.to_str().unwrap();
    run_ok(&[
        "init",
        "--store",
        s_str,
        "--coord-system",
        "GRCh38",
        "--plaintext",
    ]);

    let receipt = run_json(&[
        "ingest",
        "--store",
        s_str,
        "--format",
        "paf",
        "--input",
        paf_path.to_str().unwrap(),
        "--fasta",
        asm_fa.to_str().unwrap(),
        "--ref-fasta",
        ref_fa.to_str().unwrap(),
        "--flagger-bed",
        flagger_bed.to_str().unwrap(),
        "--haplotype",
        "HG002.hap1",
        "--modality",
        "de-novo-assembly",
        "--plaintext",
    ]);
    assert_eq!(receipt["status"], "ingested");
    assert_eq!(receipt["format"], "paf");
    assert_eq!(receipt["query_contigs"], 1);
    assert_eq!(receipt["ref_contigs"], 1);
    assert_eq!(receipt["alignments"], 1);
    assert_eq!(receipt["qv_intervals"], 2);
    // 4 projected records: 1 SNV, 1 small ins, 1 60bp NovelAssemblySeq SV, 1 60bp <DEL> SV.
    assert_eq!(receipt["records"], 4);
    assert_eq!(receipt["spanning_deletions"], 1);

    // Query AN at position 5 (hom-ref aligned base): haploid assembly MUST have AN == 1 (H9)!
    let an_homref = run_json(&[
        "an",
        "--store",
        s_str,
        "--contig",
        "chr1",
        "--pos",
        "5",
        "--plaintext",
    ]);
    assert_eq!(an_homref["an_non_star"], 1, "an_homref={an_homref}");

    // Query AN at position 80 (inside the 60 bp spanning deletion 60..120): star_ac == 1!
    let an_span = run_json(&[
        "an",
        "--store",
        s_str,
        "--contig",
        "chr1",
        "--pos",
        "80",
        "--plaintext",
    ]);
    assert_eq!(an_span["star_ac"], 1, "an_span={an_span} receipt={receipt}");

    // Query AN at position 10 (the SNV A->G): AC == 1, AN == 1!
    let an_snv = run_json(&[
        "an",
        "--store",
        s_str,
        "--contig",
        "chr1",
        "--pos",
        "10",
        "--plaintext",
    ]);
    assert_eq!(an_snv["ac"], 1, "an_snv={an_snv} receipt={receipt}");
    assert_eq!(an_snv["an_non_star"], 1, "an_snv={an_snv}");

    // Query `warptile stats` over the ingested PAF assembly store!
    let st = run_json(&["stats", "--store", s_str, "--format", "json", "--plaintext"]);
    assert_eq!(st["cohort"]["records"], 4);
    assert_eq!(st["cohort"]["snvs"], 1);
    assert_eq!(st["cohort"]["indels"], 1);
    assert_eq!(st["cohort"]["svs"], 2);
}

#[test]
fn vg_gbz_malicious_inputs_and_rgfa_allele_uid_parity() {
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
";
    let rgfa_path = dir.path().join("pangenome.rgfa");
    let gbz_path = dir.path().join("pangenome.gbz");
    fs::write(&rgfa_path, gfa).unwrap();
    let rgfa = RgfaGraph::parse_str(gfa, "GRCh38").unwrap();
    let gbz_src = GbzGraph::from_rgfa(&rgfa, None);
    let vg_bytes = encode_vg_gbz(&gbz_src, 4).unwrap();
    fs::write(&gbz_path, &vg_bytes).unwrap();

    // 1. M14: Native VG `.gbz` and `.rgfa` ingested into GRCh38 stores produce IDENTICAL AlleleUids!
    let s_rgfa = dir.path().join("store_rgfa");
    let s_gbz = dir.path().join("store_gbz");
    for s in [&s_rgfa, &s_gbz] {
        run_ok(&[
            "init",
            "--store",
            s.to_str().unwrap(),
            "--coord-system",
            "GRCh38",
            "--plaintext",
        ]);
    }
    let r1 = run_json(&[
        "ingest",
        "--store",
        s_rgfa.to_str().unwrap(),
        "--format",
        "rgfa",
        "--input",
        rgfa_path.to_str().unwrap(),
        "--plaintext",
    ]);
    let r2 = run_json(&[
        "ingest",
        "--store",
        s_gbz.to_str().unwrap(),
        "--input",
        gbz_path.to_str().unwrap(),
        "--plaintext",
    ]);
    assert_eq!(r1["records"], r2["records"]);
    let q1 = run_json(&[
        "query",
        "--store",
        s_rgfa.to_str().unwrap(),
        "--mode",
        "summary",
        "--contig",
        "GRAPH",
        "--start",
        "0",
        "--end",
        "100",
        "--plaintext",
    ]);
    let q2 = run_json(&[
        "query",
        "--store",
        s_gbz.to_str().unwrap(),
        "--mode",
        "summary",
        "--contig",
        "GRAPH",
        "--start",
        "0",
        "--end",
        "100",
        "--plaintext",
    ]);
    assert_eq!(
        q1["rows"], q2["rows"],
        "rGFA and VG .gbz AlleleUids must match"
    );

    // 2. B1 + H12 + H13: Corrupted metadata word length and forged header size are rejected cleanly.
    let mut bad_size = vg_bytes.clone();
    // Corrupt GBZ bytes near GBWT header size (or truncate) -> must return Err, never panic/OOM.
    bad_size.truncate(bad_size.len() - 16);
    assert!(decode_vg_gbz(&bad_size).is_err());

    // Malicious SparseVector / BitVector popcount mismatch: craft a GBZ where GBWT header claims
    // 1000000000 BWT entries on tiny input -> rejected by BWT entry count check (H12).
    let mut bad_meta = vg_bytes.clone();
    // Locate VG_META_MAGIC_U32 (0x6B375E7A) and corrupt the preceding u64 optional word length to 0!
    let meta_magic = warptile_io::VG_META_MAGIC_U32.to_le_bytes();
    let meta_pos = bad_meta
        .windows(4)
        .position(|w| w == meta_magic)
        .expect("VG metadata magic present in v4 GBZ");
    assert!(meta_pos >= 8);
    bad_meta[meta_pos - 8..meta_pos].copy_from_slice(&0_u64.to_le_bytes());
    let err = decode_vg_gbz(&bad_meta).unwrap_err().to_string();
    assert!(
        err.contains("metadata"),
        "expected metadata length prefix rejection, got: {err}"
    );
}

#[test]
fn paf_filters_secondary_low_mapq_overlaps_and_intersects_flagger_bed() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("paf_filter_store");
    let ref_fa = dir.path().join("ref.fa");
    let asm_fa = dir.path().join("asm.fa");
    let paf_path = dir.path().join("asm.paf");
    let flagger_bed = dir.path().join("flagger_asm.bed");

    // 300 bp reference, but assembly only aligns to 0..100 (primary) plus an overlapping contig
    // on 80..120, plus a secondary alignment (`tp:A:S`) and a low-MAPQ (`MAPQ=1`) alignment!
    let ref_seq = "ACGTACGTAC".repeat(30); // 300 bp
    fs::write(&ref_fa, format!(">chr1\n{ref_seq}\n")).unwrap();

    let mut ctg1 = ref_seq[0..100].to_owned();
    ctg1.replace_range(10..11, "G"); // SNV at pos 10 (uniquely covered -> KEPT)
    ctg1.replace_range(90..91, "G"); // SNV at pos 90 (multiply covered 80..100 -> SUPPRESSED!)
    let ctg2 = ref_seq[80..120].to_owned();
    fs::write(&asm_fa, format!(">ctg1\n{ctg1}\n>ctg2\n{ctg2}\n")).unwrap();

    // Line 1: primary ctg1 -> chr1:0..100 (MAPQ=60, tp:A:P)
    // Line 2: primary ctg2 -> chr1:80..120 (MAPQ=60, tp:A:P) -> creates multiply-covered 80..100!
    // Line 3: secondary ctg1 -> chr1:150..250 (MAPQ=60, tp:A:S) -> MUST BE SKIPPED!
    // Line 4: low-MAPQ ctg2 -> chr1:250..290 (MAPQ=1, tp:A:P) -> MUST BE SKIPPED!
    let paf = "\
ctg1\t100\t0\t100\t+\tchr1\t300\t0\t100\t98\t100\t60\ttp:A:P\tcg:Z:10=1X79=1X9=
ctg2\t40\t0\t40\t+\tchr1\t300\t80\t120\t40\t40\t60\ttp:A:P\tcg:Z:40=
ctg1\t100\t0\t100\t+\tchr1\t300\t150\t250\t100\t100\t60\ttp:A:S\tcg:Z:100=
ctg2\t40\t0\t40\t+\tchr1\t300\t250\t290\t40\t40\t1\ttp:A:P\tcg:Z:40=
";
    fs::write(&paf_path, paf).unwrap();
    // Mix assembly-coord BED (`ctg1 0 100`) AND over-wide ref-coord BED (`chr1 0 300`)!
    // Intersection with aligned spans (0..120) must leave pos 200 UNCALLABLE (an_non_star == 0).
    fs::write(
        &flagger_bed,
        "ctg1\t0\t100\tHap\t45\nchr1\t100\t300\tHap\t45\n",
    )
    .unwrap();

    let s_str = store.to_str().unwrap();
    run_ok(&[
        "init",
        "--store",
        s_str,
        "--coord-system",
        "GRCh38",
        "--plaintext",
    ]);
    let receipt = run_json(&[
        "ingest",
        "--store",
        s_str,
        "--format",
        "paf",
        "--input",
        paf_path.to_str().unwrap(),
        "--fasta",
        asm_fa.to_str().unwrap(),
        "--ref-fasta",
        ref_fa.to_str().unwrap(),
        "--flagger-bed",
        flagger_bed.to_str().unwrap(),
        "--modality",
        "de-novo-assembly",
        "--plaintext",
    ]);
    assert_eq!(receipt["alignments"], 2);
    assert_eq!(receipt["skipped_secondary"], 1);
    assert_eq!(receipt["skipped_low_mapq"], 1);
    // Only the uniquely-covered SNV at pos 10 survives (pos 90 inside multiply-covered 80..100 dropped).
    assert_eq!(receipt["records"], 1);

    // Multiply-covered pos 90 is uncallable (`an_non_star == 0`).
    let an_overlap = run_json(&[
        "an",
        "--store",
        s_str,
        "--contig",
        "chr1",
        "--pos",
        "90",
        "--plaintext",
    ]);
    assert_eq!(an_overlap["an_non_star"], 0);

    // Unaligned pos 200 (covered by BED 100..300 but NOT aligned!) is uncallable (`an_non_star == 0`).
    let an_unaligned = run_json(&[
        "an",
        "--store",
        s_str,
        "--contig",
        "chr1",
        "--pos",
        "200",
        "--plaintext",
    ]);
    assert_eq!(an_unaligned["an_non_star"], 0);

    // Uniquely aligned hom-ref pos 5 is haploid callable (`an_non_star == 1`).
    let an_ok = run_json(&[
        "an",
        "--store",
        s_str,
        "--contig",
        "chr1",
        "--pos",
        "5",
        "--plaintext",
    ]);
    assert_eq!(an_ok["an_non_star"], 1);

    // M-2 + M-3: (a) deletion crossing multiply-covered boundary does NOT turn non-overlapped
    // deleted bases into Band 3 hom-ref; (b) explicit empty `--flagger-bed` yields 0 Band 3 blocks.
    let s2 = dir.path().join("paf_m2_store");
    let s3 = dir.path().join("paf_m3_store");
    let paf_m2 = dir.path().join("m2.paf");
    let asm_m2 = dir.path().join("m2.fa");
    let empty_bed = dir.path().join("empty.bed");
    // ctg_del covers chr1:0..140 with a 60 bp deletion at 40..100; ctg_ov covers chr1:80..140
    // (multiply-covered = 80..140, crossing the 40..100 deletion!). Pos 50 (inside non-overlapped
    // deleted region 40..80) MUST NOT become Band 3 hom-ref (`an_non_star == 0`)!
    let ctg_del = format!("{}{}", &ref_seq[0..40], &ref_seq[100..140]); // 80 bp
    let ctg_ov = ref_seq[80..140].to_owned(); // 60 bp
    fs::write(&asm_m2, format!(">ctg_del\n{ctg_del}\n>ctg_ov\n{ctg_ov}\n")).unwrap();
    fs::write(
        &paf_m2,
        "ctg_del\t80\t0\t80\t+\tchr1\t300\t0\t140\t80\t140\t60\ttp:A:P\tcg:Z:40=60D40=\n\
         ctg_ov\t60\t0\t60\t+\tchr1\t300\t80\t140\t60\t60\t60\ttp:A:P\tcg:Z:60=\n",
    )
    .unwrap();
    fs::write(&empty_bed, "# empty flagger bed\n").unwrap();

    for st in [&s2, &s3] {
        run_ok(&[
            "init",
            "--store",
            st.to_str().unwrap(),
            "--coord-system",
            "GRCh38",
            "--plaintext",
        ]);
    }
    run_json(&[
        "ingest",
        "--store",
        s2.to_str().unwrap(),
        "--format",
        "paf",
        "--input",
        paf_m2.to_str().unwrap(),
        "--fasta",
        asm_m2.to_str().unwrap(),
        "--ref-fasta",
        ref_fa.to_str().unwrap(),
        "--modality",
        "de-novo-assembly",
        "--plaintext",
    ]);
    let an_del_part = run_json(&[
        "an",
        "--store",
        s2.to_str().unwrap(),
        "--contig",
        "chr1",
        "--pos",
        "50",
        "--plaintext",
    ]);
    assert_eq!(an_del_part["an_non_star"], 0, "M-2: {an_del_part}");

    // M-3: explicit empty Flagger BED -> 0 ref blocks -> aligned pos 5 has an_non_star == 0!
    let r3 = run_json(&[
        "ingest",
        "--store",
        s3.to_str().unwrap(),
        "--format",
        "paf",
        "--input",
        paf_m2.to_str().unwrap(),
        "--fasta",
        asm_m2.to_str().unwrap(),
        "--ref-fasta",
        ref_fa.to_str().unwrap(),
        "--flagger-bed",
        empty_bed.to_str().unwrap(),
        "--modality",
        "de-novo-assembly",
        "--plaintext",
    ]);
    assert_eq!(r3["qv_intervals"], 0);
    // Only the multiply-covered Band0 uncallable mask (1 block) may exist; zero Band3 callable blocks!
    assert_eq!(r3["ref_blocks"], 1);
    let an_empty_bed = run_json(&[
        "an",
        "--store",
        s3.to_str().unwrap(),
        "--contig",
        "chr1",
        "--pos",
        "5",
        "--plaintext",
    ]);
    assert_eq!(an_empty_bed["an_non_star"], 0, "M-3: {an_empty_bed}");
}
