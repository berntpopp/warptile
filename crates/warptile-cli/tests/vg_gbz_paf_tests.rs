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

use std::fs;
use std::io::Write as _;
use std::process::Command;

use flate2::Compression;
use flate2::write::GzEncoder;
use serde_json::Value;
use warptile_io::{GbzGraph, RgfaGraph, VG_GBZ_MAGIC_U32, decode_vg_gbz, encode_vg_gbz};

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

    // Ingest native VG `.gbz` directly into a Warptile store.
    let store = dir.path().join("vg_store");
    run_ok(&[
        "init",
        "--store",
        store.to_str().unwrap(),
        "--coord-system",
        "HPRC-v1.1",
        "--plaintext",
    ]);
    let ing = run_json(&[
        "ingest",
        "--store",
        store.to_str().unwrap(),
        "--input",
        gbz_path.to_str().unwrap(),
        "--plaintext",
    ]);
    assert_eq!(ing["status"], "ingested");
    assert_eq!(ing["format"], "gbz");
    assert_eq!(ing["snarls"], 2);
    assert_eq!(ing["records"], 3);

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

    // Query AN at position 10 (the SNV A->G): AC == 1!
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

    // Query `warptile stats` over the ingested PAF assembly store!
    let st = run_json(&["stats", "--store", s_str, "--format", "json", "--plaintext"]);
    assert_eq!(st["cohort"]["records"], 4);
    assert_eq!(st["cohort"]["snvs"], 1);
    assert_eq!(st["cohort"]["indels"], 1);
    assert_eq!(st["cohort"]["svs"], 2);
}
