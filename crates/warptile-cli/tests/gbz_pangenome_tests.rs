//! End-to-end integration tests for #33 / #6:
//! - HPRC GFA v1.1 `W`-line snarl decomposition (parity with `SR:i:0`-tagged `rGFA`), global
//!   reference selection ignoring sample-private contigs (`JAHKSE...`), and `RS:Z:` header support
//! - Warptile `WGBZ\x01` encoding/decoding, explicit rejection of native VG `.gbz` (`0x205A4247`),
//!   full 64-bit hashed node ID preservation, and `warptile gbz encode|inspect|svqtl`
//! - Dark-gene SV-QTL exact Student's t p-value & `PhasedHaplotypeGraph` multi-trait parity

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::fs;
use std::process::Command;

use serde_json::{Value, json};
use warptile_analytics::PhasedHaplotypeGraph;
use warptile_core::{AllelePayload, AlleleUid, CoordSystemDigest, LocusAnchor, OrientedNodeStep};
use warptile_io::{GbzGraph, MAGIC_WARP_GBZ_V1, RgfaGraph, VG_GBZ_MAGIC_U32};

fn warptile_bin() -> &'static str {
    env!("CARGO_BIN_EXE_warptile")
}

#[test]
fn hprc_wline_snarls_match_sr0_rgfa_ignore_sample_contigs_and_roundtrip_via_wgbz() {
    let dir = tempfile::tempdir().unwrap();
    let wline_gfa_path = dir.path().join("hprc_wline.gfa");
    let gbz_path = dir.path().join("hprc.gbz");

    // 1. Standard HPRC Minigraph-Cactus GFA v1.1 with `H ... RS:Z:GRCh38` and a sample-private
    // contig `JAHKSE010000001.1` on HG002 that MUST NOT be promoted to a reference spine!
    let wline_gfa = "\
H\tVN:Z:1.1\tRS:Z:GRCh38
S\t1\tACGTACGT
S\t2\tTTTTTTTT
S\t3\tCCCCCCCC
S\t4\tGGGGGGGG
S\t5\tATATATAT
S\t6\tGCGCGCGC
S\t7\tACACACAC
S\t8\tAAAACCCC
L\t1\t+\t2\t+\t0M
L\t1\t+\t3\t+\t0M
L\t2\t+\t4\t+\t0M
L\t3\t+\t4\t+\t0M
L\t4\t+\t5\t+\t0M
L\t4\t+\t6\t+\t0M
L\t5\t+\t7\t+\t0M
L\t6\t+\t7\t+\t0M
L\t7\t+\t8\t+\t0M
W\tGRCh38\t0\tchr22\t0\t32\t>1>2>4>5>7
W\tCHM13\t0\tchr22\t0\t32\t>1>3>4>5>7
W\tHG002\t1\tJAHKSE010000001.1\t0\t32\t>1>3>4>6>7
";

    // 2. Equivalent SR:i:0-tagged rGFA graph.
    let sr0_rgfa = "\
H\tVN:Z:1.0
S\t1\tACGTACGT\tSN:Z:chr22\tSO:i:0\tSR:i:0
S\t2\tTTTTTTTT\tSN:Z:chr22\tSO:i:8\tSR:i:0
S\t3\tCCCCCCCC\tSN:Z:alt1\tSO:i:0\tSR:i:1
S\t4\tGGGGGGGG\tSN:Z:chr22\tSO:i:16\tSR:i:0
S\t5\tATATATAT\tSN:Z:chr22\tSO:i:24\tSR:i:0
S\t6\tGCGCGCGC\tSN:Z:alt2\tSO:i:0\tSR:i:1
S\t7\tACACACAC\tSN:Z:chr22\tSO:i:32\tSR:i:0
S\t8\tAAAACCCC\tSN:Z:alt3\tSO:i:0\tSR:i:1
L\t1\t+\t2\t+\t0M
L\t1\t+\t3\t+\t0M
L\t2\t+\t4\t+\t0M
L\t3\t+\t4\t+\t0M
L\t4\t+\t5\t+\t0M
L\t4\t+\t6\t+\t0M
L\t5\t+\t7\t+\t0M
L\t6\t+\t7\t+\t0M
L\t7\t+\t8\t+\t0M
W\tHG002\t1\tJAHKSE010000001.1\t0\t32\t>1>3>4>6>7
";

    let g_wline = RgfaGraph::parse_str(wline_gfa, "HPRC-v1.1").unwrap();
    let g_sr0 = RgfaGraph::parse_str(sr0_rgfa, "HPRC-v1.1").unwrap();
    let snarls_wline = g_wline.detect_snarls_checked().unwrap();
    let snarls_sr0 = g_sr0.detect_snarls_checked().unwrap();
    assert_eq!(snarls_wline.len(), 2);
    assert_eq!(snarls_wline, snarls_sr0);

    // Graph with ONLY non-reference sample walks must fail detect_snarls_checked AND CLI `gbz inspect`!
    let no_ref_gfa =
        "H\tVN:Z:1.1\nS\t1\tACGT\nS\t2\tGGGG\nL\t1\t+\t2\t+\t0M\nW\tHG002\t1\tJAHKSE\t0\t8\t>1>2\n";
    let no_ref = RgfaGraph::parse_str(no_ref_gfa, "HPRC-v1.1").unwrap();
    assert!(no_ref.detect_snarls_checked().is_err());
    let no_ref_path = dir.path().join("no_ref.gfa");
    fs::write(&no_ref_path, no_ref_gfa).unwrap();
    let insp_fail = Command::new(warptile_bin())
        .args(["gbz", "inspect", "--input", no_ref_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        !insp_fail.status.success(),
        "gbz inspect must fail cleanly when no reference spine exists"
    );

    // Verify RS:Z: declaration order (CHM13 before GRCh38) AND PanSN P-line matching (CHM13#0#chr1)!
    let pansn_gfa = "\
H\tVN:Z:1.1\tRS:Z:CHM13 GRCh38
S\t1\tACGT
S\t2\tTTTT
S\t3\tCCCC
S\t4\tGGGG
L\t1\t+\t2\t+\t0M
L\t1\t+\t3\t+\t0M
L\t2\t+\t4\t+\t0M
L\t3\t+\t4\t+\t0M
P\tCHM13#0#chr1\t1+,3+,4+\t*
P\tGRCh38#0#chr1\t1+,2+,4+\t*
";
    let g_pansn = RgfaGraph::parse_str(pansn_gfa, "HPRC-v1.1").unwrap();
    let pansn_snarls = g_pansn.detect_snarls_checked().unwrap();
    assert_eq!(pansn_snarls.len(), 1);
    // CHM13 was declared FIRST in RS:Z:, so CHM13's path (1->3->4) MUST be the ref_walk!
    assert_eq!(pansn_snarls[0].ref_walk[1].node_id, 3);

    // Native VG .gbz magic (0x205A4247) is explicitly diagnosed!
    let mut vg_bytes = Vec::from(VG_GBZ_MAGIC_U32.to_le_bytes());
    vg_bytes.extend_from_slice(&[0_u8; 64]);
    let vg_err = GbzGraph::decode(&vg_bytes).unwrap_err();
    assert!(vg_err.to_string().contains("vg view -g"));

    // 3. CLI `warptile gbz encode` (omitting --reference-sample respects RS:Z:, invalid fails) & inspect
    fs::write(&wline_gfa_path, wline_gfa).unwrap();
    let bad_ref_enc = Command::new(warptile_bin())
        .args([
            "gbz",
            "encode",
            "--input",
            wline_gfa_path.to_str().unwrap(),
            "--output",
            gbz_path.to_str().unwrap(),
            "--reference-sample",
            "DOES_NOT_EXIST",
        ])
        .output()
        .unwrap();
    assert!(!bad_ref_enc.status.success());

    let enc = Command::new(warptile_bin())
        .args([
            "gbz",
            "encode",
            "--input",
            wline_gfa_path.to_str().unwrap(),
            "--output",
            gbz_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        enc.status.success(),
        "gbz encode failed: {}",
        String::from_utf8_lossy(&enc.stderr)
    );
    let raw_wgbz = fs::read(&gbz_path).unwrap();
    assert!(raw_wgbz.starts_with(&MAGIC_WARP_GBZ_V1));

    let insp = Command::new(warptile_bin())
        .args(["gbz", "inspect", "--input", gbz_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        insp.status.success(),
        "gbz inspect failed: {}",
        String::from_utf8_lossy(&insp.stderr)
    );
    let insp_json: Value = serde_json::from_slice(&insp.stdout).unwrap();
    assert_eq!(insp_json["nodes"], 8);
    assert_eq!(insp_json["walks"], 3);
    assert_eq!(insp_json["snarls"], 2);
    assert_eq!(insp_json["variant_records"], 3);

    // `.wgbz` extension must also dispatch to the binary WGBZ reader in `gbz inspect`.
    let wgbz_path = dir.path().join("hprc.wgbz");
    fs::write(&wgbz_path, &raw_wgbz).unwrap();
    let insp_wgbz = Command::new(warptile_bin())
        .args(["gbz", "inspect", "--input", wgbz_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        insp_wgbz.status.success(),
        "gbz inspect on .wgbz failed: {}",
        String::from_utf8_lossy(&insp_wgbz.stderr)
    );
    let insp_wgbz_json: Value = serde_json::from_slice(&insp_wgbz.stdout).unwrap();
    assert_eq!(insp_wgbz_json["snarls"], 2);

    let gbz = GbzGraph::from_path(&gbz_path).unwrap();
    assert_eq!(gbz.detect_snarls(), snarls_sr0);

    // Explicit --reference-sample MUST be honored even on SR:i:0 graphs (errors if absent!),
    // AND `gbz encode --reference-sample HG002 -> gbz inspect` must preserve the override!
    assert!(g_sr0.detect_snarls_for_reference(Some("NOPE")).is_err());
    assert!(g_sr0.detect_snarls_for_reference(Some("HG002")).is_ok());

    let sr0_path = dir.path().join("sr0.rgfa");
    let sr0_override_gbz = dir.path().join("sr0_hg002.gbz");
    fs::write(&sr0_path, sr0_rgfa).unwrap();
    let enc_override = Command::new(warptile_bin())
        .args([
            "gbz",
            "encode",
            "--input",
            sr0_path.to_str().unwrap(),
            "--output",
            sr0_override_gbz.to_str().unwrap(),
            "--reference-sample",
            "HG002",
        ])
        .output()
        .unwrap();
    assert!(
        enc_override.status.success(),
        "gbz encode --reference-sample HG002 failed: {}",
        String::from_utf8_lossy(&enc_override.stderr)
    );
    let insp_override = Command::new(warptile_bin())
        .args([
            "gbz",
            "inspect",
            "--input",
            sr0_override_gbz.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(insp_override.status.success());
    let gbz_override = GbzGraph::from_path(&sr0_override_gbz).unwrap();
    let override_snarls = gbz_override.detect_snarls_checked().unwrap();
    assert_eq!(override_snarls.len(), 2);
    // HG002's walk (>1>3>4>6>7) is now the reference spine (node 3 in bubble 1, NOT SR:i:0 node 2)!
    assert_eq!(override_snarls[0].ref_walk[1].node_id, 3);

    // `warptile ingest --reference-sample HG002` ingests a non-human/no-SR0/no-RS graph cleanly!
    let custom_store = dir.path().join("custom_ref_store");
    let init_ok = Command::new(warptile_bin())
        .args([
            "init",
            "--store",
            custom_store.to_str().unwrap(),
            "--coord-system",
            "CUSTOM-GRAPH",
            "--plaintext",
        ])
        .output()
        .unwrap();
    assert!(init_ok.status.success());
    let ingest_ok = Command::new(warptile_bin())
        .args([
            "ingest",
            "--store",
            custom_store.to_str().unwrap(),
            "--input",
            no_ref_path.to_str().unwrap(),
            "--reference-sample",
            "HG002",
            "--plaintext",
        ])
        .output()
        .unwrap();
    assert!(
        ingest_ok.status.success(),
        "ingest with --reference-sample HG002 failed: {}",
        String::from_utf8_lossy(&ingest_ok.stderr)
    );
}

#[test]
fn dark_gene_svqtl_cli_and_phased_haplotype_graph_work_end_to_end() {
    let dir = tempfile::tempdir().unwrap();
    let svqtl_in = dir.path().join("smn1_svqtl.json");

    let cs = CoordSystemDigest::from_descriptor("HPRC-v1.1");
    let anchor = LocusAnchor::GraphSnarl {
        start_node_id: 100,
        start_orient_rev: false,
        end_node_id: 200,
        end_orient_rev: false,
    };
    let payload_del = AllelePayload::GraphWalk {
        steps: vec![
            OrientedNodeStep {
                node_id: 100,
                reverse: false,
            },
            OrientedNodeStep {
                node_id: 200,
                reverse: false,
            },
        ],
    };
    let payload_dup = AllelePayload::GraphWalk {
        steps: vec![
            OrientedNodeStep {
                node_id: 100,
                reverse: false,
            },
            OrientedNodeStep {
                node_id: 150,
                reverse: false,
            },
            OrientedNodeStep {
                node_id: 150,
                reverse: false,
            },
            OrientedNodeStep {
                node_id: 200,
                reverse: false,
            },
        ],
    };
    let uid_del = AlleleUid::compute(cs, &anchor, &payload_del);
    let uid_dup = AlleleUid::compute(cs, &anchor, &payload_dup);

    let n = 48_usize;
    let del_dos: Vec<f64> = (0..n)
        .map(|i| f64::from(u32::try_from(i % 3).unwrap()))
        .collect();
    let dup_dos: Vec<f64> = (0..n).map(|i| if i % 4 == 0 { 1.0 } else { 0.0 }).collect();
    let batch_cov: Vec<f64> = (0..n)
        .map(|i| f64::from(u32::try_from(i % 2).unwrap()))
        .collect();
    let expr: Vec<f64> = (0..n)
        .map(|i| {
            50.0 - 8.0 * del_dos[i]
                + 1.5 * batch_cov[i]
                + (f64::from(u32::try_from(i % 7).unwrap()) - 3.0) * 0.1
        })
        .collect();

    // Also exercise JSON `null` missing dosage handling in `gbz svqtl`!
    let mut del_dos_json: Vec<Value> = del_dos.iter().map(|&d| json!(d)).collect();
    del_dos_json[0] = Value::Null;
    let input_doc = json!({
        "alleles": [
            {
                "gene": "SMN1",
                "anchor": anchor,
                "allele_uid": uid_del,
                "label": "SMN1_EX7_DEL",
                "dosages": del_dos_json,
            },
            {
                "gene": "SMN1",
                "anchor": anchor,
                "allele_uid": uid_dup,
                "label": "SMN1_DUP",
                "dosages": dup_dos,
            }
        ],
        "trait_data": {
            "trait_name": "SMN1_EXON7_EXPRESSION",
            "values": expr,
            "covariates": [batch_cov],
        }
    });
    fs::write(&svqtl_in, serde_json::to_vec_pretty(&input_doc).unwrap()).unwrap();

    let out = Command::new(warptile_bin())
        .args(["gbz", "svqtl", "--input", svqtl_in.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "gbz svqtl failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let report: Value = serde_json::from_slice(&out.stdout).unwrap();
    let lead = &report["hits"][0];
    assert_eq!(lead["gene"], "SMN1");
    assert_eq!(lead["label"], "SMN1_EX7_DEL");
    assert_eq!(lead["n_samples"], 47);
    assert!((lead["beta"].as_f64().unwrap() + 8.0).abs() < 0.1);
    assert!(lead["p_value"].as_f64().unwrap() < 1e-10);
    assert_eq!(report["bubbles"][0]["gene"], "SMN1");

    // Out-of-range dosage (e.g. 3.5) MUST be rejected!
    let bad_svqtl_in = dir.path().join("bad_svqtl.json");
    let mut bad_doc = input_doc.clone();
    bad_doc["alleles"][0]["dosages"][1] = json!(3.5);
    fs::write(&bad_svqtl_in, serde_json::to_vec(&bad_doc).unwrap()).unwrap();
    let bad_out = Command::new(warptile_bin())
        .args(["gbz", "svqtl", "--input", bad_svqtl_in.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!bad_out.status.success());

    // Verify kodama-style PhasedHaplotypeGraph exact multi-trait product parity (#6) + duplicate summing.
    let variants = vec![
        vec![(0, 1.0), (3, 1.0), (7, 2.0)],
        vec![(0, 1.0), (3, 1.0)],
        vec![(3, 1.0), (3, 1.0)],
    ];
    let graph = PhasedHaplotypeGraph::build(10, &variants).unwrap();
    let traits = vec![(0..10).map(f64::from).collect::<Vec<_>>()];
    let prod = graph.multiply_traits(&traits).unwrap();
    assert!((prod[0][0] - (0.0 + 3.0 + 14.0)).abs() < 1e-12);
    assert!((prod[1][0] - (0.0 + 3.0)).abs() < 1e-12);
    assert!((prod[2][0] - 6.0).abs() < 1e-12);
}
