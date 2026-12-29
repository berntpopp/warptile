//! End-to-end integration tests for #33 / #6:
//! - HPRC GFA v1.1 `W`-line snarl decomposition (parity with `SR:i:0`-tagged `rGFA`)
//! - Binary `.gbz` v1 encoding/decoding + `warptile gbz encode|inspect|svqtl`
//! - Dark-gene SV-QTL association query & phased-haplotype graph multi-trait parity

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::fs;
use std::process::Command;

use serde_json::{Value, json};
use warptile_catalog::PhasedHaplotypeGraph;
use warptile_core::{AllelePayload, AlleleUid, CoordSystemDigest, LocusAnchor, OrientedNodeStep};
use warptile_io::{GbzGraph, RgfaGraph};

fn warptile_bin() -> &'static str {
    env!("CARGO_BIN_EXE_warptile")
}

#[test]
fn hprc_wline_snarls_match_sr0_rgfa_and_roundtrip_via_gbz_cli() {
    let dir = tempfile::tempdir().unwrap();
    let wline_gfa_path = dir.path().join("hprc_wline.gfa");
    let gbz_path = dir.path().join("hprc.gbz");

    // 1. Standard HPRC Minigraph-Cactus GFA v1.1 (W-lines, ZERO SR:i:0 tags).
    let wline_gfa = "\
H\tVN:Z:1.1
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
W\tGRCh38\t0\tchr22\t0\t32\t>1>2>4>5>7
W\tCHM13\t0\tchr22\t0\t32\t>1>3>4>5>7
W\tHG002\t1\tchr22\t0\t32\t>1>3>4>6>7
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
L\t1\t+\t2\t+\t0M
L\t1\t+\t3\t+\t0M
L\t2\t+\t4\t+\t0M
L\t3\t+\t4\t+\t0M
L\t4\t+\t5\t+\t0M
L\t4\t+\t6\t+\t0M
L\t5\t+\t7\t+\t0M
L\t6\t+\t7\t+\t0M
W\tHG002\t1\tchr22\t0\t32\t>1>3>4>6>7
";

    let g_wline = RgfaGraph::parse_str(wline_gfa, "HPRC-v1.1").unwrap();
    let g_sr0 = RgfaGraph::parse_str(sr0_rgfa, "HPRC-v1.1").unwrap();
    let snarls_wline = g_wline.detect_snarls();
    let snarls_sr0 = g_sr0.detect_snarls();
    assert_eq!(snarls_wline.len(), 2);
    assert_eq!(snarls_wline, snarls_sr0);

    // 3. CLI `warptile gbz encode` & `warptile gbz inspect`
    fs::write(&wline_gfa_path, wline_gfa).unwrap();
    let enc = Command::new(warptile_bin())
        .args([
            "gbz",
            "encode",
            "--input",
            wline_gfa_path.to_str().unwrap(),
            "--output",
            gbz_path.to_str().unwrap(),
            "--reference-sample",
            "GRCh38",
        ])
        .output()
        .unwrap();
    assert!(
        enc.status.success(),
        "gbz encode failed: {}",
        String::from_utf8_lossy(&enc.stderr)
    );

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
    assert_eq!(insp_json["nodes"], 7);
    assert_eq!(insp_json["walks"], 3);
    assert_eq!(insp_json["snarls"], 2);
    // CHM13 differs at bubble 1; HG002 differs at bubble 1 & bubble 2 -> 3 variant records!
    assert_eq!(insp_json["variant_records"], 3);

    let gbz = GbzGraph::from_path(&gbz_path).unwrap();
    assert_eq!(gbz.detect_snarls(), snarls_sr0);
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

    let input_doc = json!({
        "alleles": [
            {
                "gene": "SMN1",
                "anchor": anchor,
                "allele_uid": uid_del,
                "label": "SMN1_EX7_DEL",
                "dosages": del_dos,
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
    assert!((lead["beta"].as_f64().unwrap() + 8.0).abs() < 0.1);
    assert!(lead["p_value"].as_f64().unwrap() < 1e-10);
    assert_eq!(report["bubbles"][0]["gene"], "SMN1");

    // Verify kodama-style PhasedHaplotypeGraph exact multi-trait product parity (#6).
    let variants = vec![vec![(0, 1.0), (3, 1.0), (7, 2.0)], vec![(0, 1.0), (3, 1.0)]];
    let graph = PhasedHaplotypeGraph::build(10, &variants);
    let traits = vec![(0..10).map(f64::from).collect::<Vec<_>>()];
    let prod = graph.multiply_traits(&traits).unwrap();
    assert!((prod[0][0] - (0.0 + 3.0 + 14.0)).abs() < 1e-12);
    assert!((prod[1][0] - (0.0 + 3.0)).abs() < 1e-12);
}
