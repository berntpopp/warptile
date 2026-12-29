//! End-to-end integration tests for #35 Matched Tumor-Normal & ctDNA Somatic Engine:
//! - `warptile pon build` & `warptile pon check` (`WPON\x01` Roaring Panel of Normals)
//! - `warptile somatic filter` (solid tumor + `--ctdna` duplex ultra-deep VAF, TLOD/NLOD,
//!   `F1R2`/`F2R1` `OxoG`/FFPE read-orientation bias, SOR strand bias, `PoN` masking, callable-territory TMB)
//! - `warptile somatic cna` (BAF/log2R CNA & LOH segmentation with integer CN + CCF)
//! - `warptile somatic signatures` (COSMIC SBS96 NNLS mutational signature decomposition)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::fs;
use std::process::Command;

use serde_json::Value;
use warptile_catalog::{
    CnaMarkerBin, NormalSiteObservation, SomaticCallEvidence, builtin_cosmic_sbs96,
};
use warptile_core::{ContigId, GlobalSubjectId};

fn warptile_bin() -> &'static str {
    env!("CARGO_BIN_EXE_warptile")
}

#[test]
fn somatic_pon_filter_tmb_cna_and_cosmic_sbs96_cli_end_to_end() {
    let dir = tempfile::tempdir().unwrap();
    let pon_obs_path = dir.path().join("normals.json");
    let pon_bin_path = dir.path().join("default.wpon");
    let calls_path = dir.path().join("tumor_normal.json");
    let ctdna_path = dir.path().join("ctdna.json");
    let cna_path = dir.path().join("cna_bins.json");
    let sig_path = dir.path().join("snvs_for_cosmic.json");

    // 1. Build Panel of Normals (site chr1:5000 recurrent in 3 normals).
    let obs = vec![
        NormalSiteObservation {
            contig: ContigId(1),
            pos_0based: 5000,
            allele_uid: None,
            subject: GlobalSubjectId(101),
            normal_vaf: 0.04,
            alt_reads: 4,
        },
        NormalSiteObservation {
            contig: ContigId(1),
            pos_0based: 5000,
            allele_uid: None,
            subject: GlobalSubjectId(102),
            normal_vaf: 0.03,
            alt_reads: 3,
        },
        NormalSiteObservation {
            contig: ContigId(1),
            pos_0based: 5000,
            allele_uid: None,
            subject: GlobalSubjectId(103),
            normal_vaf: 0.05,
            alt_reads: 5,
        },
    ];
    fs::write(&pon_obs_path, serde_json::to_vec(&obs).unwrap()).unwrap();

    let pon_build = Command::new(warptile_bin())
        .args([
            "pon",
            "build",
            "--name",
            "ONCO_PON",
            "--input",
            pon_obs_path.to_str().unwrap(),
            "--output",
            pon_bin_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        pon_build.status.success(),
        "pon build failed: {}",
        String::from_utf8_lossy(&pon_build.stderr)
    );

    let pon_check = Command::new(warptile_bin())
        .args([
            "pon",
            "check",
            "--pon",
            pon_bin_path.to_str().unwrap(),
            "--contig",
            "1",
            "--pos",
            "5000",
        ])
        .output()
        .unwrap();
    assert!(pon_check.status.success());
    let check_json: Value = serde_json::from_slice(&pon_check.stdout).unwrap();
    assert_eq!(check_json["in_pon"], true);

    // 2. Solid tumor-normal filtering + callable-territory TMB.
    let base_pass = SomaticCallEvidence {
        contig: ContigId(1),
        pos_0based: 1000,
        ref_bases: "C".to_owned(),
        alt_bases: "T".to_owned(),
        trinuc_context: Some("ACG".to_owned()),
        allele_uid: None,
        tumor_ref_reads: 75,
        tumor_alt_reads: 25,
        normal_ref_reads: 60,
        normal_alt_reads: 0,
        tlod: None,
        nlod: None,
        f1r2_alt: 13,
        f2r1_alt: 12,
        fwd_ref: 38,
        rev_ref: 37,
        fwd_alt: 12,
        rev_alt: 13,
        in_coding_territory: true,
    };
    let mut oxog = base_pass.clone();
    oxog.pos_0based = 2000;
    oxog.ref_bases = "G".to_owned();
    oxog.alt_bases = "T".to_owned();
    oxog.f1r2_alt = 24;
    oxog.f2r1_alt = 1;

    let mut in_pon = base_pass.clone();
    in_pon.pos_0based = 5000;

    let mut germline = base_pass.clone();
    germline.pos_0based = 3000;
    germline.normal_ref_reads = 30;
    germline.normal_alt_reads = 30;

    fs::write(
        &calls_path,
        serde_json::to_vec(&vec![base_pass, oxog, in_pon, germline]).unwrap(),
    )
    .unwrap();

    let filt = Command::new(warptile_bin())
        .args([
            "somatic",
            "filter",
            "--input",
            calls_path.to_str().unwrap(),
            "--pon",
            pon_bin_path.to_str().unwrap(),
            "--callable-bp",
            "4000000",
        ])
        .output()
        .unwrap();
    assert!(
        filt.status.success(),
        "somatic filter failed: {}",
        String::from_utf8_lossy(&filt.stderr)
    );
    let filt_json: Value = serde_json::from_slice(&filt.stdout).unwrap();
    assert_eq!(filt_json["tmb"]["pass_coding_mutations"], 1);
    assert!((filt_json["tmb"]["tmb_mut_per_mb"].as_f64().unwrap() - 0.25).abs() < 1e-9);
    assert_eq!(
        filt_json["calls"][0]["filters"].as_array().unwrap().len(),
        0
    );
    assert!(
        filt_json["calls"][1]["filters"]
            .as_array()
            .unwrap()
            .iter()
            .any(|v| v == "orientation_bias")
    );
    assert!(
        filt_json["calls"][2]["filters"]
            .as_array()
            .unwrap()
            .iter()
            .any(|v| v == "panel_of_normals")
    );
    assert!(
        filt_json["calls"][3]["filters"]
            .as_array()
            .unwrap()
            .iter()
            .any(|v| v == "germline_risk")
    );

    // 3. Ultra-deep ctDNA duplex MRD call at 0.2% VAF (4 alt / 2000 dp).
    let ctdna_call = SomaticCallEvidence {
        contig: ContigId(1),
        pos_0based: 9000,
        ref_bases: "C".to_owned(),
        alt_bases: "T".to_owned(),
        trinuc_context: Some("TCG".to_owned()),
        allele_uid: None,
        tumor_ref_reads: 1996,
        tumor_alt_reads: 4,
        normal_ref_reads: 100,
        normal_alt_reads: 0,
        tlod: None,
        nlod: None,
        f1r2_alt: 2,
        f2r1_alt: 2,
        fwd_ref: 998,
        rev_ref: 998,
        fwd_alt: 2,
        rev_alt: 2,
        in_coding_territory: true,
    };
    fs::write(&ctdna_path, serde_json::to_vec(&vec![ctdna_call]).unwrap()).unwrap();
    let ctdna_out = Command::new(warptile_bin())
        .args([
            "somatic",
            "filter",
            "--input",
            ctdna_path.to_str().unwrap(),
            "--ctdna",
            "--callable-bp",
            "1000000",
        ])
        .output()
        .unwrap();
    assert!(ctdna_out.status.success());
    let ctdna_json: Value = serde_json::from_slice(&ctdna_out.stdout).unwrap();
    assert_eq!(ctdna_json["preset"], "ctdna_duplex");
    assert_eq!(ctdna_json["tmb"]["pass_coding_mutations"], 1);

    // 4. BAF / log2R CNA & LOH segmentation.
    let mut bins = Vec::new();
    for i in 0..8_u32 {
        bins.push(CnaMarkerBin {
            contig: ContigId(1),
            start_0based: i * 100_000,
            end_0based: (i + 1) * 100_000,
            tumor_dp: 100,
            normal_dp: 100,
            tumor_baf: Some(0.50),
        });
    }
    for i in 8..16_u32 {
        bins.push(CnaMarkerBin {
            contig: ContigId(1),
            start_0based: i * 100_000,
            end_0based: (i + 1) * 100_000,
            tumor_dp: 100,
            normal_dp: 100,
            tumor_baf: Some(0.90),
        });
    }
    fs::write(&cna_path, serde_json::to_vec(&bins).unwrap()).unwrap();
    let cna_out = Command::new(warptile_bin())
        .args([
            "somatic",
            "cna",
            "--input",
            cna_path.to_str().unwrap(),
            "--purity",
            "0.8",
            "--ploidy",
            "2.0",
        ])
        .output()
        .unwrap();
    assert!(cna_out.status.success());
    let cna_json: Value = serde_json::from_slice(&cna_out.stdout).unwrap();
    assert_eq!(cna_json["segments"].as_array().unwrap().len(), 2);
    assert_eq!(cna_json["segments"][0]["state"], "diploid_balanced");
    assert_eq!(cna_json["segments"][1]["state"], "copy_neutral_loh");

    // 5. COSMIC SBS96 NNLS signature decomposition (pure APOBEC SBS2 + CpG SBS1 synthetic catalog).
    let _sigs = builtin_cosmic_sbs96();
    let mut snvs = Vec::new();
    for i in 0..60_u32 {
        // T[C>T]A & T[C>T]T (SBS2 hallmark)
        snvs.push(SomaticCallEvidence {
            contig: ContigId(1),
            pos_0based: i * 10,
            ref_bases: "C".to_owned(),
            alt_bases: "T".to_owned(),
            trinuc_context: Some(if i % 2 == 0 { "TCA" } else { "TCT" }.to_owned()),
            allele_uid: None,
            tumor_ref_reads: 50,
            tumor_alt_reads: 20,
            normal_ref_reads: 50,
            normal_alt_reads: 0,
            tlod: None,
            nlod: None,
            f1r2_alt: 10,
            f2r1_alt: 10,
            fwd_ref: 25,
            rev_ref: 25,
            fwd_alt: 10,
            rev_alt: 10,
            in_coding_territory: true,
        });
    }
    for i in 0..40_u32 {
        // A[C>T]G & C[C>T]G (SBS1 hallmark)
        snvs.push(SomaticCallEvidence {
            contig: ContigId(1),
            pos_0based: 10_000 + i * 10,
            ref_bases: "C".to_owned(),
            alt_bases: "T".to_owned(),
            trinuc_context: Some(if i % 2 == 0 { "ACG" } else { "CCG" }.to_owned()),
            allele_uid: None,
            tumor_ref_reads: 50,
            tumor_alt_reads: 20,
            normal_ref_reads: 50,
            normal_alt_reads: 0,
            tlod: None,
            nlod: None,
            f1r2_alt: 10,
            f2r1_alt: 10,
            fwd_ref: 25,
            rev_ref: 25,
            fwd_alt: 10,
            rev_alt: 10,
            in_coding_territory: true,
        });
    }
    fs::write(&sig_path, serde_json::to_vec(&snvs).unwrap()).unwrap();
    let sig_out = Command::new(warptile_bin())
        .args([
            "somatic",
            "signatures",
            "--input",
            sig_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        sig_out.status.success(),
        "somatic signatures failed: {}",
        String::from_utf8_lossy(&sig_out.stderr)
    );
    let sig_json: Value = serde_json::from_slice(&sig_out.stdout).unwrap();
    assert!(sig_json["cosine_similarity"].as_f64().unwrap() > 0.90);
    let top_two: Vec<&str> = sig_json["exposures"]
        .as_array()
        .unwrap()
        .iter()
        .take(2)
        .filter_map(|e| e["name"].as_str())
        .collect();
    assert!(
        top_two.contains(&"SBS2") && top_two.contains(&"SBS1"),
        "top two signatures were {top_two:?}"
    );
}
