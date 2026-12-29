//! End-to-end integration tests for #35 Matched Tumor-Normal & ctDNA Somatic Engine:
//! - `warptile pon build` & `warptile pon check` (`WPON\x01` Roaring + allele-exact Panel of Normals)
//! - `warptile somatic filter` (solid tumor + `--ctdna` duplex ultra-deep VAF, directional binomial
//!   `F1R2`/`F2R1` `OxoG`/FFPE bias, SOR strand bias, `PoN` masking, Axis-3 `--store` TMB, `null`
//!   TMB when callable territory is absent)
//! - `warptile somatic cna` (CBS t-stat BAF/log2R CNA/LOH, marker-free `minor_cn: null`, subclonal CCF)
//! - `warptile somatic signatures` (piped directly from `somatic filter` PASS output into authentic
//!   COSMIC v3.4 `GRCh38` NNLS)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::fs;
use std::process::Command;

use serde_json::Value;
use warptile_analytics::{
    COSMIC_GENOME_BUILD, COSMIC_VERSION, CnaMarkerBin, NormalSiteObservation, SomaticCallEvidence,
};
use warptile_core::{ContigId, GlobalSubjectId};

fn warptile_bin() -> &'static str {
    env!("CARGO_BIN_EXE_warptile")
}

#[test]
fn somatic_pon_filter_tmb_cna_and_authentic_cosmic_v3_4_cli_end_to_end() {
    let dir = tempfile::tempdir().unwrap();
    let pon_obs_path = dir.path().join("normals.json");
    let pon_bin_path = dir.path().join("default.wpon");
    let calls_path = dir.path().join("tumor_normal.json");
    let filtered_path = dir.path().join("filtered_report.json");
    let ctdna_path = dir.path().join("ctdna.json");
    let cna_path = dir.path().join("cna_bins.json");

    // 1. Build Panel of Normals (allele-exact C>T at chr1:5000 recurrent in 3 normals, WITHOUT
    // pre-computed AlleleUid — derived automatically from ref_bases/alt_bases!).
    let obs = vec![
        NormalSiteObservation {
            contig: ContigId(1),
            pos_0based: 5000,
            allele_uid: None,
            ref_bases: Some("C".to_owned()),
            alt_bases: Some("T".to_owned()),
            subject: GlobalSubjectId(101),
            normal_vaf: 0.04,
            alt_reads: 4,
        },
        NormalSiteObservation {
            contig: ContigId(1),
            pos_0based: 5000,
            allele_uid: None,
            ref_bases: Some("C".to_owned()),
            alt_bases: Some("T".to_owned()),
            subject: GlobalSubjectId(102),
            normal_vaf: 0.03,
            alt_reads: 3,
        },
        NormalSiteObservation {
            contig: ContigId(1),
            pos_0based: 5000,
            allele_uid: None,
            ref_bases: Some("C".to_owned()),
            alt_bases: Some("T".to_owned()),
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
        .args(["pon", "check", "--pon", pon_bin_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(pon_check.status.success());
    let check_json: Value = serde_json::from_slice(&pon_check.stdout).unwrap();
    assert_eq!(check_json["flagged_alleles"], 1);
    assert_eq!(check_json["flagged_loci"], 0);

    // `pon check` with `--contig --pos` WITHOUT `--ref/--alt` must NOT return false for allele-exact PoN!
    let pon_pos_only = Command::new(warptile_bin())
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
    assert!(pon_pos_only.status.success());
    let pos_only_json: Value = serde_json::from_slice(&pon_pos_only.stdout).unwrap();
    assert!(pos_only_json["in_pon"].is_null());
    assert_eq!(
        pos_only_json["check_status"],
        "allele_exact_requires_ref_alt"
    );

    // `pon check` WITH `--ref/--alt` returns exact true for C>T and exact false for C>A!
    let pon_hit_exact = Command::new(warptile_bin())
        .args([
            "pon",
            "check",
            "--pon",
            pon_bin_path.to_str().unwrap(),
            "--contig",
            "1",
            "--pos",
            "5000",
            "--ref",
            "C",
            "--alt",
            "T",
        ])
        .output()
        .unwrap();
    assert!(pon_hit_exact.status.success());
    let hit_exact_json: Value = serde_json::from_slice(&pon_hit_exact.stdout).unwrap();
    assert_eq!(hit_exact_json["in_pon"], true);

    let pon_miss_exact = Command::new(warptile_bin())
        .args([
            "pon",
            "check",
            "--pon",
            pon_bin_path.to_str().unwrap(),
            "--contig",
            "1",
            "--pos",
            "5000",
            "--ref",
            "C",
            "--alt",
            "A",
        ])
        .output()
        .unwrap();
    assert!(pon_miss_exact.status.success());
    let miss_exact_json: Value = serde_json::from_slice(&pon_miss_exact.stdout).unwrap();
    assert_eq!(miss_exact_json["in_pon"], false);

    // 2. Solid tumor-normal filtering + directional binomial OxoG test + callable-territory TMB.
    let base_pass = SomaticCallEvidence {
        contig: ContigId(1),
        pos_0based: 1000,
        ref_bases: "C".to_owned(),
        alt_bases: "T".to_owned(),
        trinuc_context: Some("TCA".to_owned()),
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
    // True OxoG G>T artifact per Picard CollectOxoGMetrics / GATK: 24 F1R2 vs 1 F2R1 -> orientation_bias!
    let mut oxog = base_pass.clone();
    oxog.pos_0based = 2000;
    oxog.ref_bases = "G".to_owned();
    oxog.alt_bases = "T".to_owned();
    oxog.trinuc_context = Some("AGT".to_owned());
    oxog.f1r2_alt = 24;
    oxog.f2r1_alt = 1;

    let mut in_pon = base_pass.clone();
    in_pon.pos_0based = 5000;

    let mut germline = base_pass.clone();
    germline.pos_0based = 3000;
    germline.normal_ref_reads = 30;
    germline.normal_alt_reads = 30;

    let mut all_calls = vec![base_pass.clone(), oxog, in_pon, germline];
    // Add 30 clean SBS2 (TCA/TCT) + 20 clean SBS1 (ACG/CCG) calls so piping filtered output
    // directly into `somatic signatures` exercises PASS-only extraction and COSMIC v3.4 fit!
    for i in 0..30_u32 {
        let mut c = base_pass.clone();
        c.pos_0based = 10_000 + i * 10;
        c.trinuc_context = Some(if i % 2 == 0 { "TCA" } else { "TCT" }.to_owned());
        all_calls.push(c);
    }
    for i in 0..20_u32 {
        let mut c = base_pass.clone();
        c.pos_0based = 20_000 + i * 10;
        c.trinuc_context = Some(if i % 2 == 0 { "ACG" } else { "CCG" }.to_owned());
        all_calls.push(c);
    }
    fs::write(&calls_path, serde_json::to_vec(&all_calls).unwrap()).unwrap();

    // Without --callable-bp or --store, tmb_mut_per_mb MUST be null (never fabricated 30 Mb!).
    let no_denom = Command::new(warptile_bin())
        .args([
            "somatic",
            "filter",
            "--input",
            calls_path.to_str().unwrap(),
            "--pon",
            pon_bin_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(no_denom.status.success());
    let no_denom_json: Value = serde_json::from_slice(&no_denom.stdout).unwrap();
    assert!(no_denom_json["tmb"]["tmb_mut_per_mb"].is_null());

    // With explicit --callable-bp 4000000 and --out filtered_report.json.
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
            "--out",
            filtered_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        filt.status.success(),
        "somatic filter failed: {}",
        String::from_utf8_lossy(&filt.stderr)
    );
    let filt_json: Value = serde_json::from_slice(&filt.stdout).unwrap();
    assert_eq!(filt_json["tmb"]["pass_coding_mutations"], 51);
    assert!((filt_json["tmb"]["tmb_mut_per_mb"].as_f64().unwrap() - 12.75).abs() < 1e-9);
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

    // 3. Pipe `somatic filter` JSON output DIRECTLY into `somatic signatures`!
    // Must fit ONLY the 51 PASS calls (ignoring the 3 filtered artifacts) against COSMIC v3.4!
    let sig_out = Command::new(warptile_bin())
        .args([
            "somatic",
            "signatures",
            "--input",
            filtered_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        sig_out.status.success(),
        "somatic signatures failed: {}",
        String::from_utf8_lossy(&sig_out.stderr)
    );
    let sig_json: Value = serde_json::from_slice(&sig_out.stdout).unwrap();
    assert_eq!(sig_json["cosmic_version"], COSMIC_VERSION);
    assert_eq!(sig_json["genome_build"], COSMIC_GENOME_BUILD);
    assert_eq!(sig_json["total_mutations"], 51.0);
    assert_eq!(sig_json["skipped_missing_context"], 0);
    assert_eq!(sig_json["skipped_invalid_or_non_snv"], 0);
    assert_eq!(sig_json["is_reliable"], true);

    // Indel / N-context / REF-mismatched SNVs only -> tallied SBS96 sum is 0 -> MUST error!
    let unusable_path = dir.path().join("unusable_sigs.json");
    let mut bad_indel = base_pass.clone();
    bad_indel.ref_bases = "AT".to_owned();
    bad_indel.alt_bases = "A".to_owned();
    bad_indel.trinuc_context = Some("ATC".to_owned());
    let mut bad_n = base_pass.clone();
    bad_n.trinuc_context = Some("NCG".to_owned());
    fs::write(
        &unusable_path,
        serde_json::to_vec(&vec![bad_indel, bad_n]).unwrap(),
    )
    .unwrap();
    let bad_sig_out = Command::new(warptile_bin())
        .args([
            "somatic",
            "signatures",
            "--input",
            unusable_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !bad_sig_out.status.success(),
        "somatic signatures must error when tallied SBS96 spectrum sum is 0"
    );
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

    // 4. Ultra-deep ctDNA duplex MRD call at 0.2% VAF (4 alt / 2000 dp).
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

    // 5. BAF / log2R CNA & LOH segmentation.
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
    assert_eq!(cna_json["segments"][1]["minor_cn"], 0);

    // 6. Male haploid chrX (`--sex M`) baseline -> haploid_neutral & FGA == 0.0!
    let male_cna_path = dir.path().join("male_chrx.json");
    let male_bins: Vec<CnaMarkerBin> = (0..8_u32)
        .map(|i| CnaMarkerBin {
            contig: ContigId(23),
            start_0based: i * 100_000,
            end_0based: (i + 1) * 100_000,
            tumor_dp: 50,
            normal_dp: 50,
            tumor_baf: None,
        })
        .collect();
    fs::write(&male_cna_path, serde_json::to_vec(&male_bins).unwrap()).unwrap();
    let male_out = Command::new(warptile_bin())
        .args([
            "somatic",
            "cna",
            "--input",
            male_cna_path.to_str().unwrap(),
            "--sex",
            "M",
        ])
        .output()
        .unwrap();
    assert!(male_out.status.success());
    let male_json: Value = serde_json::from_slice(&male_out.stdout).unwrap();
    assert_eq!(male_json["segments"][0]["state"], "haploid_neutral");
    assert_eq!(male_json["segments"][0]["total_cn"], 1);
    assert_eq!(male_json["fraction_genome_altered"], 0.0);
}
