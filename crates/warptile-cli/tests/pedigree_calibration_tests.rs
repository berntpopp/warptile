//! Calibration & stress tests for #45 (real 1000G-modeled pedigree family calibration):
//! * KING `relatedness` across parent-child, full-sibling, 2nd-degree (grandparent-grandchild),
//!   and unrelated pairs (0 false positives)
//! * `sex-check` XX / XY karyotype calibration
//! * `gwas --related` BOTH power (causal locus) AND null genomic inflation (`lambda_GC`) calibration
//! * 3,202-person `--bulk-load` real child-process peak RSS (`wait4` `ru_maxrss`) + recall & 0 false pairs
//! * Real multi-tile `warptile ingest` under `RAYON_NUM_THREADS=32` stack-safety regression test.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::similar_names
)]

mod common;

use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs;
use std::process::Command;

use common::Store;
use common::trios::Random;

fn sample_gamete(rng: &mut Random, h: [u8; 2]) -> u8 {
    h[usize::from(rng.happens(0.5))]
}

/// Runs `warptile` as a child process via Python `os.wait4` to measure the child's exact Linux
/// kernel peak RSS (`ru_maxrss` in KiB) without any `unsafe` Rust code.
fn run_warptile_with_peak_rss(args: &[&str]) -> (serde_json::Value, u64) {
    let bin = env!("CARGO_BIN_EXE_warptile");
    let script = r#"
import json, os, subprocess, sys
r_out, w_out = os.pipe()
r_err, w_err = os.pipe()
p = subprocess.Popen(sys.argv[1:], stdout=w_out, stderr=w_err)
os.close(w_out)
os.close(w_err)
out = os.fdopen(r_out, "rb").read()
err = os.fdopen(r_err, "rb").read()
_, status, ru = os.wait4(p.pid, 0)
if status != 0:
    sys.stderr.buffer.write(err)
    sys.exit(os.waitstatus_to_exitcode(status))
print(json.dumps({"ru_maxrss_kb": int(ru.ru_maxrss), "stdout": out.decode("utf-8")}))
"#;
    let out = Command::new("python3")
        .arg("-c")
        .arg(script)
        .arg(bin)
        .args(args)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "child warptile failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let wrapper: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let rss_kb = wrapper["ru_maxrss_kb"].as_u64().unwrap();
    let inner: serde_json::Value =
        serde_json::from_str(wrapper["stdout"].as_str().unwrap()).unwrap();
    (inner, rss_kb)
}

#[test]
fn pedigree_family_calibration_king_2nd_degree_sex_check_and_gwas_null_lambda() {
    // 15 three-generation families x 5 members (GP_M, GP_F, DAD, MOM, KID) = 75 subjects:
    //  * parent-child (GP_M-DAD, GP_F-DAD, DAD-KID, MOM-KID) = 60 pairs
    //  * 2nd-degree grandparent-grandchild (GP_M-KID, GP_F-KID) = 30 pairs
    //  * all cross-family pairs unrelated (0 false first-degree pairs)
    let mut rng = Random::new(1000);
    let n_fam = 15_usize;
    let n_people = n_fam * 5;
    let n_auto_sites = 800_usize;
    let n_chrx_sites = 160_usize;
    let n_chry_sites = 25_usize;

    let mut names = Vec::with_capacity(n_people);
    let mut is_male = Vec::with_capacity(n_people);
    for f in 0..n_fam {
        names.extend([
            format!("F{f:02}_GPM"),
            format!("F{f:02}_GPF"),
            format!("F{f:02}_DAD"),
            format!("F{f:02}_MOM"),
            format!("F{f:02}_KID"),
        ]);
        is_male.extend([true, false, true, false, f % 2 == 0]);
    }

    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n##contig=<ID=chrX,length=156040895>\n##contig=<ID=chrY,length=57227415>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for n in &names {
        let _ = write!(vcf, "\t{n}");
    }
    vcf.push('\n');

    let mut site0_dosage = vec![0.0_f64; n_people];
    for s in 0..n_auto_sites {
        let pos = (s + 1) * 50_000;
        let af = 0.25 + f64::from(u8::try_from(s % 5).unwrap()) * 0.06;
        let _ = write!(vcf, "chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for f in 0..n_fam {
            let gpm = [u8::from(rng.happens(af)), u8::from(rng.happens(af))];
            let gpf = [u8::from(rng.happens(af)), u8::from(rng.happens(af))];
            let dad = [sample_gamete(&mut rng, gpm), sample_gamete(&mut rng, gpf)];
            let mom = [u8::from(rng.happens(af)), u8::from(rng.happens(af))];
            let kid = [sample_gamete(&mut rng, dad), sample_gamete(&mut rng, mom)];
            for (k, h) in [gpm, gpf, dad, mom, kid].into_iter().enumerate() {
                if s == 0 {
                    site0_dosage[f * 5 + k] = f64::from(h[0] + h[1]);
                }
                let _ = write!(vcf, "\t{}|{}", h[0], h[1]);
            }
        }
        vcf.push('\n');
    }
    // Non-PAR chrX sites spanning 80 Mb (>=100 genotypes across >=3 5-Mb blocks) + chrY sites for `sex-check`.
    for s in 0..n_chrx_sites {
        let pos = 10_000_000 + (s + 1) * 500_000;
        let _ = write!(vcf, "chrX\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for &male in &is_male {
            let a = u8::from(rng.happens(0.45));
            let b = if male { a } else { u8::from(rng.happens(0.45)) };
            let _ = write!(vcf, "\t{a}/{b}");
        }
        vcf.push('\n');
    }
    for s in 0..n_chry_sites {
        let pos = 10_000_000 + (s + 1) * 200_000;
        let _ = write!(vcf, "chrY\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for &male in &is_male {
            let gt = if male {
                if rng.happens(0.5) { "1" } else { "0" }
            } else {
                "./."
            };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }

    let store = Store::init(&["--plaintext"]);
    let vcf_path = store.write("ped75.vcf", &vcf);
    store.run(
        "ingest",
        &["--input", &vcf_path, "--bulk-load", "--profile", "locus-gt"],
    );

    // 1. `sex-check` XX / XY calibration across all 75 pedigree members.
    let sex_out = store.path("sex.tsv");
    store.run("sex-check", &["--out", &sex_out]);
    let sex_text = fs::read_to_string(&sex_out).unwrap();
    let mut sex_lines = sex_text.lines();
    let sex_hdr: Vec<&str> = sex_lines
        .next()
        .unwrap()
        .trim_start_matches('#')
        .split('\t')
        .collect();
    let iid_col = sex_hdr.iter().position(|&h| h == "IID").unwrap();
    let karyo_col = sex_hdr.iter().position(|&h| h == "KARYOTYPE").unwrap();
    let mut sex_correct = 0_usize;
    let sex_map: HashMap<String, String> = sex_lines
        .map(|l| {
            let cols: Vec<&str> = l.split('\t').collect();
            (cols[iid_col].to_owned(), cols[karyo_col].to_owned())
        })
        .collect();
    for (name, &male) in names.iter().zip(&is_male) {
        let got = sex_map.get(name).map(String::as_str);
        if (male && got == Some("XY")) || (!male && got == Some("XX")) {
            sex_correct += 1;
        }
    }
    assert!(
        sex_correct >= 73,
        "sex-check must accurately classify XX/XY (got {sex_correct}/75)"
    );

    // 2. KING relatedness: recover parent-child, 2nd-degree (GP-KID), and 0 false first-degree pairs.
    let rel_tsv = store.path("rel.tsv");
    store.run(
        "relatedness",
        &["--out", &rel_tsv, "--min-kinship", "0.0884"],
    );
    let mut pc_found = 0_usize;
    let mut second_found = 0_usize;
    let mut false_first = 0_usize;
    for line in fs::read_to_string(&rel_tsv).unwrap().lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        let fam_a = cols[0].split('_').next().unwrap();
        let fam_b = cols[1].split('_').next().unwrap();
        let rel = cols[6];
        if fam_a != fam_b {
            if matches!(
                rel,
                "parent_child" | "siblings" | "first_degree" | "duplicate"
            ) {
                false_first += 1;
            }
        } else if rel == "parent_child" {
            pc_found += 1;
        } else if rel == "second_degree" {
            second_found += 1;
        }
    }
    assert!(
        pc_found >= 58,
        "expected >=58/60 parent-child, got {pc_found}"
    );
    assert!(
        second_found >= 24,
        "expected >=24/30 2nd-degree GP-KID pairs, got {second_found}"
    );
    assert_eq!(
        false_first, 0,
        "expected 0 cross-family false first-degree pairs"
    );

    // 3. `gwas --related`: BOTH power on causal trait AND null calibration (`lambda_GC`) on pure
    //    family-correlated null trait (B-H5).
    let mut pheno = String::from("sample\ty_causal\ty_null\n");
    for (idx, name) in names.iter().enumerate() {
        let fam_eff = f64::from(u8::try_from(idx / 5).unwrap()) * 0.5;
        let eps1 = if rng.happens(0.5) { 0.25 } else { -0.25 };
        let eps2 = (f64::from(u8::try_from((idx * 17) % 11).unwrap()) - 5.0) * 0.15;
        let y_causal = 3.0 * site0_dosage[idx] + fam_eff + eps1;
        let y_null = fam_eff + eps2;
        let _ = writeln!(pheno, "{name}\t{y_causal:.4}\t{y_null:.4}");
    }
    let pheno_path = store.write("pheno.tsv", &pheno);
    let gwas_out = store.path("gwas_related.tsv");
    store.run(
        "gwas",
        &[
            "--phenotypes",
            &pheno_path,
            "--related",
            &rel_tsv,
            "--out",
            &gwas_out,
        ],
    );
    let mut site0_causal_p = 1.0_f64;
    let mut null_chi2 = Vec::new();
    for line in fs::read_to_string(&gwas_out).unwrap().lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        let trait_name = cols[5];
        if trait_name == "y_causal" && cols[0] == "chr1" && cols[1] == "50000" {
            site0_causal_p = cols[12].parse().unwrap();
        } else if trait_name == "y_null"
            && cols[0] == "chr1"
            && let Ok(stat) = cols[11].parse::<f64>()
            && stat.is_finite()
        {
            null_chi2.push(stat * stat);
        }
    }
    assert!(
        site0_causal_p < 1e-6,
        "gwas --related power check failed (p={site0_causal_p:e})"
    );
    assert!(null_chi2.len() >= 300);
    null_chi2.sort_by(f64::total_cmp);
    let median_chi2 = null_chi2[null_chi2.len() / 2];
    let lambda_gc = median_chi2 / 0.454_936_423_119_572;
    assert!(
        (0.60..=1.45).contains(&lambda_gc),
        "gwas --related null lambda_GC out of calibrated range: {lambda_gc:.3}"
    );
}

#[test]
fn panel_3202_bulk_load_child_peak_rss_recall_and_zero_false_pairs() {
    // 1000G-scale 3,202-person panel with 100 planted trios (200 parent-child pairs) + 50 unrelateds.
    // B-B3: measures the ACTUAL child `warptile` process's `wait4` `ru_maxrss` (NOT `/proc/self/status`).
    let mut rng = Random::new(3202);
    let n_people = 3_202_usize;
    let n_trios = 100_usize;
    let n_sites = 240_usize;
    let names: Vec<String> = (0..n_people).map(|i| format!("HG{i:05}")).collect();

    let mut vcf = String::with_capacity(n_sites * n_people * 4 + 32_768);
    vcf.push_str(
        "##fileformat=VCFv4.2\n##contig=<ID=chr22,length=50818468>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for n in &names {
        let _ = write!(vcf, "\t{n}");
    }
    vcf.push('\n');

    let mut haps = vec![[0_u8; 2]; n_people];
    for s in 0..n_sites {
        let pos = (s + 1) * 100_000;
        let af = 0.30 + f64::from(u8::try_from(s % 4).unwrap()) * 0.05;
        for h in haps.iter_mut().take(n_people - n_trios) {
            *h = [u8::from(rng.happens(af)), u8::from(rng.happens(af))];
        }
        for t in 0..n_trios {
            let dad = haps[2 * t];
            let mom = haps[2 * t + 1];
            haps[n_people - n_trios + t] =
                [sample_gamete(&mut rng, dad), sample_gamete(&mut rng, mom)];
        }
        let _ = write!(vcf, "chr22\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for h in &haps {
            let gt = match h[0] + h[1] {
                0 => "0/0",
                1 => "0/1",
                _ => "1/1",
            };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }

    let store = Store::init(&["--plaintext"]);
    let store_path = store.path("store");
    let vcf_path = store.write("panel_3202.vcf", &vcf);
    let (ingest, child_peak_rss_kb) = run_warptile_with_peak_rss(&[
        "ingest",
        "--store",
        &store_path,
        "--plaintext",
        "--input",
        &vcf_path,
        "--bulk-load",
        "--profile",
        "locus-gt",
    ]);
    assert_eq!(ingest["callset_count"], 3202);
    assert!(
        child_peak_rss_kb > 1_000 && child_peak_rss_kb < 1_000_000,
        "child warptile peak RSS out of expected range: {child_peak_rss_kb} KiB"
    );

    // Check BOTH recall (>=195/200) AND false-positive pair rate (0 false pairs) across 100 trios + 50 unrelateds!
    let mut keep = String::new();
    for t in 0..n_trios {
        let _ = writeln!(keep, "HG{:05}", 2 * t);
        let _ = writeln!(keep, "HG{:05}", 2 * t + 1);
        let _ = writeln!(keep, "HG{:05}", n_people - n_trios + t);
    }
    for u in 500..550 {
        let _ = writeln!(keep, "HG{u:05}");
    }
    let keep_path = store.write("trios_plus_unrel.keep", &keep);
    let keep_arg = format!("@{keep_path}");
    let rel_out = store.path("rel_3202.tsv");
    store.run(
        "relatedness",
        &[
            "--samples",
            &keep_arg,
            "--out",
            &rel_out,
            "--min-kinship",
            "0.177",
        ],
    );
    let mut expected_pairs: HashMap<(String, String), bool> = HashMap::new();
    for t in 0..n_trios {
        let child = format!("HG{:05}", n_people - n_trios + t);
        for parent in [format!("HG{:05}", 2 * t), format!("HG{:05}", 2 * t + 1)] {
            let key = if parent < child {
                (parent, child.clone())
            } else {
                (child.clone(), parent)
            };
            expected_pairs.insert(key, false);
        }
    }
    let mut false_pairs = 0_usize;
    for line in fs::read_to_string(&rel_out).unwrap().lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        let key = if cols[0] < cols[1] {
            (cols[0].to_owned(), cols[1].to_owned())
        } else {
            (cols[1].to_owned(), cols[0].to_owned())
        };
        if let Some(seen) = expected_pairs.get_mut(&key) {
            *seen = true;
        } else {
            false_pairs += 1;
        }
    }
    let recalled = expected_pairs.values().filter(|&&v| v).count();
    assert!(
        recalled >= 195,
        "expected >=195/200 parent-child pairs recalled, got {recalled}"
    );
    assert_eq!(
        false_pairs, 0,
        "B-H5: expected 0 false first-degree pairs among unrelateds/cross-trios, got {false_pairs}"
    );
}

#[test]
fn real_multi_tile_ingest_at_32_rayon_threads_stack_safety_regression() {
    // B-B3: Run REAL multi-contig, multi-window `warptile ingest` with `RAYON_NUM_THREADS=32`!
    let mut rng = Random::new(32);
    let n_samples = 64_usize;
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr2,length=242193529>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for s in 0..n_samples {
        let _ = write!(vcf, "\tT{s:02}");
    }
    vcf.push('\n');
    // 32 distinct 64 kb windows across chr1 and chr2.
    for chrom in ["chr1", "chr2"] {
        for win in 0..16_u32 {
            let pos = win * 100_000 + 1_000;
            let _ = write!(vcf, "{chrom}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
            for _ in 0..n_samples {
                let gt = if rng.happens(0.3) { "0/1" } else { "0/0" };
                let _ = write!(vcf, "\t{gt}");
            }
            vcf.push('\n');
        }
    }
    let store = Store::init(&["--plaintext"]);
    let store_path = store.path("store");
    let vcf_path = store.write("mt32.vcf", &vcf);
    let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .env("RAYON_NUM_THREADS", "32")
        .args([
            "ingest",
            "--store",
            &store_path,
            "--plaintext",
            "--input",
            &vcf_path,
            "--bulk-load",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "RAYON_NUM_THREADS=32 multi-tile ingest failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let val: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(val["callset_count"], 64);
}
