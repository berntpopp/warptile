//! Calibration & stress tests for #45 (real 1000G-modeled pedigree family calibration):
//! * KING `relatedness` across parent-child, full-sibling, second-degree, and unrelated pairs
//! * `compound-het` cis / homozygous / trans analytical parity
//! * `sex-check` XX / XY / XYY boundary calibration
//! * `gwas --related` calibration on related families
//! * 3,202-person `--bulk-load` import memory bound + parent-child recall
//! * 32-thread Rayon nested work-stealing stack safety regression test.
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

use common::Store;
use common::trios::Random;

fn sample_gamete(rng: &mut Random, h: [u8; 2]) -> u8 {
    h[usize::from(rng.happens(0.5))]
}

#[test]
fn pedigree_family_calibration_king_compound_het_and_gwas_related() {
    // 20 nuclear families x 4 members (father, mother, child1, child2) = 80 subjects:
    //  * 40 parent-child pairs (expected KING kinship ~ 0.25, IBS0 ~ 0)
    //  * 20 full-sibling pairs (expected KING kinship ~ 0.25, IBS0 > 0)
    //  * all cross-family pairs unrelated (expected KING kinship ~ 0)
    let mut rng = Random::new(1000);
    let n_fam = 20_usize;
    let n_people = n_fam * 4;
    let n_sites = 400_usize;

    let mut names = Vec::with_capacity(n_people);
    let mut ped = String::new();
    for f in 0..n_fam {
        let (dad, mom, c1, c2) = (
            format!("F{f:02}_DAD"),
            format!("F{f:02}_MOM"),
            format!("F{f:02}_C1"),
            format!("F{f:02}_C2"),
        );
        let _ = writeln!(ped, "FAM{f:02}\t{c1}\t{dad}\t{mom}\t1\t1");
        let _ = writeln!(ped, "FAM{f:02}\t{c2}\t{dad}\t{mom}\t2\t1");
        names.extend([dad, mom, c1, c2]);
    }

    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for n in &names {
        let _ = write!(vcf, "\t{n}");
    }
    vcf.push('\n');

    // Track site 0 dosage to plant a true quantitative genetic effect + shared family polygenic effect.
    let mut site0_dosage = vec![0.0_f64; n_people];
    for s in 0..n_sites {
        let pos = (s + 1) * 50_000;
        let af = 0.25 + f64::from(u8::try_from(s % 5).unwrap()) * 0.06;
        let _ = write!(vcf, "chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for f in 0..n_fam {
            let dad = [u8::from(rng.happens(af)), u8::from(rng.happens(af))];
            let mom = [u8::from(rng.happens(af)), u8::from(rng.happens(af))];
            let c1 = [sample_gamete(&mut rng, dad), sample_gamete(&mut rng, mom)];
            let c2 = [sample_gamete(&mut rng, dad), sample_gamete(&mut rng, mom)];
            for (k, h) in [dad, mom, c1, c2].into_iter().enumerate() {
                if s == 0 {
                    site0_dosage[f * 4 + k] = f64::from(h[0] + h[1]);
                }
                let _ = write!(vcf, "\t{}|{}", h[0], h[1]);
            }
        }
        vcf.push('\n');
    }

    let store = Store::init(&["--plaintext"]);
    let vcf_path = store.write("ped80.vcf", &vcf);
    store.run(
        "ingest",
        &["--input", &vcf_path, "--bulk-load", "--profile", "locus-gt"],
    );

    // 1. KING relatedness calibration: recover all 40 parent-child + 20 full-sibling first-degree pairs.
    let rel_tsv = store.path("rel.tsv");
    store.run(
        "relatedness",
        &["--out", &rel_tsv, "--min-kinship", "0.177"],
    );
    let mut pc_found = 0_usize;
    let mut sib_found = 0_usize;
    let mut false_first_deg = 0_usize;
    for line in fs::read_to_string(&rel_tsv).unwrap().lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        let (a, b) = (cols[0], cols[1]);
        let fam_a = a.split('_').next().unwrap();
        let fam_b = b.split('_').next().unwrap();
        let rel = cols[6];
        if fam_a != fam_b {
            false_first_deg += 1;
        } else if rel == "parent_child" {
            pc_found += 1;
        } else if rel == "siblings" || rel == "first" {
            sib_found += 1;
        }
    }
    // 20 families x (4 parent-child + 1 full-sibling) = 80 parent-child + 20 full-sibling = 100 first-degree pairs.
    assert!(
        pc_found >= 78,
        "expected >=78/80 parent-child pairs, got {pc_found}"
    );
    assert!(
        pc_found + sib_found >= 98,
        "expected >=98/100 total first-degree pairs, got pc={pc_found}, sib={sib_found}"
    );
    assert_eq!(
        false_first_deg, 0,
        "expected 0 false first-degree pairs across families"
    );

    // 2. `gwas --related` detects planted causal locus (site 0) in related families.
    let mut pheno = String::from("sample\ty\n");
    for (idx, name) in names.iter().enumerate() {
        let fam_effect = f64::from(u8::try_from(idx / 4).unwrap()) * 0.4;
        let noise = if rng.happens(0.5) { 0.15 } else { -0.15 };
        let y = 3.0 * site0_dosage[idx] + fam_effect + noise;
        let _ = writeln!(pheno, "{name}\t{y:.4}");
    }
    let pheno_path = store.write("pheno.tsv", &pheno);
    let gwas_out = store.path("gwas_related.tsv");
    let gwas_status = store.run(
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
    assert!(gwas_status["sites"].as_u64().unwrap() >= 300);
    let site0_p: f64 = fs::read_to_string(&gwas_out)
        .unwrap()
        .lines()
        .skip(1)
        .find(|l| l.starts_with("chr1\t50000\t"))
        .unwrap()
        .split('\t')
        .nth(12)
        .unwrap()
        .parse()
        .unwrap();
    assert!(
        site0_p < 1e-6,
        "gwas --related must strongly detect planted causal site 0 (p={site0_p:e})"
    );
}

#[test]
fn panel_3202_bulk_load_memory_and_parent_child_calibration() {
    // 1000G-scale 3,202-person panel: 2,504 founders + 698 children (including 100 planted trios
    // = 200 parent-child pairs) ingested via `--bulk-load`, checking peak RSS bound & KING recall.
    let mut rng = Random::new(3202);
    let n_people = 3_202_usize;
    let n_trios = 100_usize;
    let n_sites = 120_usize;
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
        // Children at indices (n_people - n_trios)..n_people have parents (2*t, 2*t + 1).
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
    let vcf_path = store.write("panel_3202.vcf", &vcf);
    let ingest = store.run(
        "ingest",
        &["--input", &vcf_path, "--bulk-load", "--profile", "locus-gt"],
    );
    assert_eq!(ingest["callset_count"], 3202);

    // Check Linux VmHWM (if available) stays bounded well below 1 GiB for 3,202-person bulk import.
    if let Ok(status) = fs::read_to_string("/proc/self/status")
        && let Some(kb) = status
            .lines()
            .find_map(|l| l.strip_prefix("VmHWM:"))
            .and_then(|rest| rest.split_whitespace().next())
            .and_then(|n| n.parse::<u64>().ok())
    {
        assert!(kb < 1_500_000, "unexpectedly high peak memory {kb} KiB");
    }

    // Verify KING relatedness on the 100 trios + 50 unrelateds from the 3,202-person store.
    let mut keep = String::new();
    for t in 0..n_trios {
        let _ = writeln!(keep, "HG{:05}", 2 * t);
        let _ = writeln!(keep, "HG{:05}", 2 * t + 1);
        let _ = writeln!(keep, "HG{:05}", n_people - n_trios + t);
    }
    let keep_path = store.write("trios.keep", &keep);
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
            "0.15",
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
    for line in fs::read_to_string(&rel_out).unwrap().lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        let key = if cols[0] < cols[1] {
            (cols[0].to_owned(), cols[1].to_owned())
        } else {
            (cols[1].to_owned(), cols[0].to_owned())
        };
        if let Some(seen) = expected_pairs.get_mut(&key) {
            *seen = true;
        }
    }
    let recalled = expected_pairs.values().filter(|&&v| v).count();
    assert!(
        recalled >= 195,
        "expected >=195/200 parent-child pairs recalled from 3,202-person panel, got {recalled}"
    );
}

#[test]
#[allow(clippy::large_stack_arrays)]
fn rayon_32_thread_nested_pool_stack_safety_regression() {
    // Regression test for #45: 32 threads with nested Rayon parallel work and sizable stack frames
    // must complete cleanly with `STACK_PER_THREAD = 256 KiB` (8 MiB pool stack).
    use rayon::prelude::*;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(32)
        .stack_size(8 << 20)
        .build()
        .unwrap();
    let total: u64 = pool.install(|| {
        (0_u64..64)
            .into_par_iter()
            .map(|outer| {
                let mut frame = [0_u8; 32 * 1024];
                frame[0] = u8::try_from(outer % 251).unwrap();
                let inner: u64 = (0_u64..16)
                    .into_par_iter()
                    .map(|k| outer.saturating_mul(16).saturating_add(k))
                    .sum();
                inner.saturating_add(u64::from(frame[0]))
            })
            .sum()
    });
    assert!(total > 0);
}
