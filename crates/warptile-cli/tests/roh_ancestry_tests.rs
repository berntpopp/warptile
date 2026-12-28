//! Integration tests for #43 (ROH `F_ROH`, exome LD weighting, short runs) and #46 (ancestry
//! `GRCh37` `b37`/`hg19` harmonization, sparse exome/array parity & admixed guard, neighbouring
//! population hierarchical calibration).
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
use common::trios::{Random, cohort, sexes};
use warptile_catalog::{AncestryModel, AncestryReference};

#[test]
fn roh_f_roh_column_short_run_and_exome_ld_weighting() {
    let mut rng = Random::new(42);
    let persons = 40_usize;
    let names: Vec<String> = (0..persons).map(|i| format!("S{i:02}")).collect();
    let sex_str = names
        .iter()
        .map(|n| format!("{n}:F"))
        .collect::<Vec<_>>()
        .join(" ");

    // Simulate a 20 Mb chr1 with:
    //  1) A true planted 700 kb short ROH in S00 (4.0 Mb..4.7 Mb).
    //  2) A false-positive trap in S01: 4 tightly-linked exon clusters across 1.2 Mb (12.0..13.2 Mb)
    //     where SNPs within each 2 kb exon are in perfect LD (r^2 = 1.0) across the cohort, and
    //     S01 happens to be homozygous for the shared haplotype block!
    let mut lines = Vec::new();
    let mut positions = Vec::new();
    // Even background every 20 kb from 0.2 Mb to 20 Mb.
    for k in 10..=1000_u32 {
        positions.push((k * 20_000, None::<usize>));
    }
    // Exon clusters in perfect LD (10 sites per 1 kb exon, 6 exons across 1.2 Mb).
    for exon in 0..6_u32 {
        let base = 12_000_000 + exon * 200_000;
        for s in 1..=10_u32 {
            positions.push((base + s * 100, Some(exon as usize)));
        }
    }
    positions.sort_unstable_by_key(|&(p, _)| p);
    positions.dedup_by_key(|p| p.0);

    // Pre-draw one correlated haplotype per exon across the 40 subjects so exon SNPs have r^2 = 1.0.
    let mut exon_gts: Vec<Vec<&'static str>> = Vec::new();
    for _ in 0..6 {
        let mut row = Vec::with_capacity(persons);
        for p in 0..persons {
            if p == 1 {
                row.push("1/1");
            } else {
                let a = u8::from(rng.happens(0.35));
                let b = u8::from(rng.happens(0.35));
                row.push(match a + b {
                    0 => "0/0",
                    1 => "0/1",
                    _ => "1/1",
                });
            }
        }
        exon_gts.push(row);
    }

    for (pos, exon_id) in positions {
        let calls: Vec<&'static str> = if let Some(ex) = exon_id {
            exon_gts[ex].clone()
        } else {
            (0..persons)
                .map(|p| {
                    let a = u8::from(rng.happens(0.35));
                    let mut b = u8::from(rng.happens(0.35));
                    if p == 0 && (4_000_000..=4_700_000).contains(&pos) {
                        b = a;
                    }
                    match a + b {
                        0 => "0/0",
                        1 => "0/1",
                        _ => "1/1",
                    }
                })
                .collect()
        };
        lines.push(format!("chr1 {pos} A G GT {}", calls.join(" ")));
    }

    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("roh_ld.vcf", &cohort(&names.join(" "), &lines));
    let map = store.write("roh_ld.sex", &sexes(&sex_str));
    store.run("ingest", &["--input", &vcf, "--samples", &map]);

    // 1. Short-run preset recovers the 700 kb planted run in S00 and computes F_ROH in `--totals`.
    let out_short = store.path("short.tsv");
    let tot_short = store.path("short_totals.tsv");
    let status_short = store.run(
        "roh",
        &[
            "--preset",
            "short-run",
            "--out",
            &out_short,
            "--totals",
            &tot_short,
        ],
    );
    assert!(
        status_short["mean_ld_weight"].as_f64().unwrap() < 0.99,
        "LD weighting must downweight tightly linked exon sites: {status_short}"
    );
    let short_runs = fs::read_to_string(&out_short).unwrap();
    assert!(
        short_runs.lines().any(|l| l.starts_with("S00\tchr1\t")),
        "short-run preset should recover 700 kb planted run in S00: {short_runs}"
    );

    let totals_text = fs::read_to_string(&tot_short).unwrap();
    assert_eq!(
        totals_text.lines().next().unwrap(),
        "SAMPLE\tRUNS\tLENGTH\tLONGEST\tAUTOSOMAL_LENGTH\tF_ROH"
    );
    let s00_row: Vec<&str> = totals_text
        .lines()
        .find(|l| l.starts_with("S00\t"))
        .unwrap()
        .split('\t')
        .collect();
    let f_roh: f64 = s00_row[5].parse().unwrap();
    // 700 kb / ~19.8 Mb ~ 0.035.
    assert!(
        (0.02..=0.06).contains(&f_roh),
        "unexpected F_ROH for 700 kb run on 20 Mb chr1: {f_roh} ({s00_row:?})"
    );

    // 2. Explicit `--autosome-length` override updates F_ROH deterministically.
    let tot_override = store.path("override_totals.tsv");
    store.run(
        "roh",
        &[
            "--preset",
            "short-run",
            "--autosome-length",
            "100000000",
            "--out",
            &out_short,
            "--totals",
            &tot_override,
        ],
    );
    let ov_text = fs::read_to_string(&tot_override).unwrap();
    let s00_ov: Vec<&str> = ov_text
        .lines()
        .find(|l| l.starts_with("S00\t"))
        .unwrap()
        .split('\t')
        .collect();
    let f_roh_ov: f64 = s00_ov[5].parse().unwrap();
    assert!(
        (0.004..=0.012).contains(&f_roh_ov),
        "expected F_ROH ~ 0.007 with 100 Mb override, got {f_roh_ov}"
    );

    // 3. Exome LD weighting lowers PHRED quality / false positives on linked exon clusters vs un-weighted.
    let out_no_ld = store.path("exome_nold.tsv");
    let out_with_ld = store.path("exome_ld.tsv");
    store.run(
        "roh",
        &[
            "--preset",
            "exome",
            "--ld-window-bp",
            "0",
            "--out",
            &out_no_ld,
        ],
    );
    let st_ld = store.run("roh", &["--preset", "exome", "--out", &out_with_ld]);
    assert!(st_ld["mean_ld_weight"].as_f64().unwrap() < 0.99);
    let q_nold: f64 = fs::read_to_string(&out_no_ld)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("S01\t"))
        .filter_map(|l| l.rsplit('\t').next()?.parse::<f64>().ok())
        .sum();
    let q_ld: f64 = fs::read_to_string(&out_with_ld)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("S01\t"))
        .filter_map(|l| l.rsplit('\t').next()?.parse::<f64>().ok())
        .sum();
    assert!(
        q_ld <= q_nold,
        "LD weighting must not inflate false-positive linked-exon evidence (ld={q_ld}, nold={q_nold})"
    );
}

#[test]
fn ancestry_hierarchical_neighbour_calibration_tempers_overconfidence() {
    // Two superpopulations: EUR (with closely overlapping neighbours GBR and CEU, separated by 0.8 SD)
    // and EAS (well separated at +20).
    let mut raw: Vec<(&str, &str, [f64; 2])> = Vec::new();
    for i in 0..20 {
        let off = f64::from(i - 10) * 0.25;
        let y = f64::from((i % 5) - 2) * 0.4;
        raw.push(("EUR", "GBR", [off, y]));
        raw.push(("EUR", "CEU", [0.7 + off, y + 0.15]));
        raw.push(("EAS", "CHB", [20.0 + off, y]));
    }
    let refs: Vec<AncestryReference<'_>> = raw
        .iter()
        .map(|(g, p, s)| AncestryReference {
            group: g,
            population: p,
            scores: s,
        })
        .collect();
    let model = AncestryModel::new(&refs, 2).unwrap();

    // A sample sitting near CEU/GBR overlap boundary (x = 1.4).
    let hier = model.place_hierarchical(&[1.4, 0.0], &[0.0, 0.0]).unwrap();
    let flat_max = hier
        .flat
        .populations
        .iter()
        .copied()
        .fold(0.0_f64, f64::max);
    let hier_max = hier.populations.iter().copied().fold(0.0_f64, f64::max);
    // Superpopulation probability stays ~1.0 EUR, while overconfident neighbour probability is tempered!
    assert!(hier.flat.groups[1] > 0.999);
    assert!(
        hier_max < flat_max,
        "hierarchical model should temper overconfident neighbour prob (hier={hier_max:.4} vs flat={flat_max:.4})"
    );
    assert!(hier.neighbour_population.is_some());
    assert!(hier.separation_ratio > 5.0);

    // An admixed sample halfway between EUR and EAS (x = 10.0) has separation_ratio near 1.0!
    let admixed = model
        .place_hierarchical(&[10.0, 0.0], &[25.0, 25.0])
        .unwrap();
    assert!(
        admixed.separation_ratio < 1.35,
        "admixed sample should have low separation ratio: {}",
        admixed.separation_ratio
    );
}

#[test]
fn ancestry_grch37_b37_hg19_harmonization_and_sparse_array_admixed_guard() {
    let mut rng = Random::new(77);
    let n_sites = 300_usize;
    let n_per_pop = 25_usize;
    let n_people = n_per_pop * 2;
    let people: Vec<String> = (0..n_people).map(|i| format!("REF{i:02}")).collect();

    // Build a GRCh37 (b37: contigs `1` and `2`, no `chr` prefix) reference store.
    let mut ref_vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=249250621>\n##contig=<ID=2,length=243199373>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for name in &people {
        let _ = write!(ref_vcf, "\t{name}");
    }
    ref_vcf.push('\n');

    let mut freqs = Vec::with_capacity(n_sites);
    for s in 0..n_sites {
        let f1 = if s % 2 == 0 { 0.80 } else { 0.20 };
        let f2 = 1.0 - f1;
        freqs.push((f1, f2));
        let chrom = if s < n_sites / 2 { "1" } else { "2" };
        let pos = (s % (n_sites / 2) + 1) * 100_000;
        let _ = write!(ref_vcf, "{chrom}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for p in 0..n_people {
            let f = if p < n_per_pop { f1 } else { f2 };
            let d = u8::from(rng.happens(f)) + u8::from(rng.happens(f));
            let gt = match d {
                0 => "0/0",
                1 => "0/1",
                _ => "1/1",
            };
            let _ = write!(ref_vcf, "\t{gt}");
        }
        ref_vcf.push('\n');
    }

    let ref_store = Store::init(&["--plaintext"]);
    let ref_vcf_path = ref_store.write("b37_ref.vcf", &ref_vcf);
    ref_store.run(
        "ingest",
        &["--input", &ref_vcf_path, "--coord-system", "GRCh37"],
    );
    let mut labels = String::from("sample\tancestry\tpopulation\n");
    for (i, name) in people.iter().enumerate() {
        let (grp, pop) = if i < n_per_pop {
            ("EUR", if i < 12 { "GBR" } else { "CEU" })
        } else {
            ("AFR", "YRI")
        };
        let _ = writeln!(labels, "{name}\t{grp}\t{pop}");
    }
    let labels_path = ref_store.write("labels.tsv", &labels);
    let loadings_path = ref_store.path("grch37_ref.tsv");
    let pcs_path = ref_store.path("pcs.tsv");
    ref_store.run(
        "pca",
        &[
            "--labels",
            &labels_path,
            "--loadings",
            &loadings_path,
            "--components",
            "3",
            "--indep-pairwise",
            "1kb",
            "1",
            "0.99",
            "--out",
            &pcs_path,
        ],
    );

    // Query store uses `hg19` coord-system alias AND `chr1`/`chr2` prefix (with only 15% of sites = sparse exome/array!).
    let mut q_vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=249250621>\n##contig=<ID=chr2,length=243199373>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tQ_EUR\tQ_AFR\tQ_ADMIX\n",
    );
    for (s, &(f1, f2)) in freqs.iter().enumerate() {
        // Odd stride (5) keeps balanced AF=0.80 / AF=0.20 sites (20% sparse exome/array subset).
        if s % 5 != 0 {
            continue;
        }
        let chrom = if s < n_sites / 2 { "chr1" } else { "chr2" };
        let pos = (s % (n_sites / 2) + 1) * 100_000;
        let draw =
            |f: f64, rng: &mut Random| match u8::from(rng.happens(f)) + u8::from(rng.happens(f)) {
                0 => "0/0",
                1 => "0/1",
                _ => "1/1",
            };
        let g_eur = draw(f1, &mut rng);
        let g_afr = draw(f2, &mut rng);
        let g_admix = match u8::from(rng.happens(f1)) + u8::from(rng.happens(f2)) {
            0 => "0/0",
            1 => "0/1",
            _ => "1/1",
        };
        let _ = writeln!(
            q_vcf,
            "{chrom}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t{g_eur}\t{g_afr}\t{g_admix}"
        );
    }

    let q_store = Store::init(&["--plaintext"]);
    let q_vcf_path = q_store.write("hg19_array.vcf", &q_vcf);
    q_store.run(
        "ingest",
        &["--input", &q_vcf_path, "--coord-system", "hg19"],
    );
    let out_anc = q_store.path("ancestry_hg19.tsv");
    q_store.run(
        "ancestry",
        &[
            "--reference",
            &loadings_path,
            "--hierarchical",
            "--assay",
            "array",
            "--out",
            &out_anc,
        ],
    );
    let rows: HashMap<String, Vec<String>> = fs::read_to_string(&out_anc)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let cols: Vec<String> = l.split('\t').map(ToOwned::to_owned).collect();
            (cols[0].clone(), cols)
        })
        .collect();
    assert_eq!(rows["Q_EUR"][1], "EUR", "{rows:?}");
    assert_eq!(rows["Q_AFR"][1], "AFR", "{rows:?}");
    assert_eq!(
        rows["Q_ADMIX"][1], "unassigned",
        "sparse array admixed guard must keep Q_ADMIX unassigned: {rows:?}"
    );

    // A GRCh38 store must still refuse the GRCh37 reference with a clear error.
    let grch38_store = Store::init(&["--plaintext"]);
    let grch38_vcf = grch38_store.write("hg38.vcf", &q_vcf);
    grch38_store.run(
        "ingest",
        &["--input", &grch38_vcf, "--coord-system", "GRCh38"],
    );
    let err = grch38_store.fail(
        "ancestry",
        &[
            "--reference",
            &loadings_path,
            "--out",
            &grch38_store.path("x.tsv"),
        ],
    );
    assert!(err.contains("GRCh37") && err.contains("GRCh38"), "{err}");
}
