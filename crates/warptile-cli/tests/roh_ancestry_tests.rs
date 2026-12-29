//! Integration tests for #43 (ROH `F_ROH`, store-wide LD weighting invariance, short runs,
//! parameter validation) and #46 (ancestry `GRCh37` `b37`/`hg19` harmonization, LOO-calibrated
//! neighbouring populations keeping well-separated siblings sharp, sparse array sensitivity +
//! admixed rejection).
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
use warptile_analytics::{AncestryModel, AncestryReference};

#[test]
fn roh_f_roh_store_wide_ld_invariance_and_strict_linked_exon_downweighting() {
    let mut rng = Random::new(42);
    let persons = 40_usize;
    let names: Vec<String> = (0..persons).map(|i| format!("S{i:02}")).collect();
    let sex_str = names
        .iter()
        .map(|n| format!("{n}:F"))
        .collect::<Vec<_>>()
        .join(" ");

    // Simulate a 20 Mb chr1 with:
    //  1) True planted 700 kb short ROH in S00 (4.0 Mb..4.7 Mb, unlinked sites).
    //  2) Linked-exon cluster ROH in S01 (12.0..13.2 Mb): 12 dense exons with 10 SNPs each in
    //     perfect LD (r^2 = 1.0) across the cohort, all homozygous in S01!
    let mut lines = Vec::new();
    let mut positions = Vec::new();
    for k in 10..=1000_u32 {
        positions.push((k * 20_000, None::<usize>));
    }
    for exon in 0..12_u32 {
        let base = 12_000_000 + exon * 100_000;
        for s in 1..=10_u32 {
            positions.push((base + s * 100, Some(exon as usize)));
        }
    }
    positions.sort_unstable_by_key(|&(p, _)| p);
    positions.dedup_by_key(|p| p.0);

    let mut exon_gts: Vec<Vec<&'static str>> = Vec::new();
    for _ in 0..12 {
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
                    if (p == 0 && (4_000_000..=4_700_000).contains(&pos))
                        || (p == 1 && (12_000_000..=13_200_000).contains(&pos))
                    {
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

    // 1. Short-run preset recovers 700 kb planted run in S00 and computes F_ROH.
    let out_short = store.path("short.tsv");
    let tot_short = store.path("short_totals.tsv");
    let st_short = store.run(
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
    assert!(st_short["mean_ld_weight"].as_f64().unwrap() < 0.99);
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
    assert!((0.02..=0.06).contains(&f_roh), "unexpected F_ROH: {f_roh}");

    // B-M1: `--autosome-length 0` and too-small `--autosome-length` must fail closed.
    let _ = store.fail(
        "roh",
        &[
            "--preset",
            "short-run",
            "--autosome-length",
            "0",
            "--out",
            &out_short,
            "--totals",
            &tot_short,
        ],
    );
    let _ = store.fail(
        "roh",
        &[
            "--preset",
            "short-run",
            "--autosome-length",
            "1000",
            "--out",
            &out_short,
            "--totals",
            &tot_short,
        ],
    );

    // 2. B-M4: Non-vacuous LD test: linked-exon ROH in S01 has strictly lower quality with LD
    //    weighting (`q_nold > 0.0 && q_ld < q_nold`), while unlinked S00 stays stable!
    let out_nold = store.path("exome_nold.tsv");
    let out_ld = store.path("exome_ld.tsv");
    store.run(
        "roh",
        &[
            "--preset",
            "exome",
            "--ld-window-bp",
            "0",
            "--out",
            &out_nold,
        ],
    );
    store.run("roh", &["--preset", "exome", "--out", &out_ld]);
    let quality_of = |path: &str, sample: &str| -> f64 {
        fs::read_to_string(path)
            .unwrap()
            .lines()
            .filter(|l| l.starts_with(&format!("{sample}\t")))
            .filter_map(|l| l.rsplit('\t').next()?.parse::<f64>().ok())
            .sum()
    };
    let q_s01_nold = quality_of(&out_nold, "S01");
    let q_s01_ld = quality_of(&out_ld, "S01");
    assert!(
        q_s01_nold > 50.0 && q_s01_ld < q_s01_nold * 0.7,
        "B-M4: LD weighting must substantially downweight linked-exon cluster (nold={q_s01_nold}, ld={q_s01_ld})"
    );

    // 3. B-B2: Single-sample `--samples S01` MUST produce identical LD-weighted ROH quality as full
    //    cohort (store-wide cohort panel invariance!).
    let out_s01_only = store.path("exome_s01_only.tsv");
    store.run(
        "roh",
        &[
            "--preset",
            "exome",
            "--samples",
            "S01",
            "--out",
            &out_s01_only,
        ],
    );
    let q_s01_subset = quality_of(&out_s01_only, "S01");
    assert!(
        (q_s01_subset - q_s01_ld).abs() < 1e-6,
        "B-B2: single-sample ROH with LD must match full-cohort LD (subset={q_s01_subset}, full={q_s01_ld})"
    );
}

#[test]
fn ancestry_loo_hierarchical_tempers_overlap_while_keeping_separated_siblings_sharp() {
    // Realistic 1000G-scale reference (60 people/pop): EUR has closely overlapping, wider-variance
    // GBR/CEU PLUS tight well-separated FIN (-10.0); EAS has tight CHB (+20.0), AFR tight YRI (-25.0).
    // Because `SHARED` shrinks GBR/CEU's wider covariance toward the tighter pooled covariance,
    // flat Student-t is genuinely overconfident on overlapping GBR/CEU.
    // H9: exact rank-1 LOO calibration must temper GBR/CEU, keep FIN sharp (tau==1.0, p>0.99),
    // stay continuous across the boundary, and strictly improve held-out test-set NLL!
    let mut raw: Vec<(&str, &str, [f64; 2])> = Vec::new();
    let mut rng = Random::new(2026);
    let draw_gauss = |rng: &mut Random, sd: f64| -> f64 {
        let mut s = 0.0_f64;
        for _ in 0..12 {
            s += f64::from(u8::from(rng.happens(0.5))) - 0.5;
        }
        s * (sd / 1.732_050_8)
    };
    for _ in 0..60 {
        let gx = draw_gauss(&mut rng, 1.3);
        let gy = draw_gauss(&mut rng, 0.35);
        let cx = 1.2 + draw_gauss(&mut rng, 1.3);
        let cy = draw_gauss(&mut rng, 0.35);
        let fx = -10.0 + draw_gauss(&mut rng, 0.25);
        let fy = draw_gauss(&mut rng, 0.25);
        let ex = 20.0 + draw_gauss(&mut rng, 0.25);
        let ey = draw_gauss(&mut rng, 0.25);
        let ax = -25.0 + draw_gauss(&mut rng, 0.25);
        let ay = draw_gauss(&mut rng, 0.25);
        raw.push(("EUR", "GBR", [gx, gy]));
        raw.push(("EUR", "CEU", [cx, cy]));
        raw.push(("EUR", "FIN", [fx, fy]));
        raw.push(("EAS", "CHB", [ex, ey]));
        raw.push(("AFR", "YRI", [ax, ay]));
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

    let gbr_idx = model.populations.iter().position(|p| p == "GBR").unwrap();
    let ceu_idx = model.populations.iter().position(|p| p == "CEU").unwrap();
    let fin_idx = model.populations.iter().position(|p| p == "FIN").unwrap();
    let chb_idx = model.populations.iter().position(|p| p == "CHB").unwrap();
    assert!(
        model.population_temperature(gbr_idx) > 1.0
            && (model.population_temperature(gbr_idx) - model.population_temperature(ceu_idx))
                .abs()
                < 1e-12,
        "EUR superpopulation with overlapping GBR/CEU must share calibrated tau > 1.0 (gbr={}, ceu={})",
        model.population_temperature(gbr_idx),
        model.population_temperature(ceu_idx)
    );
    assert!(
        (model.population_temperature(chb_idx) - 1.0).abs() < 1e-9,
        "non-overlapping EAS must keep tau == 1.0, got {}",
        model.population_temperature(chb_idx)
    );

    let overlap = model.place_hierarchical(&[1.1, 0.0], &[0.0, 0.0]).unwrap();
    let flat_max = overlap
        .flat
        .populations
        .iter()
        .copied()
        .fold(0.0_f64, f64::max);
    let hier_max = overlap.populations.iter().copied().fold(0.0_f64, f64::max);
    assert!(
        hier_max < flat_max,
        "hier={hier_max:.4} vs flat={flat_max:.4}"
    );

    // Well-separated FIN stays sharp >= 0.99!
    let fin_place = model
        .place_hierarchical(&[-10.0, 0.0], &[0.0, 0.0])
        .unwrap();
    assert!(
        fin_place.populations[fin_idx] > 0.99,
        "B-H3: well-separated FIN must stay >= 0.99, got {}",
        fin_place.populations[fin_idx]
    );

    // H9: Verify continuous transition across GBR<->CEU boundary (zero jump) AND strictly better
    // held-out test-set NLL on 300 fresh samples drawn from the same distribution!
    let p_left = model
        .place_hierarchical(&[0.599, 0.0], &[0.0, 0.0])
        .unwrap();
    let p_right = model
        .place_hierarchical(&[0.601, 0.0], &[0.0, 0.0])
        .unwrap();
    assert!(
        (p_left.populations[gbr_idx] - p_right.populations[gbr_idx]).abs() < 0.01,
        "H9: probabilities must be continuous across boundary (left={}, right={})",
        p_left.populations[gbr_idx],
        p_right.populations[gbr_idx]
    );
    let mut flat_nll = 0.0_f64;
    let mut hier_nll = 0.0_f64;
    for _ in 0..100 {
        let pts = [
            (
                gbr_idx,
                [draw_gauss(&mut rng, 1.3), draw_gauss(&mut rng, 0.35)],
            ),
            (
                ceu_idx,
                [1.2 + draw_gauss(&mut rng, 1.3), draw_gauss(&mut rng, 0.35)],
            ),
            (
                fin_idx,
                [
                    -10.0 + draw_gauss(&mut rng, 0.25),
                    draw_gauss(&mut rng, 0.25),
                ],
            ),
        ];
        for (true_idx, pt) in pts {
            let h = model.place_hierarchical(&pt, &[0.0, 0.0]).unwrap();
            flat_nll -= h.flat.populations[true_idx].max(1e-12).ln();
            hier_nll -= h.populations[true_idx].max(1e-12).ln();
        }
    }
    assert!(
        hier_nll < flat_nll,
        "H9: held-out NLL must strictly improve (hier={hier_nll:.3} vs flat={flat_nll:.3})"
    );
}

#[test]
fn ancestry_grch37_harmonization_sparse_sensitivity_and_admixed_rejection() {
    let mut rng = Random::new(77);
    let n_sites = 1_200_usize;
    let n_per_pop = 25_usize;
    let n_people = n_per_pop * 2;
    let people: Vec<String> = (0..n_people).map(|i| format!("REF{i:02}")).collect();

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
            let gt = match u8::from(rng.happens(f)) + u8::from(rng.happens(f)) {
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

    // B-H4: Query store (`hg19` + `chr1`/`chr2`, 20% sparse sites) with 20 true EUR, 20 true AFR,
    // and 5 50/50 admixed samples to verify BOTH high true-group sensitivity (>=90%) AND admixed rejection!
    let mut q_names = Vec::new();
    for i in 0..20 {
        q_names.push(format!("EUR_{i:02}"));
    }
    for i in 0..20 {
        q_names.push(format!("AFR_{i:02}"));
    }
    for i in 0..5 {
        q_names.push(format!("ADMIX_{i:02}"));
    }
    let mut q_vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=249250621>\n##contig=<ID=chr2,length=243199373>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for name in &q_names {
        let _ = write!(q_vcf, "\t{name}");
    }
    q_vcf.push('\n');

    for (s, &(f1, f2)) in freqs.iter().enumerate() {
        if s % 5 != 0 {
            continue;
        }
        let chrom = if s < n_sites / 2 { "chr1" } else { "chr2" };
        let pos = (s % (n_sites / 2) + 1) * 100_000;
        let _ = write!(q_vcf, "{chrom}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for i in 0..45 {
            let (pa, pb) = if i < 20 {
                (f1, f1)
            } else if i < 40 {
                (f2, f2)
            } else {
                (f1, f2)
            };
            let gt = match u8::from(rng.happens(pa)) + u8::from(rng.happens(pb)) {
                0 => "0/0",
                1 => "0/1",
                _ => "1/1",
            };
            let _ = write!(q_vcf, "\t{gt}");
        }
        q_vcf.push('\n');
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
    let rows: HashMap<String, String> = fs::read_to_string(&out_anc)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let mut it = l.split('\t');
            (it.next().unwrap().to_owned(), it.next().unwrap().to_owned())
        })
        .collect();
    let true_correct = (0..20)
        .filter(|i| rows.get(&format!("EUR_{i:02}")).map(String::as_str) == Some("EUR"))
        .count()
        + (0..20)
            .filter(|i| rows.get(&format!("AFR_{i:02}")).map(String::as_str) == Some("AFR"))
            .count();
    let admix_unassigned = (0..5)
        .filter(|i| rows.get(&format!("ADMIX_{i:02}")).map(String::as_str) == Some("unassigned"))
        .count();
    assert!(
        true_correct >= 36,
        "B-H4: sparse array sensitivity must be >= 90% (got {true_correct}/40)"
    );
    assert!(
        admix_unassigned >= 4,
        "B-H4: sparse array admixed samples must be unassigned (got {admix_unassigned}/5)"
    );

    // B-M6: `--min-sites` exceeding reference allele count must fail closed.
    let err_min = q_store.fail(
        "ancestry",
        &[
            "--reference",
            &loadings_path,
            "--min-sites",
            "999999",
            "--out",
            &q_store.path("bad.tsv"),
        ],
    );
    assert!(err_min.contains("--min-sites"), "{err_min}");

    // Part B Medium: <= 5% sparse site overlap (`array` vs `wgs` control) + GRCh37-vs-GRCh38 mismatch!
    let mut ultra_vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=249250621>\n##contig=<ID=chr2,length=243199373>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..10 {
        let _ = write!(ultra_vcf, "\tUEUR_{i:02}");
    }
    for i in 0..5 {
        let _ = write!(ultra_vcf, "\tUADMIX_{i:02}");
    }
    ultra_vcf.push('\n');
    // 58 of 1,200 sites = 4.83% (<= 5% overlap, odd stride keeps balanced allele polarity!).
    for (s, &(f1, f2)) in freqs.iter().enumerate().step_by(21) {
        let chrom = if s < n_sites / 2 { "chr1" } else { "chr2" };
        let pos = (s % (n_sites / 2) + 1) * 100_000;
        let _ = write!(ultra_vcf, "{chrom}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for i in 0..15 {
            let (pa, pb) = if i < 10 { (f1, f1) } else { (f1, f2) };
            let gt = match u8::from(rng.happens(pa)) + u8::from(rng.happens(pb)) {
                0 => "0/0",
                1 => "0/1",
                _ => "1/1",
            };
            let _ = write!(ultra_vcf, "\t{gt}");
        }
        ultra_vcf.push('\n');
    }
    let u_store = Store::init(&["--plaintext"]);
    let u_path = u_store.write("sparse5pct.vcf", &ultra_vcf);
    u_store.run("ingest", &["--input", &u_path, "--coord-system", "hg19"]);
    let out_arr = u_store.path("u_arr.tsv");
    let out_wgs = u_store.path("u_wgs.tsv");
    u_store.run(
        "ancestry",
        &[
            "--reference",
            &loadings_path,
            "--assay",
            "array",
            "--min-sites",
            "10",
            "--out",
            &out_arr,
        ],
    );
    u_store.run(
        "ancestry",
        &[
            "--reference",
            &loadings_path,
            "--assay",
            "wgs",
            "--min-sites",
            "10",
            "--out",
            &out_wgs,
        ],
    );
    let parse_calls = |path: &str| -> HashMap<String, String> {
        fs::read_to_string(path)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| {
                let mut it = l.split('\t');
                (it.next().unwrap().to_owned(), it.next().unwrap().to_owned())
            })
            .collect()
    };
    let arr_calls = parse_calls(&out_arr);
    let wgs_calls = parse_calls(&out_wgs);
    let arr_admix_unassigned = (0..5)
        .filter(|i| {
            arr_calls.get(&format!("UADMIX_{i:02}")).map(String::as_str) == Some("unassigned")
        })
        .count();
    let wgs_eur_called = (0..10)
        .filter(|i| wgs_calls.get(&format!("UEUR_{i:02}")).map(String::as_str) == Some("EUR"))
        .count();
    assert!(
        arr_admix_unassigned >= 4,
        "5% sparse array guard must reject admixed samples (got {arr_admix_unassigned}/5): {arr_calls:?}"
    );
    assert!(
        wgs_eur_called >= 8,
        "5% sparse wgs control should call true EUR samples (got {wgs_eur_called}/10): {wgs_calls:?}"
    );

    // GRCh37 loadings vs GRCh38 query store must fail closed on assembly mismatch!
    let b38_store = Store::init(&["--plaintext"]);
    let b38_path = b38_store.write("b38.vcf", &ultra_vcf);
    b38_store.run(
        "ingest",
        &["--input", &b38_path, "--coord-system", "GRCh38"],
    );
    let mismatch_err = b38_store.fail(
        "ancestry",
        &[
            "--reference",
            &loadings_path,
            "--out",
            &b38_store.path("mismatch.tsv"),
        ],
    );
    assert!(
        mismatch_err.contains("GRCh37")
            || mismatch_err.contains("GRCh38")
            || mismatch_err.contains("assembly"),
        "GRCh37 vs GRCh38 mismatch must fail closed: {mismatch_err}"
    );
}
