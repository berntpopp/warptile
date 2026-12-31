//! Integration tests for methylation (`WMETH` v2) tracks (`v0.6.0`):
//! * All 4 live `.wmeth` bug fixes (CHH/CHG filter, `--combine-strands`, `combined` vs
//!   `unassigned`, `c0.wmeth` v0.5 GDPR erasure sentinel + `meth/` excluded from `SHARED_DIRS`)
//! * `WMTH\x02` per-person indexed codec (`<= 1.5 B/site`, `O(1)` seek, legacy `WMTH\x01` compat)
//! * `warptile meth ingest --input-list` + 11-column `--format bedmethyl` export
//! * `warptile meth assoc` (FWL OLS + HC3 + `lambda_GC` + `.wtl` CpG-SNP masking)
//! * Bounded `methylation` and `methylation_sites` SQL providers (with `--features sql`)
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::similar_names
)]

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;

use common::{Store, warptile};
use serde_json::Value;
use warptile_analytics::{
    BedMethylParseOptions, HaplotypeTrack, MethCatalog, MethModKind, MethSampleTrack, MethSite,
    parse_bedmethyl_with_options,
};
use warptile_core::GlobalSubjectId;
use warptile_io::meth_v2::{MethV2Reader, v2_sentinel_bytes};

fn run_json(args: &[&str]) -> Value {
    let out = warptile(args);
    assert!(
        out.status.success(),
        "{args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

fn register_cohort(store: &Store, names: &[(&str, &str)], snp_pos: Option<u32>) {
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr15,length=101991189>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for (name, _) in names {
        vcf.push('\t');
        vcf.push_str(name);
    }
    vcf.push_str("\nchr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT");
    for _ in names {
        vcf.push_str("\t0/1");
    }
    vcf.push('\n');
    if let Some(pos1) = snp_pos {
        let _ = write!(vcf, "chr1\t{pos1}\t.\tC\tT\t.\tPASS\t.\tGT");
        for _ in names {
            vcf.push_str("\t0/1");
        }
        vcf.push('\n');
    }
    let mut sex_tsv = String::from("sample\tsubject_id\tsex\n");
    for (idx, (name, sex)) in names.iter().enumerate() {
        let _ = writeln!(sex_tsv, "{name}\t{}\t{sex}", idx + 1);
    }
    let vcf_path = store.write("seed.vcf", &vcf);
    let sex_path = store.write("seed.sex", &sex_tsv);
    store.run("ingest", &["--input", &vcf_path, "--samples", &sex_path]);
}

#[test]
fn bug_fixes_chh_filter_strand_collapse_unassigned_and_v05_sentinel() {
    // Bug 1 + Bug 2: CHH/CHG must be ignored; `+` at 100 and `-` at 101 must collapse to 100.
    let bed = "\
chr1\t100\t101\tm,CG,0\t10\t+\t100\t101\t255,0,0\t10\t80.00\t8\t2\t0\t0\t0\t0\t0
chr1\t101\t102\tm,CG,0\t10\t-\t101\t102\t255,0,0\t10\t60.00\t6\t4\t0\t0\t0\t0\t0
chr1\t120\t121\tm,CHH,0\t20\t+\t120\t121\t255,0,0\t20\t95.00\t19\t1\t0\t0\t0\t0\t0
chr1\t130\t131\tm,CHG,0\t20\t+\t130\t131\t255,0,0\t20\t95.00\t19\t1\t0\t0\t0\t0\t0
";
    let combined = parse_bedmethyl_with_options(
        bed,
        "S1",
        GlobalSubjectId(1),
        HaplotypeTrack::Unphased,
        None,
        1,
        BedMethylParseOptions {
            combine_strands: true,
        },
    )
    .unwrap();
    assert_eq!(combined.len(), 1);
    let sites = &combined[0].contigs["chr1"];
    assert_eq!(
        sites.len(),
        1,
        "CHH/CHG dropped + strands collapsed: {sites:?}"
    );
    assert_eq!(sites[0].pos_0based, 100);
    assert_eq!(sites[0].valid_cov, 20);
    assert_eq!(sites[0].mod_bps, 7000);

    // With combine_strands = false, + and - stay separate (still filtering CHH/CHG).
    let raw = parse_bedmethyl_with_options(
        bed,
        "S1",
        GlobalSubjectId(1),
        HaplotypeTrack::Unphased,
        None,
        1,
        BedMethylParseOptions {
            combine_strands: false,
        },
    )
    .unwrap();
    assert_eq!(raw[0].contigs["chr1"].len(), 2);

    // Bug 3: Combined vs Unassigned pooling semantics.
    let mut cat = MethCatalog::new();
    let mk_track = |hap: HaplotypeTrack, cov: u16, bps: u16| MethSampleTrack {
        subject_id: GlobalSubjectId(1),
        sample_name: "S1".to_owned(),
        mod_kind: MethModKind::M5mC,
        haplotype: hap,
        contigs: BTreeMap::from([(
            "chr1".to_owned(),
            vec![MethSite {
                pos_0based: 100,
                valid_cov: cov,
                mod_bps: bps,
            }],
        )]),
    };
    cat.upsert_track(mk_track(HaplotypeTrack::Hap1, 10, 10_000));
    cat.upsert_track(mk_track(HaplotypeTrack::Hap2, 10, 0));
    cat.upsert_track(mk_track(HaplotypeTrack::Unassigned, 20, 5_000));
    let reg = warptile_analytics::MethRegion {
        name: "R".to_owned(),
        contig: "chr1".to_owned(),
        start_0based: 90,
        end_0based_excl: 120,
    };
    let rows = cat.query_region(&reg, &warptile_analytics::MethQueryOptions::default());
    assert_eq!(rows.len(), 1);
    assert!((rows[0].mean_cov - 40.0).abs() < 1e-6);
    assert!((rows[0].mod_frac - 0.50).abs() < 1e-6);

    // Bug 4: v0.5 GDPR erasure sentinel MUST fail closed on legacy `MethCatalog::decode`.
    let sentinel = v2_sentinel_bytes();
    assert!(
        MethCatalog::decode(&sentinel).is_err(),
        "v0.5 MethCatalog::decode must reject WMTHv2 sentinel"
    );
}

#[test]
fn input_list_wmeth_v2_bedmethyl_export_and_legacy_v1_compat() {
    let store = Store::init(&[]);
    let store_path = store.path("store");
    register_cohort(&store, &[("S1", "F"), ("S2", "M"), ("S3", "F")], None);

    let s1_hp1 = store.write(
        "s1_hp1.bed",
        "chr15\t25200100\t25200101\tm,CG,0\t20\t+\t25200100\t25200101\t255,0,0\t20\t90.00\t18\t2\t0\t0\t0\t0\t0\n\
         chr15\t25200101\t25200102\tm,CG,0\t20\t-\t25200101\t25200102\t255,0,0\t20\t90.00\t18\t2\t0\t0\t0\t0\t0\n\
         chr15\t25200110\t25200111\tm,CHH,0\t20\t+\t25200110\t25200111\t255,0,0\t20\t95.00\t19\t1\t0\t0\t0\t0\t0\n",
    );
    let s1_hp2 = store.write(
        "s1_hp2.bed",
        "chr15\t25200100\t25200101\tm,CG,0\t20\t+\t25200100\t25200101\t255,0,0\t20\t10.00\t2\t18\t0\t0\t0\t0\t0\n",
    );
    let s2_comb = store.write(
        "s2.bed",
        "chr15\t25200100\t25200101\t50.0\tcombined\t30\t15\t15\t0.1\n",
    );
    let list_tsv = store.write(
        "inputs.tsv",
        &format!(
            "sample\thaplotype\tpath\n\
             S1\thap1\t{s1_hp1}\n\
             S1\thap2\t{s1_hp2}\n\
             S2\tcombined\t{s2_comb}\n"
        ),
    );

    let ing = run_json(&[
        "meth",
        "ingest",
        "--store",
        &store_path,
        "--input-list",
        &list_tsv,
        "--caller",
        "modkit",
        "--model",
        "dna_r10.4.1_sup",
        "--chemistry",
        "R10.4.1",
    ]);
    assert_eq!(ing["format"], "WMTHv2");
    assert_eq!(ing["samples"], 2);
    assert_eq!(ing["encrypted"], true);

    // Check 1 file per person + sentinel + metadata.
    let meth_dir = PathBuf::from(&store_path)
        .join("warptile_meta")
        .join("meth");
    assert!(meth_dir.join("s1.wmeth").exists());
    assert!(meth_dir.join("s2.wmeth").exists());
    assert!(meth_dir.join("c0.wmeth").exists());
    let rdr = MethV2Reader::open(&meth_dir.join("s1.wmeth")).unwrap();
    assert!(rdr.is_encrypted());
    assert_eq!(rdr.metadata.caller, "modkit");
    assert_eq!(rdr.metadata.chemistry, "R10.4.1");
    assert!(rdr.metadata.strand_normalized);

    // 11-column `--format bedmethyl` export for S1.
    let exp_bed = store.path("s1_export.bed");
    let exp = run_json(&[
        "meth",
        "query",
        "--store",
        &store_path,
        "--region",
        "chr15:25200050-25200200",
        "--samples",
        "S1",
        "--format",
        "bedmethyl",
        "--out",
        &exp_bed,
    ]);
    assert_eq!(exp["format"], "bedmethyl");
    assert_eq!(exp["sites"], 1);
    let bed_text = fs::read_to_string(&exp_bed).unwrap();
    let cols: Vec<&str> = bed_text.trim().split('\t').collect();
    assert_eq!(cols.len(), 11, "expected 11-col bedMethyl: {bed_text}");
    assert_eq!(cols[0], "chr15");
    assert_eq!(cols[1], "25200100");
    assert_eq!(cols[2], "25200101");
    assert_eq!(cols[3], "m");
    assert_eq!(cols[9], "60"); // 40 (collapsed hp1) + 20 (hp2)

    // Legacy WMTHv1 read compatibility: drop a plaintext WMTHv1 file `c15_s3.wmeth` for S3.
    let mut legacy_cat = MethCatalog::new();
    legacy_cat.upsert_track(MethSampleTrack {
        subject_id: GlobalSubjectId(3),
        sample_name: String::new(),
        mod_kind: MethModKind::M5mC,
        haplotype: HaplotypeTrack::Unphased,
        contigs: BTreeMap::from([(
            "chr15".to_owned(),
            vec![MethSite {
                pos_0based: 25_200_100,
                valid_cov: 25,
                mod_bps: 8000,
            }],
        )]),
    });
    fs::write(meth_dir.join("c15_s3.wmeth"), legacy_cat.encode().unwrap()).unwrap();
    let q_v1 = store.path("q_v1.tsv");
    run_json(&[
        "meth",
        "query",
        "--store",
        &store_path,
        "--region",
        "chr15:25200050-25200200",
        "--out",
        &q_v1,
    ]);
    let q_text = fs::read_to_string(&q_v1).unwrap();
    assert!(
        q_text.contains("\tS3\t"),
        "legacy WMTHv1 S3 missing: {q_text}"
    );
}

#[test]
fn meth_assoc_fwl_ols_hc3_lambda_gc_and_cpg_snp_masking() {
    let store = Store::init(&["--plaintext"]);
    let store_path = store.path("store");
    let cohort = [
        ("C1", "F"),
        ("C2", "M"),
        ("C3", "F"),
        ("C4", "M"),
        ("A1", "F"),
        ("A2", "M"),
        ("A3", "F"),
        ("A4", "M"),
    ];
    // Place a common `.wtl` SNP at 1-based pos 20051 (0-based 20050) to test CpG-SNP masking!
    register_cohort(&store, &cohort, Some(20_051));

    let mut list = String::from("sample\thaplotype\tpath\n");
    for (idx, (name, _)) in cohort.iter().enumerate() {
        let is_case = idx >= 4;
        let jitter = u16::try_from(idx % 3).unwrap();
        // Region 1 (10000..10500): strong true methylation signal (~0.15 in controls vs ~0.85 in cases).
        // Region 2 (20000..20500): CpG at 20050 overlaps the .wtl SNP at 20050!
        let (k_sig, n_sig) = if is_case {
            (16 + jitter, 20)
        } else {
            (2 + jitter, 20)
        };
        let (k_snp, n_snp) = if is_case {
            (17 + (jitter % 2), 20)
        } else {
            (1 + (jitter % 2), 20)
        };
        let bed = format!(
            "chr1\t10100\t10101\tm,CG,0\t{n_sig}\t+\t10100\t10101\t255,0,0\t{n_sig}\t{:.2}\t{k_sig}\t{}\t0\t0\t0\t0\t0\n\
             chr1\t10200\t10201\tm,CG,0\t{n_sig}\t+\t10200\t10201\t255,0,0\t{n_sig}\t{:.2}\t{k_sig}\t{}\t0\t0\t0\t0\t0\n\
             chr1\t20050\t20051\tm,CG,0\t{n_snp}\t+\t20050\t20051\t255,0,0\t{n_snp}\t{:.2}\t{k_snp}\t{}\t0\t0\t0\t0\t0\n",
            100.0 * f64::from(k_sig) / f64::from(n_sig),
            n_sig - k_sig,
            100.0 * f64::from(k_sig) / f64::from(n_sig),
            n_sig - k_sig,
            100.0 * f64::from(k_snp) / f64::from(n_snp),
            n_snp - k_snp,
        );
        let p = store.write(&format!("{name}.bed"), &bed);
        let _ = writeln!(list, "{name}\tcombined\t{p}");
    }
    let list_path = store.write("assoc_list.tsv", &list);
    run_json(&[
        "meth",
        "ingest",
        "--store",
        &store_path,
        "--plaintext",
        "--input-list",
        &list_path,
    ]);

    let pheno = store.write(
        "pheno.tsv",
        "sample\ttrait\nC1\t0\nC2\t0\nC3\t0\nC4\t0\nA1\t1\nA2\t1\nA3\t1\nA4\t1\n",
    );
    let covar = store.write(
        "covar.tsv",
        "sample\tage\tsex\nC1\t30\tF\nC2\t40\tM\nC3\t50\tF\nC4\t60\tM\nA1\t31\tF\nA2\t41\tM\nA3\t51\tF\nA4\t61\tM\n",
    );
    let regions_bed = store.write(
        "assoc_regions.bed",
        "chr1\t10000\t10500\tTRUE_DMR\nchr1\t20000\t20500\tSNP_CPG_ONLY\n",
    );

    // Masked run: SNP_CPG_ONLY is completely masked out; TRUE_DMR has strong effect ~0.70.
    let out_masked = store.path("assoc_masked.tsv");
    let res = run_json(&[
        "meth",
        "assoc",
        "--store",
        &store_path,
        "--plaintext",
        "--phenotypes",
        &pheno,
        "--covariates",
        &covar,
        "--regions",
        &regions_bed,
        "--out",
        &out_masked,
    ]);
    assert_eq!(res["tested"], 1);
    assert!(res["masked_cpg_sites"].as_u64().unwrap() >= 1);
    assert!(res["lambda_gc"].as_f64().is_some());
    let text = fs::read_to_string(&out_masked).unwrap();
    assert!(text.contains("TRUE_DMR\t"), "{text}");
    assert!(
        !text.contains("SNP_CPG_ONLY\t"),
        "CpG-SNP region must be masked: {text}"
    );

    // Unmasked site-level M-value run: both 10100, 10200, and 20050 are tested.
    let out_site = store.path("assoc_site.tsv");
    let res_site = run_json(&[
        "meth",
        "assoc",
        "--store",
        &store_path,
        "--plaintext",
        "--phenotypes",
        &pheno,
        "--regions",
        &regions_bed,
        "--site-level",
        "--scale",
        "m-value",
        "--no-mask-cpg-snps",
        "--out",
        &out_site,
    ]);
    assert_eq!(res_site["tested"], 3);
    assert_eq!(res_site["scale"], "m-value");
}

#[cfg(feature = "sql")]
#[tokio::test]
async fn sql_methylation_and_methylation_sites_bounded_encrypted_and_gdpr() {
    use std::sync::Arc;
    use warptile_capsule::FileEnvelopeKeyring;
    use warptile_sql::{SqlOpenOptions, WarptileSqlSession, register_meth_tables};

    let store = Store::init(&[]);
    let store_path = store.path("store");
    register_cohort(&store, &[("S1", "F"), ("S2", "M")], None);
    store.run("migrate", &["--to-v9"]);

    let s1 = store.write(
        "sql_s1.bed",
        "chr15\t25200100\t25200101\tm,CG,0\t20\t+\t25200100\t25200101\t255,0,0\t20\t90.00\t18\t2\t0\t0\t0\t0\t0\n",
    );
    let s1_hp1 = store.write(
        "sql_s1_hp1.bed",
        "chr15\t25200100\t25200101\tm,CG,0\t10\t+\t25200100\t25200101\t255,0,0\t10\t90.00\t9\t1\t0\t0\t0\t0\t0\n",
    );
    let s2 = store.write(
        "sql_s2.bed",
        "chr15\t25200100\t25200101\tm,CG,0\t20\t+\t25200100\t25200101\t255,0,0\t20\t10.00\t2\t18\t0\t0\t0\t0\t0\n",
    );
    let list = store.write(
        "sql_list.tsv",
        &format!(
            "sample\thaplotype\tpath\n\
             S1\tcombined\t{s1}\n\
             S1\thap1\t{s1_hp1}\n\
             S2\tcombined\t{s2}\n"
        ),
    );
    run_json(&[
        "meth",
        "ingest",
        "--store",
        &store_path,
        "--input-list",
        &list,
    ]);
    // H2: drop a stale legacy v1 shard for S1; `methylation_sites` must prefer v2 `combined`
    // and NOT double-count `hap1` or legacy v1.
    let mut stale_v1 = MethCatalog::new();
    stale_v1.upsert_track(MethSampleTrack {
        subject_id: GlobalSubjectId(1),
        sample_name: String::new(),
        mod_kind: MethModKind::M5mC,
        haplotype: HaplotypeTrack::Unphased,
        contigs: BTreeMap::from([(
            "chr15".to_owned(),
            vec![MethSite {
                pos_0based: 25_200_100,
                valid_cov: 99,
                mod_bps: 5000,
            }],
        )]),
    });
    fs::write(
        PathBuf::from(&store_path)
            .join("warptile_meta")
            .join("meth")
            .join("c15_s1.wmeth"),
        stale_v1.encode().unwrap(),
    )
    .unwrap();

    let meta_dir = PathBuf::from(&store_path).join("warptile_meta");
    let keyring =
        Arc::new(FileEnvelopeKeyring::open_readonly(meta_dir.join("keyring.wkey")).unwrap());
    let session = WarptileSqlSession::open(&store_path, SqlOpenOptions::default())
        .await
        .unwrap();
    register_meth_tables(
        session.session_context(),
        Arc::clone(session.store_context()),
        Some(meta_dir.clone()),
        Some(Arc::clone(&keyring)),
    )
    .unwrap();

    // Unbounded AND half-bounded (`pos_0based >= 0`) queries MUST fail closed (M3).
    assert!(
        session
            .execute_sql("SELECT * FROM methylation")
            .await
            .is_err()
    );
    assert!(
        session
            .execute_sql("SELECT * FROM methylation WHERE contig = 'chr15' AND pos_0based >= 0")
            .await
            .is_err()
    );
    assert!(
        session
            .execute_sql("SELECT * FROM methylation_sites")
            .await
            .is_err()
    );
    assert!(
        session
            .execute_sql(
                "SELECT * FROM methylation_sites WHERE contig = 'chr15' AND pos_0based >= 0"
            )
            .await
            .is_err()
    );

    // Bounded region query on `methylation` (S1 combined + S1 hap1 + S2 combined = 3 rows;
    // stale legacy v1 for S1 suppressed).
    let batches = session
        .execute_sql(
            "SELECT subject_id, valid_cov, mod_count, beta FROM methylation \
             WHERE contig = 'chr15' AND pos_0based BETWEEN 25200000 AND 25200200 \
             ORDER BY subject_id",
        )
        .await
        .unwrap();
    let total_rows: usize = batches.iter().map(arrow_array::RecordBatch::num_rows).sum();
    assert_eq!(total_rows, 3);

    // Bounded `methylation_sites` query (H2: total_cov = 20 + 20 = 40, NOT 50 or 149).
    let site_batches = session
        .execute_sql(
            "SELECT n_subjects, total_cov, total_mod, weighted_beta FROM methylation_sites \
             WHERE contig = 'chr15' AND pos_0based = 25200100",
        )
        .await
        .unwrap();
    let site_rows: usize = site_batches
        .iter()
        .map(arrow_array::RecordBatch::num_rows)
        .sum();
    assert_eq!(site_rows, 1);
    let total_cov_arr = site_batches[0]
        .column(1)
        .as_any()
        .downcast_ref::<arrow_array::UInt64Array>()
        .unwrap();
    assert_eq!(total_cov_arr.value(0), 40);

    // Fail-closed encryption without keyring.
    let nokey_session = WarptileSqlSession::open(&store_path, SqlOpenOptions::default())
        .await
        .unwrap();
    register_meth_tables(
        nokey_session.session_context(),
        Arc::clone(nokey_session.store_context()),
        Some(meta_dir.clone()),
        None,
    )
    .unwrap();
    assert!(
        nokey_session
            .execute_sql("SELECT * FROM methylation WHERE subject_id = 1")
            .await
            .is_err()
    );

    // GDPR erasure removes S1 from SQL results.
    store.run("delete", &["--shred-subject", "1"]);
    let post_session = WarptileSqlSession::open(&store_path, SqlOpenOptions::default())
        .await
        .unwrap();
    register_meth_tables(
        post_session.session_context(),
        Arc::clone(post_session.store_context()),
        Some(meta_dir),
        Some(keyring),
    )
    .unwrap();
    let post_batches = post_session
        .execute_sql(
            "SELECT subject_id FROM methylation \
             WHERE contig = 'chr15' AND pos_0based BETWEEN 25200000 AND 25200200",
        )
        .await
        .unwrap();
    let post_rows: usize = post_batches
        .iter()
        .map(arrow_array::RecordBatch::num_rows)
        .sum();
    assert_eq!(post_rows, 1);
}
