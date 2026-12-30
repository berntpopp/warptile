//! Regression tests for Round-1 audit findings on issue #75:
//! - B1: partial `--merge` preserves untouched windows, sites, genes, and text slots
//! - H1: `--refresh` preserves `GFLD` gene fields and refuses merged layers cleanly
//! - H3: legacy v1 `.wann` refused by `--merge` with `--refresh` guidance
//! - H4: per-gene `--merge` resolves Ensembl version-stripped IDs and tracks unresolved entries
//! - M3: `--merge` warns and reports `skipped_unindexed_alleles` when store grew since annotation
//! - M4: `--merge --text-fields` promotes/preserves shared dictionaries
//! - M5: `--merge` preserves `.wann` file permissions on Unix
//! - M6/M8/M9: `--run-record` redacts `--genes @FILE` & `--gene-priors FILE`; `fdr_p_column`; `--genes ""`
//! - M12: `--gene-table` duplicate rows keep non-missing values and reject conflicting duplicates
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

mod common;

use std::fs;

use common::{Store, one_site_vcf};
use serde_json::Value;

const COHORT: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4
chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0\t0/1\t0/0
chr1\t300\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\t0/1\t0/0\t0/0
chr1\t70000\t.\tG\tA\t.\tPASS\t.\tGT\t0/0\t0/1\t0/0\t0/1
";

const BASE_ANN: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. \
Format: Allele|Consequence|IMPACT|SYMBOL|Gene|REVEL|NOTE\">
##INFO=<ID=SCORE,Number=A,Type=Float,Description=\"Score\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t100\t.\tA\tG\t.\t.\tSCORE=4.0;CSQ=G|missense_variant|MODERATE|G1|ENSG00000000001.2|0.7|orig_one
chr1\t300\t.\tG\tA\t.\t.\tSCORE=5.0;CSQ=\
A|missense_variant|MODERATE|G1|ENSG00000000001.2|0.2|g1_note,\
A|missense_variant|MODERATE|G2|ENSG00000000002.1|0.8|g2_note
chr1\t70000\t.\tG\tA\t.\t.\tSCORE=6.0;CSQ=A|missense_variant|MODERATE|G2|ENSG00000000002.1|0.9|win1_orig
";

fn cohort_store() -> Store {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("cohort.vcf", COHORT);
    store.run("ingest", &["--input", &vcf, "--bulk-load"]);
    store
}

fn summary_rows(store: &Store, args: &[&str]) -> Vec<String> {
    let out = store.path("summary.tsv");
    let fixed = [
        "--mode",
        "summary",
        "--contig",
        "chr1",
        "--annotation",
        "default",
        "--out",
        &out,
    ];
    store.run("query", &[args, &fixed].concat());
    let text = fs::read_to_string(&out).unwrap();
    let mut lines = text.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let header = lines.next().unwrap();
    let at = |name: &str| header.iter().position(|h| *h == name).unwrap();
    lines
        .filter(|l| l[at("GENE")] != "NA")
        .map(|l| {
            let first = [l[at("POS")], l[at("GENE")]];
            [&first, &l[at("CONSEQUENCE") + 1..]].concat().join(" ")
        })
        .collect()
}

#[test]
fn b1_h4_m4_partial_merge_preserves_untouched_values_resolves_ensembl_and_keeps_shared_dicts() {
    let store = cohort_store();
    let vep = store.write("vep.vcf", BASE_ANN);
    store.run(
        "annotate",
        &[
            "--input",
            &vep,
            "--fields",
            "SCORE,REVEL",
            "--text-fields",
            "NOTE",
        ],
    );

    // Partial merge touching ONLY window 0 (pos 100 allele-level + pos 300 G1 via version-stripped
    // Ensembl ID + pos 300 NA for SCORE/NOTE + an unresolved gene row on pos 100).
    // Window 1 (pos 70000) and pos 300 G2 must keep their original SCORE, REVEL, and NOTE values.
    let patch = store.write(
        "patch.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE_ID\tSCORE\tREVEL\tNOTE\tTIER\n\
         chr1\t100\tA\tG\t.\t9.5\t.\tupdated_one\tHIGH\n\
         chr1\t100\tA\tG\tENSG00000999999.1\t.\t0.99\t.\t.\n\
         chr1\t300\tG\tA\tENSG00000000001.9\tNA\t0.45\t.\tMED\n",
    );
    let status = store.run(
        "annotate",
        &[
            "--merge",
            "--input",
            &patch,
            "--fields",
            "SCORE,REVEL",
            "--text-fields",
            "NOTE,TIER",
        ],
    );
    assert_eq!(status["alleles_matched"], 2);
    assert_eq!(status["unresolved_gene_entries"], 1);

    let rows = summary_rows(&store, &[]);
    assert_eq!(rows.len(), 3, "{rows:?}");
    // pos 100 updated SCORE=9.5, kept REVEL=0.7, updated NOTE=updated_one, added TIER=HIGH
    assert!(
        rows[0].starts_with("100 G1 9.5 0.7 updated_one HIGH"),
        "{:?}",
        rows[0]
    );
    // pos 300 preserved SCORE=5, updated G1 REVEL->0.45 while preserving G2 REVEL=0.8 & both NOTEs
    assert!(rows[1].contains("5 0.45;0.8"), "{:?}", rows[1]);
    assert!(
        rows[1].contains("g1_note") && rows[1].contains("g2_note"),
        "{:?}",
        rows[1]
    );
    assert!(rows[1].contains("MED"), "{:?}", rows[1]);
    // pos 70000 (window 1, completely untouched) preserved SCORE=6, REVEL=0.9, NOTE=win1_orig
    assert!(
        rows[2].starts_with("70000 G2 6 0.9 win1_orig"),
        "{:?}",
        rows[2]
    );

    // M4: Both NOTE and newly merged TIER have shared dictionaries, so typo in --where suggests known values.
    let err = store.fail(
        "query",
        &[
            "--annotation",
            "default",
            "--where",
            "TIER == 'HIGG'",
            "--out",
            &store.path("q.tsv"),
        ],
    );
    assert!(
        err.contains("HIGH"),
        "expected shared-dict suggestion, got: {err}"
    );

    // H4: Merge containing ONLY an unresolved gene-scoped entry must NOT inflate alleles_matched.
    let only_bad_gene = store.write(
        "only_bad.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE_ID\tEXTRA\nchr1\t100\tA\tG\tENSG00000999999\t0.5\n",
    );
    let err = store.fail(
        "annotate",
        &["--merge", "--input", &only_bad_gene, "--fields", "EXTRA"],
    );
    assert!(err.contains("none of the"), "{err}");
}

#[test]
fn h1_refresh_preserves_gene_fields_and_refuses_merged_layer() {
    let store = Store::init(&["--plaintext"]);
    let vcf1 = store.write("s1.vcf", &one_site_vcf("S1", 100));
    store.run(
        "ingest",
        &["--input", &vcf1, "--callset-id", "1", "--subject-id", "1"],
    );
    let base = store.write(
        "base.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\tX\n\
         chr1\t100\tA\tG\tG1\tHIGH\t3.0\n\
         chr1\t200\tA\tG\tG2\tHIGH\t7.0\n",
    );
    store.run(
        "annotate",
        &["--name", "vep", "--input", &base, "--fields", "X"],
    );

    let gtab = store.write(
        "genes.tsv",
        "SYMBOL\tngs\ttier\nG1\t0.95\tT1\nG2\t0.20\tT2\n",
    );
    store.run(
        "annotate",
        &[
            "--name",
            "vep",
            "--gene-table",
            &gtab,
            "--fields",
            "ngs",
            "--text-fields",
            "tier",
        ],
    );

    // Ingest a second allele so the layer becomes refreshable.
    let vcf2 = store.write("s2.vcf", &one_site_vcf("S2", 200));
    store.run(
        "ingest",
        &["--input", &vcf2, "--callset-id", "2", "--subject-id", "2"],
    );

    // Inspect's refresh_with must NOT include gene-level fields (ngs, tier) in --fields/--text-fields.
    let insp = store.run("inspect", &[]);
    let refresh_cmd = insp["annotations"][0]["refresh_with"].as_str().unwrap();
    assert!(
        !refresh_cmd.contains("ngs") && !refresh_cmd.contains("tier"),
        "{refresh_cmd}"
    );

    let query_ngs = |name: &str| {
        let out = store.path(name);
        let args = [
            "--mode",
            "summary",
            "--contig",
            "chr1",
            "--annotation",
            "vep",
            "--where",
            "ngs >= 0.90 and tier == 'T1'",
            "--out",
            &out,
        ];
        store.run("query", &args);
        fs::read_to_string(&out).unwrap()
    };

    // Refresh succeeds and preserves GFLD gene fields on remapped genes!
    store.run("annotate", &["--name", "vep", "--refresh"]);
    let body = query_ngs("after_refresh.tsv");
    assert!(body.contains("G1") && body.contains("0.95"), "{body}");

    // After --merge patches base `X` AND adds new `CUSTOM`, --refresh refuses cleanly,
    // `refresh_with` omits `--refresh` and `CUSTOM` while KEEPING base `X` (R3-1), and
    // re-importing with `--input` preserves GFLD while warning to re-apply `--merge` (R3-2).
    let merge_tsv = store.write(
        "m.tsv",
        "CHROM\tPOS\tREF\tALT\tX\tCUSTOM\nchr1\t100\tA\tG\t4.0\t0.88\n",
    );
    store.run(
        "annotate",
        &[
            "--name", "vep", "--merge", "--input", &merge_tsv, "--fields", "X,CUSTOM",
        ],
    );
    let insp_merged = store.run("inspect", &[]);
    let merged_refresh = insp_merged["annotations"][0]["refresh_with"]
        .as_str()
        .unwrap();
    assert!(
        !merged_refresh.contains("--refresh")
            && !merged_refresh.contains("CUSTOM")
            && merged_refresh.contains("--fields X")
            && merged_refresh.contains("--input"),
        "unexpected refresh_with for merged file layer: {merged_refresh}"
    );
    let err = store.fail("annotate", &["--name", "vep", "--refresh"]);
    assert!(err.contains("--merge"), "{err}");

    let reimport = store.output(
        "annotate",
        &["--name", "vep", "--input", &base, "--fields", "X"],
    );
    let reimport_stderr = String::from_utf8_lossy(&reimport.stderr);
    assert!(reimport.status.success(), "{reimport_stderr}");
    assert!(reimport_stderr.contains("--merge"), "{reimport_stderr}");
    assert!(query_ngs("after_reimport.tsv").contains("0.95"));

    // R4-1: Plain `--input` still repairs/overwrites a corrupted `.wann` file with a warning.
    let vep_path = store.path("store/warptile_meta/annotations/vep.wann");
    fs::write(&vep_path, b"CORRUPTED_HEADER").unwrap();
    let repair = store.output(
        "annotate",
        &["--name", "vep", "--input", &base, "--fields", "X"],
    );
    let repair_stderr = String::from_utf8_lossy(&repair.stderr);
    assert!(repair.status.success(), "{repair_stderr}");
    assert!(repair_stderr.contains("unreadable"), "{repair_stderr}");
}

#[test]
fn h3_m3_m5_legacy_v1_refusal_unindexed_warning_and_file_mode() {
    let store = Store::init(&["--plaintext"]);
    let vcf1 = store.write("s1.vcf", &one_site_vcf("S1", 100));
    store.run(
        "ingest",
        &["--input", &vcf1, "--callset-id", "1", "--subject-id", "1"],
    );
    let base = store.write(
        "base.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\nchr1\t100\tA\tG\tG1\tHIGH\n",
    );
    store.run("annotate", &["--input", &base]);

    let layer_file = store.path("store/warptile_meta/annotations/default.wann");
    let saved_v3 = fs::read(&layer_file).unwrap();

    // H3: Legacy v1 united-numbers `.wann` must be cleanly refused by --merge.
    let v1 = include_bytes!("fixtures/wann/version1.wann");
    fs::write(&layer_file, v1).unwrap();
    let patch = store.write("p.tsv", "CHROM\tPOS\tREF\tALT\tS\nchr1\t100\tA\tG\t0.5\n");
    let err = store.fail("annotate", &["--merge", "--input", &patch, "--fields", "S"]);
    assert!(err.contains("--refresh"), "{err}");

    // Restore v3 layer, set Unix mode 0o640, ingest a new unindexed allele, and run --merge.
    fs::write(&layer_file, &saved_v3).unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        fs::set_permissions(&layer_file, fs::Permissions::from_mode(0o640)).unwrap();
    }
    let vcf2 = store.write("s2.vcf", &one_site_vcf("S2", 200));
    store.run(
        "ingest",
        &["--input", &vcf2, "--callset-id", "2", "--subject-id", "2"],
    );

    let out = store.output("annotate", &["--merge", "--input", &patch, "--fields", "S"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let status: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(status["skipped_unindexed_alleles"], 1);
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let mode = fs::metadata(&layer_file).unwrap().permissions().mode() & 0o777;
        assert_eq!(
            mode, 0o640,
            "merge must preserve existing .wann file permissions"
        );
    }
}

#[test]
fn m6_m8_m9_m12_run_record_redaction_empty_genes_and_duplicate_gene_table_rows() {
    let store = cohort_store();
    let vep = store.write("vep.vcf", BASE_ANN);
    store.run("annotate", &["--input", &vep, "--fields", "SCORE"]);

    // M12: Duplicate gene row with NA preserves earlier valid value; conflicting duplicate errors.
    let dup_ok = store.write("dup_ok.tsv", "SYMBOL\tngs\nG1\t0.91\nG1\tNA\nG2\t0.33\n");
    store.run("annotate", &["--gene-table", &dup_ok, "--fields", "ngs"]);
    let dup_conflict = store.write("dup_bad.tsv", "SYMBOL\tngs\nG1\t0.91\nG1\t0.42\n");
    let err = store.fail(
        "annotate",
        &["--gene-table", &dup_conflict, "--fields", "ngs"],
    );
    assert!(err.contains("conflicting"), "{err}");

    // M9: Empty `--genes ""` fails cleanly.
    let pheno = store.write(
        "pheno.tsv",
        "SAMPLE\tY\nS1\t1.0\nS2\t0.2\nS3\t1.4\nS4\t0.1\n",
    );
    let err = store.fail(
        "gene-test",
        &[
            "--phenotypes",
            &pheno,
            "--annotation",
            "default",
            "--mask",
            "all=MODERATE",
            "--genes",
            "",
            "--out",
            &store.path("empty.tsv"),
        ],
    );
    assert!(err.contains("no gene names"), "{err}");

    // M6 & M8: --run-record strips directory paths and records hashes for --genes @FILE & --gene-priors FILE.
    let secret_dir = std::path::PathBuf::from(store.path("private_clinical_dir"));
    fs::create_dir_all(&secret_dir).unwrap();
    let panel_path = secret_dir.join("panel.txt");
    let priors_path = secret_dir.join("priors.tsv");
    fs::write(&panel_path, "G1\nG2\n").unwrap();
    fs::write(&priors_path, "GENE\tSCORE\nG1\t0.95\nG2\t0.15\n").unwrap();
    let record_path = store.path("run_record.json");
    let status = store.run(
        "gene-test",
        &[
            "--phenotypes",
            &pheno,
            "--annotation",
            "default",
            "--mask",
            "all=MODERATE",
            "--max-af",
            "0.5",
            "--genes",
            &format!("@{}", panel_path.display()),
            "--gene-priors",
            priors_path.to_str().unwrap(),
            "--run-record",
            &record_path,
            "--out",
            &store.path("gt.tsv"),
        ],
    );
    assert_eq!(status["gene_priors"]["source"], "priors.tsv");
    assert_eq!(status["gene_priors"]["fdr_p_column"], "P");

    let rec_text = fs::read_to_string(&record_path).unwrap();
    assert!(
        !rec_text.contains("private_clinical_dir"),
        "run record must not leak directory paths:\n{rec_text}"
    );
    let rec: Value = serde_json::from_str(&rec_text).unwrap();
    let hashed_files: Vec<&str> = rec["@graph"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|e| e["@type"] == "File" && e["sha256"].as_str().is_some_and(|s| s.len() == 64))
        .filter_map(|e| e["name"].as_str())
        .collect();
    assert!(hashed_files.contains(&"panel.txt"), "{hashed_files:?}");
    assert!(hashed_files.contains(&"priors.tsv"), "{hashed_files:?}");

    // N5: Conflicting duplicate scores in `--gene-priors FILE` fail cleanly.
    let conflict_priors = store.write("bad_p.tsv", "GENE\tSCORE\nG1\t0.95\nG1\t0.10\n");
    let err = store.fail(
        "gene-test",
        &[
            "--phenotypes",
            &pheno,
            "--annotation",
            "default",
            "--mask",
            "all=MODERATE",
            "--max-af",
            "0.5",
            "--gene-priors",
            &conflict_priors,
            "--out",
            &store.path("bad_gt.tsv"),
        ],
    );
    assert!(err.contains("conflicting"), "{err}");
}

#[test]
fn n1_n2_n3_rule_change_refusal_single_gene_merge_isolation_and_vep_merge_guard() {
    let store = cohort_store();
    let vep = store.write("vep.vcf", BASE_ANN);
    store.run("annotate", &["--input", &vep, "--fields", "SCORE,REVEL"]);

    // N1: Refusing rule change on existing numeric field leaves multi-gene untouched window valid.
    let layer_file = store.path("store/warptile_meta/annotations/default.wann");
    let before = fs::read(&layer_file).unwrap();
    let patch_rule = store.write(
        "p_rule.tsv",
        "CHROM\tPOS\tREF\tALT\tREVEL\nchr1\t100\tA\tG\t0.5\n",
    );
    let err = store.fail(
        "annotate",
        &["--merge", "--input", &patch_rule, "--fields", "REVEL:min"],
    );
    assert!(err.contains("cannot change aggregation rule"), "{err}");
    assert_eq!(fs::read(&layer_file).unwrap(), before);

    // N2: Merging a brand-new column for ONLY G1 on 2-gene site (pos 300: G1, G2) must leave G2 NA.
    let g_only = store.write(
        "g_only.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tG_ONLY\nchr1\t300\tG\tA\tG1\t0.45\n",
    );
    let status = store.run(
        "annotate",
        &["--merge", "--input", &g_only, "--fields", "G_ONLY"],
    );
    assert_eq!(status["alleles_matched"], 1);
    let rows = summary_rows(&store, &["--where", "pos == 300"]);
    assert_eq!(rows.len(), 1, "{rows:?}");
    assert!(
        rows[0].ends_with("0.45;NA"),
        "G1 must get 0.45 and G2 must stay NA (no cross-gene leakage), got: {:?}",
        rows[0]
    );
    assert_eq!(
        summary_rows(&store, &["--where", "gene == G2 and G_ONLY >= 0"]),
        Vec::<String>::new()
    );
    assert_eq!(
        summary_rows(
            &store,
            &["--where", "pos == 300 and gene == G2 and missing(G_ONLY)"]
        )
        .len(),
        1
    );

    // N3 & N6: Repeating `--vep` on a merged layer must refuse unless `--full-refresh` is passed,
    // `inspect`'s `refresh_with` must include `--full-refresh` and omit merged fields, and
    // `--vep` introducing a new gene after `--gene-table` must warn about unmapped new genes.
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let mock_vep_g1 = store.write(
            "mock_vep_g1.sh",
            "#!/bin/sh\ncat <<'EOF'\n\
##fileformat=VCFv4.2\n\
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|REVEL|NOTE\">\n\
##INFO=<ID=SCORE,Number=A,Type=Float,Description=\"Score\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
chr1\t100\t.\tA\tG\t.\t.\tSCORE=4.0;CSQ=G|missense_variant|MODERATE|G1|ENSG00000000001.2|0.7|orig_one\n\
EOF\n",
        );
        let mock_vep = store.write(
            "mock_vep.sh",
            &format!("#!/bin/sh\ncat <<'EOF'\n{BASE_ANN}EOF\n"),
        );
        fs::set_permissions(&mock_vep_g1, fs::Permissions::from_mode(0o755)).unwrap();
        fs::set_permissions(&mock_vep, fs::Permissions::from_mode(0o755)).unwrap();
        store.run(
            "annotate",
            &[
                "--name",
                "vep_layer",
                "--vep",
                &mock_vep_g1,
                "--fields",
                "SCORE,REVEL",
                "--",
                "--cache",
            ],
        );
        let gtab = store.write("vep_gt.tsv", "SYMBOL\tngs\nG1\t0.91\n");
        store.run(
            "annotate",
            &[
                "--name",
                "vep_layer",
                "--gene-table",
                &gtab,
                "--fields",
                "ngs",
            ],
        );
        // N6: Running `--vep` that introduces new gene G2 warns about unmapped new gene.
        let vep_new_out = store.output(
            "annotate",
            &[
                "--name",
                "vep_layer",
                "--vep",
                &mock_vep,
                "--full-refresh",
                "--fields",
                "SCORE,REVEL",
                "--",
                "--cache",
            ],
        );
        assert!(
            vep_new_out.status.success(),
            "{}",
            String::from_utf8_lossy(&vep_new_out.stderr)
        );
        let vep_stderr = String::from_utf8_lossy(&vep_new_out.stderr);
        assert!(
            vep_stderr.contains("1 new gene") && vep_stderr.contains("--gene-table"),
            "expected unmapped new-gene warning on stderr, got: {vep_stderr}"
        );
        store.run(
            "annotate",
            &[
                "--name",
                "vep_layer",
                "--merge",
                "--input",
                &g_only,
                "--fields",
                "G_ONLY",
            ],
        );
        let insp = store.run("inspect", &[]);
        let vep_entry = insp["annotations"]
            .as_array()
            .unwrap()
            .iter()
            .find(|a| a["name"] == "vep_layer")
            .unwrap();
        let cmd = vep_entry["refresh_with"].as_str().unwrap();
        assert!(
            cmd.contains("--vep") && !cmd.contains("G_ONLY"),
            "unexpected vep refresh_with: {cmd}"
        );
        // #83.3c: Incremental `--vep` succeeds cleanly on a merged layer and preserves `G_ONLY`.
        let inc = store.run(
            "annotate",
            &[
                "--name",
                "vep_layer",
                "--vep",
                &mock_vep,
                "--fields",
                "SCORE,REVEL",
                "--",
                "--cache",
            ],
        );
        assert_eq!(inc["vep_alleles_sent"], 0);
        assert!(
            inc["fields"]
                .as_array()
                .unwrap()
                .iter()
                .any(|f| f == "G_ONLY"),
            "merged field G_ONLY must be preserved across incremental --vep: {inc}"
        );
        // Explicit `--full-refresh` (alias for `--force-full-refresh`) rebuilds cleanly.
        store.run(
            "annotate",
            &[
                "--name",
                "vep_layer",
                "--vep",
                &mock_vep,
                "--full-refresh",
                "--fields",
                "SCORE,REVEL",
                "--",
                "--cache",
            ],
        );
    }
}
