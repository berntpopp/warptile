//! Integration tests for Issue #29: `warptile migrate --to-v9` (atomic upgrade, dry-run,
//! idempotency, pre-commit backup & verification, non-V9 rollback) and V9 `WMDR`/`WALP`/`WCSP`
//! lazy read paths (`warptile an`, `warptile export --regions` with spanning deletions across
//! region starts & 64 kb boundaries, guarded pending-erasure checks, read-only window guards,
//! and lazy V9 `BeaconService` auth-before-I/O & manifest-change invalidation).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::fs::{self, File};
use std::path::Path;
use std::process::Command;
use std::sync::Arc;
use std::time::Instant;

use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use serde_json::Value;
use warptile_catalog::{
    BeaconConfig, BeaconGranularity, BeaconService, BeaconVariantQuery, EngineConfig,
    MAGIC_MANIFEST_V9, StoreUri, WarptileEngine,
};
use warptile_core::{ContigId, WindowId};

fn warptile_bin() -> &'static str {
    env!("CARGO_BIN_EXE_warptile")
}

fn run_json(args: &[&str]) -> Value {
    let out = Command::new(warptile_bin()).args(args).output().unwrap();
    assert!(
        out.status.success(),
        "warptile {:?} failed:\nstdout: {}\nstderr: {}",
        args,
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr),
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

fn vcf_data_lines(s: &str) -> Vec<&str> {
    s.lines().filter(|l| !l.starts_with("##")).collect()
}

fn write_multi_window_vcf(path: &Path) {
    // Includes:
    // - chr1:396 (1-based) 10-bp deletion overlapping `--regions chr1:401-600` start (B1)
    // - chr1:501 SNV inside window 0
    // - chr1:65531 (1-based) 15-bp deletion crossing 64 kb window 0 -> window 1 boundary (B1)
    // - chr1:200001 SNV inside window 3
    // - chr2:1001 SNV on chr2
    let vcf = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=248956422>\n",
        "##contig=<ID=chr2,length=242193529>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n",
        "chr1\t396\trs_del1\tACGTACGTAA\tA\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t0/0:50:30\t0/0:50:30\t0/0:50:30\n",
        "chr1\t501\trs1\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t1/1:50:30\t0/0:50:30\t0/0:50:30\n",
        "chr1\t65531\trs_del64k\tACGTACGTACGTACG\tA\t.\tPASS\t.\tGT:GQ:DP\t0/0:50:30\t0/1:50:30\t0/0:50:30\t0/0:50:30\n",
        "chr1\t200001\trs2\tC\tT\t.\tPASS\t.\tGT:GQ:DP\t0/0:50:30\t0/1:50:30\t0/0:50:30\t0/0:50:30\n",
        "chr2\t1001\trs3\tG\tA\t.\tPASS\t.\tGT:GQ:DP\t0/0:50:30\t0/0:50:30\t0/1:50:30\t1/1:50:30\n",
    );
    fs::write(path, vcf).unwrap();
}

#[tokio::test]
async fn migrate_to_v9_and_lazy_read_paths_preserve_exact_parity() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("store");
    let store_s = store.to_str().unwrap();
    let vcf = dir.path().join("cohort.vcf");
    write_multi_window_vcf(&vcf);

    // 1. Build a standard v0.4 store and compact it so it is quiescent.
    run_json(&["init", "--store", store_s, "--plaintext"]);
    run_json(&[
        "ingest",
        "--store",
        store_s,
        "--plaintext",
        "--input",
        vcf.to_str().unwrap(),
    ]);
    run_json(&["compact", "--store", store_s, "--plaintext", "--force"]);

    // Capture baseline v0.4 `an` and `export --regions` outputs (VCF, PGEN, Parquet) including
    // deletions spanning region start (chr1:401-600) AND crossing 64 kb boundary (chr1:65537-65600)!
    let an_before = run_json(&[
        "an",
        "--store",
        store_s,
        "--plaintext",
        "--contig",
        "chr1",
        "--pos",
        "500",
    ]);
    assert_eq!(an_before["ac"], 3);
    assert_eq!(an_before["an_non_star"], 8);
    assert_eq!(an_before["hom_alt_subjects"], 1);
    assert!(an_before.get("v9_lazy_directory").is_none());

    let export_before_vcf = dir.path().join("before.vcf");
    run_json(&[
        "export",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "vcf",
        "--regions",
        "chr1:401-600",
        "--regions",
        "chr1:65537-65600",
        "--output",
        export_before_vcf.to_str().unwrap(),
    ]);
    let vcf_before_text = fs::read_to_string(&export_before_vcf).unwrap();

    let export_before_pgen = dir.path().join("before_pgen");
    run_json(&[
        "export",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "pgen",
        "--regions",
        "chr1:401-600",
        "--regions",
        "chr1:65537-65600",
        "--output",
        export_before_pgen.to_str().unwrap(),
    ]);

    let export_before_pq = dir.path().join("before.parquet");
    run_json(&[
        "export",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "parquet",
        "--regions",
        "chr1:65537-65600",
        "--output",
        export_before_pq.to_str().unwrap(),
    ]);

    // 2. Dry-run migrate must not mutate manifest sequence.
    let dry = run_json(&[
        "migrate",
        "--store",
        store_s,
        "--plaintext",
        "--to-v9",
        "--dry-run",
    ]);
    assert_eq!(dry["status"], "dry_run");
    assert_eq!(dry["plan"]["already_v9"], false);
    assert_eq!(dry["plan"]["alleles"], 5);
    assert_eq!(dry["plan"]["samples"], 4);
    let pre_seq = dry["plan"]["current_seq"].as_u64().unwrap();

    // 3. Atomic migrate --to-v9 with pre-commit manifest backup & full count/digest verification.
    let backup = dir.path().join("pre_v9.manifest.bin");
    let mig = run_json(&[
        "migrate",
        "--store",
        store_s,
        "--plaintext",
        "--to-v9",
        "--backup-manifest",
        backup.to_str().unwrap(),
    ]);
    assert_eq!(mig["status"], "migrated_to_v9");
    assert_eq!(mig["pre_seq"], pre_seq);
    assert!(mig["post_seq"].as_u64().unwrap() > pre_seq);
    assert_eq!(mig["alleles_migrated"], 5);
    assert_eq!(mig["samples_migrated"], 4);
    assert_eq!(mig["pages_preserved_for_backup"], true);
    assert_eq!(mig["verification"]["magic_v9_verified"], true);
    assert_eq!(mig["verification"]["partition_pointers_verified"], true);
    assert_eq!(mig["verification"]["lazy_open_l1_shards_read"], 0);
    assert_eq!(mig["verification"]["verified_alleles"], 5);
    assert_eq!(mig["verification"]["verified_samples"], 4);
    assert!(backup.exists() && fs::metadata(&backup).unwrap().len() > 0);
    assert!(!fs::read(&backup).unwrap().starts_with(&MAGIC_MANIFEST_V9));

    // 4. Second migrate --to-v9 must be a safe no-op (`already_v9`) and M-9: MUST NOT overwrite
    //    the existing pre-V9 `--backup-manifest` file!
    let backup_before_retry = fs::read(&backup).unwrap();
    let again = run_json(&[
        "migrate",
        "--store",
        store_s,
        "--plaintext",
        "--to-v9",
        "--backup-manifest",
        backup.to_str().unwrap(),
    ]);
    assert_eq!(again["status"], "already_v9");
    assert_eq!(again["pre_seq"], mig["post_seq"]);
    assert_eq!(again["post_seq"], mig["post_seq"]);
    assert_eq!(fs::read(&backup).unwrap(), backup_before_retry);

    // 5. Hot read path #1: `warptile an` uses V9 lazy directory + WALP with exact AC/AN parity.
    let an_after = run_json(&[
        "an",
        "--store",
        store_s,
        "--plaintext",
        "--contig",
        "chr1",
        "--pos",
        "500",
    ]);
    assert_eq!(an_after["v9_lazy_directory"], true);
    assert_eq!(an_after["ac"], an_before["ac"]);
    assert_eq!(an_after["an_non_star"], an_before["an_non_star"]);
    assert_eq!(an_after["hom_alt_subjects"], an_before["hom_alt_subjects"]);
    assert_eq!(an_after["allele_uid"], an_before["allele_uid"]);

    // 6. Hot read path #2 (B1): `warptile export --regions` preserves exact parity for VCF, PGEN,
    //    AND Parquet across deletions spanning region start & 64 kb window boundary!
    let export_after_vcf = dir.path().join("after.vcf");
    let exp_status = run_json(&[
        "export",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "vcf",
        "--regions",
        "chr1:401-600",
        "--regions",
        "chr1:65537-65600",
        "--output",
        export_after_vcf.to_str().unwrap(),
    ]);
    assert_eq!(exp_status["v9_lazy_directory"], true);
    assert_eq!(exp_status["sites"], 3);
    assert_eq!(exp_status["samples"], 4);
    assert_eq!(
        vcf_data_lines(&fs::read_to_string(&export_after_vcf).unwrap()),
        vcf_data_lines(&vcf_before_text)
    );

    let export_after_pgen = dir.path().join("after_pgen");
    let pgen_status = run_json(&[
        "export",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "pgen",
        "--regions",
        "chr1:401-600",
        "--regions",
        "chr1:65537-65600",
        "--output",
        export_after_pgen.to_str().unwrap(),
    ]);
    assert_eq!(pgen_status["v9_lazy_directory"], true);
    assert_eq!(
        fs::read(export_after_pgen.with_extension("pgen")).unwrap(),
        fs::read(export_before_pgen.with_extension("pgen")).unwrap()
    );
    assert_eq!(
        fs::read_to_string(export_after_pgen.with_extension("pvar")).unwrap(),
        fs::read_to_string(export_before_pgen.with_extension("pvar")).unwrap()
    );

    let export_after_pq = dir.path().join("after.parquet");
    let pq_status = run_json(&[
        "export",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "parquet",
        "--regions",
        "chr1:65537-65600",
        "--output",
        export_after_pq.to_str().unwrap(),
    ]);
    assert_eq!(pq_status["v9_lazy_directory"], true);
    let count_pq_rows = |p: &Path| -> usize {
        ParquetRecordBatchReaderBuilder::try_new(File::open(p).unwrap())
            .unwrap()
            .build()
            .unwrap()
            .map(|b| b.unwrap().num_rows())
            .sum()
    };
    assert_eq!(
        count_pq_rows(&export_after_pq),
        count_pq_rows(&export_before_pq)
    );
    assert!(count_pq_rows(&export_after_pq) > 0);

    // 7. M13: Window-scoped lazy engine rejects accidental `flush()` while still answering queries.
    let uri = StoreUri::parse(store_s).unwrap();
    let (mut win_eng, win_stats) = WarptileEngine::open_lazy_windows(
        &uri,
        EngineConfig::default(),
        vec![
            WindowId::from_linear_pos(ContigId(1), 500).0
                ..=WindowId::from_linear_pos(ContigId(1), 500).0,
        ],
    )
    .await
    .unwrap();
    assert!(win_stats.used_v9_directory);
    assert!(
        win_eng.flush().await.is_err(),
        "window-scoped lazy engine must refuse accidental flush()"
    );

    // 8. B2: Pending GDPR erasure marker must cause lazy V9 `an` and `export` to fail closed!
    let pending_marker = store.join("warptile_meta/pending_erasure.bin");
    fs::write(&pending_marker, b"corrupt-or-pending").unwrap();
    let blocked_an = Command::new(warptile_bin())
        .args([
            "an",
            "--store",
            store_s,
            "--plaintext",
            "--contig",
            "chr1",
            "--pos",
            "500",
        ])
        .output()
        .unwrap();
    assert!(
        !blocked_an.status.success(),
        "V9 lazy `an` must fail closed when pending_erasure.bin exists"
    );
    fs::remove_file(&pending_marker).unwrap();

    // 9. Hot read path #3: Lazy V9 `BeaconService` (M1 auth/assembly before I/O + H6 live refresh
    //    on GDPR erasure/commit!).
    let t0 = Instant::now();
    let lazy_eng = WarptileEngine::open_local(
        &store,
        EngineConfig {
            lazy_directory: true,
            ..EngineConfig::default()
        },
    )
    .await
    .unwrap();
    let open_ms = t0.elapsed().as_secs_f64() * 1_000.0;
    assert!(lazy_eng.is_lazy_readonly());
    assert!(
        lazy_eng
            .current_snapshot()
            .encode()
            .unwrap()
            .starts_with(&MAGIC_MANIFEST_V9)
    );
    assert_eq!(lazy_eng.open_paged_directory().stats().shards_read, 0);
    assert!(open_ms < 500.0, "cold lazy open took {open_ms:.2} ms");

    let mut bcfg = BeaconConfig::default_human("GRCh38");
    bcfg.min_count_threshold = 0;
    bcfg.max_granularity = BeaconGranularity::Aggregated;
    bcfg.contigs.insert("chr1".to_owned(), (ContigId(1), None));
    bcfg.contigs.insert("chr2".to_owned(), (ContigId(2), None));
    bcfg.bearer_tokens.insert(
        "secret-token".to_owned(),
        warptile_core::duo::AccessRequest::general(),
    );
    let beacon = BeaconService::new(Arc::new(lazy_eng), bcfg, None);

    // M1: Unauthorized (401/403) and assembly mismatch (400) MUST do 0 window loads!
    let unauth = beacon
        .handle_g_variants_async(
            &BeaconVariantQuery {
                reference_name: "chr1".to_owned(),
                start: 500,
                reference_bases: "A".to_owned(),
                alternate_bases: "G".to_owned(),
                assembly_id: Some("GRCh38".to_owned()),
                requested_granularity: Some(BeaconGranularity::Aggregated),
                duo_codes: None,
            },
            None,
        )
        .await;
    assert_eq!(unauth.status, 401);
    assert_eq!(beacon.cached_lazy_windows(), 0);

    let bad_asm = beacon
        .handle_g_variants_async(
            &BeaconVariantQuery {
                reference_name: "chr1".to_owned(),
                start: 500,
                reference_bases: "A".to_owned(),
                alternate_bases: "G".to_owned(),
                assembly_id: Some("GRCh37".to_owned()),
                requested_granularity: Some(BeaconGranularity::Aggregated),
                duo_codes: None,
            },
            Some("secret-token"),
        )
        .await;
    assert_eq!(bad_asm.status, 400);
    assert_eq!(beacon.cached_lazy_windows(), 0);

    // Authorized requests hydrate on demand and return exact counts.
    let indiv = beacon
        .handle_individuals_async(Some("secret-token"), None, Some(BeaconGranularity::Count))
        .await;
    assert_eq!(indiv.status, 200);
    assert_eq!(indiv.body["responseSummary"]["numTotalResults"], 4);

    let gvar = beacon
        .handle_g_variants_async(
            &BeaconVariantQuery {
                reference_name: "chr1".to_owned(),
                start: 500,
                reference_bases: "A".to_owned(),
                alternate_bases: "G".to_owned(),
                assembly_id: Some("GRCh38".to_owned()),
                requested_granularity: Some(BeaconGranularity::Aggregated),
                duo_codes: None,
            },
            Some("secret-token"),
        )
        .await;
    assert_eq!(gvar.status, 200);
    assert_eq!(gvar.body["responseSummary"]["exists"], true);
    assert_eq!(beacon.cached_lazy_windows(), 1);
    let freq = &gvar.body["response"]["resultSets"][0]["results"][0]["frequencyInPopulations"][0]["frequencies"]
        [0];
    assert_eq!(freq["alleleCount"], 3);
    assert_eq!(freq["alleleNumber"], 8);

    // H6: Shred subject 2 (hom-alt 1/1 carrier of rs1) + compact while Beacon is alive; Beacon
    // must automatically detect manifest sequence advance, clear cache, and serve updated counts!
    run_json(&[
        "delete",
        "--store",
        store_s,
        "--plaintext",
        "--shred-subject",
        "2",
    ]);
    run_json(&["compact", "--store", store_s, "--plaintext", "--force"]);

    let indiv_after = beacon
        .handle_individuals_async(Some("secret-token"), None, Some(BeaconGranularity::Count))
        .await;
    assert_eq!(indiv_after.status, 200);
    assert_eq!(indiv_after.body["responseSummary"]["numTotalResults"], 3);

    let gvar_after = beacon
        .handle_g_variants_async(
            &BeaconVariantQuery {
                reference_name: "chr1".to_owned(),
                start: 500,
                reference_bases: "A".to_owned(),
                alternate_bases: "G".to_owned(),
                assembly_id: Some("GRCh38".to_owned()),
                requested_granularity: Some(BeaconGranularity::Aggregated),
                duo_codes: None,
            },
            Some("secret-token"),
        )
        .await;
    assert_eq!(gvar_after.status, 200);
    let freq_after = &gvar_after.body["response"]["resultSets"][0]["results"][0]["frequencyInPopulations"]
        [0]["frequencies"][0];
    assert_eq!(freq_after["alleleCount"], 1);
    assert_eq!(freq_after["alleleNumber"], 6);

    // 10. H7 + LOW: Dry-run rollback plan + real rollback clears BOTH directory and meta_catalog
    //     so committed manifest is non-V9 (`!starts_with(&MAGIC_MANIFEST_V9)`).
    let rb_dry = run_json(&[
        "migrate",
        "--store",
        store_s,
        "--plaintext",
        "--rollback-to-flat",
        "--dry-run",
    ]);
    assert_eq!(rb_dry["status"], "dry_run");
    assert_eq!(rb_dry["target"], "flat");
    assert_eq!(rb_dry["plan"]["currently_v9"], true);

    let rb = run_json(&[
        "migrate",
        "--store",
        store_s,
        "--plaintext",
        "--rollback-to-flat",
    ]);
    assert_eq!(rb["status"], "rolled_back_to_flat");
    let flat_eng = WarptileEngine::open_local(&store, EngineConfig::default())
        .await
        .unwrap();
    let flat_bytes = flat_eng.current_snapshot().encode().unwrap();
    assert!(
        !flat_bytes.starts_with(&MAGIC_MANIFEST_V9),
        "rolled-back manifest must NOT encode with MAGIC_MANIFEST_V9"
    );
    let an_rb = run_json(&[
        "an",
        "--store",
        store_s,
        "--plaintext",
        "--contig",
        "chr1",
        "--pos",
        "500",
    ]);
    assert_eq!(an_rb["ac"], 1);
    assert_eq!(an_rb["an_non_star"], 6);
}

#[test]
fn v9_lazy_export_disambiguates_duplicate_sample_names_like_eager() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("dup_store");
    let store_s = store.to_str().unwrap();
    let vcf = dir.path().join("dup.vcf");
    fs::write(
        &vcf,
        concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr1,length=248956422>\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDUP\n",
            "chr1\t501\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n",
        ),
    )
    .unwrap();
    run_json(&["init", "--store", store_s, "--plaintext"]);
    run_json(&[
        "ingest",
        "--store",
        store_s,
        "--plaintext",
        "--subject-id",
        "1",
        "--input",
        vcf.to_str().unwrap(),
    ]);
    run_json(&[
        "ingest",
        "--store",
        store_s,
        "--plaintext",
        "--subject-id",
        "2",
        "--input",
        vcf.to_str().unwrap(),
    ]);
    run_json(&["compact", "--store", store_s, "--plaintext", "--force"]);

    let eager_vcf = dir.path().join("eager.vcf");
    run_json(&[
        "export",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "vcf",
        "--regions",
        "chr1:400-600",
        "--output",
        eager_vcf.to_str().unwrap(),
    ]);
    run_json(&["migrate", "--store", store_s, "--plaintext", "--to-v9"]);

    let lazy_vcf = dir.path().join("lazy.vcf");
    let st = run_json(&[
        "export",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "vcf",
        "--regions",
        "chr1:400-600",
        "--output",
        lazy_vcf.to_str().unwrap(),
    ]);
    assert_eq!(st["v9_lazy_directory"], true);
    let lazy_text = fs::read_to_string(&lazy_vcf).unwrap();
    assert!(lazy_text.contains("DUP.S1\tDUP.S2"), "{lazy_text}");
    assert_eq!(
        vcf_data_lines(&lazy_text),
        vcf_data_lines(&fs::read_to_string(&eager_vcf).unwrap())
    );
}
