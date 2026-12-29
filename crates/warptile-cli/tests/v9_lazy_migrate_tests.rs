//! Integration tests for Issue #29: `warptile migrate --to-v9` (atomic upgrade, dry-run,
//! idempotency, backup/rollback) and V9 `WMDR`/`WALP`/`WCSP` lazy read paths (`warptile an`,
//! `warptile export --region`, and lazy V9 `BeaconService`).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::fs;
use std::path::Path;
use std::process::Command;
use std::sync::Arc;
use std::time::Instant;

use serde_json::Value;
use warptile_catalog::{
    BeaconConfig, BeaconGranularity, BeaconService, BeaconVariantQuery, EngineConfig,
    MAGIC_MANIFEST_V9, WarptileEngine,
};
use warptile_core::ContigId;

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
    // 3 windows across chr1 and chr2 so region-scoped lazy reads prune untouched windows!
    let vcf = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=248956422>\n",
        "##contig=<ID=chr2,length=242193529>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n",
        "chr1\t501\trs1\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t1/1:50:30\t0/0:50:30\t0/0:50:30\n",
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

    // Capture baseline v0.4 `an` and `export --region` outputs.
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

    let export_before = dir.path().join("before.vcf");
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
        export_before.to_str().unwrap(),
    ]);
    let vcf_before_text = fs::read_to_string(&export_before).unwrap();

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
    assert_eq!(dry["plan"]["alleles"], 3);
    assert_eq!(dry["plan"]["samples"], 4);
    let pre_seq = dry["plan"]["current_seq"].as_u64().unwrap();

    // 3. Atomic migrate --to-v9 with manifest backup & full verification.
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
    assert_eq!(mig["alleles_migrated"], 3);
    assert_eq!(mig["samples_migrated"], 4);
    assert_eq!(mig["verification"]["magic_v9_verified"], true);
    assert_eq!(mig["verification"]["lazy_open_l1_shards_read"], 0);
    assert_eq!(mig["verification"]["verified_sample_spot_check"], true);
    assert_eq!(mig["verification"]["verified_allele_spot_check"], true);
    assert!(backup.exists() && fs::metadata(&backup).unwrap().len() > 0);

    // 4. Second migrate --to-v9 must be a safe no-op (`already_v9`).
    let again = run_json(&["migrate", "--store", store_s, "--plaintext", "--to-v9"]);
    assert_eq!(again["status"], "already_v9");
    assert_eq!(again["pre_seq"], mig["post_seq"]);
    assert_eq!(again["post_seq"], mig["post_seq"]);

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

    // 6. Hot read path #2: `warptile export --region` uses V9 lazy directory + WALP/WCSP with
    //    exact VCF genotype parity.
    let export_after = dir.path().join("after.vcf");
    let exp_status = run_json(&[
        "export",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "vcf",
        "--regions",
        "chr1:400-600",
        "--output",
        export_after.to_str().unwrap(),
    ]);
    assert_eq!(exp_status["v9_lazy_directory"], true);
    assert_eq!(exp_status["sites"], 1);
    assert_eq!(exp_status["samples"], 4);
    let vcf_after_text = fs::read_to_string(&export_after).unwrap();
    assert_eq!(
        vcf_data_lines(&vcf_after_text),
        vcf_data_lines(&vcf_before_text)
    );

    // 7. Hot read path #3: Lazy V9 `BeaconService` opens in O(1) with 0 L1 shard reads and
    //    hydrates ONLY the queried window on demand!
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
    let beacon = BeaconService::new(Arc::new(lazy_eng), bcfg, None);

    let indiv = beacon
        .handle_individuals_async(None, None, Some(BeaconGranularity::Count))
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
            None,
        )
        .await;
    assert_eq!(gvar.status, 200);
    assert_eq!(gvar.body["responseSummary"]["exists"], true);
    let freq = &gvar.body["response"]["resultSets"][0]["results"][0]["frequencyInPopulations"][0]["frequencies"]
        [0];
    assert_eq!(freq["alleleCount"], 3);
    assert_eq!(freq["alleleNumber"], 8);

    // 8. Safe rollback to flat manifest preserves 100% of data.
    let rb = run_json(&[
        "migrate",
        "--store",
        store_s,
        "--plaintext",
        "--rollback-to-flat",
    ]);
    assert_eq!(rb["status"], "rolled_back_to_flat");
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
    assert_eq!(an_rb["ac"], 3);
    assert_eq!(an_rb["an_non_star"], 8);
}
