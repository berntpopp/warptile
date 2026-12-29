//! Integration tests for Issue #31: Apache `DataFusion` SQL `TableProvider` (`variants`,
//! `annotations`, `subjects`, `genotypes`), window/region & `.wtl.ann` consequence-bitmap
//! pushdown (`0` `.wtl` decodes on pruned windows), and `warptile sql` CLI formats.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::fs::{self, File};
use std::process::Command;

use arrow_ipc::reader::FileReader as IpcFileReader;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use serde_json::Value;
use warptile_sql::{SqlOpenOptions, WarptileSqlSession};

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

fn setup_annotated_v9_store(dir: &std::path::Path) -> String {
    let store = dir.join("store");
    let store_s = store.to_str().unwrap().to_owned();
    // 3 disjoint 64 kb windows:
    // - chr1 window 0 (pos 501): missense
    // - chr1 window 3 (pos 200001): loss_of_function
    // - chr2 window 0 (pos 1001): synonymous
    let vcf = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=248956422>\n",
        "##contig=<ID=chr2,length=242193529>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE\tBOB\tCAROL\n",
        "chr1\t501\t.\tA\tG\t.\tPASS\t.\tGT:GQ\t0/1:50\t0/0:50\t0/0:50\n",
        "chr1\t200001\t.\tC\tT\t.\tPASS\t.\tGT:GQ\t0/1:50\t1/1:50\t0/0:50\n",
        "chr2\t1001\t.\tG\tA\t.\tPASS\t.\tGT:GQ\t0/0:50\t0/0:50\t1/1:50\n",
    );
    let vcf_path = dir.join("cohort.vcf");
    fs::write(&vcf_path, vcf).unwrap();

    run_json(&["init", "--store", &store_s, "--plaintext"]);
    run_json(&[
        "ingest",
        "--store",
        &store_s,
        "--plaintext",
        "--input",
        vcf_path.to_str().unwrap(),
    ]);
    run_json(&["compact", "--store", &store_s, "--plaintext", "--force"]);

    // Fetch AlleleUids and attach distinct consequence classes on each window.
    let uid_w0 = run_json(&[
        "an",
        "--store",
        &store_s,
        "--plaintext",
        "--contig",
        "chr1",
        "--pos",
        "500",
    ])["allele_uid"]
        .as_str()
        .unwrap()
        .to_owned();
    let uid_w3 = run_json(&[
        "an",
        "--store",
        &store_s,
        "--plaintext",
        "--contig",
        "chr1",
        "--pos",
        "200000",
    ])["allele_uid"]
        .as_str()
        .unwrap()
        .to_owned();
    let chr2_uid = run_json(&[
        "an",
        "--store",
        &store_s,
        "--plaintext",
        "--contig",
        "chr2",
        "--pos",
        "1000",
    ])["allele_uid"]
        .as_str()
        .unwrap()
        .to_owned();

    for (uid, cons) in [
        (&uid_w0, "missense"),
        (&uid_w3, "loss-of-function"),
        (&chr2_uid, "synonymous"),
    ] {
        run_json(&[
            "annotate",
            "--store",
            &store_s,
            "--plaintext",
            "--allele",
            uid,
            "--consequence",
            cons,
        ]);
    }

    // Upgrade to V9 so WALP/WCSP metadata is also populated natively for SQL.
    run_json(&["migrate", "--store", &store_s, "--plaintext", "--to-v9"]);
    store_s
}

#[tokio::test]
async fn datafusion_sql_prunes_windows_by_region_and_consequence_bitmap() {
    let dir = tempfile::tempdir().unwrap();
    let store_s = setup_annotated_v9_store(dir.path());

    let session = WarptileSqlSession::open(
        &store_s,
        SqlOpenOptions {
            plaintext: true,
            ..SqlOpenOptions::default()
        },
    )
    .await
    .unwrap();

    // 1. Region pushdown: query ONLY chr1:1-1000 -> prunes chr1 window 3 AND chr2 window 0!
    session.reset_metrics();
    let batches = session
        .execute_sql(
            "SELECT contig, pos_1based, ref, alt, ac, an_non_star, consequence \
             FROM variants WHERE contig = 'chr1' AND pos_1based BETWEEN 1 AND 1000",
        )
        .await
        .unwrap();
    let rows = warptile_sql::format_batches_json(&batches).unwrap();
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0]["contig"], "chr1");
    assert_eq!(rows[0]["pos_1based"], 501);
    assert_eq!(rows[0]["ref"], "A");
    assert_eq!(rows[0]["alt"], "G");
    assert_eq!(rows[0]["ac"], 1);
    assert_eq!(rows[0]["an_non_star"], 6);
    assert_eq!(rows[0]["consequence"], "missense");
    let m1 = session.metrics();
    assert_eq!(m1.windows_total, 3);
    assert_eq!(m1.windows_pruned_region, 2);
    assert_eq!(
        m1.tiles_decoded, 1,
        "only the 1 matching window tile should decode"
    );

    // 2. Consequence-bitmap pushdown: query ONLY loss_of_function -> prunes 2 windows via
    //    .wtl.ann BEFORE touching .wtl genotype tiles!
    session.reset_metrics();
    let batches = session
        .execute_sql(
            "SELECT contig, pos_1based, ac, hom_alt_subjects \
             FROM variants WHERE consequence = 'loss_of_function'",
        )
        .await
        .unwrap();
    let rows = warptile_sql::format_batches_json(&batches).unwrap();
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0]["contig"], "chr1");
    assert_eq!(rows[0]["pos_1based"], 200_001);
    assert_eq!(rows[0]["ac"], 3);
    assert_eq!(rows[0]["hom_alt_subjects"], 1);
    let m2 = session.metrics();
    assert_eq!(m2.windows_pruned_consequence, 2);
    assert_eq!(m2.tiles_decoded, 1);

    // 3. `annotations` table reads ONLY .wtl.ann (`0` .wtl tile decodes!).
    session.reset_metrics();
    let ann_batches = session
        .execute_sql("SELECT contig, consequence, COUNT(*) AS n FROM annotations GROUP BY contig, consequence ORDER BY contig, consequence")
        .await
        .unwrap();
    let ann_rows = warptile_sql::format_batches_json(&ann_batches).unwrap();
    assert_eq!(ann_rows.len(), 3);
    assert_eq!(session.metrics().tiles_decoded, 0);

    // 4. `subjects` and `genotypes` JOIN with pushdown!
    let join_batches = session
        .execute_sql(
            "SELECT s.sample_name, g.contig, g.pos_1based, g.dosage \
             FROM genotypes g JOIN subjects s ON g.subject_id = s.subject_id \
             WHERE g.contig = 'chr2' ORDER BY s.sample_name",
        )
        .await
        .unwrap();
    let join_rows = warptile_sql::format_batches_json(&join_batches).unwrap();
    assert_eq!(join_rows.len(), 1);
    assert_eq!(join_rows[0]["sample_name"], "CAROL");
    assert_eq!(join_rows[0]["dosage"], 2);
}

#[test]
fn warptile_sql_cli_outputs_json_tsv_parquet_and_arrow_ipc() {
    let dir = tempfile::tempdir().unwrap();
    let store_s = setup_annotated_v9_store(dir.path());

    // JSON output with pushdown telemetry.
    let res = run_json(&[
        "sql",
        "--store",
        &store_s,
        "--plaintext",
        "--format",
        "json",
        "SELECT contig, pos_1based, ac FROM variants WHERE consequence = 'loss_of_function'",
    ]);
    assert_eq!(res["row_count"], 1);
    assert_eq!(res["rows"][0]["pos_1based"], 200_001);
    assert_eq!(res["pushdown"]["windows_pruned_consequence"], 2);

    // Parquet export + round-trip via `parquet::arrow::arrow_reader`.
    let pq_path = dir.path().join("sql_out.parquet");
    let pq_status = run_json(&[
        "sql",
        "--store",
        &store_s,
        "--plaintext",
        "--format",
        "parquet",
        "--out",
        pq_path.to_str().unwrap(),
        "SELECT contig, pos_1based, ac FROM variants ORDER BY contig, pos_1based",
    ]);
    assert_eq!(pq_status["rows"], 3);
    let pq_file = File::open(&pq_path).unwrap();
    let pq_reader = ParquetRecordBatchReaderBuilder::try_new(pq_file)
        .unwrap()
        .build()
        .unwrap();
    let pq_rows: usize = pq_reader.map(|b| b.unwrap().num_rows()).sum();
    assert_eq!(pq_rows, 3);

    // Arrow IPC export + round-trip via `arrow_ipc::reader::FileReader`.
    let ipc_path = dir.path().join("sql_out.arrow");
    let ipc_status = run_json(&[
        "sql",
        "--store",
        &store_s,
        "--plaintext",
        "--format",
        "arrow-ipc",
        "--out",
        ipc_path.to_str().unwrap(),
        "SELECT contig, pos_1based, ac FROM variants WHERE contig = 'chr1' ORDER BY pos_1based",
    ]);
    assert_eq!(ipc_status["rows"], 2);
    let ipc_file = File::open(&ipc_path).unwrap();
    let ipc_reader = IpcFileReader::try_new(ipc_file, None).unwrap();
    let ipc_rows: usize = ipc_reader.map(|b| b.unwrap().num_rows()).sum();
    assert_eq!(ipc_rows, 2);
}
