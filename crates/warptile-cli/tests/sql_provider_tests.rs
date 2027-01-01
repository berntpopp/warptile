//! Integration tests for Issue #31: Apache `DataFusion` SQL `TableProvider` (`variants`,
//! `annotations`, `subjects`, `genotypes`), window/region & `.wtl.ann` consequence-bitmap
//! pushdown (`0` `.wtl` decodes on pruned windows), and `warptile sql` CLI formats.

#![cfg(feature = "sql")]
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
        m1.tiles_decoded, 0,
        "the stored summary of the window has the counts"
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
    assert_eq!(m2.tiles_decoded, 0);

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

    // 5. H8: DDL, DML, COPY, CREATE EXTERNAL TABLE, and SET must all be strictly rejected!
    for forbidden in [
        "COPY (SELECT * FROM variants) TO '/tmp/exfil.csv'",
        "CREATE EXTERNAL TABLE ext STORED AS CSV LOCATION '/etc/passwd'",
        "INSERT INTO variants VALUES ('chr1',0,1,'A','G','0',1,2,2,0,0.5,1,0,1,'missense')",
        "SET datafusion.execution.batch_size = 1",
    ] {
        assert!(
            session.execute_sql(forbidden).await.is_err(),
            "forbidden statement must fail closed: {forbidden}"
        );
    }

    // 6. H9: `EXPLAIN` must perform ZERO window scans and ZERO tile decodes!
    session.reset_metrics();
    let explain = session
        .execute_sql("EXPLAIN SELECT contig, pos_1based FROM variants WHERE contig = 'chr1'")
        .await
        .unwrap();
    assert_ne!(explain.len(), 0);
    let em = session.metrics();
    assert_eq!(em.windows_total, 0);
    assert_eq!(em.tiles_decoded, 0);

    // 7. H-1: Plain string semantics for `consequence` across `=`, `!=`, `OR`, and `CASE`!
    session.reset_metrics();
    let lof_eq = session
        .execute_sql(
            "SELECT contig, pos_1based FROM variants WHERE consequence = 'loss_of_function'",
        )
        .await
        .unwrap();
    let lof_rows = warptile_sql::format_batches_json(&lof_eq).unwrap();
    assert_eq!(lof_rows.len(), 1);
    assert_eq!(lof_rows[0]["pos_1based"], 200_001);
    assert_eq!(session.metrics().tiles_decoded, 0);

    let neq = session
        .execute_sql(
            "SELECT pos_1based FROM variants WHERE consequence != 'missense' ORDER BY pos_1based",
        )
        .await
        .unwrap();
    assert_eq!(warptile_sql::format_batches_json(&neq).unwrap().len(), 2);

    let or_mix = session
        .execute_sql(
            "SELECT pos_1based FROM variants WHERE consequence = 'missense' OR ac >= 2 ORDER BY pos_1based",
        )
        .await
        .unwrap();
    assert!(warptile_sql::format_batches_json(&or_mix).unwrap().len() >= 2);

    let case_q = session
        .execute_sql(
            "SELECT SUM(CASE WHEN consequence = 'loss_of_function' THEN 1 ELSE 0 END) AS n_lof \
             FROM variants",
        )
        .await
        .unwrap();
    assert_eq!(
        warptile_sql::format_batches_json(&case_q).unwrap()[0]["n_lof"],
        1
    );

    // 8. LOW: Empty SQL result preserves schema headers!
    let (empty_schema, empty_batches) = session
        .execute_sql_with_schema("SELECT contig, pos_1based, ac FROM variants WHERE 1 = 0")
        .await
        .unwrap();
    assert_eq!(empty_schema.fields().len(), 3);
    assert!(empty_batches.iter().all(|b| b.num_rows() == 0));
    let empty_tsv = warptile_sql::format_batches_tsv(&empty_schema, &empty_batches).unwrap();
    assert_eq!(empty_tsv, "contig\tpos_1based\tac\n");
}

#[tokio::test]
async fn sql_pre_v9_wmeta_multiclass_stripe_prune_custom_contig_and_deactivated_filter() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("pre_v9_store");
    let store_s = store.to_str().unwrap();
    let vcf1 = dir.path().join("s1.vcf");
    let vcf2 = dir.path().join("s2.vcf");
    // Subject 1 (stripe 0) carries a private allele on custom contig `chrCustom` + shared chr1 allele.
    fs::write(
        &vcf1,
        concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr1,length=248956422>\n",
            "##contig=<ID=chrCustom,length=1000000>\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE_PRE\n",
            "chr1\t501\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            "chrCustom\t701\t.\tC\tT\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
        ),
    )
    .unwrap();
    // Subject 65537 (stripe 1!) carries chr1:501 so we have 2 distinct stripes for M11!
    fs::write(
        &vcf2,
        concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr1,length=248956422>\n",
            "##contig=<ID=chrCustom,length=1000000>\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tBOB_STRIPE1\n",
            "chr1\t501\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t1/1:50:30\n",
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
        vcf1.to_str().unwrap(),
    ]);
    run_json(&[
        "ingest",
        "--store",
        store_s,
        "--plaintext",
        "--subject-id",
        "65537",
        "--input",
        vcf2.to_str().unwrap(),
    ]);
    // M12: Assign BOTH missense AND loss_of_function to chr1:501!
    let uid_chr1 = run_json(&[
        "an",
        "--store",
        store_s,
        "--plaintext",
        "--contig",
        "chr1",
        "--pos",
        "500",
    ])["allele_uid"]
        .as_str()
        .unwrap()
        .to_owned();
    run_json(&[
        "annotate",
        "--store",
        store_s,
        "--plaintext",
        "--allele",
        &uid_chr1,
        "--contig",
        "chr1",
        "--pos",
        "500",
        "--consequence",
        "missense,loss-of-function",
    ]);
    run_json(&["compact", "--store", store_s, "--plaintext", "--force"]);

    // H10: Pre-V9 store (binary `alleles.wmeta`, NOT migrated!) via `warptile sql` CLI returns
    // real REF/ALT bases, real sample names, and exact custom contig name (`H11`).
    let pre_v9_vars = run_json(&[
        "sql",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "json",
        "SELECT contig, pos_1based, ref, alt, ac FROM variants ORDER BY contig, pos_1based",
    ]);
    assert_eq!(pre_v9_vars["row_count"], 2);
    assert_eq!(pre_v9_vars["rows"][0]["contig"], "chr1");
    assert_eq!(pre_v9_vars["rows"][0]["ref"], "A");
    assert_eq!(pre_v9_vars["rows"][0]["alt"], "G");
    assert_eq!(pre_v9_vars["rows"][1]["contig"], "chrCustom");
    assert_eq!(pre_v9_vars["rows"][1]["ref"], "C");
    assert_eq!(pre_v9_vars["rows"][1]["alt"], "T");

    let pre_v9_subjs = run_json(&[
        "sql",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "json",
        "SELECT subject_id, sample_name FROM subjects ORDER BY subject_id",
    ]);
    assert_eq!(pre_v9_subjs["rows"][0]["sample_name"], "ALICE_PRE");
    assert_eq!(pre_v9_subjs["rows"][1]["sample_name"], "BOB_STRIPE1");

    // H-1: Plain string semantics on `variants.consequence` (`''` for unannotated, exact
    // comma-joined `'missense,loss_of_function'`, `!=`, `OR` mix, `CASE`) AND normalized
    // per-class rows on `annotations`!
    let unann = run_json(&[
        "sql",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "json",
        "SELECT contig, pos_1based FROM variants WHERE consequence = ''",
    ]);
    assert_eq!(unann["row_count"], 1);
    assert_eq!(unann["rows"][0]["contig"], "chrCustom");

    let joined_eq = run_json(&[
        "sql",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "json",
        "SELECT pos_1based FROM variants WHERE consequence = 'missense,loss_of_function'",
    ]);
    assert_eq!(joined_eq["row_count"], 1);
    assert_eq!(joined_eq["rows"][0]["pos_1based"], 501);

    for q in [
        "SELECT pos_1based FROM annotations WHERE consequence = 'loss_of_function'",
        "SELECT pos_1based FROM annotations WHERE consequence = 'missense'",
        "SELECT v.pos_1based FROM variants v JOIN annotations a ON v.allele_uid = a.allele_uid \
         WHERE a.consequence = 'loss_of_function'",
    ] {
        let r = run_json(&[
            "sql",
            "--store",
            store_s,
            "--plaintext",
            "--format",
            "json",
            q,
        ]);
        assert_eq!(
            r["row_count"], 1,
            "query failed for multi-class allele: {q}"
        );
        assert_eq!(r["rows"][0]["pos_1based"], 501);
    }

    // M-5 + M-11: Stripe pushdown in `genotypes` prunes untouched stripe BEFORE decoding tiles!
    let pruned_gt = run_json(&[
        "sql",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "json",
        "SELECT subject_id, stripe_id, dosage FROM genotypes WHERE contig = 'chr1' AND pos_1based = 501 AND stripe_id = 1",
    ]);
    assert_eq!(pruned_gt["row_count"], 1);
    assert_eq!(pruned_gt["rows"][0]["subject_id"], 65537);
    assert_eq!(pruned_gt["rows"][0]["dosage"], 2);
    assert_eq!(pruned_gt["pushdown"]["stripes_pruned"], 1);
    assert_eq!(pruned_gt["pushdown"]["tiles_decoded"], 1);

    // M-10: Retract ALICE_PRE's callset -> her private `chrCustom:701` allele (`ac == 0`) MUST NOT
    // appear in SQL `variants`!
    run_json(&[
        "delete",
        "--store",
        store_s,
        "--plaintext",
        "--callset-id",
        "1",
    ]);
    let after_del = run_json(&[
        "sql",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "json",
        "SELECT contig, pos_1based, ac FROM variants ORDER BY contig, pos_1based",
    ]);
    assert_eq!(after_del["row_count"], 1);
    assert_eq!(after_del["rows"][0]["contig"], "chr1");
    assert_eq!(after_del["rows"][0]["ac"], 2);

    // M-7: Multi-modality SV precedence parity between `variants` and `genotypes`!
    let sv_hifi = dir.path().join("sv_hifi.vcf");
    let sv_srs = dir.path().join("sv_srs.vcf");
    let sv_header = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=248956422>\n",
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SVTYPE\">\n",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"END\">\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE_PRE\n",
    );
    fs::write(
        &sv_hifi,
        format!("{sv_header}chr1\t2001\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2500\tGT:GQ:DP\t1/1:50:30\n"),
    )
    .unwrap();
    fs::write(
        &sv_srs,
        format!("{sv_header}chr1\t2001\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2500\tGT:GQ:DP\t0/1:50:30\n"),
    )
    .unwrap();
    run_json(&[
        "ingest",
        "--store",
        store_s,
        "--plaintext",
        "--subject-id",
        "1",
        "--modality",
        "srs-wgs",
        "--input",
        sv_srs.to_str().unwrap(),
    ]);
    run_json(&[
        "ingest",
        "--store",
        store_s,
        "--plaintext",
        "--subject-id",
        "1",
        "--modality",
        "hifi-wgs",
        "--input",
        sv_hifi.to_str().unwrap(),
    ]);
    let sv_gt = run_json(&[
        "sql",
        "--store",
        store_s,
        "--plaintext",
        "--format",
        "json",
        "SELECT subject_id, dosage, modality FROM genotypes WHERE contig = 'chr1' AND pos_1based = 2001",
    ]);
    assert_eq!(sv_gt["row_count"], 1);
    assert_eq!(sv_gt["rows"][0]["dosage"], 2);
    assert_eq!(sv_gt["rows"][0]["modality"], "hifi-wgs");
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

/// Two deletions of one position differ in SQL by more than their identifier.
#[test]
fn symbolic_alleles_of_one_position_have_their_end() {
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name).to_str().unwrap().to_owned();
    let (store, input) = (path("store"), path("sv.vcf"));
    let vcf = "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=242193529>\n\
        ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
        chr2\t7000\t.\tA\t<DEL>\t.\t.\tEND=7900\tGT\t0/1\n\
        chr2\t7000\t.\tA\t<DEL>\t.\t.\tEND=250000\tGT\t0/1\n\
        chr2\t9000\t.\tACG\tA\t.\t.\t.\tGT\t0/1\n";
    fs::write(&input, vcf).unwrap();
    run_json(&["init", "--store", &store, "--plaintext"]);
    run_json(&[
        "ingest",
        "--store",
        &store,
        "--plaintext",
        "--input",
        &input,
    ]);
    let query = "SELECT pos_1based, end_1based FROM variants ORDER BY 1, 2";
    let args = ["sql", "--store", &store, "--plaintext", query];
    let out = Command::new(warptile_bin()).args(args).output().unwrap();
    let text = String::from_utf8(out.stdout).unwrap();
    let rows: Vec<&str> = text.lines().skip(1).collect();
    assert_eq!(rows, ["7000\t7900", "7000\t250000", "9000\t9002"]);
}
