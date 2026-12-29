//! Integration tests for #31: binary Parquet & Arrow IPC export (`warptile export --format parquet`
//! and `--format arrow-ipc`) with lossless round-trip verification against `--format arrow-json`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fs::{self, File};
use std::io::Cursor;

use arrow_array::cast::AsArray;
use arrow_array::types::{Float64Type, UInt32Type, UInt64Type};
use arrow_ipc::reader::FileReader as IpcFileReader;
use common::{HEADER, Store};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use serde_json::Value;

const COHORT_RECORDS: &str = "\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
chr1\t100\trs1\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t./.:.:.\t0/0:40:20
chr1\t200\trs2\tC\tT\t60\tPASS\t.\tGT:GQ:DP\t1/1:60:35\t0/1:45:22\t0/0:33:19
chr1\t300\t.\tG\tA\t40\tLowQual\t.\tGT:GQ:DP\t0/1:70:31\t0/0:99:30\t0/0:25:18
chrX\t50000000\trs3\tT\tC\t55\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t1:50:15\t0/0:50:30
";

fn build_cohort_store() -> Store {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("in.vcf", &format!("{HEADER}{COHORT_RECORDS}"));
    let map = store.write(
        "map.tsv",
        "sample\tsubject_id\tsex\nA\t10\tF\nB\t20\tM\nC\t30\tunknown\n",
    );
    store.run("ingest", &["--input", &vcf, "--samples", &map]);
    store
}

fn read_parquet_batches(path: &str) -> Vec<arrow_array::RecordBatch> {
    let file = File::open(path).unwrap();
    let reader = ParquetRecordBatchReaderBuilder::try_new(file)
        .unwrap()
        .build()
        .unwrap();
    reader.collect::<Result<Vec<_>, _>>().unwrap()
}

fn read_ipc_batches(bytes: &[u8]) -> Vec<arrow_array::RecordBatch> {
    let reader = IpcFileReader::try_new(Cursor::new(bytes), None).unwrap();
    reader.collect::<Result<Vec<_>, _>>().unwrap()
}

#[test]
fn cohort_parquet_and_arrow_ipc_match_arrow_json() {
    let store = build_cohort_store();
    let json_path = store.path("cohort.arrow.json");
    let parquet_path = store.path("cohort.parquet");
    let ipc_path = store.path("cohort.arrow");

    let j_rep = store.run(
        "export",
        &["--format", "arrow-json", "--output", &json_path],
    );
    let p_rep = store.run(
        "export",
        &["--format", "parquet", "--output", &parquet_path],
    );
    let i_rep = store.run("export", &["--format", "arrow-ipc", "--output", &ipc_path]);

    assert_eq!(p_rep["format"], "parquet");
    assert_eq!(i_rep["format"], "arrow-ipc");
    assert_eq!(p_rep["rows"], 4);
    assert_eq!(i_rep["rows"], 4);
    assert_eq!(p_rep["rows"], j_rep["rows"]);
    assert_eq!(p_rep["columns"], j_rep["columns"]);
    assert_eq!(i_rep["columns"], j_rep["columns"]);

    let pq_bytes = fs::read(&parquet_path).unwrap();
    assert!(pq_bytes.starts_with(b"PAR1"), "Parquet magic missing");
    assert!(pq_bytes.ends_with(b"PAR1"), "Parquet footer magic missing");
    let ipc_bytes = fs::read(&ipc_path).unwrap();
    assert!(ipc_bytes.starts_with(b"ARROW1"), "Arrow IPC magic missing");

    let pq_batches = read_parquet_batches(&parquet_path);
    let ipc_batches = read_ipc_batches(&ipc_bytes);
    let pq_rows: usize = pq_batches
        .iter()
        .map(arrow_array::RecordBatch::num_rows)
        .sum();
    let ipc_rows: usize = ipc_batches
        .iter()
        .map(arrow_array::RecordBatch::num_rows)
        .sum();
    assert_eq!(pq_rows, 4);
    assert_eq!(ipc_rows, 4);

    let json_doc: Value = serde_json::from_str(&fs::read_to_string(&json_path).unwrap()).unwrap();
    let json_rows = json_doc.as_array().unwrap();
    assert_eq!(json_rows.len(), 4);

    // Compare pos_0based, ref, alt, ac, and af columns across Parquet, Arrow IPC, and arrow-json.
    let pq_batch = &pq_batches[0];
    let ipc_batch = &ipc_batches[0];
    assert_eq!(
        pq_batch.schema().fields().len(),
        ipc_batch.schema().fields().len()
    );
    let pq_pos = pq_batch
        .column_by_name("pos_0based")
        .unwrap()
        .as_primitive::<UInt32Type>();
    let ipc_pos = ipc_batch
        .column_by_name("pos_0based")
        .unwrap()
        .as_primitive::<UInt32Type>();
    let pq_ref = pq_batch.column_by_name("ref").unwrap().as_string::<i32>();
    let pq_alt = pq_batch.column_by_name("alt").unwrap().as_string::<i32>();
    let pq_ac = pq_batch
        .column_by_name("ac")
        .unwrap()
        .as_primitive::<UInt64Type>();
    let ipc_ac = ipc_batch
        .column_by_name("ac")
        .unwrap()
        .as_primitive::<UInt64Type>();
    let pq_denom = pq_batch
        .column_by_name("an_non_star")
        .unwrap()
        .as_primitive::<UInt64Type>();
    let pq_freq = pq_batch
        .column_by_name("af")
        .unwrap()
        .as_primitive::<Float64Type>();
    let ipc_freq = ipc_batch
        .column_by_name("af")
        .unwrap()
        .as_primitive::<Float64Type>();
    for (idx, row) in json_rows.iter().enumerate() {
        let want_pos = u32::try_from(row["pos_0based"].as_u64().unwrap()).unwrap();
        let want_ac = row["ac"].as_u64().unwrap();
        assert_eq!(pq_pos.value(idx), want_pos);
        assert_eq!(ipc_pos.value(idx), want_pos);
        assert_eq!(pq_ref.value(idx), row["ref"].as_str().unwrap());
        assert_eq!(pq_alt.value(idx), row["alt"].as_str().unwrap());
        assert_eq!(pq_ac.value(idx), want_ac);
        assert_eq!(ipc_ac.value(idx), want_ac);
        let expected_freq = f64::from(u32::try_from(want_ac).unwrap())
            / f64::from(u32::try_from(pq_denom.value(idx)).unwrap());
        assert!((pq_freq.value(idx) - expected_freq).abs() < 1e-12);
        assert!((ipc_freq.value(idx) - expected_freq).abs() < 1e-12);
    }
}

#[test]
fn callset_and_filtered_parquet_and_ipc_export() {
    let store = build_cohort_store();

    // Callset-level export with custom field projection.
    let cs_pq = store.path("cs1.parquet");
    let cs_ipc = store.path("cs1.arrow");
    let rep_pq = store.run(
        "export",
        &[
            "--format",
            "parquet",
            "--callset-id",
            "1",
            "--fields",
            "contig,pos,gt,gq,dp,pass",
            "--output",
            &cs_pq,
        ],
    );
    let rep_ipc = store.run(
        "export",
        &[
            "--format",
            "arrow-ipc",
            "--callset-id",
            "1",
            "--fields",
            "contig,pos,gt,gq,dp,pass",
            "--output",
            &cs_ipc,
        ],
    );
    assert_eq!(rep_pq["rows"], 4);
    assert_eq!(rep_pq["columns"], 6);
    assert_eq!(rep_ipc["rows"], 4);
    assert_eq!(rep_ipc["columns"], 6);

    let pq_batches = read_parquet_batches(&cs_pq);
    let ipc_batches = read_ipc_batches(&fs::read(&cs_ipc).unwrap());
    assert_eq!(pq_batches[0].num_columns(), 6);
    assert_eq!(ipc_batches[0].num_columns(), 6);
    assert_eq!(pq_batches[0].column_by_name("gt").unwrap().len(), 4);
    assert_eq!(ipc_batches[0].column_by_name("gq").unwrap().len(), 4);

    // Region-filtered cohort Parquet export.
    let slice_pq = store.path("chr1_slice.parquet");
    let rep_reg = store.run(
        "export",
        &[
            "--format",
            "parquet",
            "--regions",
            "chr1:150-250",
            "--output",
            &slice_pq,
        ],
    );
    assert_eq!(rep_reg["rows"], 1);
    let reg_batches = read_parquet_batches(&slice_pq);
    let pos_col = reg_batches[0]
        .column_by_name("pos_0based")
        .unwrap()
        .as_primitive::<UInt32Type>();
    assert_eq!(pos_col.value(0), 199);

    // `--output -` streams binary Arrow IPC directly to stdout cleanly.
    let out = store.output("export", &["--format", "arrow-ipc", "--output", "-"]);
    assert!(
        out.status.success(),
        "stdout arrow-ipc failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let streamed = read_ipc_batches(&out.stdout);
    let total: usize = streamed
        .iter()
        .map(arrow_array::RecordBatch::num_rows)
        .sum();
    assert_eq!(total, 4);
}
