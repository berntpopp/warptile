#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use arrow_array::{RecordBatch, StringArray, UInt32Array, UInt64Array};
use warptile_capsule::HeaderTemplateStore;
use warptile_catalog::{EngineConfig, WarptileEngine};
use warptile_core::{CallsetId, GlobalSubjectId};
use warptile_io::{ContigRegistry, VcfIngestOptions, ingest_vcf_str, into_callset_submission};

use super::*;

#[test]
fn store_handle_rejects_typo_path_missing_keyring_and_pending_erasure() {
    let dir = tempfile::tempdir().unwrap();
    let missing = dir.path().join("does_not_exist");
    assert!(WarptileStoreHandle::open(&missing, None, None, false).is_err());
    assert!(
        !missing.exists(),
        "open() on nonexistent path must never create an empty directory"
    );

    let store_path = dir.path().join("real_store");
    let rt = tokio::runtime::Runtime::new().unwrap();
    rt.block_on(async {
        let _ = WarptileEngine::open_local(&store_path, EngineConfig::default())
            .await
            .unwrap();
    });

    // Explicit missing keyring must error cleanly rather than falling back to plaintext.
    let bad_key = dir.path().join("missing.wkey");
    assert!(WarptileStoreHandle::open(&store_path, None, Some(&bad_key), false).is_err());

    // Pending GDPR erasure blocks reads until `warptile compact` finishes it.
    let meta = store_path.join("warptile_meta");
    std::fs::create_dir_all(&meta).unwrap();
    std::fs::write(meta.join("pending_erasure.bin"), b"WPER").unwrap();
    assert!(WarptileStoreHandle::open(&store_path, None, None, true).is_err());
}

#[test]
#[allow(clippy::too_many_lines)]
fn store_handle_scans_uncompacted_wal_and_compacted_tiles_lazily() {
    let dir = tempfile::tempdir().unwrap();
    let store_path = dir.path().join("store");
    let rt = tokio::runtime::Runtime::new().unwrap();
    let vcf = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=248956422>\n",
        "##contig=<ID=chr2,length=242193529>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n",
        "chr1\t100\trs1\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t0/0:45:28\n",
        "chr1\t70000\trs2\tC\tT\t55\tPASS\t.\tGT:GQ:DP\t1/1:60:32\t0/1:55:29\n",
        "chr2\t500\trs3\tG\tA\t60\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t0/0:40:25\n",
    );
    let mut headers = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::grch38_default();
    let opts = VcfIngestOptions {
        base_callset_id: CallsetId(1),
        base_subject_id: GlobalSubjectId(1),
        ..VcfIngestOptions::default()
    };
    let callsets = ingest_vcf_str(vcf, &opts, &mut headers, &mut contigs, None).unwrap();
    rt.block_on(async {
        let mut engine = WarptileEngine::open_local(&store_path, EngineConfig::default())
            .await
            .unwrap();
        for item in callsets {
            engine
                .ingest_callset(into_callset_submission(item))
                .await
                .unwrap();
        }
        engine.flush().await.unwrap();
    });
    std::fs::create_dir_all(store_path.join("warptile_meta")).unwrap();
    std::fs::write(
        store_path.join("warptile_meta/contigs.json"),
        serde_json::to_vec(&contigs).unwrap(),
    )
    .unwrap();

    // Uncompacted WAL scan BEFORE compaction sees all 3 alleles.
    let wal_handle = WarptileStoreHandle::open(&store_path, None, None, true).unwrap();
    let wal_rows: usize = wal_handle
        .scan(&ScanRequest::default())
        .unwrap()
        .map(|b| b.unwrap().num_rows())
        .sum();
    assert_eq!(wal_rows, 3);
    drop(wal_handle);

    // Compact all stripes and verify identical lazy chunked scan from .wtl Super-Tiles.
    rt.block_on(async {
        let mut engine = WarptileEngine::open_local(&store_path, EngineConfig::default())
            .await
            .unwrap();
        for stripe in engine.known_stripes() {
            engine
                .compact_stripe(stripe, warptile_catalog::CompactionOptions { force: true })
                .await
                .unwrap();
        }
    });

    let handle = WarptileStoreHandle::open(&store_path, None, None, true).unwrap();
    let summary = handle.summary().unwrap();
    assert_eq!(summary.callset_count, 2);
    assert_eq!(summary.window_count, 3);

    // Chunked batch_size=2 yields 2 lazy batches (2 + 1 = 3 rows).
    let req_all = ScanRequest {
        batch_size: 2,
        ..ScanRequest::default()
    };
    let all_batches: Vec<RecordBatch> =
        handle.scan(&req_all).unwrap().map(Result::unwrap).collect();
    assert_eq!(all_batches.len(), 2);
    let total_rows: usize = all_batches.iter().map(RecordBatch::num_rows).sum();
    assert_eq!(total_rows, 3);

    // Region-pruned scan on chr1:65537-80000 yields only chr1:70000 (0-based 69999).
    let req = ScanRequest {
        region: Some("chr1:65537-80000".to_owned()),
        fields: vec![
            "contig".to_owned(),
            "pos_0based".to_owned(),
            "ac".to_owned(),
            "af".to_owned(),
        ],
        consequences: Vec::new(),
        batch_size: 2,
    };
    let reg_batches: Vec<RecordBatch> = handle.scan(&req).unwrap().map(Result::unwrap).collect();
    assert_eq!(reg_batches.len(), 1);
    let b = &reg_batches[0];
    assert_eq!(b.num_rows(), 1);
    let c = b.column(0).as_any().downcast_ref::<StringArray>().unwrap();
    let p = b.column(1).as_any().downcast_ref::<UInt32Array>().unwrap();
    let ac = b.column(2).as_any().downcast_ref::<UInt64Array>().unwrap();
    assert_eq!(c.value(0), "chr1");
    assert_eq!(p.value(0), 69_999);
    assert_eq!(ac.value(0), 3);

    // Single-callset scan reads capsule #1 lazily in batch_size=2 chunks.
    let cap_batches: Vec<RecordBatch> = handle
        .scan_callset(1, &req_all)
        .unwrap()
        .map(Result::unwrap)
        .collect();
    assert_eq!(cap_batches.len(), 2);
    let cap_rows: usize = cap_batches.iter().map(RecordBatch::num_rows).sum();
    assert_eq!(cap_rows, 3);

    // A-H3: A long-lived open handle refreshes automatically when a post-open erasure commits!
    rt.block_on(async {
        let mut engine = WarptileEngine::open_local(&store_path, EngineConfig::default())
            .await
            .unwrap();
        engine
            .shred_and_scrub_subject(GlobalSubjectId(1))
            .await
            .unwrap();
        engine.flush().await.unwrap();
    });
    assert_eq!(
        handle.summary().unwrap().callset_count,
        1,
        "long-lived handle must see post-open erasure without reopening"
    );
    let after_shred_ac: u64 = handle
        .scan(&req)
        .unwrap()
        .map(|b| {
            let batch = b.unwrap();
            let col = batch
                .column(2)
                .as_any()
                .downcast_ref::<UInt64Array>()
                .unwrap();
            (0..col.len()).map(|i| col.value(i)).sum::<u64>()
        })
        .sum();
    // Subject 1 (1/1 at chr1:70000) was shredded -> only subject 2 (0/1) remains => AC = 1.
    assert_eq!(after_shred_ac, 1);
}

#[test]
fn a_region_finds_deletions_that_start_far_before_it() {
    let dir = tempfile::tempdir().unwrap();
    let store_path = dir.path().join("store");
    let rt = tokio::runtime::Runtime::new().unwrap();
    let vcf = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
chr1\t1000\t.\tA\t<DEL>\t50\tPASS\tEND=3000\tGT\t0/1\n\
chr1\t5000\t.\tA\t<DEL>\t50\tPASS\tEND=900000\tGT\t0/1\n";
    let mut headers = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::grch38_default();
    let opts = VcfIngestOptions {
        base_callset_id: CallsetId(1),
        base_subject_id: GlobalSubjectId(1),
        ..VcfIngestOptions::default()
    };
    let callsets = ingest_vcf_str(vcf, &opts, &mut headers, &mut contigs, None).unwrap();
    rt.block_on(async {
        let mut engine = WarptileEngine::open_local(&store_path, EngineConfig::default())
            .await
            .unwrap();
        for item in callsets {
            engine
                .ingest_callset(into_callset_submission(item))
                .await
                .unwrap();
        }
        engine.flush().await.unwrap();
    });
    let meta = store_path.join("warptile_meta");
    std::fs::create_dir_all(&meta).unwrap();
    std::fs::write(
        meta.join("contigs.json"),
        serde_json::to_vec(&contigs).unwrap(),
    )
    .unwrap();
    let rows = |region: Option<&str>| -> usize {
        let h = WarptileStoreHandle::open(&store_path, None, None, true).unwrap();
        let req = ScanRequest {
            region: region.map(str::to_owned),
            ..ScanRequest::default()
        };
        h.scan(&req).unwrap().map(|b| b.unwrap().num_rows()).sum()
    };
    assert_eq!(rows(None), 2);
    assert_eq!(rows(Some("chr1:2000-2100")), 1);
    assert_eq!(rows(Some("chr1:500000-500100")), 1);
    assert_eq!(rows(Some("chr1:3500-3600")), 0);
}
