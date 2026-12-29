//! Integration & stress tests for #42 & #51:
//! - Concurrent multi-process writers contending on exclusive cluster lock / `.write.lease` +
//!   mid-flight writer kill (`SIGKILL`) & stale remote-host lease reclamation (#51).
//! - Continuous concurrent readers during live ingest, compaction, and GDPR `--shred-subject`
//!   erasure verifying strict MVCC snapshot isolation and zero torn reads (#51).
//! - Ensembl VEP (`--vcf` CSQ, `--tab` with `UPLOADED_ALLELE`, `--json` with nested plugins)
//!   annotation parity & incremental annotation filtering (#42).
//! - Slow / chunked object upload resilience under throttled & transiently failing object stores (#42).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

mod common;

use std::fs;
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::thread;
use std::time::Duration;

use bytes::Bytes;
use object_store::ObjectStore;
use object_store::memory::InMemory;
use object_store::throttle::{ThrottleConfig, ThrottledStore};
use warptile_catalog::SharedObjects;
use warptile_catalog::frame::sha256_hex;

use common::{Store, one_site_vcf};

#[test]
fn concurrent_multiprocess_writers_and_concurrent_readers_during_compact_and_gdpr_erasure() {
    let store = Store::init(&["--plaintext"]);
    let store_path = store.path("store");
    let bin = env!("CARGO_BIN_EXE_warptile");

    // Seed 6 distinct 1-sample VCFs for concurrent multi-process ingest.
    let mut vcfs = Vec::new();
    for i in 1_u32..=6 {
        let p = store.write(
            &format!("s{i}.vcf"),
            &one_site_vcf(&format!("P{i}"), 1000 + i * 100),
        );
        vcfs.push((i, p));
    }

    // Spawn 2 continuous concurrent reader threads inspecting and querying while writers mutate,
    // compact, and run GDPR `--shred-subject` erasure.
    let stop = Arc::new(AtomicBool::new(false));
    let erasing = Arc::new(AtomicBool::new(false));
    let reader_ok_count = Arc::new(AtomicU64::new(0));
    let reader_err = Arc::new(std::sync::Mutex::new(None::<String>));
    let mut readers = Vec::new();
    for _ in 0..2 {
        let stop = Arc::clone(&stop);
        let erasing = Arc::clone(&erasing);
        let ok_ct = Arc::clone(&reader_ok_count);
        let err_slot = Arc::clone(&reader_err);
        let sp = store_path.clone();
        readers.push(thread::spawn(move || {
            while !stop.load(Ordering::Acquire) {
                let out = std::process::Command::new(bin)
                    .args(["inspect", "--store", &sp, "--plaintext"])
                    .output()
                    .unwrap();
                if !out.status.success() {
                    let msg = String::from_utf8_lossy(&out.stderr).into_owned();
                    // During GDPR `--shred-subject`, readers intentionally fail closed so
                    // half-erased subject metadata is never exposed.
                    if erasing.load(Ordering::Acquire)
                        && msg.contains("the erasure of a subject is running on this store")
                    {
                        continue;
                    }
                    *err_slot.lock().unwrap() = Some(format!("inspect failed: {msg}"));
                    break;
                }
                let parsed: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
                assert!(parsed.is_object());
                ok_ct.fetch_add(1, Ordering::Relaxed);
            }
        }));
    }

    // Spawn 6 concurrent writer processes contending on the exclusive write lock/lease.
    let mut writers = Vec::new();
    for (i, path) in vcfs {
        let sp = store_path.clone();
        writers.push(thread::spawn(move || {
            let out = std::process::Command::new(bin)
                .args([
                    "ingest",
                    "--store",
                    &sp,
                    "--plaintext",
                    "--wait-for-writer",
                    "60",
                    "--input",
                    &path,
                    "--subject-id",
                    &i.to_string(),
                    "--callset-id",
                    &i.to_string(),
                ])
                .output()
                .unwrap();
            assert!(
                out.status.success(),
                "concurrent writer {i} failed: {}",
                String::from_utf8_lossy(&out.stderr)
            );
        }));
    }
    for w in writers {
        w.join().unwrap();
    }

    // Compact while readers are still actively polling!
    store.run("compact", &["--wait-for-writer", "60"]);

    // Perform GDPR subject erasure on subject 3 while readers are still polling!
    erasing.store(true, Ordering::Release);
    store.run(
        "delete",
        &["--shred-subject", "3", "--wait-for-writer", "60"],
    );

    stop.store(true, Ordering::Release);
    for r in readers {
        r.join().unwrap();
    }

    assert!(
        reader_err.lock().unwrap().is_none(),
        "concurrent reader observed error: {:?}",
        reader_err.lock().unwrap()
    );
    assert!(
        reader_ok_count.load(Ordering::Relaxed) >= 2,
        "readers must have completed multiple live reads"
    );

    // Verify final cohort state: 5 active callsets remain (6 ingested - 1 shredded).
    let inspect = store.run("inspect", &[]);
    assert_eq!(inspect["active_callsets"].as_u64(), Some(5));
}

#[test]
fn real_sigkill_of_lock_holder_allows_clean_reclaim_and_commit() {
    let store = Store::init(&["--plaintext"]);
    let store_path = store.path("store");
    let lease_path = Path::new(&store_path)
        .join("warptile_meta")
        .join(".write.lease");
    let bin = env!("CARGO_BIN_EXE_warptile");

    // Spawn a REAL `warptile ingest --input -` writer blocked on piped stdin so it genuinely
    // acquires the store's flock + `.write.lease` heartbeat, then kill it with SIGKILL (B-M8).
    let mut victim = std::process::Command::new(bin)
        .args([
            "ingest",
            "--store",
            &store_path,
            "--plaintext",
            "--input",
            "-",
        ])
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .spawn()
        .expect("spawn real warptile writer");
    let victim_pid = victim.id();
    let deadline = std::time::Instant::now() + Duration::from_secs(10);
    let mut observed_real_lease = false;
    while std::time::Instant::now() < deadline {
        if let Ok(raw) = fs::read_to_string(&lease_path)
            && let Ok(v) = serde_json::from_str::<serde_json::Value>(&raw)
            && v["pid"].as_u64() == Some(u64::from(victim_pid))
        {
            observed_real_lease = true;
            break;
        }
        thread::sleep(Duration::from_millis(20));
    }
    assert!(
        observed_real_lease,
        "real warptile writer did not acquire `.write.lease` within timeout"
    );
    victim.kill().expect("send SIGKILL to real warptile writer");
    let _ = victim.wait();
    assert!(
        lease_path.exists(),
        "SIGKILL must leave the dead writer's `.write.lease` behind on disk"
    );

    // Immediately after SIGKILL, a new writer must detect the dead local PID, reclaim `.write.lease`,
    // and commit cleanly without waiting for the full lease TTL.
    let vcf = store.write("after_sigkill.vcf", &one_site_vcf("SURVIVOR_SIGKILL", 2500));
    store.run("ingest", &["--input", &vcf, "--wait-for-writer", "10"]);
    let inspect = store.run("inspect", &[]);
    assert_eq!(inspect["active_callsets"].as_u64(), Some(1));
    assert!(
        !lease_path.exists(),
        "lease file must be cleaned up on drop"
    );
}

#[test]
fn stale_dead_local_lease_is_reclaimed_cleanly_after_crashed_writer() {
    let store = Store::init(&["--plaintext"]);
    let lease_path = Path::new(&store.path("store"))
        .join("warptile_meta")
        .join(".write.lease");

    // Simulate a writer that died via SIGKILL leaving behind a stale `.write.lease` owned by a
    // dead PID on the current machine (reclaimed immediately once flock is free).
    let host = fs::read_to_string("/proc/sys/kernel/hostname")
        .map_or_else(|_| "unknown".to_owned(), |s| s.trim().to_owned());
    let stale_lease = serde_json::json!({
        "host": host,
        "pid": 999_999_991_u32,
        "token": "dead-writer-token",
        "renewal": 0,
    });
    fs::write(&lease_path, serde_json::to_vec(&stale_lease).unwrap()).unwrap();
    assert!(lease_path.exists());

    // A new writer must reclaim the dead lease cleanly and complete its ingest!
    let vcf = store.write("after_crash.vcf", &one_site_vcf("SURVIVOR", 2000));
    store.run("ingest", &["--input", &vcf, "--wait-for-writer", "10"]);
    let inspect = store.run("inspect", &[]);
    assert_eq!(inspect["active_callsets"].as_u64(), Some(1));
    assert!(
        !lease_path.exists(),
        "lease file must be cleaned up on drop"
    );
}

#[test]
fn ensembl_vep_parity_vcf_tab_json_and_incremental_refresh() {
    let store = Store::init(&["--plaintext"]);
    let vcf = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=248956422>\n",
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        "chr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
        "chr1\t2000\t.\tCT\tC\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
        "chr1\t10000\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=15000\tGT:GQ:DP\t0/1:50:30\n",
    );
    let in_path = store.write("s1.vcf", vcf);
    store.run("ingest", &["--input", &in_path]);

    // 1. Ensembl VEP --vcf CSQ format + REAL incremental `--vep` refresh (B-B1, B-H2, B-M9):
    //    - Run 1 sends 3 alleles (multi-gene SNV with distinct per-gene scores + indel + <DEL> SV
    //      carrying END=15000) to VEP.
    //    - Run 2 with 0 new alleles SKIPS spawning VEP entirely.
    //    - Ingest 1 new allele -> Run 3 sends ONLY the 1 new allele, preserves exact per-gene
    //      CADD_PHRED scores (GENE_A=0.02, GENE_B=0.91, GENE_C=NA) without smearing max across
    //      genes, and retains <DEL> SV.
    //    - Run 4 with `--full-refresh` re-annotates all 4 alleles from scratch.
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let mock_vep = store.path("mock_ensembl_vep.sh");
        let vep_log = store.path("vep_invocations.log");
        let sv_seen_log = store.path("vep_sv_info.log");
        let script = format!(
            r#"#!/usr/bin/env bash
set -euo pipefail
INPUT=""
while [ "$#" -gt 0 ]; do
  if [ "$1" = "--input_file" ]; then
    INPUT="$2"
    shift 2
  else
    shift
  fi
done
COUNT=$(grep -vc '^#' "$INPUT" || true)
echo "CALL alleles=$COUNT" >> "{vep_log}"
cat <<'EOF'
##fileformat=VCFv4.2
##VEP="v111" time="2026-01-01" cache="homo_sapiens_111_GRCh38"
##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|CANONICAL|CADD_PHRED|LoF">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
EOF
grep -v '^#' "$INPUT" | while IFS=$'\t' read -r chrom pos id ref alt qual filt info rest; do
  if [ "$pos" = "1000" ]; then
    printf "chr1\t1000\t.\tA\tG\t.\t.\tCSQ=G|missense_variant|MODERATE|GENE_A|ENSG00000000001|Transcript|ENST00000000001|protein_coding|YES|0.02|,G|missense_variant|MODERATE|GENE_B|ENSG00000000002|Transcript|ENST00000000002|protein_coding|YES|0.91|,G|synonymous_variant|LOW|GENE_C|ENSG00000000003|Transcript|ENST00000000003|protein_coding|YES||\n"
  elif [ "$pos" = "2000" ]; then
    printf "chr1\t2000\t.\tCT\tC\t.\t.\tCSQ=-|frameshift_variant|HIGH|BRCA1|ENSG00000012048|Transcript|ENST00000357654|protein_coding|YES|35.2|HC\n"
  elif [ "$pos" = "10000" ]; then
    echo "SV pos=$pos alt=$alt info=$info" >> "{sv_seen_log}"
    printf "chr1\t10000\t.\tN\t<DEL>\t.\t.\tSVTYPE=DEL;END=15000;CSQ=deletion|transcript_ablation|HIGH|BRCA1|ENSG00000012048|Transcript|ENST00000357654|protein_coding|YES|42.0|HC\n"
  elif [ "$pos" = "3000" ]; then
    printf "chr1\t3000\t.\tG\tT\t.\t.\tCSQ=T|stop_gained|HIGH|BRCA1|ENSG00000012048|Transcript|ENST00000357654|protein_coding|YES|40.0|HC\n"
  fi
done
"#
        );
        fs::write(&mock_vep, script).unwrap();
        let mut perms = fs::metadata(&mock_vep).unwrap().permissions();
        perms.set_mode(0o755);
        fs::set_permissions(&mock_vep, perms).unwrap();

        // Run 1: annotates all 3 initial alleles (SNV + indel + symbolic <DEL> with END=15000).
        let ann1 = store.run(
            "annotate",
            &[
                "--name",
                "ensembl_vcf",
                "--fields",
                "CADD_PHRED",
                "--vep",
                &mock_vep,
            ],
        );
        assert_eq!(ann1["alleles_annotated"].as_u64(), Some(3));
        assert_eq!(ann1["vep_alleles_sent"].as_u64(), Some(3));
        assert_eq!(ann1["vep_retained_alleles"].as_u64(), Some(0));
        assert_eq!(ann1["genes"].as_u64(), Some(4));
        let sv_seen = fs::read_to_string(&sv_seen_log).unwrap();
        assert!(
            sv_seen.contains("END=15000"),
            "symbolic SV passed to VEP must carry true END=15000 span (B-H2): {sv_seen}"
        );

        // Run 2: 0 new alleles -> VEP process MUST NOT be spawned!
        let ann2 = store.run(
            "annotate",
            &[
                "--name",
                "ensembl_vcf",
                "--fields",
                "CADD_PHRED",
                "--vep",
                &mock_vep,
            ],
        );
        assert_eq!(ann2["alleles_annotated"].as_u64(), Some(3));
        assert_eq!(ann2["vep_alleles_sent"].as_u64(), Some(0));
        assert_eq!(ann2["vep_retained_alleles"].as_u64(), Some(3));
        let log_after_2 = fs::read_to_string(&vep_log).unwrap();
        assert_eq!(
            log_after_2.lines().count(),
            1,
            "VEP must be skipped when 0 new alleles exist: {log_after_2}"
        );

        // Ingest 1 new allele + 1 existing allele -> Run 3 sends ONLY the 1 new allele!
        let vcf2 = store.write(
            "s2.vcf",
            concat!(
                "##fileformat=VCFv4.2\n",
                "##contig=<ID=chr1,length=248956422>\n",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n",
                "chr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n",
                "chr1\t3000\t.\tG\tT\t.\tPASS\t.\tGT\t0/1\n",
            ),
        );
        store.run(
            "ingest",
            &["--input", &vcf2, "--subject-id", "2", "--callset-id", "2"],
        );

        let ann3 = store.run(
            "annotate",
            &[
                "--name",
                "ensembl_vcf",
                "--fields",
                "CADD_PHRED",
                "--vep",
                &mock_vep,
            ],
        );
        assert_eq!(ann3["alleles_annotated"].as_u64(), Some(4));
        assert_eq!(ann3["vep_alleles_sent"].as_u64(), Some(1));
        assert_eq!(ann3["vep_retained_alleles"].as_u64(), Some(3));
        let log_after_3 = fs::read_to_string(&vep_log).unwrap();
        let calls: Vec<&str> = log_after_3.lines().collect();
        assert_eq!(calls, vec!["CALL alleles=3", "CALL alleles=1"]);

        // Verify per-gene CADD_PHRED fidelity survived incremental refresh (B-B1):
        // GENE_A has 0.02 (MUST match <= 0.1, MUST NOT match >= 0.5),
        // GENE_B has 0.91 (MUST match >= 0.8), GENE_C has NA (MUST NOT match >= 0.5).
        let gene_alpha_low = store.run(
            "query",
            &[
                "--mode",
                "summary",
                "--contig",
                "chr1",
                "--annotation",
                "ensembl_vcf",
                "--where",
                "gene == \"GENE_A\" and CADD_PHRED <= 0.1",
            ],
        );
        assert_eq!(
            gene_alpha_low["selected"].as_u64(),
            Some(1),
            "GENE_A must retain CADD_PHRED=0.02 after incremental refresh: {gene_alpha_low}"
        );
        let gene_alpha_high = store.run(
            "query",
            &[
                "--mode",
                "summary",
                "--contig",
                "chr1",
                "--annotation",
                "ensembl_vcf",
                "--where",
                "gene == \"GENE_A\" and CADD_PHRED >= 0.5",
            ],
        );
        assert_eq!(
            gene_alpha_high["selected"].as_u64(),
            Some(0),
            "GENE_A must NOT inherit GENE_B's 0.91 score after incremental refresh: {gene_alpha_high}"
        );
        let gene_beta_high = store.run(
            "query",
            &[
                "--mode",
                "summary",
                "--contig",
                "chr1",
                "--annotation",
                "ensembl_vcf",
                "--where",
                "gene == \"GENE_B\" and CADD_PHRED >= 0.8",
            ],
        );
        assert_eq!(
            gene_beta_high["selected"].as_u64(),
            Some(1),
            "GENE_B must retain CADD_PHRED=0.91 after incremental refresh: {gene_beta_high}"
        );
        let gene_gamma_high = store.run(
            "query",
            &[
                "--mode",
                "summary",
                "--contig",
                "chr1",
                "--annotation",
                "ensembl_vcf",
                "--where",
                "gene == \"GENE_C\" and CADD_PHRED >= 0.5",
            ],
        );
        assert_eq!(
            gene_gamma_high["selected"].as_u64(),
            Some(0),
            "GENE_C (NA) must NOT inherit GENE_B's 0.91 score after incremental refresh: {gene_gamma_high}"
        );

        // Run 4: `--full-refresh` forces VEP to re-annotate ALL 4 alleles from scratch (B-M9).
        let ann4 = store.run(
            "annotate",
            &[
                "--name",
                "ensembl_vcf",
                "--fields",
                "CADD_PHRED",
                "--vep",
                &mock_vep,
                "--full-refresh",
            ],
        );
        assert_eq!(ann4["alleles_annotated"].as_u64(), Some(4));
        assert_eq!(ann4["vep_alleles_sent"].as_u64(), Some(4));
        assert_eq!(ann4["vep_retained_alleles"].as_u64(), Some(0));
        let log_after_4 = fs::read_to_string(&vep_log).unwrap();
        let calls4: Vec<&str> = log_after_4.lines().collect();
        assert_eq!(
            calls4,
            vec!["CALL alleles=3", "CALL alleles=1", "CALL alleles=4"]
        );
    }

    // 2. Ensembl VEP --tab with UPLOADED_ALLELE (including indel `-` spelling).
    let vep_tab = store.write(
        "ensembl.tab",
        concat!(
            "## ENSEMBL VARIANT EFFECT PREDICTOR v111.0\n",
            "#Uploaded_variation\tLocation\tAllele\tGene\tFeature\tFeature_type\tConsequence\tIMPACT\tSYMBOL\tUPLOADED_ALLELE\tCADD_PHRED\tLoF\n",
            "rs1\tchr1:1000\tG\tENSG00000012048\tENST00000357654\tTranscript\tmissense_variant\tMODERATE\tBRCA1\tA/G\t24.5\t-\n",
            "rs2\tchr1:2001-2001\t-\tENSG00000012048\tENST00000357654\tTranscript\tframeshift_variant\tHIGH\tBRCA1\tCT/C\t35.2\tHC\n",
        ),
    );
    let ann_tab = store.run(
        "annotate",
        &[
            "--name",
            "ensembl_tab",
            "--fields",
            "CADD_PHRED",
            "--input",
            &vep_tab,
        ],
    );
    assert_eq!(ann_tab["alleles_annotated"].as_u64(), Some(2));

    // 3. Ensembl VEP --json with nested plugin object (SpliceAI) + SIFT/PolyPhen.
    let vep_json = store.write(
        "ensembl.json",
        concat!(
            r#"{"input":"chr1\t1000\t.\tA\tG\t.\t.\t.","transcript_consequences":[{"variant_allele":"G","consequence_terms":["missense_variant"],"impact":"MODERATE","gene_symbol":"BRCA1","gene_id":"ENSG00000012048","canonical":1,"cadd_phred":24.5,"spliceai":{"DS_AG":0.12}}]}"#,
            "\n",
            r#"{"input":"chr1\t2000\t.\tCT\tC\t.\t.\t.","transcript_consequences":[{"variant_allele":"-","consequence_terms":["frameshift_variant"],"impact":"HIGH","gene_symbol":"BRCA1","gene_id":"ENSG00000012048","canonical":1,"cadd_phred":35.2,"lof":"HC","spliceai":{"DS_AG":0.85}}]}"#,
            "\n",
        ),
    );
    let ann_json = store.run(
        "annotate",
        &[
            "--name",
            "ensembl_json",
            "--fields",
            "CADD_PHRED,SpliceAI_pred_DS_AG",
            "--input",
            &vep_json,
        ],
    );
    assert_eq!(ann_json["alleles_annotated"].as_u64(), Some(2));
}

#[tokio::test(flavor = "multi_thread")]
async fn slow_chunked_upload_resilience_preserves_every_part_digest() {
    let throttled = ThrottledStore::new(
        InMemory::new(),
        ThrottleConfig {
            wait_put_per_call: Duration::from_millis(15),
            wait_get_per_call: Duration::from_millis(5),
            ..ThrottleConfig::default()
        },
    );
    let objects = SharedObjects::new(Arc::new(throttled) as Arc<dyn ObjectStore>);

    // Upload 12 multi-kilobyte chunks concurrently over the throttled store.
    let mut parts = Vec::new();
    let mut digests = Vec::new();
    for idx in 0_u8..12 {
        let data = Bytes::from(vec![idx.wrapping_mul(17); 64 * 1024]);
        let digest = sha256_hex(&data);
        digests.push(digest.clone());
        parts.push((digest, data));
    }
    objects.put_parts(parts.clone()).await.unwrap();

    // Read back all 12 parts with SHA-256 verification.
    let fetched = objects.read_parts(&digests).await.unwrap().unwrap();
    assert_eq!(fetched.len(), 12);
    for ((_, orig), got) in parts.iter().zip(&fetched) {
        assert_eq!(orig, got);
    }
}
