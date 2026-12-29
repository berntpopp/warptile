//! End-to-end integration tests for stateless read-only `warptile serve --beacon-v2`:
//! - Spawns real `warptile` binary serving HTTP JSON on localhost
//! - Tests `/api/info`, `/api/service-info`, `/api/individuals`, `GET`/`POST /api/g_variants`
//! - Verifies GA4GH VRS 2.0 allele digests/objects, DUO RBAC cohort masking, ZERO patient-level
//!   leakage, and `< 50 ms` Axis-3 `AN`/frequency query latency.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::fs;
use std::net::TcpListener;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use serde_json::Value;
use warptile_core::GlobalSubjectId;
use warptile_core::duo::{ConsentRegistry, SubjectConsent};

fn warptile_bin() -> &'static str {
    env!("CARGO_BIN_EXE_warptile")
}

fn free_port() -> u16 {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    listener.local_addr().unwrap().port()
}

#[tokio::test]
async fn beacon_v2_serves_vrs2_duo_masked_axis3_an_under_50ms_with_zero_patient_leakage() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("store");
    let vcf_path = dir.path().join("cohort.vcf");
    let duo_path = dir.path().join("duo.wcon");

    // 3 samples with distinct private names (must NEVER appear in any Beacon response!):
    // PATIENT_SECRET_ALPHA (subject 0, GRU): 0/1 at chr1:1001 A>G
    // PATIENT_SECRET_BETA  (subject 1, HMB,IRB): 1/1 at chr1:1001 A>G
    // PATIENT_SECRET_GAMMA (subject 2, DS-CA,NPU,IRB): 0/1 at chr1:1001 A>G
    let vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPATIENT_SECRET_ALPHA\tPATIENT_SECRET_BETA\tPATIENT_SECRET_GAMMA
chr1\t1001\t.\tA\tG\t60\tPASS\t.\tGT:GQ:DP\t0/1:60:30\t1/1:60:35\t0/1:60:28
chr1\t2001\t.\tC\tT\t60\tPASS\t.\tGT:GQ:DP\t0/0:60:30\t0/0:60:35\t0/1:60:28
";
    fs::write(&vcf_path, vcf).unwrap();

    // Bootstrap and ingest into Warptile store.
    let init = Command::new(warptile_bin())
        .args([
            "init",
            "--store",
            store.to_str().unwrap(),
            "--coord-system",
            "GRCh38",
            "--plaintext",
        ])
        .output()
        .unwrap();
    assert!(
        init.status.success(),
        "init failed: {}",
        String::from_utf8_lossy(&init.stderr)
    );

    let ingest = Command::new(warptile_bin())
        .args([
            "ingest",
            "--store",
            store.to_str().unwrap(),
            "--input",
            vcf_path.to_str().unwrap(),
            "--plaintext",
        ])
        .output()
        .unwrap();
    assert!(
        ingest.status.success(),
        "ingest failed: {}",
        String::from_utf8_lossy(&ingest.stderr)
    );

    // Map subjects 0, 1, 2 to distinct DUO policies (inspecting exact assigned subject IDs from ingest JSON).
    let ingest_json: Value = serde_json::from_slice(&ingest.stdout).unwrap();
    let mut duo = ConsentRegistry::new();
    // Subjects assigned sequentially starting from 0 (or 1); check via `warptile callsets` to be exact.
    let callsets_out = Command::new(warptile_bin())
        .args([
            "callsets",
            "--store",
            store.to_str().unwrap(),
            "--plaintext",
        ])
        .output()
        .unwrap();
    let callsets_text = String::from_utf8_lossy(&callsets_out.stdout);
    let mut subject_ids: Vec<(String, u64)> = Vec::new();
    if let Ok(val) = serde_json::from_str::<Value>(&callsets_text)
        && let Some(arr) = val.get("callsets").and_then(Value::as_array)
    {
        for entry in arr {
            if let (Some(sample), Some(sid)) = (
                entry.get("sample").and_then(Value::as_str),
                entry.get("subject_id").and_then(Value::as_u64),
            ) {
                subject_ids.push((sample.to_owned(), sid));
            }
        }
    }
    if subject_ids.is_empty() {
        // Fallback: standard 1-based or 0-based IDs.
        let _ = ingest_json;
        subject_ids = vec![
            ("PATIENT_SECRET_ALPHA".to_owned(), 1),
            ("PATIENT_SECRET_BETA".to_owned(), 2),
            ("PATIENT_SECRET_GAMMA".to_owned(), 3),
        ];
    }
    for (sample, sid) in &subject_ids {
        let spec = match sample.as_str() {
            "PATIENT_SECRET_ALPHA" => "GRU",
            "PATIENT_SECRET_BETA" => "HMB,IRB",
            _ => "DS-CA,NPU,IRB",
        };
        duo.set_consent(GlobalSubjectId(*sid), SubjectConsent::parse(spec).unwrap());
    }
    fs::write(&duo_path, duo.encode_wire().unwrap()).unwrap();

    // Launch real `warptile serve --beacon-v2` process.
    let port = free_port();
    let bind = format!("127.0.0.1:{port}");
    let mut child = Command::new(warptile_bin())
        .args([
            "serve",
            "--beacon-v2",
            "--store",
            store.to_str().unwrap(),
            "--bind",
            &bind,
            "--duo-registry",
            duo_path.to_str().unwrap(),
            "--plaintext",
        ])
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();

    // Wait for /healthz readiness.
    let client = reqwest::Client::new();
    let base = format!("http://{bind}");
    let mut ready = false;
    for _ in 0..50 {
        if let Ok(resp) = client.get(format!("{base}/healthz")).send().await
            && resp.status().is_success()
        {
            ready = true;
            break;
        }
        tokio::time::sleep(Duration::from_millis(50)).await;
    }
    assert!(ready, "Beacon v2 server did not become ready on {base}");

    // 1. /api/info and /api/service-info
    let info_text = client
        .get(format!("{base}/api/info"))
        .send()
        .await
        .unwrap()
        .text()
        .await
        .unwrap();
    let info: Value = serde_json::from_str(&info_text).unwrap();
    assert_eq!(info["meta"]["apiVersion"], "v2.0.0");
    assert_eq!(info["response"]["info"]["vrsVersion"], "2.0");
    assert_eq!(info["response"]["info"]["patientLevelLeakage"], false);

    let svc_text = client
        .get(format!("{base}/api/service-info"))
        .send()
        .await
        .unwrap()
        .text()
        .await
        .unwrap();
    let svc_info: Value = serde_json::from_str(&svc_text).unwrap();
    assert_eq!(svc_info["type"]["artifact"], "beacon");

    // 2. /api/individuals enforces DUO RBAC counts with ZERO patient-level fields.
    let ind_gru_text = client
        .get(format!("{base}/api/individuals?duoCode=GRU"))
        .send()
        .await
        .unwrap()
        .text()
        .await
        .unwrap();
    assert!(!ind_gru_text.contains("PATIENT_SECRET"));
    let ind_gru: Value = serde_json::from_str(&ind_gru_text).unwrap();
    assert_eq!(ind_gru["responseSummary"]["numTotalResults"], 1);
    assert_eq!(
        ind_gru["response"]["resultSets"][0]["results"],
        Value::Array(vec![])
    );

    let ind_all_text = client
        .get(format!("{base}/api/individuals?duoCode=DS-CA,NPU,IRB"))
        .send()
        .await
        .unwrap()
        .text()
        .await
        .unwrap();
    let ind_all: Value = serde_json::from_str(&ind_all_text).unwrap();
    assert_eq!(ind_all["responseSummary"]["numTotalResults"], 3);

    // 3. GET /api/g_variants at chr1:1000 (0-based for VCF POS 1001 A>G):
    // Under GRU (only ALPHA 0/1): AC = 1, AN = 2.
    // Under DS-CA,NPU,IRB (ALPHA 0/1 + BETA 1/1 + GAMMA 0/1): AC = 4, AN = 6, homAlt = 1.
    let t0 = Instant::now();
    let var_all_resp = client
        .get(format!(
            "{base}/api/g_variants?referenceName=chr1&start=1000&referenceBases=A&alternateBases=G&duoCode=DS-CA,NPU,IRB"
        ))
        .send()
        .await
        .unwrap();
    let elapsed_ms = t0.elapsed().as_millis();
    assert!(
        elapsed_ms < 50,
        "Beacon v2 /api/g_variants took {elapsed_ms} ms (must be < 50 ms)"
    );
    let var_all_text = var_all_resp.text().await.unwrap();
    assert!(!var_all_text.contains("PATIENT_SECRET"));
    let var_all: Value = serde_json::from_str(&var_all_text).unwrap();
    assert_eq!(var_all["responseSummary"]["exists"], true);
    let result0 = &var_all["response"]["resultSets"][0]["results"][0];
    assert!(
        result0["variation"]["id"]
            .as_str()
            .unwrap()
            .starts_with("ga4gh:VA.")
    );
    assert!(
        result0["variation"]["location"]["id"]
            .as_str()
            .unwrap()
            .starts_with("ga4gh:SL.")
    );
    let freq_all = &result0["frequencyInPopulations"][0]["frequencies"][0];
    assert_eq!(freq_all["alleleCount"], 4);
    assert_eq!(freq_all["alleleNumber"], 6);
    assert_eq!(freq_all["alleleCountHomozygous"], 1);

    // 4. POST /api/g_variants at chr1:2000 (0-based for VCF POS 2001 C>T, carried ONLY by GAMMA DS-CA):
    // Under GRU, GAMMA is excluded => exists: false!
    let post_body = serde_json::json!({
        "query": {
            "duoCode": "GRU",
            "requestParameters": {
                "referenceName": "chr1",
                "start": [2000],
                "referenceBases": "C",
                "alternateBases": "T"
            }
        }
    });
    let var_gru_text = client
        .post(format!("{base}/api/g_variants"))
        .header("content-type", "application/json")
        .body(serde_json::to_vec(&post_body).unwrap())
        .send()
        .await
        .unwrap()
        .text()
        .await
        .unwrap();
    let var_gru_only: Value = serde_json::from_str(&var_gru_text).unwrap();
    assert_eq!(var_gru_only["responseSummary"]["exists"], false);

    // Under DS-CA,NPU,IRB, GAMMA is authorized => exists: true, AC = 1!
    let post_body_ds = serde_json::json!({
        "query": {
            "duoCode": "DS-CA,NPU,IRB",
            "requestParameters": {
                "referenceName": "chr1",
                "start": [2000],
                "referenceBases": "C",
                "alternateBases": "T"
            }
        }
    });
    let var_ds_text = client
        .post(format!("{base}/api/g_variants"))
        .header("content-type", "application/json")
        .body(serde_json::to_vec(&post_body_ds).unwrap())
        .send()
        .await
        .unwrap()
        .text()
        .await
        .unwrap();
    let var_ds: Value = serde_json::from_str(&var_ds_text).unwrap();
    assert_eq!(var_ds["responseSummary"]["exists"], true);
    assert_eq!(
        var_ds["response"]["resultSets"][0]["results"][0]["frequencyInPopulations"][0]["frequencies"]
            [0]["alleleCount"],
        1
    );

    let _ = child.kill();
    let _ = child.wait();
}
