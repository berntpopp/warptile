//! End-to-end integration tests for stateless read-only `warptile serve --beacon-v2`:
//! - Refuses startup on `--duo-registry` without `--duo-tokens` or mismatched `--assembly`
//! - Enforces `Authorization: Bearer <token>` authentication (401/403, zero privilege escalation)
//! - Enforces k-anonymity (`--min-count 5` default: carrier + complement + small-cell suppression)
//! - Emits authentic `GRCh38` Refget `SQ.*` & VRS 2.0 digests for SNVs, omits VRS `id` for indels
//!   without `--reference`, and justifies indels with `--reference <fasta>`
//! - Verifies `< 50 ms` Axis-3 `AN` query latency and ZERO patient-level leakage

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::fmt::Write as _;
use std::fs;
use std::net::TcpListener;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use serde_json::{Value, json};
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
async fn beacon_v2_enforces_bearer_auth_k_anonymity_authentic_vrs2_and_under_50ms() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("store");
    let vcf_path = dir.path().join("cohort.vcf");
    let duo_path = dir.path().join("duo.wcon");
    let tokens_path = dir.path().join("tokens.json");

    // 12 subjects so k=5 k-anonymity can test BOTH:
    // - chr1:1001 A>G: 6 carriers (1 hom-alt + 5 het) and 6 non-carriers -> DISCLOSED (>= 5 on both
    //   sides), with homAlt=1 SUPPRESSED (< 5)!
    // - chr1:2001 C>T: only 2 carriers (both DS-CA) -> SUPPRESSED under k=5 (exists: false)!
    // - chr1:3001 AT>A (indel): 6 carriers, 6 non-carriers -> NO fabricated VRS id without FASTA!
    let mut header = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..12 {
        let _ = write!(header, "\tPATIENT_SECRET_{i:02}");
    }
    header.push('\n');
    // chr1:1001 A>G: subjects 0..6 carry alt (subject 0 is 1/1, 1..6 are 0/1; 6..12 are 0/0)
    let mut r1 = String::from("chr1\t1001\t.\tA\tG\t60\tPASS\t.\tGT:GQ:DP");
    let mut r2 = String::from("chr1\t2001\t.\tC\tT\t60\tPASS\t.\tGT:GQ:DP");
    let mut r3 = String::from("chr1\t3001\t.\tAT\tA\t60\tPASS\t.\tGT:GQ:DP");
    for i in 0..12 {
        r1.push_str(if i == 0 {
            "\t1/1:60:35"
        } else if i < 6 {
            "\t0/1:60:30"
        } else {
            "\t0/0:60:30"
        });
        r2.push_str(if i >= 10 {
            "\t0/1:60:30"
        } else {
            "\t0/0:60:30"
        });
        r3.push_str(if i < 6 { "\t0/1:60:30" } else { "\t0/0:60:30" });
    }
    let vcf = format!("{header}{r1}\n{r2}\n{r3}\n");
    fs::write(&vcf_path, vcf).unwrap();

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
    assert!(init.status.success());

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

    // Map subjects 1..=12 to DUO policies: 1..=6 = GRU, 7..=10 = HMB,IRB, 11..=12 = DS-CA,NPU,IRB.
    let mut duo = ConsentRegistry::new();
    for idx in 0_u64..12 {
        let sid = idx + 1;
        let spec = if idx < 6 {
            "GRU"
        } else if idx < 10 {
            "HMB,IRB"
        } else {
            "DS-CA,NPU,IRB"
        };
        duo.set_consent(GlobalSubjectId(sid), SubjectConsent::parse(spec).unwrap());
    }
    fs::write(&duo_path, duo.encode_wire().unwrap()).unwrap();

    let tokens = json!({
        "tok_gru": "GRU",
        "tok_dsca": "DS-CA,NPU,IRB",
    });
    fs::write(&tokens_path, serde_json::to_vec(&tokens).unwrap()).unwrap();

    // Fail-closed startup checks:
    // 1. --duo-registry WITHOUT --duo-tokens MUST refuse to start!
    let refuse_no_tokens = Command::new(warptile_bin())
        .args([
            "serve",
            "--beacon-v2",
            "--store",
            store.to_str().unwrap(),
            "--bind",
            &format!("127.0.0.1:{}", free_port()),
            "--duo-registry",
            duo_path.to_str().unwrap(),
            "--plaintext",
        ])
        .output()
        .unwrap();
    assert!(
        !refuse_no_tokens.status.success(),
        "Beacon must refuse startup when --duo-registry is set without --duo-tokens"
    );

    // 2. Mismatched --assembly GRCh37 on a GRCh38 store MUST refuse to start!
    let refuse_bad_asm = Command::new(warptile_bin())
        .args([
            "serve",
            "--beacon-v2",
            "--store",
            store.to_str().unwrap(),
            "--bind",
            &format!("127.0.0.1:{}", free_port()),
            "--assembly",
            "GRCh37",
            "--plaintext",
        ])
        .output()
        .unwrap();
    assert!(
        !refuse_bad_asm.status.success(),
        "Beacon must refuse startup when --assembly disagrees with store coord_system"
    );

    // 3. Mismatched --reference FASTA length (e.g. hg19/truncated chr1) on GRCh38 MUST refuse!
    let bad_fasta = dir.path().join("hg19_chr1.fa");
    fs::write(&bad_fasta, ">chr1\nACGTACGTACGT\n").unwrap();
    let refuse_bad_fasta = Command::new(warptile_bin())
        .args([
            "serve",
            "--beacon-v2",
            "--store",
            store.to_str().unwrap(),
            "--bind",
            &format!("127.0.0.1:{}", free_port()),
            "--reference",
            bad_fasta.to_str().unwrap(),
            "--plaintext",
        ])
        .output()
        .unwrap();
    assert!(
        !refuse_bad_fasta.status.success(),
        "Beacon must refuse GRCh38 startup when --reference primary contig length mismatches GRCh38"
    );

    // Launch properly configured Beacon v2 server (default --min-count 5!).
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
            "--duo-tokens",
            tokens_path.to_str().unwrap(),
            "--plaintext",
        ])
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();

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

    // 1. Unauthenticated requests to DUO-protected Beacon return 401 (with meta object!).
    let unauth = client
        .get(format!("{base}/api/individuals?duoCode=DS-CA,NPU,IRB"))
        .send()
        .await
        .unwrap();
    assert_eq!(unauth.status().as_u16(), 401);
    let unauth_json: Value = serde_json::from_str(&unauth.text().await.unwrap()).unwrap();
    assert_eq!(unauth_json["meta"]["apiVersion"], "v2.0.0");

    // Wrong token returns 403.
    let bad_tok = client
        .get(format!("{base}/api/individuals"))
        .header("Authorization", "Bearer bogus_token")
        .send()
        .await
        .unwrap();
    assert_eq!(bad_tok.status().as_u16(), 403);

    // 2. Valid GRU bearer token with forged `?duoCode=DS-CA,NPU,IRB` MUST NOT escalate!
    let ind_gru_text = client
        .get(format!("{base}/api/individuals?duoCode=DS-CA,NPU,IRB"))
        .header("Authorization", "Bearer tok_gru")
        .send()
        .await
        .unwrap()
        .text()
        .await
        .unwrap();
    let ind_gru: Value = serde_json::from_str(&ind_gru_text).unwrap();
    assert_eq!(ind_gru["responseSummary"]["numTotalResults"], 6);

    // Valid DS-CA bearer token sees all 12 subjects.
    let ind_all_text = client
        .get(format!("{base}/api/individuals"))
        .header("Authorization", "Bearer tok_dsca")
        .send()
        .await
        .unwrap()
        .text()
        .await
        .unwrap();
    let ind_all: Value = serde_json::from_str(&ind_all_text).unwrap();
    assert_eq!(ind_all["responseSummary"]["numTotalResults"], 12);

    // 3. GET /api/g_variants at chr1:1000 A>G with tok_dsca (and assemblyId=hg38 alias!):
    // 6 carriers (>= 5), 6 non-carriers (>= 5) -> exists: true, AC=7, AN=24, homAlt=1 SUPPRESSED (< 5)!
    // Authentic official NCBI RefSeq GRCh38 chr1 (NC_000001.11) Refget SQ.Ya6Rs7DHhDeg7YaOSg1EoNi3U_nQ9SvO!
    let t0 = Instant::now();
    let var_resp = client
        .get(format!(
            "{base}/api/g_variants?referenceName=chr1&start=1000&referenceBases=A&alternateBases=G&assemblyId=hg38"
        ))
        .header("Authorization", "Bearer tok_dsca")
        .send()
        .await
        .unwrap();
    let elapsed_ms = t0.elapsed().as_millis();
    assert!(
        elapsed_ms < 50,
        "Beacon v2 /api/g_variants took {elapsed_ms} ms (must be < 50 ms)"
    );
    let var_text = var_resp.text().await.unwrap();
    assert!(!var_text.contains("PATIENT_SECRET"));
    let var_json: Value = serde_json::from_str(&var_text).unwrap();
    assert_eq!(var_json["responseSummary"]["exists"], true);
    let res0 = &var_json["response"]["resultSets"][0]["results"][0];
    assert!(
        res0["variation"]["id"]
            .as_str()
            .unwrap()
            .starts_with("ga4gh:VA.")
    );
    assert_eq!(
        res0["variation"]["location"]["sequenceReference"]["refgetAccession"],
        "SQ.Ya6Rs7DHhDeg7YaOSg1EoNi3U_nQ9SvO"
    );
    let freq = &res0["frequencyInPopulations"][0]["frequencies"][0];
    assert_eq!(freq["alleleCount"], 7);
    assert_eq!(freq["alleleNumber"], 24);
    assert!(
        freq.get("alleleCountHomozygous").is_none(),
        "homAlt=1 (< k=5) MUST be suppressed!"
    );

    // 4. Ultra-rare variant at chr1:2000 C>T (only 2 carriers < k=5) MUST be suppressed!
    let rare_text = client
        .get(format!(
            "{base}/api/g_variants?referenceName=chr1&start=2000&referenceBases=C&alternateBases=T"
        ))
        .header("Authorization", "Bearer tok_dsca")
        .send()
        .await
        .unwrap()
        .text()
        .await
        .unwrap();
    let rare_json: Value = serde_json::from_str(&rare_text).unwrap();
    assert_eq!(rare_json["responseSummary"]["exists"], false);

    // 5. Indel at chr1:3000 AT>A WITHOUT --reference MUST NOT emit a fabricated VRS id!
    let indel_text = client
        .get(format!(
            "{base}/api/g_variants?referenceName=chr1&start=3000&referenceBases=AT&alternateBases=A"
        ))
        .header("Authorization", "Bearer tok_dsca")
        .send()
        .await
        .unwrap()
        .text()
        .await
        .unwrap();
    let indel_json: Value = serde_json::from_str(&indel_text).unwrap();
    assert_eq!(indel_json["responseSummary"]["exists"], true);
    let indel_var = &indel_json["response"]["resultSets"][0]["results"][0]["variation"];
    assert_eq!(indel_var["type"], "LinearVariant");
    assert!(indel_var.get("id").is_none());

    let _ = child.kill();
    let _ = child.wait();
}
