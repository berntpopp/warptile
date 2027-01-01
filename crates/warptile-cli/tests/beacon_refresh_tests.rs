//! A running `warptile serve --beacon-v2` must not keep answering with erased people.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::fmt::Write as _;
use std::fs;
use std::net::TcpListener;
use std::path::Path;
use std::process::{Child, Command, Stdio};
use std::time::Duration;

use serde_json::Value;

struct Server(Child, String);

impl Drop for Server {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

fn warptile(store: &Path, command: &str, args: &[&str]) {
    let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args([command, "--plaintext", "--store"])
        .arg(store)
        .args(args)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{command}: {stderr}");
}

/// A store with 12 people, of whom the first 7 carry `chr1:1001 A>G`.
fn store_of_12(dir: &Path) -> std::path::PathBuf {
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 1..=12 {
        write!(vcf, "\tS{i}").unwrap();
    }
    vcf.push_str("\nchr1\t1001\t.\tA\tG\t.\tPASS\t.\tGT");
    for i in 1..=12 {
        vcf.push_str(if i <= 7 { "\t0/1" } else { "\t0/0" });
    }
    vcf.push('\n');
    let input = dir.join("cohort.vcf");
    fs::write(&input, vcf).unwrap();
    let store = dir.join("store");
    warptile(&store, "init", &["--coord-system", "GRCh38"]);
    warptile(&store, "ingest", &["--input", input.to_str().unwrap()]);
    store
}

async fn serve(store: &Path, args: &[&str]) -> Server {
    let port = {
        let free = TcpListener::bind("127.0.0.1:0").unwrap();
        free.local_addr().unwrap().port()
    };
    let bind = format!("127.0.0.1:{port}");
    let child = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args(["serve", "--beacon-v2", "--plaintext", "--bind", &bind])
        .arg("--store")
        .arg(store)
        .args(args)
        .stderr(Stdio::null())
        .spawn()
        .unwrap();
    let server = Server(child, format!("http://{bind}"));
    for _ in 0..100 {
        if reqwest::get(format!("{}/healthz", server.1)).await.is_ok() {
            return server;
        }
        tokio::time::sleep(Duration::from_millis(50)).await;
    }
    panic!("the Beacon did not start");
}

async fn get(server: &Server, path: &str) -> Value {
    let request = reqwest::Client::new()
        .get(format!("{}/api/{path}", server.1))
        .header("Authorization", "Bearer token");
    let text = request.send().await.unwrap().text().await.unwrap();
    serde_json::from_str(&text).unwrap()
}

/// People of the cohort, and `AC` and `AN` of the variant.
async fn counts(server: &Server) -> (Value, Value, Value) {
    let people = get(server, "individuals").await;
    let variant = "g_variants?referenceName=chr1&start=1000&referenceBases=A&alternateBases=G";
    let variant = get(server, variant).await;
    let result = &variant["response"]["resultSets"][0]["results"][0];
    let freq = &result["frequencyInPopulations"][0]["frequencies"][0];
    (
        people["responseSummary"]["numTotalResults"].clone(),
        freq["alleleCount"].clone(),
        freq["alleleNumber"].clone(),
    )
}

#[tokio::test]
async fn a_running_beacon_forgets_an_erased_person() {
    let dir = tempfile::tempdir().unwrap();
    let store = store_of_12(dir.path());
    let server = serve(&store, &[]).await;
    assert_eq!(counts(&server).await, (12.into(), 7.into(), 24.into()));
    warptile(&store, "delete", &["--shred-subject", "1"]);
    assert_eq!(counts(&server).await, (11.into(), 6.into(), 22.into()));
}
