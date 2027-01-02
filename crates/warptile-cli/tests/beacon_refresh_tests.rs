//! A running `warptile serve --beacon-v2` must not keep answering with people who were erased or withdrew
//! their consent, and knows contigs that were added.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::fmt::Write as _;
use std::fs;
use std::net::TcpListener;
use std::path::Path;
use std::process::{Child, Command, Stdio};
use std::time::Duration;

use serde_json::Value;
use warptile_core::GlobalSubjectId;
use warptile_core::duo::{ConsentRegistry, SubjectConsent};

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

#[tokio::test]
async fn consent_counts_only_people_in_the_store() {
    let dir = tempfile::tempdir().unwrap();
    let store = store_of_12(dir.path());
    let mut registry = ConsentRegistry::new();
    for id in 1..=20 {
        registry.set_consent(GlobalSubjectId(id), SubjectConsent::parse("GRU").unwrap());
    }
    let (consent, tokens) = (dir.path().join("c.wcon"), dir.path().join("t.json"));
    fs::write(&consent, registry.encode_wire().unwrap()).unwrap();
    fs::write(&tokens, r#"{"token": "GRU"}"#).unwrap();
    let paths = [consent.to_str().unwrap(), tokens.to_str().unwrap()];
    let args = ["--duo-registry", paths[0], "--duo-tokens", paths[1]];
    let server = serve(&store, &args).await;
    assert_eq!(counts(&server).await, (12.into(), 7.into(), 24.into()));
    warptile(&store, "delete", &["--shred-subject", "1"]);
    assert_eq!(counts(&server).await, (11.into(), 6.into(), 22.into()));
}

#[tokio::test]
async fn absent_may_mean_few_and_invalid_requests_are_refused() {
    let dir = tempfile::tempdir().unwrap();
    let store = store_of_12(dir.path());
    let server = serve(&store, &["--min-count", "8"]).await;
    let variant = "g_variants?referenceName=chr1&start=1000&referenceBases=A";
    let hidden = get(&server, &format!("{variant}&alternateBases=G")).await;
    let absent = get(&server, &format!("{variant}&alternateBases=T")).await;
    assert_eq!(hidden["responseSummary"]["exists"], false);
    assert!(
        hidden["info"]["note"]
            .as_str()
            .unwrap()
            .contains("fewer than 8")
    );
    // Nothing tells a hidden allele from an absent one.
    assert_eq!(hidden["info"], absent["info"]);
    assert_eq!(hidden["responseSummary"], absent["responseSummary"]);
    assert_eq!(hidden["response"], absent["response"]);
    for bad in [
        format!("{variant}&alternateBases=XQ"),
        format!("{variant}&alternateBases=G&requestedGranularity=bogus"),
        "individuals?requestedGranularity=bogus".to_owned(),
    ] {
        assert_eq!(get(&server, &bad).await["error"]["errorCode"], 400, "{bad}");
    }
}

fn write_registry(path: &Path, people: impl IntoIterator<Item = u64>) {
    let mut registry = ConsentRegistry::new();
    for id in people {
        registry.set_consent(GlobalSubjectId(id), SubjectConsent::parse("GRU").unwrap());
    }
    // As an editor does, which replaces the file.
    let new = path.with_extension("new");
    fs::write(&new, registry.encode_wire().unwrap()).unwrap();
    fs::rename(new, path).unwrap();
}

#[tokio::test]
async fn a_running_beacon_applies_changed_consent_and_stops_without_valid_files() {
    let dir = tempfile::tempdir().unwrap();
    let store = store_of_12(dir.path());
    let (consent, tokens) = (dir.path().join("c.wcon"), dir.path().join("t.json"));
    write_registry(&consent, 1..=12);
    fs::write(&tokens, r#"{"token": "GRU"}"#).unwrap();
    let paths = [consent.to_str().unwrap(), tokens.to_str().unwrap()];
    let args = ["--duo-registry", paths[0], "--duo-tokens", paths[1]];
    let server = serve(&store, &args).await;
    assert_eq!(counts(&server).await, (12.into(), 7.into(), 24.into()));
    write_registry(&consent, 2..=12);
    assert_eq!(counts(&server).await, (11.into(), 6.into(), 22.into()));

    let good = fs::read(&consent).unwrap();
    let variant = "g_variants?referenceName=chr1&start=1000&referenceBases=A&alternateBases=G";
    for break_files in [
        &|| fs::write(&consent, &good[..good.len() - 1]).unwrap(),
        &|| fs::remove_file(&consent).unwrap(),
        // A map without tokens would switch the check of tokens off.
        &|| fs::write(&tokens, "{}").unwrap(),
        &|| fs::remove_file(&tokens).unwrap(),
    ] as [&dyn Fn(); 4]
    {
        break_files();
        for path in ["individuals", variant] {
            assert_eq!(get(&server, path).await["error"]["errorCode"], 503);
        }
        assert!(get(&server, "info").await["response"].is_object());
        fs::write(&consent, &good).unwrap();
        fs::write(&tokens, r#"{"token": "GRU"}"#).unwrap();
        assert_eq!(counts(&server).await, (11.into(), 6.into(), 22.into()));
    }
    fs::write(&tokens, r#"{"another": "GRU"}"#).unwrap();
    let refused = get(&server, "individuals").await;
    assert_eq!(refused["error"]["errorCode"], 403);
}

async fn serve_with_consent(store: &Path, registry: &Path) -> Server {
    let tokens = registry.with_extension("tokens");
    fs::write(&tokens, r#"{"token": "GRU"}"#).unwrap();
    let paths = [registry.to_str().unwrap(), tokens.to_str().unwrap()];
    serve(
        store,
        &["--duo-registry", paths[0], "--duo-tokens", paths[1]],
    )
    .await
}

/// Longer than the server reads files again that do not change.
const SETTLED: Duration = Duration::from_millis(2_500);

#[tokio::test]
async fn a_consent_file_with_the_old_size_and_time_is_still_a_new_one() {
    let dir = tempfile::tempdir().unwrap();
    let store = store_of_12(dir.path());
    let consent = dir.path().join("c.wcon");
    write_registry(&consent, 1..=12);
    let old = fs::metadata(&consent).unwrap();
    let server = serve_with_consent(&store, &consent).await;
    for _ in 0..2 {
        assert_eq!(counts(&server).await, (12.into(), 7.into(), 24.into()));
        tokio::time::sleep(SETTLED).await;
    }
    assert_eq!(counts(&server).await, (12.into(), 7.into(), 24.into()));

    // Person 0 is not in the store. Written in place, with the time set back as by `cp -p`.
    let other = dir.path().join("other.wcon");
    write_registry(&other, (2..=12).chain([0]));
    fs::write(&consent, fs::read(&other).unwrap()).unwrap();
    let file = fs::File::options().write(true).open(&consent).unwrap();
    file.set_modified(old.modified().unwrap()).unwrap();
    assert_eq!(fs::metadata(&consent).unwrap().len(), old.len());
    assert_eq!(counts(&server).await, (11.into(), 6.into(), 22.into()));
}

#[cfg(target_os = "linux")]
#[tokio::test]
async fn a_broken_consent_file_is_not_read_for_every_request() {
    let dir = tempfile::tempdir().unwrap();
    let store = store_of_12(dir.path());
    let consent = dir.path().join("c.wcon");
    write_registry(&consent, 1..=12);
    let server = serve_with_consent(&store, &consent).await;
    let megabyte = 1 << 20;
    fs::write(&consent, vec![b'x'; megabyte]).unwrap();
    let bytes_read = || -> usize {
        let io = fs::read_to_string(format!("/proc/{}/io", server.0.id())).unwrap();
        let line = io.lines().find_map(|l| l.strip_prefix("rchar: "));
        line.unwrap().parse().unwrap()
    };
    let health = || async {
        let url = format!("{}/healthz", server.1);
        assert!(reqwest::get(url).await.unwrap().status().is_success());
    };
    // Not even once for this, although the file has just changed.
    let before = bytes_read();
    health().await;
    assert!(get(&server, "info").await["response"].is_object());
    assert!(bytes_read() - before < megabyte);

    for _ in 0..2 {
        assert_eq!(get(&server, "individuals").await["error"]["errorCode"], 503);
        tokio::time::sleep(SETTLED).await;
    }
    let before = bytes_read();
    for _ in 0..10 {
        assert_eq!(get(&server, "individuals").await["error"]["errorCode"], 503);
    }
    assert!(bytes_read() - before < 2 * megabyte);
}

#[tokio::test]
async fn a_running_beacon_knows_a_contig_that_was_added() {
    for v9 in [false, true] {
        let dir = tempfile::tempdir().unwrap();
        let store = store_of_12(dir.path());
        if v9 {
            warptile(&store, "migrate", &["--to-v9"]);
        }
        let server = serve(&store, &[]).await;
        let variant =
            "g_variants?referenceName=chrNew&start=1000&referenceBases=A&alternateBases=G";
        for _ in 0..2 {
            let unknown = get(&server, variant).await;
            assert_eq!(unknown["error"]["errorCode"], 400, "{unknown}");
        }
        let vcf = fs::read_to_string(dir.path().join("cohort.vcf")).unwrap();
        let vcf = vcf.replace("chr1", "chrNew").replace("\tS", "\tN");
        let input = dir.path().join("new.vcf");
        fs::write(&input, vcf).unwrap();
        warptile(&store, "ingest", &["--input", input.to_str().unwrap()]);
        let known = get(&server, variant).await;
        assert_eq!(known["responseSummary"]["exists"], true, "{v9}: {known}");
    }
}

#[tokio::test]
async fn an_idle_connection_is_closed_before_the_limit_for_a_request() {
    use std::io::Read as _;
    let dir = tempfile::tempdir().unwrap();
    let store = store_of_12(dir.path());
    let server = serve(&store, &[]).await;
    let address = server.1.strip_prefix("http://").unwrap();
    let mut idle = std::net::TcpStream::connect(address).unwrap();
    idle.set_read_timeout(Some(Duration::from_secs(7))).unwrap();
    assert_eq!(idle.read(&mut [0]).unwrap(), 0);
}

#[test]
fn a_public_address_without_tokens_gives_a_warning() {
    use std::io::{BufRead as _, BufReader};
    let dir = tempfile::tempdir().unwrap();
    let store = store_of_12(dir.path());
    let child = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args(["serve", "--plaintext", "--bind", "0.0.0.0:0", "--store"])
        .arg(&store)
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut server = Server(child, String::new());
    let (send, lines) = std::sync::mpsc::channel();
    let stderr = BufReader::new(server.0.stderr.take().unwrap());
    std::thread::spawn(move || stderr.lines().try_for_each(|line| send.send(line.unwrap())));
    let line = lines.recv_timeout(Duration::from_secs(20)).unwrap();
    assert!(line.contains("without a token"), "{line}");
}
