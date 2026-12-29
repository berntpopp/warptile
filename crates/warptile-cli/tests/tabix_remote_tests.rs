//! Hardened remote `.tbi`/`.csi` HTTP/1.1 & `gs://` byte-range slicing integration tests (#34).
//!
//! Verifies:
//! - Real `gs://bucket/subdir/file.vcf.gz` CLI ingest against `scripts/gcs/fake_gcs.py` (no
//!   double-prefixing — B-B1).
//! - Rejecting HTTP `200` on range requests without downloading the body (B-H1).
//! - Rejecting short/truncated HTTP `206` bodies (B-B2).
//! - Decoding `Transfer-Encoding: chunked` on sibling `.tbi`/`.csi` indexes (B-M3).
//! - URL injection rejection, `?query` preservation before `.tbi`/`.csi`, `#fragment` stripping,
//!   IPv6 `[::1]` authority, and HTTP `403` fallback to `.csi` (B-M4, L1).
//! - Remote header-only inspection (`sample_count`, `inspect_vcf_headers`) without `--region` (B-H3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use std::collections::HashMap;
use std::fs;
use std::io::{BufRead as _, BufReader, Write as _};
use std::net::{TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread;
use std::time::Duration;

use warptile_io::{
    HttpRangeSource, IngestRegion, RemoteByteRangeSource as _, fetch_remote_bgzf_header,
    sample_count, slice_remote_indexed_bgzf,
};

const BIN: &str = env!("CARGO_BIN_EXE_warptile");

fn run_warptile(args: &[&str], envs: &[(&str, &str)]) -> serde_json::Value {
    let mut cmd = Command::new(BIN);
    cmd.args(args);
    for (k, v) in envs {
        cmd.env(k, v);
    }
    let out = cmd.output().expect("spawn warptile");
    assert!(
        out.status.success(),
        "warptile {:?} failed:\nstdout: {}\nstderr: {}",
        args,
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

fn build_indexed_vcf_gz(dir: &Path) -> (PathBuf, PathBuf) {
    let store = dir.join("seed_store");
    let store_s = store.to_str().unwrap();
    run_warptile(&["init", "--store", store_s, "--plaintext"], &[]);
    let vcf = dir.join("seed.vcf");
    fs::write(
        &vcf,
        concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr1,length=248956422>\n",
            "##contig=<ID=chr22,length=50818468>\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tREM_S1\n",
            "chr1\t1500\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            "chr1\t9000\t.\tC\tT\t.\tPASS\t.\tGT:GQ:DP\t1/1:50:30\n",
            "chr22\t20000100\t.\tG\tA\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
        ),
    )
    .unwrap();
    run_warptile(
        &[
            "ingest",
            "--store",
            store_s,
            "--plaintext",
            "--input",
            vcf.to_str().unwrap(),
        ],
        &[],
    );
    let out_gz = dir.join("cohort.vcf.gz");
    run_warptile(
        &[
            "export",
            "--store",
            store_s,
            "--plaintext",
            "--format",
            "vcf",
            "--write-index",
            "tbi",
            "--output",
            out_gz.to_str().unwrap(),
        ],
        &[],
    );
    let out_tbi = PathBuf::from(format!("{}.tbi", out_gz.display()));
    (out_gz, out_tbi)
}

#[test]
fn http_url_parsing_rejects_injection_preserves_query_and_handles_ipv6() {
    assert!(HttpRangeSource::parse("http://127.0.0.1:8080/a\r\nX-Inject: 1").is_err());
    assert!(HttpRangeSource::parse("http://127.0.0.1:8080/a b.vcf.gz").is_err());

    let signed = HttpRangeSource::parse(
        "http://127.0.0.1:9000/bucket/cohort.vcf.gz?X-Amz-Signature=abc123#frag",
    )
    .unwrap();
    assert_eq!(
        signed.sibling_request_target(".tbi"),
        "/bucket/cohort.vcf.gz.tbi?X-Amz-Signature=abc123"
    );
    assert_eq!(
        signed.sibling_request_target(".csi"),
        "/bucket/cohort.vcf.gz.csi?X-Amz-Signature=abc123"
    );

    let ipv6 = HttpRangeSource::parse("http://[::1]:8080/data/x.vcf.gz").unwrap();
    assert_eq!(ipv6.sibling_request_target(".tbi"), "/data/x.vcf.gz.tbi");
    assert!(HttpRangeSource::parse("http://[::1]/data/x.vcf.gz").is_ok());
}

enum ServerMode {
    NormalChunkedIndexAnd403Fallback,
    IgnoreRangeReturn200,
    Truncated206Body,
}

fn spawn_test_http_server(
    files: HashMap<String, Vec<u8>>,
    mode: ServerMode,
) -> (String, Arc<AtomicBool>, thread::JoinHandle<()>) {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let addr = listener.local_addr().unwrap();
    listener.set_nonblocking(true).unwrap();
    let stop = Arc::new(AtomicBool::new(false));
    let stop_bg = Arc::clone(&stop);
    let mode = Arc::new(mode);
    let handle = thread::spawn(move || {
        while !stop_bg.load(Ordering::Relaxed) {
            match listener.accept() {
                Ok((stream, _)) => handle_conn(stream, &files, &mode),
                Err(e) if e.kind() == std::io::ErrorKind::WouldBlock => {
                    thread::sleep(Duration::from_millis(5));
                }
                Err(_) => break,
            }
        }
    });
    (format!("http://{addr}"), stop, handle)
}

fn handle_conn(mut stream: TcpStream, files: &HashMap<String, Vec<u8>>, mode: &ServerMode) {
    let _ = stream.set_read_timeout(Some(Duration::from_secs(5)));
    let mut reader = BufReader::new(stream.try_clone().unwrap());
    let mut req_line = String::new();
    if reader.read_line(&mut req_line).unwrap_or(0) == 0 {
        return;
    }
    let parts: Vec<&str> = req_line.split_whitespace().collect();
    let (method, raw_path) = (parts[0], parts[1]);
    let path = raw_path.split('?').next().unwrap_or(raw_path);
    let mut range_hdr: Option<(usize, usize)> = None;
    loop {
        let mut line = String::new();
        if reader.read_line(&mut line).unwrap_or(0) == 0 || line == "\r\n" {
            break;
        }
        if let Some(v) = line
            .strip_prefix("Range: bytes=")
            .or_else(|| line.strip_prefix("range: bytes="))
            && let Some((s, e)) = v.trim().split_once('-')
            && let (Ok(s), Ok(e)) = (s.parse::<usize>(), e.parse::<usize>())
        {
            range_hdr = Some((s, e));
        }
    }
    if matches!(mode, ServerMode::NormalChunkedIndexAnd403Fallback)
        && Path::new(path)
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("tbi"))
    {
        // Simulate S3/GCS 403 on missing .tbi so client falls back to .csi (L1).
        let _ = write!(
            stream,
            "HTTP/1.1 403 Forbidden\r\nContent-Length: 0\r\n\r\n"
        );
        return;
    }
    let Some(data) = files.get(path) else {
        let _ = write!(
            stream,
            "HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\n\r\n"
        );
        return;
    };
    if method == "HEAD" {
        let _ = write!(
            stream,
            "HTTP/1.1 200 OK\r\nContent-Length: {}\r\n\r\n",
            data.len()
        );
        return;
    }
    if let Some((start, end)) = range_hdr {
        match mode {
            ServerMode::IgnoreRangeReturn200 => {
                let _ = write!(
                    stream,
                    "HTTP/1.1 200 OK\r\nContent-Length: {}\r\n\r\n",
                    data.len()
                );
                let _ = stream.write_all(data);
            }
            ServerMode::Truncated206Body => {
                let end = end.min(data.len().saturating_sub(1));
                let slice = &data[start..=end];
                let short = &slice[..slice.len().saturating_sub(1)];
                let _ = write!(
                    stream,
                    "HTTP/1.1 206 Partial Content\r\nContent-Range: bytes {start}-{end}/{}\r\nContent-Length: {}\r\n\r\n",
                    data.len(),
                    short.len()
                );
                let _ = stream.write_all(short);
            }
            ServerMode::NormalChunkedIndexAnd403Fallback => {
                let end = end.min(data.len().saturating_sub(1));
                let slice = &data[start..=end];
                let _ = write!(
                    stream,
                    "HTTP/1.1 206 Partial Content\r\nContent-Range: bytes {start}-{end}/{}\r\nContent-Length: {}\r\n\r\n",
                    data.len(),
                    slice.len()
                );
                let _ = stream.write_all(slice);
            }
        }
        return;
    }
    // Serve index with Transfer-Encoding: chunked (B-M3).
    let _ = write!(
        stream,
        "HTTP/1.1 200 OK\r\nTransfer-Encoding: chunked\r\n\r\n"
    );
    for chunk in data.chunks(128) {
        let _ = write!(stream, "{:x}\r\n", chunk.len());
        let _ = stream.write_all(chunk);
        let _ = stream.write_all(b"\r\n");
    }
    let _ = stream.write_all(b"0\r\n\r\n");
}

#[test]
fn http_hardening_chunked_index_403_csi_fallback_header_only_and_fail_closed_errors() {
    let dir = tempfile::tempdir().unwrap();
    let (gz_path, _tbi_path) = build_indexed_vcf_gz(dir.path());
    // Also export a .csi index for the same BGZF file.
    let store_s = dir.path().join("seed_store");
    let csi_gz = dir.path().join("cohort_csi.vcf.gz");
    run_warptile(
        &[
            "export",
            "--store",
            store_s.to_str().unwrap(),
            "--plaintext",
            "--format",
            "vcf",
            "--write-index",
            "csi",
            "--output",
            csi_gz.to_str().unwrap(),
        ],
        &[],
    );
    let csi_path = PathBuf::from(format!("{}.csi", csi_gz.display()));

    let mut files = HashMap::new();
    files.insert("/data/cohort.vcf.gz".to_owned(), fs::read(&csi_gz).unwrap());
    files.insert(
        "/data/cohort.vcf.gz.csi".to_owned(),
        fs::read(&csi_path).unwrap(),
    );

    // 1. Chunked .csi fallback after HTTP 403 on .tbi + remote header-only sample_count (B-M3, L1, B-H3).
    let (base, stop, h) =
        spawn_test_http_server(files.clone(), ServerMode::NormalChunkedIndexAnd403Fallback);
    let url = format!("{base}/data/cohort.vcf.gz?token=sig123");
    let src = Arc::new(HttpRangeSource::parse(&url).unwrap());
    let (is_bcf, hdr, contigs) = fetch_remote_bgzf_header(src.clone()).unwrap();
    assert!(!is_bcf && !hdr.is_empty() && contigs.contains(&"chr22".to_owned()));
    assert_eq!(sample_count(Path::new(&url)).unwrap(), 1);
    let reg = vec![IngestRegion::parse("chr22:20000000-20000500").unwrap()];
    let sliced = slice_remote_indexed_bgzf(src, &reg, &[]).unwrap();
    let body = String::from_utf8(sliced.body_bytes).unwrap();
    assert!(body.contains("chr22\t20000100"));
    stop.store(true, Ordering::Relaxed);
    h.join().unwrap();

    // 2. Server returning HTTP 200 on Range request MUST fail closed (B-H1).
    let (base200, stop200, h200) =
        spawn_test_http_server(files.clone(), ServerMode::IgnoreRangeReturn200);
    let src200 = HttpRangeSource::parse(&format!("{base200}/data/cohort.vcf.gz")).unwrap();
    let err200 = src200.fetch_range(0..28).unwrap_err().to_string();
    assert!(err200.contains("HTTP 200"), "unexpected error: {err200}");
    stop200.store(true, Ordering::Relaxed);
    h200.join().unwrap();

    // 3. Server returning truncated HTTP 206 body MUST fail closed (B-B2).
    let (base_tr, stop_tr, h_tr) = spawn_test_http_server(files, ServerMode::Truncated206Body);
    let src_tr = HttpRangeSource::parse(&format!("{base_tr}/data/cohort.vcf.gz")).unwrap();
    let err_tr = src_tr.fetch_range(0..28).unwrap_err().to_string();
    assert!(err_tr.contains("short HTTP"), "unexpected error: {err_tr}");
    stop_tr.store(true, Ordering::Relaxed);
    h_tr.join().unwrap();
    let _ = gz_path;
}

struct ChildGuard(Child);
impl Drop for ChildGuard {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

#[test]
#[allow(clippy::too_many_lines)]
fn gs_remote_indexed_ingest_uses_single_key_prefix_against_fake_gcs() {
    let dir = tempfile::tempdir().unwrap();
    let (gz_path, tbi_path) = build_indexed_vcf_gz(dir.path());

    let port = {
        let l = TcpListener::bind("127.0.0.1:0").unwrap();
        l.local_addr().unwrap().port()
    };
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let script = manifest_dir
        .join("..")
        .join("..")
        .join("scripts")
        .join("gcs")
        .join("fake_gcs.py");
    let child = Command::new("python3")
        .args([script.to_str().unwrap(), "--port", &port.to_string()])
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .expect("spawn fake_gcs.py");
    let _guard = ChildGuard(child);

    // Wait for fake_gcs.py to bind.
    for _ in 0..40 {
        if TcpStream::connect(("127.0.0.1", port)).is_ok() {
            break;
        }
        thread::sleep(Duration::from_millis(50));
    }

    // Upload cohort.vcf.gz and cohort.vcf.gz.tbi to fake_gcs.py via XML API PUT.
    for (key, file_path) in [
        ("/test-bucket/nested/dir/cohort.vcf.gz", &gz_path),
        ("/test-bucket/nested/dir/cohort.vcf.gz.tbi", &tbi_path),
    ] {
        let payload = fs::read(file_path).unwrap();
        let mut s = TcpStream::connect(("127.0.0.1", port)).unwrap();
        write!(
            s,
            "PUT {key} HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
            payload.len()
        )
        .unwrap();
        s.write_all(&payload).unwrap();
        let mut resp = String::new();
        let mut br = BufReader::new(s);
        br.read_line(&mut resp).unwrap();
        assert!(
            resp.contains("200") || resp.contains("201"),
            "PUT {key} failed: {resp}"
        );
    }

    let endpoint = format!("http://127.0.0.1:{port}");
    let dst_store = dir.path().join("dst_store");
    let dst_s = dst_store.to_str().unwrap();
    let envs = [
        ("GOOGLE_BASE_URL", endpoint.as_str()),
        ("GOOGLE_SKIP_SIGNATURE", "true"),
        ("GOOGLE_ALLOW_HTTP", "true"),
    ];
    run_warptile(&["init", "--store", dst_s, "--plaintext"], &envs);

    // Ingest directly from gs://test-bucket/nested/dir/cohort.vcf.gz with --region (B-B1)!
    let gs_uri = "gs://test-bucket/nested/dir/cohort.vcf.gz";
    let res = run_warptile(
        &[
            "ingest",
            "--store",
            dst_s,
            "--plaintext",
            "--input",
            gs_uri,
            "--region",
            "chr22:20000000-20000500",
        ],
        &envs,
    );
    assert_eq!(res["status"].as_str(), Some("ingested"));

    let out_tsv = dir.path().join("summary.tsv");
    run_warptile(
        &[
            "query",
            "--store",
            dst_s,
            "--plaintext",
            "--mode",
            "summary",
            "--contig",
            "chr22",
            "--out",
            out_tsv.to_str().unwrap(),
        ],
        &envs,
    );
    let tsv = fs::read_to_string(&out_tsv).unwrap();
    assert!(
        tsv.contains("chr22\t20000100\t"),
        "missing chr22 site: {tsv}"
    );
    assert!(!tsv.contains("chr1\t"), "chr1 must not be ingested: {tsv}");

    // Also test `--input-list` with `gs://` URIs exercising Rayon `par_iter()` header inspection
    // without a thread-local Tokio handle (B-H4).
    let list_store = dir.path().join("dst_list_store");
    let list_store_s = list_store.to_str().unwrap();
    run_warptile(&["init", "--store", list_store_s, "--plaintext"], &envs);
    let input_list = dir.path().join("gs_inputs.txt");
    fs::write(&input_list, format!("{gs_uri}\n")).unwrap();
    let list_res = run_warptile(
        &[
            "ingest",
            "--store",
            list_store_s,
            "--plaintext",
            "--input-list",
            input_list.to_str().unwrap(),
            "--region",
            "chr22:20000000-20000500",
        ],
        &envs,
    );
    assert_eq!(list_res["status"].as_str(), Some("ingested"));
    let list_tsv = dir.path().join("summary_list.tsv");
    run_warptile(
        &[
            "query",
            "--store",
            list_store_s,
            "--plaintext",
            "--mode",
            "summary",
            "--contig",
            "chr22",
            "--out",
            list_tsv.to_str().unwrap(),
        ],
        &envs,
    );
    let ltsv = fs::read_to_string(&list_tsv).unwrap();
    assert!(
        ltsv.contains("chr22\t20000100\t"),
        "missing chr22 site via --input-list gs://: {ltsv}"
    );
    assert!(
        !ltsv.contains("chr1\t"),
        "chr1 must not be ingested via --input-list gs://: {ltsv}"
    );
}
