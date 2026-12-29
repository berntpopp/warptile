//! Integration tests for #34:
//! - Native `.tbi` (Tabix) and `.csi` (Coordinate-Sorted Index, including `> 512 Mb` contigs)
//!   emission via `warptile export --write-index auto|tbi|csi|none`, verified with `noodles` AND
//!   real `tabix` CLI when installed.
//! - Remote `.tbi`/`.csi` region slicing over HTTP/1.1 (`HttpRangeSource`) and `ObjectStore`
//!   (`ObjectStoreRangeSource`), plus end-to-end CLI `warptile ingest --input http://... --region`,
//!   proving sub-linear byte-range fetches and fail-closed truncated BGZF detection.
//! - FASTA-backed Tan et al. (2015) indel left-alignment & parsimony normalization verifying
//!   identical `AlleleUid` convergence for right-shifted vs left-shifted repeat indels.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

mod common;

use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs;
use std::io::{BufRead, BufReader, Write as _};
use std::net::TcpListener;
use std::path::Path;
use std::process::Command;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread;

use object_store::memory::InMemory;
use object_store::path::Path as ObjPath;
use object_store::{ObjectStore, ObjectStoreExt as _, PutPayload};
use warptile_io::{
    HttpRangeSource, IngestRegion, ObjectStoreRangeSource, ReferenceGenome,
    normalize_variant_on_genome, slice_remote_indexed_bgzf,
};

use common::Store;

/// Minimal HTTP/1.1 server supporting `HEAD`, `GET`, and `Range: bytes=start-end` (`206`).
struct RangeHttpServer {
    base_url: String,
    stop: Arc<AtomicBool>,
    handle: Option<thread::JoinHandle<()>>,
}

impl RangeHttpServer {
    fn start(files: HashMap<String, Vec<u8>>) -> Self {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        listener.set_nonblocking(true).unwrap();
        let stop = Arc::new(AtomicBool::new(false));
        let stop_flag = Arc::clone(&stop);
        let files = Arc::new(files);
        let handle = thread::spawn(move || {
            while !stop_flag.load(Ordering::Acquire) {
                match listener.accept() {
                    Ok((mut stream, _)) => {
                        let _ = stream.set_nonblocking(false);
                        handle_http_conn(&mut stream, &files);
                    }
                    Err(e) if e.kind() == std::io::ErrorKind::WouldBlock => {
                        thread::sleep(std::time::Duration::from_millis(5));
                    }
                    Err(_) => break,
                }
            }
        });
        Self {
            base_url: format!("http://{addr}"),
            stop,
            handle: Some(handle),
        }
    }
}

impl Drop for RangeHttpServer {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Release);
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
    }
}

fn handle_http_conn(stream: &mut std::net::TcpStream, files: &HashMap<String, Vec<u8>>) {
    let mut reader = BufReader::new(stream.try_clone().unwrap());
    let mut req_line = String::new();
    if reader.read_line(&mut req_line).unwrap_or(0) == 0 {
        return;
    }
    let parts: Vec<&str> = req_line.split_ascii_whitespace().collect();
    let (method, path) = (
        parts.first().copied().unwrap_or(""),
        parts.get(1).copied().unwrap_or(""),
    );
    let mut range_hdr: Option<String> = None;
    loop {
        let mut line = String::new();
        if reader.read_line(&mut line).unwrap_or(0) == 0 || line == "\r\n" || line == "\n" {
            break;
        }
        if let Some((k, v)) = line.split_once(':')
            && k.trim().eq_ignore_ascii_case("range")
        {
            range_hdr = Some(v.trim().to_owned());
        }
    }
    let Some(data) = files.get(path) else {
        let _ = stream.write_all(b"HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\n\r\n");
        return;
    };
    if method == "HEAD" {
        let resp = format!(
            "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nAccept-Ranges: bytes\r\n\r\n",
            data.len()
        );
        let _ = stream.write_all(resp.as_bytes());
        return;
    }
    if let Some(range) = range_hdr.and_then(|r| r.strip_prefix("bytes=").map(str::to_owned))
        && let Some((s, e)) = range.split_once('-')
    {
        let start: usize = s.parse().unwrap_or(0);
        let end_incl: usize = e
            .parse()
            .unwrap_or(data.len().saturating_sub(1))
            .min(data.len().saturating_sub(1));
        if start >= data.len() || start > end_incl {
            let _ = stream
                .write_all(b"HTTP/1.1 416 Range Not Satisfiable\r\nContent-Length: 0\r\n\r\n");
            return;
        }
        let slice = &data[start..=end_incl];
        let hdr = format!(
            "HTTP/1.1 206 Partial Content\r\nContent-Range: bytes {start}-{end_incl}/{}\r\nContent-Length: {}\r\n\r\n",
            data.len(),
            slice.len()
        );
        let _ = stream.write_all(hdr.as_bytes());
        let _ = stream.write_all(slice);
        return;
    }
    let hdr = format!("HTTP/1.1 200 OK\r\nContent-Length: {}\r\n\r\n", data.len());
    let _ = stream.write_all(hdr.as_bytes());
    let _ = stream.write_all(data);
}

#[test]
fn export_write_index_tbi_and_csi_including_over_512mb_and_tabix_cli_parity() {
    let store = Store::init(&["--plaintext"]);
    let vcf = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr22,length=50818468>\n",
        "##contig=<ID=chrGiant,length=700000000>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n",
        "chr22\t20000100\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t0/0:50:30\n",
        "chr22\t20000500\t.\tC\tT\t.\tPASS\t.\tGT:GQ:DP\t1/1:50:30\t0/1:50:30\n",
        "chr22\t20100000\t.\tG\tA\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t0/0:50:30\n",
        "chrGiant\t600000500\t.\tT\tC\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t0/0:50:30\n",
    );
    let in_path = store.write("in.vcf", vcf);
    store.run("ingest", &["--input", &in_path]);

    // 1. Export chr22 with explicit `--write-index tbi`: emits `.tbi` and passes `tabix` CLI query!
    let vcf_tbi = store.path("chr22.vcf.gz");
    let st = store.run(
        "export",
        &[
            "--format",
            "vcf",
            "--regions",
            "chr22",
            "--write-index",
            "tbi",
            "--output",
            &vcf_tbi,
        ],
    );
    let tbi_path = format!("{vcf_tbi}.tbi");
    assert_eq!(st["index"].as_str(), Some(tbi_path.as_str()));
    assert!(Path::new(&tbi_path).exists());
    let tbi_raw = fs::read(&tbi_path).unwrap();
    assert!(
        tbi_raw.starts_with(&[0x1f, 0x8b]),
        "tbi must be BGZF/gzip compressed"
    );

    // If real `tabix` binary is present on PATH, verify byte-exact HTSlib query parity (skip ONLY
    // if binary is NotFound; never swallow failed exit codes — B-M1).
    match Command::new("tabix")
        .args([&vcf_tbi, "chr22:20000100-20000500"])
        .output()
    {
        Ok(out) => {
            assert!(
                out.status.success(),
                "tabix rejected warptile .tbi: {}",
                String::from_utf8_lossy(&out.stderr)
            );
            let stdout = String::from_utf8(out.stdout).unwrap();
            let lines: Vec<&str> = stdout.lines().collect();
            assert_eq!(
                lines.len(),
                2,
                "tabix must return exactly 2 records: {stdout}"
            );
            assert!(lines[0].starts_with("chr22\t20000100\t"));
            assert!(lines[1].starts_with("chr22\t20000500\t"));
        }
        Err(e) => assert_eq!(
            e.kind(),
            std::io::ErrorKind::NotFound,
            "failed to invoke tabix: {e}"
        ),
    }

    // 2. Force `--write-index csi` on small `.vcf.gz`.
    let vcf_csi = store.path("chr22_csi.vcf.gz");
    let st_csi = store.run(
        "export",
        &[
            "--format",
            "vcf",
            "--regions",
            "chr22",
            "--write-index",
            "csi",
            "--output",
            &vcf_csi,
        ],
    );
    let csi_path = format!("{vcf_csi}.csi");
    assert_eq!(st_csi["index"].as_str(), Some(csi_path.as_str()));
    assert!(Path::new(&csi_path).exists());
    assert!(fs::read(&csi_path).unwrap().starts_with(&[0x1f, 0x8b]));

    // 3. Contig > 512 Mb: auto selects `.csi`, explicit `--write-index tbi` fails closed!
    let giant_auto = store.path("giant_auto.vcf.gz");
    let st_giant = store.run("export", &["--format", "vcf", "--output", &giant_auto]);
    let giant_csi = format!("{giant_auto}.csi");
    assert_eq!(st_giant["index"].as_str(), Some(giant_csi.as_str()));
    assert!(Path::new(&giant_csi).exists());
    match Command::new("tabix")
        .args([&giant_auto, "chrGiant:600000000-600001000"])
        .output()
    {
        Ok(out) => {
            assert!(
                out.status.success(),
                "tabix rejected warptile >512Mb .csi: {}",
                String::from_utf8_lossy(&out.stderr)
            );
            let stdout = String::from_utf8(out.stdout).unwrap();
            assert_eq!(stdout.lines().count(), 1);
            assert!(stdout.contains("chrGiant\t600000500"));
        }
        Err(e) => assert_eq!(
            e.kind(),
            std::io::ErrorKind::NotFound,
            "failed to invoke tabix: {e}"
        ),
    }

    // Explicit `--write-index tbi` on plain uncompressed `.vcf` must error (B-M2).
    let plain_vcf = store.path("plain.vcf");
    let plain_err = store.fail(
        "export",
        &[
            "--format",
            "vcf",
            "--write-index",
            "tbi",
            "--output",
            &plain_vcf,
        ],
    );
    assert!(
        plain_err.contains("BGZF") || plain_err.contains("--write-index"),
        "unexpected plain VCF index error: {plain_err}"
    );

    let giant_tbi = store.path("giant_bad.vcf.gz");
    let err = store.fail(
        "export",
        &[
            "--format",
            "vcf",
            "--write-index",
            "tbi",
            "--output",
            &giant_tbi,
        ],
    );
    assert!(err.contains("512 Mb"), "unexpected error: {err}");

    // 4. BCF export with `--write-index csi` succeeds, `--write-index tbi` fails closed.
    let bcf_out = store.path("cohort.bcf");
    let st_bcf = store.run(
        "export",
        &[
            "--format",
            "bcf",
            "--write-index",
            "csi",
            "--output",
            &bcf_out,
        ],
    );
    let bcf_csi = format!("{bcf_out}.csi");
    assert_eq!(st_bcf["index"].as_str(), Some(bcf_csi.as_str()));
    assert!(fs::read(&bcf_csi).unwrap().starts_with(&[0x1f, 0x8b]));

    let bcf_bad = store.path("cohort_bad.bcf");
    let bcf_err = store.fail(
        "export",
        &[
            "--format",
            "bcf",
            "--write-index",
            "tbi",
            "--output",
            &bcf_bad,
        ],
    );
    assert!(bcf_err.contains("BCF"), "unexpected error: {bcf_err}");
}

#[tokio::test(flavor = "multi_thread")]
async fn remote_tbi_and_csi_region_slicing_over_http_and_object_store() {
    // Build a multi-block BGZF VCF (~6000 variants spanning chr1 & chr22 across many BGZF blocks)
    // using Warptile's own exporter so we simultaneously test writer + remote reader parity!
    let src_store = Store::init(&["--plaintext"]);
    let mut big_vcf = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr22,length=50818468>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n",
    );
    for i in 0_u32..10_000 {
        let pos = 10_000 + i * 250;
        let h = i.wrapping_mul(2_654_435_761);
        let _ = writeln!(
            big_vcf,
            "chr1\t{pos}\trs{h:08x}\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:45:25\t0/0:50:30\t1/1:60:40\t0/1:40:20"
        );
    }
    for i in 0_u32..2_000 {
        let pos = 19_500_000 + i * 500;
        let h = i.wrapping_mul(1_597_334_677);
        let _ = writeln!(
            big_vcf,
            "chr22\t{pos}\trs{h:08x}\tC\tT\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t0/0:50:30\t0/0:50:30\t1/1:55:35"
        );
    }
    let big_in = src_store.write("big.vcf", &big_vcf);
    src_store.run("ingest", &["--input", &big_in]);

    let exported_vcf = src_store.path("remote_cohort.vcf.gz");
    src_store.run(
        "export",
        &[
            "--format",
            "vcf",
            "--write-index",
            "tbi",
            "--output",
            &exported_vcf,
        ],
    );
    let exported_csi_vcf = src_store.path("remote_cohort_csi.vcf.gz");
    src_store.run(
        "export",
        &[
            "--format",
            "vcf",
            "--write-index",
            "csi",
            "--output",
            &exported_csi_vcf,
        ],
    );

    let bgz_bytes = fs::read(&exported_vcf).unwrap();
    let tbi_bytes = fs::read(format!("{exported_vcf}.tbi")).unwrap();
    let csi_bytes = fs::read(format!("{exported_csi_vcf}.csi")).unwrap();
    assert!(
        bgz_bytes.len() > 65_536,
        "expected multi-block BGZF > 64 KiB, got {}",
        bgz_bytes.len()
    );

    // 1. Test ObjectStoreRangeSource (.tbi) & verify sub-linear byte fetches.
    let mem: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
    mem.put(
        &ObjPath::from("cohort.vcf.gz"),
        PutPayload::from(bgz_bytes.clone()),
    )
    .await
    .unwrap();
    mem.put(
        &ObjPath::from("cohort.vcf.gz.tbi"),
        PutPayload::from(tbi_bytes.clone()),
    )
    .await
    .unwrap();
    let region = IngestRegion::parse("chr22:20000000-20002000").unwrap();
    let obj_src = Arc::new(ObjectStoreRangeSource::new(
        Arc::clone(&mem),
        "cohort.vcf.gz",
        "mem://cohort.vcf.gz",
        tokio::runtime::Handle::current(),
    ));
    let sliced = slice_remote_indexed_bgzf(obj_src, std::slice::from_ref(&region), &[]).unwrap();
    assert!(!sliced.is_bcf);
    assert!(
        sliced.stats.bytes_fetched < sliced.stats.total_file_bytes,
        "remote slicing must fetch strictly fewer bytes than full file: {:?}",
        sliced.stats
    );
    let body_text = String::from_utf8(sliced.body_bytes).unwrap();
    assert!(body_text.contains("chr22\t20000000\t"));
    assert!(body_text.contains("chr22\t20002000\t"));
    assert!(!body_text.contains("chr1\t10000\t"));

    // 2. Test truncated remote BGZF fails closed!
    let truncated = bgz_bytes[..bgz_bytes.len() - 28].to_vec();
    mem.put(&ObjPath::from("trunc.vcf.gz"), PutPayload::from(truncated))
        .await
        .unwrap();
    mem.put(
        &ObjPath::from("trunc.vcf.gz.tbi"),
        PutPayload::from(tbi_bytes.clone()),
    )
    .await
    .unwrap();
    let trunc_src = Arc::new(ObjectStoreRangeSource::new(
        Arc::clone(&mem),
        "trunc.vcf.gz",
        "mem://trunc.vcf.gz",
        tokio::runtime::Handle::current(),
    ));
    let err = slice_remote_indexed_bgzf(trunc_src, std::slice::from_ref(&region), &[])
        .unwrap_err()
        .to_string();
    assert!(err.contains("truncated"), "expected truncated error: {err}");

    // 3. Test HTTP/1.1 Range server with BOTH `.tbi` and `.csi`, PLUS end-to-end CLI remote ingest!
    let mut http_files = HashMap::new();
    http_files.insert("/cohort.vcf.gz".to_owned(), bgz_bytes);
    http_files.insert("/cohort.vcf.gz.tbi".to_owned(), tbi_bytes);
    http_files.insert(
        "/cohort_csi.vcf.gz".to_owned(),
        fs::read(&exported_csi_vcf).unwrap(),
    );
    http_files.insert("/cohort_csi.vcf.gz.csi".to_owned(), csi_bytes);
    let server = RangeHttpServer::start(http_files);

    // Direct HttpRangeSource over `.csi`
    let http_csi = Arc::new(
        HttpRangeSource::parse(&format!("{}/cohort_csi.vcf.gz", server.base_url)).unwrap(),
    );
    let csi_sliced =
        slice_remote_indexed_bgzf(http_csi, std::slice::from_ref(&region), &[]).unwrap();
    assert!(
        String::from_utf8(csi_sliced.body_bytes)
            .unwrap()
            .contains("chr22\t20001000\t")
    );

    // End-to-end CLI `warptile ingest --input http://.../cohort.vcf.gz --region chr22:20000000-20002000`
    let dst_store = Store::init(&["--plaintext"]);
    let remote_url = format!("{}/cohort.vcf.gz", server.base_url);
    dst_store.run(
        "ingest",
        &[
            "--input",
            &remote_url,
            "--region",
            "chr22:20000000-20002000",
        ],
    );
    let tsv = dst_store.path("sliced_rows.tsv");
    dst_store.run(
        "query",
        &[
            "--mode", "summary", "--contig", "chr22", "--start", "1", "--end", "50000000", "--out",
            &tsv,
        ],
    );
    let text = fs::read_to_string(&tsv).unwrap();
    let rows: Vec<Vec<&str>> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    // 20000000, 20000500, 20001000, 20001500, 20002000 => exactly 5 sites!
    assert_eq!(rows.len(), 5, "expected 5 sliced sites, got {text}");
    let positions: Vec<u64> = rows.iter().map(|r| r[1].parse().unwrap()).collect();
    assert_eq!(
        positions,
        vec![20_000_000, 20_000_500, 20_001_000, 20_001_500, 20_002_000]
    );
}

#[test]
fn fasta_indel_left_alignment_converges_to_identical_allele_uid() {
    let store = Store::init(&["--plaintext"]);
    // Reference: 1-based "GGCACACATTTTTTTG" (CA tandem repeat at 3..8, T homopolymer at 9..15)
    let fa_path = store.path("ref.fa");
    let seq = "GGCACACATTTTTTTG";
    fs::write(&fa_path, format!(">chr1\n{seq}\n")).unwrap();
    fs::write(
        store.path("ref.fa.fai"),
        format!("chr1\t{}\t6\t{}\t{}\n", seq.len(), seq.len(), seq.len() + 1),
    )
    .unwrap();

    // Verify direct library helper (uses #60's 2 MiB shared FASTA cache).
    let genome = ReferenceGenome::open(Path::new(&fa_path)).unwrap();
    let n_right = normalize_variant_on_genome(&genome, "chr1", 5, b"ACA", &[b"A"]).unwrap();
    let n_left = normalize_variant_on_genome(&genome, "chr1", 1, b"GCA", &[b"G"]).unwrap();
    assert_eq!(n_right.pos_0based, n_left.pos_0based);
    assert_eq!(n_right.ref_bases, n_left.ref_bases);
    assert_eq!(n_right.alt_bases, n_left.alt_bases);
    assert_eq!(
        (n_right.pos_0based, n_right.ref_bases.as_slice()),
        (1, &b"GCA"[..])
    );

    // End-to-end CLI: Sample 1 has right-shifted indel (pos 6 ACA->A) + right-shifted T deletion (pos 14 TT->T).
    // Sample 2 has left-shifted indels (pos 2 GCA->G and pos 8 AT->A).
    let vcf_s1 = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=16>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tGATK_S1\n",
        "chr1\t6\t.\tACA\tA\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
        "chr1\t14\t.\tTT\tT\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
    );
    let vcf_s2 = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=16>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDV_S2\n",
        "chr1\t2\t.\tGCA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
        "chr1\t8\t.\tAT\tA\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
    );
    let p1 = store.write("s1.vcf", vcf_s1);
    let p2 = store.write("s2.vcf", vcf_s2);
    store.run(
        "ingest",
        &[
            "--input",
            &p1,
            "--reference",
            &fa_path,
            "--subject-id",
            "1",
            "--callset-id",
            "1",
        ],
    );
    store.run(
        "ingest",
        &[
            "--input",
            &p2,
            "--reference",
            &fa_path,
            "--subject-id",
            "2",
            "--callset-id",
            "2",
        ],
    );

    // Both samples MUST converge to exactly 2 alleles with AC=2 each!
    let tsv = store.path("norm_rows.tsv");
    store.run(
        "query",
        &[
            "--mode", "summary", "--contig", "chr1", "--start", "1", "--end", "16", "--out", &tsv,
        ],
    );
    let text = fs::read_to_string(&tsv).unwrap();
    let rows: Vec<Vec<&str>> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(
        rows.len(),
        2,
        "indels must converge to 2 canonical alleles: {text}"
    );
    for row in &rows {
        assert_eq!(row[4], "2", "converged allele must have AC=2: {row:?}");
    }
}
