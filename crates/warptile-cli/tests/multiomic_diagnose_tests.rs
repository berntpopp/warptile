//! End-to-end integration tests for multi-omic `diagnose` (`v0.6.0`):
//! - Multi-omic `diagnose`: SV precedence (`VariantClass::StructuralVariant`), full UPD segment
//!   coordinates in JSON, unscored `findings` (`.wtr` non-benign calls with cis `AM`/`METH`,
//!   UPD × curated germline ICRs + unphaseable isodisomy via `|beta-0.5|>0.35 && |z|>=3.0`,
//!   cross-modality `FXN`/`RFC1` `second_hit`).
//! - `warptile_core::seqcol` RFC-8785 Level-1 digests, NCBI `chrY` PAR-masking warnings,
//!   `AlleleUid` stability, and `warptile info` alias for `warptile inspect`.
//! - Beacon v2 HTTP `400` on symbolic SV and `variantType` queries (no false-negative `exists:false`).
//! - Tier 0 golden fixtures `< 1 MB` budget check.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

mod common;

use std::fs::{self, File};
use std::io::BufReader;
use std::net::TcpListener as StdTcpListener;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::Duration;

use common::Store;
use common::trios::{cohort, sexes};
use tokio::io::{AsyncReadExt as _, AsyncWriteExt as _};
use tokio::net::TcpStream;
use warptile_catalog::{CatalogContigEntry, CatalogContigRegistry};
use warptile_core::seqcol::SeqColMetadata;
use warptile_core::{
    AllelePayload, AlleleUid, ContigId, ContigPloidyKind, CoordSystemDigest, LocusAnchor,
};

fn fixtures_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/v060")
}

fn warptile_bin() -> &'static str {
    env!("CARGO_BIN_EXE_warptile")
}

#[test]
fn tier0_fixtures_stay_under_1mb_and_drive_multiomic_diagnose_findings() {
    let dir = fixtures_dir();
    let total_bytes: u64 = fs::read_dir(&dir)
        .unwrap()
        .filter_map(Result::ok)
        .map(|e| e.metadata().unwrap().len())
        .sum();
    assert!(
        total_bytes > 0 && total_bytes < 1_000_000,
        "Tier 0 fixtures must be < 1 MB (got {total_bytes} bytes)"
    );

    let store = Store::init(&["--plaintext"]);
    let sex_file = store.write("samples.tsv", &sexes("FATHER:M MOTHER:F PROBAND:F"));
    store.run(
        "ingest",
        &[
            "--input",
            dir.join("trio_multiomic.vcf").to_str().unwrap(),
            "--samples",
            &sex_file,
            "--modality",
            "hifi-wgs",
        ],
    );
    let store_path = store.path("store");
    let tr_status = Command::new(warptile_bin())
        .args([
            "tr",
            "ingest",
            "--store",
            &store_path,
            "--plaintext",
            "--input",
            dir.join("tr_tralala_golden.vcf").to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(tr_status.success(), "tr ingest failed");
    let meth_status = Command::new(warptile_bin())
        .args([
            "meth",
            "ingest",
            "--store",
            &store_path,
            "--plaintext",
            "--input",
            dir.join("icr_isodisomy.bedmethyl").to_str().unwrap(),
            "--sample",
            "PROBAND",
        ])
        .status()
        .unwrap();
    assert!(meth_status.success(), "meth ingest failed");

    let out_tsv = store.write("multiomic.tsv", "");
    let res = store.run(
        "diagnose",
        &[
            "--proband",
            "PROBAND",
            "--father",
            "FATHER",
            "--mother",
            "MOTHER",
            "--scores-tsv",
            dir.join("vep_scores_golden.tsv").to_str().unwrap(),
            "--no-roh",
            "--no-upd",
            "--out",
            &out_tsv,
        ],
    );

    // Unscored findings: FXN carrier (with cis AM=8200) + FMR1 premutation (AM=1500); HTT benign omitted.
    let tr_findings = res["findings"]["repeat_expansions"].as_array().unwrap();
    assert_eq!(tr_findings.len(), 2, "HTT benign must be omitted: {res}");
    let fxn = tr_findings
        .iter()
        .find(|r| r["trid"] == "FXN_GAA")
        .expect("FXN_GAA finding");
    assert_eq!(fxn["clinical_class"], "carrier");
    assert_eq!(fxn["hap2_meth_bps"], 8200);
    assert_eq!(fxn["second_hit"], true);

    let fmr1 = tr_findings
        .iter()
        .find(|r| r["trid"] == "FMR1_CGG")
        .expect("FMR1_CGG finding");
    assert_eq!(fmr1["clinical_class"], "premutation");
    assert_eq!(fmr1["hap2_meth_bps"], 1500);

    // Cross-modality second_hit: FXN expansion + rare damaging FXN SNV.
    let second_hits = res["findings"]["second_hits"].as_array().unwrap();
    assert_eq!(second_hits.len(), 1, "{res}");
    assert_eq!(second_hits[0]["gene"], "FXN");
    assert_eq!(second_hits[0]["trid"], "FXN_GAA");

    // Unphaseable ICR isodisomy caught via |beta - 0.50| > 0.35 && |z| >= 3.0 even without trio UPD.
    let icrs = res["findings"]["icr_imprinting"].as_array().unwrap();
    let snrpn = icrs
        .iter()
        .find(|i| i["icr"] == "SNURF/SNRPN-IC")
        .expect("SNURF/SNRPN-IC methylation finding");
    assert_eq!(snrpn["isodisomy_meth_flag"], true);
    assert!(snrpn["proband_beta"].as_f64().unwrap() > 0.90);
    assert!(snrpn["meth_z_score"].as_f64().unwrap().abs() >= 3.0);
}

#[test]
fn diagnose_uses_sv_precedence_so_ont_sv_overrides_srs_hom_ref() {
    let store = Store::init(&["--plaintext"]);
    let srs_vcf = store.write(
        "srs.vcf",
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=1000000>\n\
         ##ALT=<ID=DEL,Description=\"Deletion\">\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\n\
         chr1\t50000\t.\tA\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=55000\tGT\t0/0\n",
    );
    let ont_vcf = store.write(
        "ont.vcf",
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=1000000>\n\
         ##ALT=<ID=DEL,Description=\"Deletion\">\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\n\
         chr1\t50000\t.\tA\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=55000\tGT\t0/1\n",
    );
    store.run(
        "ingest",
        &[
            "--input",
            &srs_vcf,
            "--subject-id",
            "1",
            "--modality",
            "srs-wgs",
        ],
    );
    store.run(
        "ingest",
        &[
            "--input",
            &ont_vcf,
            "--subject-id",
            "1",
            "--modality",
            "ont-wgs",
        ],
    );

    let out_tsv = store.write("sv_prec.tsv", "");
    let res = store.run(
        "diagnose",
        &[
            "--proband",
            "PROBAND",
            "--no-roh",
            "--no-upd",
            "--out",
            &out_tsv,
        ],
    );
    // Under SNV precedence SrsWgs (0/0) would mask OntWgs (0/1); under SV precedence OntWgs wins!
    assert_eq!(
        res["candidates"], 1,
        "ONT <DEL> must override SRS 0/0: {res}"
    );
    assert_eq!(res["top_candidates"][0]["pos"], 50_000);
}

#[test]
fn diagnose_emits_full_upd_segment_coords_and_icr_overlap() {
    let store = Store::init(&["--plaintext"]);
    let mut lines = Vec::new();
    // 60 informative maternal isodisomy markers across chr15:20M..30M spanning SNURF/SNRPN-IC (24.95M).
    for i in 0..60_u32 {
        let pos = 20_000_000 + i * 160_000;
        lines.push(format!("chr15 {pos} A G GT 0/0 1/1 1/1"));
    }
    let vcf = store.write("upd15.vcf", &cohort("FATHER MOTHER PROBAND", &lines));
    let sex_file = store.write("samples.tsv", &sexes("FATHER:M MOTHER:F PROBAND:F"));
    store.run("ingest", &["--input", &vcf, "--samples", &sex_file]);

    let out_tsv = store.write("upd.tsv", "");
    let res = store.run(
        "diagnose",
        &[
            "--proband",
            "PROBAND",
            "--father",
            "FATHER",
            "--mother",
            "MOTHER",
            "--no-roh",
            "--out",
            &out_tsv,
        ],
    );
    assert!(res["upd_segments"].as_u64().unwrap() >= 1, "{res}");
    let upd = res["upd"].as_array().unwrap();
    assert!(!upd.is_empty(), "{res}");
    assert_eq!(upd[0]["contig"], "chr15");
    assert_eq!(upd[0]["parent"], "maternal");
    assert!(upd[0]["start"].as_u64().unwrap() >= 20_000_000);
    assert!(upd[0]["end"].as_u64().unwrap() <= 30_000_000);
    assert!(
        matches!(
            upd[0]["kind"].as_str().unwrap(),
            "isodisomy" | "heterodisomy" | "unclear"
        ),
        "{res}"
    );

    let icrs = res["findings"]["icr_imprinting"].as_array().unwrap();
    assert!(
        icrs.iter()
            .any(|i| i["icr"] == "SNURF/SNRPN-IC" && i["upd_overlap"].is_string()),
        "UPD on chr15:20M..30M must flag SNURF/SNRPN-IC: {res}"
    );
}

#[test]
fn seqcol_digests_par_warning_allele_uid_stability_and_info_alias() {
    let dir = fixtures_dir();
    let ref_a = SeqColMetadata::from_fasta_reader(BufReader::new(
        File::open(dir.join("mini_ref.fa")).unwrap(),
    ))
    .unwrap();
    let ref_b = SeqColMetadata::from_fasta_reader(BufReader::new(
        File::open(dir.join("mini_ref_par_masked.fa")).unwrap(),
    ))
    .unwrap();

    let mut reg = CatalogContigRegistry::default();
    for (i, c) in ref_a.contigs.iter().enumerate() {
        reg.upsert_checked(CatalogContigEntry {
            id: ContigId(u16::try_from(i + 1).unwrap()),
            name: c.name.clone(),
            length: Some(c.length),
            ploidy: ContigPloidyKind::Autosome,
        })
        .unwrap();
    }
    let anchor = LocusAnchor::Linear {
        contig: ContigId(1),
        pos_0based: 10,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"G".to_vec(),
    };
    let uid_before = AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38"),
        &anchor,
        &payload,
    );

    let first = reg.apply_seqcol(&ref_a);
    assert!(!first.has_hard_mismatch());
    assert_eq!(reg.seqcol.as_ref().unwrap().digest, ref_a.level1.digest);

    // Comparing against NCBI PAR-masked chrY emits a warning, NOT a hard mismatch.
    let second = reg.apply_seqcol(&ref_b);
    assert!(!second.has_hard_mismatch());
    assert_eq!(second.par_masking_warnings.len(), 1);
    assert!(second.par_masking_warnings[0].contains("PAR1/PAR2"));

    // AlleleUid is strictly independent of seqcol metadata.
    let uid_after = AlleleUid::compute(
        CoordSystemDigest::from_descriptor("GRCh38"),
        &anchor,
        &payload,
    );
    assert_eq!(uid_before, uid_after);

    // `warptile info` is a visible alias for `warptile inspect`.
    let store = Store::init(&["--plaintext"]);
    let info_out = store.run("info", &[]);
    let inspect_out = store.run("inspect", &[]);
    assert_eq!(info_out["storage_profile"], inspect_out["storage_profile"]);
    assert!(info_out.get("seqcol").is_some());
}

#[tokio::test]
async fn beacon_http_returns_400_on_symbolic_sv_and_variant_type() {
    let store = Store::init(&["--plaintext"]);
    let port = {
        let l = StdTcpListener::bind("127.0.0.1:0").unwrap();
        l.local_addr().unwrap().port()
    };
    let bind = format!("127.0.0.1:{port}");
    let store_path = store.path("store");
    let mut child = Command::new(warptile_bin())
        .args([
            "serve",
            "--beacon-v2",
            "--store",
            &store_path,
            "--plaintext",
            "--bind",
            &bind,
            "--min-count",
            "0",
        ])
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .unwrap();

    // Wait for server socket to accept connections.
    let mut connected = false;
    for _ in 0..40 {
        if TcpStream::connect(&bind).await.is_ok() {
            connected = true;
            break;
        }
        tokio::time::sleep(Duration::from_millis(50)).await;
    }
    assert!(connected, "Beacon server did not start on {bind}");

    // 1. GET with symbolic alternateBases=<DEL> -> HTTP 400
    let mut s1 = TcpStream::connect(&bind).await.unwrap();
    s1.write_all(
        b"GET /api/g_variants?referenceName=chr1&start=1000&referenceBases=A&alternateBases=%3CDEL%3E HTTP/1.1\r\nHost: localhost\r\nConnection: close\r\n\r\n",
    )
    .await
    .unwrap();
    let mut r1 = String::new();
    s1.read_to_string(&mut r1).await.unwrap();
    assert!(
        r1.starts_with("HTTP/1.1 400"),
        "GET <DEL> must return 400: {r1}"
    );

    // 2. POST with variantType=DEL -> HTTP 400
    let body = r#"{"query":{"requestParameters":{"referenceName":"chr1","start":[1000],"variantType":"DEL"}}}"#;
    let mut s2 = TcpStream::connect(&bind).await.unwrap();
    let req2 = format!(
        "POST /api/g_variants HTTP/1.1\r\nHost: localhost\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}",
        body.len()
    );
    s2.write_all(req2.as_bytes()).await.unwrap();
    let mut r2 = String::new();
    s2.read_to_string(&mut r2).await.unwrap();
    assert!(
        r2.starts_with("HTTP/1.1 400"),
        "POST variantType=DEL must return 400: {r2}"
    );

    // 3. M9: GET with linear variantType=SNP -> HTTP 200 (not falsely rejected as SV)
    let mut s3 = TcpStream::connect(&bind).await.unwrap();
    s3.write_all(
        b"GET /api/g_variants?referenceName=chr1&start=1000&referenceBases=A&alternateBases=G&variantType=SNP HTTP/1.1\r\nHost: localhost\r\nConnection: close\r\n\r\n",
    )
    .await
    .unwrap();
    let mut r3 = String::new();
    s3.read_to_string(&mut r3).await.unwrap();
    assert!(
        r3.starts_with("HTTP/1.1 200"),
        "GET variantType=SNP must return 200: {r3}"
    );

    let _ = child.kill();
    let _ = child.wait();
}

#[test]
fn encrypted_multiomic_diagnose_reads_wtr_v2_and_wmeth_v2_and_seqcol_persists_on_reference() {
    let dir = fixtures_dir();
    // Encrypted store (no --plaintext): tests B1 (WMTH\x02 + c0.wmeth sentinel) & B2 (encrypted WTRG\x02).
    let store = Store::init(&[]);
    let store_path = store.path("store");
    let sex_file = store.write("samples.tsv", &sexes("FATHER:M MOTHER:F PROBAND:F"));
    store.run(
        "ingest",
        &[
            "--input",
            dir.join("trio_multiomic.vcf").to_str().unwrap(),
            "--samples",
            &sex_file,
            "--modality",
            "hifi-wgs",
        ],
    );
    for args in [
        vec![
            "tr",
            "ingest",
            "--store",
            &store_path,
            "--input",
            dir.join("tr_tralala_golden.vcf").to_str().unwrap(),
        ],
        vec![
            "meth",
            "ingest",
            "--store",
            &store_path,
            "--input",
            dir.join("icr_isodisomy.bedmethyl").to_str().unwrap(),
            "--sample",
            "PROBAND",
        ],
    ] {
        let st = Command::new(warptile_bin()).args(&args).status().unwrap();
        assert!(st.success(), "encrypted sidecar ingest failed: {args:?}");
    }
    let out_tsv = store.write("enc_multiomic.tsv", "");
    let res = store.run(
        "diagnose",
        &[
            "--proband",
            "PROBAND",
            "--father",
            "FATHER",
            "--mother",
            "MOTHER",
            "--scores-tsv",
            dir.join("vep_scores_golden.tsv").to_str().unwrap(),
            "--no-roh",
            "--no-upd",
            "--out",
            &out_tsv,
        ],
    );
    assert_eq!(
        res["findings"]["repeat_expansions"]
            .as_array()
            .unwrap()
            .len(),
        2
    );
    assert_eq!(res["findings"]["second_hits"].as_array().unwrap().len(), 1);
    assert!(
        res["findings"]["icr_imprinting"]
            .as_array()
            .unwrap()
            .iter()
            .any(|i| i["icr"] == "SNURF/SNRPN-IC" && i["isodisomy_meth_flag"] == true),
        "encrypted WMTHv2 ICR isodisomy must be detected: {res}"
    );

    // H4: --reference on ingest persists seqcol.json, surfaced by `info`, and rejects mismatch on serve.
    let ref_store = Store::init(&["--plaintext"]);
    let ref_fa = ref_store.write("ref.fa", ">chr1\nACGTACGTACGTACGT\n");
    let _ref_fai = ref_store.write("ref.fa.fai", "chr1\t16\t6\t16\t17\n");
    let vcf = ref_store.write(
        "one.vcf",
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=16>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchr1\t1\t.\tA\tG\t99\tPASS\t.\tGT\t0/1\n",
    );
    ref_store.run("ingest", &["--input", &vcf, "--reference", &ref_fa]);
    let info = ref_store.run("info", &[]);
    assert!(
        info["seqcol"]["digest"]
            .as_str()
            .is_some_and(|d| d.len() == 32),
        "info must report persisted seqcol digest: {info}"
    );

    let bad_fa = ref_store.write("bad.fa", ">chr1\nACGTACGT\n");
    let bad_serve = Command::new(warptile_bin())
        .args([
            "serve",
            "--beacon-v2",
            "--store",
            &ref_store.path("store"),
            "--plaintext",
            "--reference",
            &bad_fa,
            "--assembly",
            "custom",
            "--bind",
            "127.0.0.1:0",
        ])
        .output()
        .unwrap();
    assert!(
        !bad_serve.status.success(),
        "serve --reference with mismatched seqcol length must fail loudly"
    );
}
