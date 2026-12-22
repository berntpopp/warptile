//! Phase 2–4 CLI hardening tests: default `FileEnvelopeKeyring` encryption + GDPR shred sidecar
//! scrubbing, 0-based `BED` `--assay-scope` + `--resolution-pass` / `--site-qc-fail`, canonical
//! 1:1 `structural` & `repeat-expansion` consequence round-trips, and parallel `bench` parity.

use std::fs;
use std::path::Path;
use std::process::Command;

use warptile_capsule::{FileEnvelopeKeyring, MAGIC_WARPENC_V1, WarpCapsuleReader};
use warptile_catalog::BlobPackReader;
use warptile_core::{CallsetId, CoreError, EnvelopeCryptor as _, GlobalSubjectId};

use crate::run_warptile;

fn find_capsule_in_store_blobs(dir: &Path, callset: CallsetId) -> Option<Vec<u8>> {
    for entry in fs::read_dir(dir).ok()? {
        let path = entry.ok()?.path();
        if path.is_dir() {
            if let Some(found) = find_capsule_in_store_blobs(&path, callset) {
                return Some(found);
            }
        } else if path.extension().and_then(|e| e.to_str()) == Some("blob") {
            let raw = fs::read(&path).unwrap();
            let reader = BlobPackReader::open(&raw).unwrap();
            if let Some(slot) = reader.find_callset(callset) {
                return Some(reader.read_slot(slot).unwrap().to_vec());
            }
        }
    }
    None
}

#[test]
fn cli_default_keyring_encryption_and_gdpr_shred_scrubs_sidecars() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("enc_store");
    let store_str = store.to_str().unwrap();

    let init_out = run_warptile(&["init", "--store", store_str]);
    assert_eq!(init_out["encrypted"], true);
    let keyring_path = store.join("warptile_meta").join("keyring.wkey");
    let lock_path = store.join("warptile_meta").join(".write.lock");
    assert!(keyring_path.is_file());
    assert!(lock_path.is_file());

    let vcf_s1 = tmp.path().join("alice.vcf");
    fs::write(
        &vcf_s1,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tALICE
chr1\t100\trs_shared\tA\tG\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:35
",
    )
    .unwrap();

    let vcf_s2 = tmp.path().join("bob.vcf");
    fs::write(
        &vcf_s2,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tBOB_SECRET
chr1\t100\trs_shared\tA\tG\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:35
chr1\t250\trs_bob_private\tC\tT\t99\tPASS\t.\tGT:GQ:DP\t0/1:90:40
",
    )
    .unwrap();

    let ing1 = run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--input",
        vcf_s1.to_str().unwrap(),
        "--callset-id",
        "1",
        "--subject-id",
        "1",
        "--karyotype",
        "xx",
    ]);
    assert_eq!(ing1["encrypted"], true);
    let ing2 = run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--input",
        vcf_s2.to_str().unwrap(),
        "--callset-id",
        "2",
        "--subject-id",
        "2",
        "--karyotype",
        "xy",
    ]);
    assert_eq!(ing2["encrypted"], true);

    // Annotate Subject 2's singleton before shred to verify sidecar .wtl.ann scrubbing too.
    run_warptile(&[
        "annotate",
        "--store",
        store_str,
        "--contig",
        "chr1",
        "--pos",
        "249",
        "--consequence",
        "missense",
    ]);

    // Extract raw capsule bytes for callset 2 directly from the .blob pack on disk.
    let raw_cap2 = find_capsule_in_store_blobs(&store, CallsetId(2)).unwrap();
    assert!(raw_cap2.starts_with(&MAGIC_WARPENC_V1));
    assert!(WarpCapsuleReader::open(&raw_cap2, None).is_err());

    let kr_before = FileEnvelopeKeyring::open(&keyring_path).unwrap();
    assert!(kr_before.has_active_kek(GlobalSubjectId(1)));
    assert!(kr_before.has_active_kek(GlobalSubjectId(2)));
    assert!(!kr_before.is_shredded(GlobalSubjectId(2)));
    let inner_warp = kr_before
        .decrypt_with_aad(GlobalSubjectId(2), &raw_cap2, &2_u64.to_le_bytes())
        .unwrap();
    assert!(WarpCapsuleReader::open(&inner_warp, None).is_err());
    assert!(WarpCapsuleReader::open(&inner_warp, Some(&kr_before)).is_ok());

    // Export callset 2 succeeds before shred.
    let bob_vcf_before = tmp.path().join("bob_before.vcf");
    run_warptile(&[
        "export",
        "--store",
        store_str,
        "--format",
        "vcf",
        "--callset-id",
        "2",
        "--output",
        bob_vcf_before.to_str().unwrap(),
    ]);
    assert!(
        fs::read_to_string(&bob_vcf_before)
            .unwrap()
            .contains("rs_bob_private")
    );

    // GDPR shred Subject 2.
    let del_out = run_warptile(&["delete", "--store", store_str, "--shred-subject", "2"]);
    assert_eq!(del_out["newly_shredded"], true);
    assert_eq!(del_out["pruned_alleles"], 1);

    // 1. Keyring persisted permanent shred tombstone and wiped KEK for Subject 2.
    let kr_after = FileEnvelopeKeyring::open(&keyring_path).unwrap();
    assert!(kr_after.is_shredded(GlobalSubjectId(2)));
    assert!(!kr_after.has_active_kek(GlobalSubjectId(2)));
    assert!(kr_after.has_active_kek(GlobalSubjectId(1)));

    // 2. Both raw .blob WARPENC1 decrypt and inner .warp WarpCapsuleReader::open fail with CryptoShredded(2).
    assert!(matches!(
        kr_after.decrypt_with_aad(GlobalSubjectId(2), &raw_cap2, &2_u64.to_le_bytes()),
        Err(CoreError::CryptoShredded(s)) if s == GlobalSubjectId(2)
    ));
    assert!(matches!(
        WarpCapsuleReader::open(&inner_warp, Some(&kr_after)),
        Err(CoreError::CryptoShredded(s)) if s == GlobalSubjectId(2)
    ));

    // 3. Sidecar samples.json & binary Zstd alleles.wmeta scrubbed of Subject 2 and private
    //    singleton (with zero legacy alleles.json / allele_owners.json written).
    let samples_text = fs::read_to_string(store.join("warptile_meta/samples.json")).unwrap();
    assert!(samples_text.contains("ALICE"));
    assert!(!samples_text.contains("BOB_SECRET"));
    assert!(!samples_text.contains("\"subject_id\": 2"));
    assert!(!store.join("warptile_meta/alleles.json").exists());
    assert!(!store.join("warptile_meta/allele_owners.json").exists());
    let wmeta_raw = fs::read(store.join("warptile_meta/alleles.wmeta")).unwrap();
    assert!(wmeta_raw.starts_with(b"WMTA\x01\x00\x00\x00"));
    let wmeta_plain = zstd::stream::decode_all(&wmeta_raw[24..]).unwrap();
    let wmeta_lossy = String::from_utf8_lossy(&wmeta_plain);
    assert!(wmeta_lossy.contains("rs_shared"));
    assert!(!wmeta_lossy.contains("rs_bob_private"));

    // 4. CLI export of callset 2 fails cleanly; Subject 1 still exports cleanly.
    let bob_vcf_after = tmp.path().join("bob_after.vcf");
    let fail = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args([
            "export",
            "--store",
            store_str,
            "--format",
            "vcf",
            "--callset-id",
            "2",
            "--output",
            bob_vcf_after.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!fail.status.success());
    assert!(String::from_utf8_lossy(&fail.stderr).contains("crypto-shredded"));

    let alice_out = tmp.path().join("alice_after.vcf");
    run_warptile(&[
        "export",
        "--store",
        store_str,
        "--format",
        "vcf",
        "--callset-id",
        "1",
        "--output",
        alice_out.to_str().unwrap(),
    ]);
    assert!(
        fs::read_to_string(&alice_out)
            .unwrap()
            .contains("rs_shared")
    );
}

#[test]
fn cli_targeted_assay_scope_bed_and_resolution_pass() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("targeted_store");
    let store_str = store.to_str().unwrap();
    run_warptile(&["init", "--store", store_str]);

    let bed = tmp.path().join("panel.bed");
    fs::write(&bed, "# 0-based amplicon targets\nchr1\t90\t150\n").unwrap();

    let vcf = tmp.path().join("panel.vcf");
    fs::write(
        &vcf,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1
chr1\t102\tin_bed_passed\tA\tG\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:40
chr1\t130\tin_bed_unpassed\tC\tT\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:40
chr1\t300\tout_of_bed\tG\tA\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:40
",
    )
    .unwrap();

    run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--input",
        vcf.to_str().unwrap(),
        "--modality",
        "targeted-amplicon",
        "--assay-scope",
        bed.to_str().unwrap(),
        "--resolution-pass",
        "chr1:101",
    ]);

    let an_passed = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr1", "--pos", "101",
    ]);
    assert_eq!(an_passed["ac"], 1);
    assert_eq!(an_passed["an_non_star"], 2);

    let an_qcfail = run_warptile(&[
        "an",
        "--store",
        store_str,
        "--contig",
        "chr1",
        "--pos",
        "101",
        "--site-qc-fail",
        "chr1:101",
    ]);
    assert_eq!(an_qcfail["ac"], 0);
    assert_eq!(an_qcfail["an_non_star"], 0);

    let an_unpassed = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr1", "--pos", "129",
    ]);
    assert_eq!(an_unpassed["ac"], 0);
    assert_eq!(an_unpassed["an_non_star"], 0);

    let an_adhoc_pass = run_warptile(&[
        "an",
        "--store",
        store_str,
        "--contig",
        "chr1",
        "--pos",
        "129",
        "--resolution-pass",
        "chr1:129",
    ]);
    assert_eq!(an_adhoc_pass["ac"], 1);
    assert_eq!(an_adhoc_pass["an_non_star"], 2);

    let an_out = run_warptile(&[
        "an",
        "--store",
        store_str,
        "--contig",
        "chr1",
        "--pos",
        "299",
        "--resolution-pass",
        "chr1:299",
    ]);
    assert_eq!(an_out["ac"], 0);
    assert_eq!(an_out["an_non_star"], 0);
}

#[test]
fn cli_annotate_and_query_structural_and_repeat_expansion() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("cons_store");
    let store_str = store.to_str().unwrap();
    run_warptile(&["init", "--store", store_str]);

    let vcf = tmp.path().join("sv_repeat.vcf");
    fs::write(
        &vcf,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"SV length\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t100\tsv_del\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=250;SVLEN=-150\tGT:GQ:DP\t0/1:90:35
chr1\t400\tstr_exp\tC\tCCAGCAGCAGCAG\t99\tPASS\t.\tGT:GQ:DP\t0/1:90:35
",
    )
    .unwrap();

    run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--input",
        vcf.to_str().unwrap(),
    ]);

    let ann_sv = run_warptile(&[
        "annotate",
        "--store",
        store_str,
        "--contig",
        "chr1",
        "--pos",
        "99",
        "--consequence",
        "structural",
    ]);
    assert_eq!(ann_sv["annotated_count"], 1);
    let sv_uid = ann_sv["alleles"][0].as_str().unwrap().to_owned();

    let ann_rep = run_warptile(&[
        "annotate",
        "--store",
        store_str,
        "--contig",
        "chr1",
        "--pos",
        "399",
        "--consequence",
        "repeat-expansion",
    ]);
    assert_eq!(ann_rep["annotated_count"], 1);
    let rep_uid = ann_rep["alleles"][0].as_str().unwrap().to_owned();
    assert_ne!(sv_uid, rep_uid);

    let q_sv = run_warptile(&[
        "query",
        "--store",
        store_str,
        "--mode",
        "consequence",
        "--contig",
        "chr1",
        "--start",
        "0",
        "--end",
        "500",
        "--consequence",
        "structural",
    ]);
    assert_eq!(q_sv["count"], 1);
    assert_eq!(q_sv["alleles"][0], sv_uid);

    let q_rep = run_warptile(&[
        "query",
        "--store",
        store_str,
        "--mode",
        "consequence",
        "--contig",
        "chr1",
        "--start",
        "0",
        "--end",
        "500",
        "--consequence",
        "repeat-expansion",
    ]);
    assert_eq!(q_rep["count"], 1);
    assert_eq!(q_rep["alleles"][0], rep_uid);

    let q_lof = run_warptile(&[
        "query",
        "--store",
        store_str,
        "--mode",
        "consequence",
        "--contig",
        "chr1",
        "--start",
        "0",
        "--end",
        "500",
        "--consequence",
        "loss-of-function",
    ]);
    assert_eq!(q_lof["count"], 0);

    let b_par = run_warptile(&["bench", "--stripes", "16", "--modalities", "4"]);
    let b_1t = run_warptile(&[
        "bench",
        "--stripes",
        "16",
        "--modalities",
        "4",
        "--single-thread",
    ]);
    assert_eq!(b_par["execution_mode"], "rayon_parallel");
    assert_eq!(b_1t["execution_mode"], "single_thread");
    assert_eq!(b_par["ac"], b_1t["ac"]);
    assert_eq!(b_par["an_non_star"], b_1t["an_non_star"]);
    assert!(b_par["gelem_per_sec"].as_f64().unwrap() > 0.0);
}

#[test]
fn cli_file_uri_and_object_store_getrange_bench() {
    let tmp = tempfile::tempdir().unwrap();
    let store_dir = tmp.path().join("uri_store");
    let state_dir = tmp.path().join("local_state");
    let store_uri = format!("file://{}", store_dir.display());
    let state_str = state_dir.to_str().unwrap();

    let init = run_warptile(&[
        "init",
        "--store",
        &store_uri,
        "--local-state-dir",
        state_str,
    ]);
    assert_eq!(init["status"], "initialized");
    assert_eq!(init["store"], store_uri);
    assert!(state_dir.join("warptile_meta/keyring.wkey").exists());

    let insp = run_warptile(&[
        "inspect",
        "--store",
        &store_uri,
        "--local-state-dir",
        state_str,
    ]);
    assert_eq!(insp["encrypted"], true);

    let bench = run_warptile(&[
        "bench",
        "--store",
        &store_uri,
        "--gcs-iterations",
        "4",
        "--plaintext",
    ]);
    assert_eq!(bench["benchmark"], "object_store_getrange");
    assert_eq!(bench["remote"], false);
    assert_eq!(bench["iterations"], 4);
    assert!(bench["blob_range_bytes"].as_u64().unwrap() > 0);
    assert!(bench["wtl_bytes"].as_u64().unwrap() > 0);
    assert!(bench["blob_get_range_ms"]["p50"].as_f64().unwrap() >= 0.0);
    assert!(bench["wtl_get_and_view_ms"]["p99"].as_f64().unwrap() >= 0.0);
}
