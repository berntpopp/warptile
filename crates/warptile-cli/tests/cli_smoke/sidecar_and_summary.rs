//! Integration tests for binary Zstd `alleles.wmeta`, legacy `alleles.json` fallback, zero
//! `allele_owners.json` persistence, minimal read-only loading, and single-process
//! `warptile query --mode summary` across multiple 64 kb windows.

use std::collections::BTreeMap;
use std::fs;

use warptile_core::{
    AllelePayload, AlleleUid, ContigId, CoordSystemDigest, LocusAnchor, VariantClass,
};
use warptile_io::{CohortVariantSite, encode_uid_hex};
use warptile_stripe::AlleleAnnotationTable;

use crate::run_warptile;

#[test]
fn cli_binary_sidecar_minimal_load_and_region_summary_multi_window() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("summary_store");
    let store_str = store.to_str().unwrap();

    run_warptile(&["init", "--store", store_str, "--plaintext"]);

    // 3 samples spanning three distinct 64 kb windows on chr22:
    // - Window 0: pos 100 (1-based) -> 0-based 99: S1=0/1, S2=1/1, S3=0/0 -> AC=3, AN=6, carriers=2, hom_alt=1
    // - Window 1: pos 70000 (1-based) -> 0-based 69999: multiallelic A->G (S1=0/1, S2=0/0, S3=0/0) and A->T (S1=0/0, S2=0/1, S3=0/0)
    // - Window 2: pos 140000 (1-based) -> 0-based 139999: S1=1/1, S2=1/1, S3=0/1 -> AC=5, AN=6, carriers=3, hom_alt=2
    let vcf = tmp.path().join("multi_win.vcf");
    fs::write(
        &vcf,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr22,length=50818468>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3
chr22\t100\trs_w0\tA\tG\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:35\t1/1:85:40\t0/0:70:30
chr22\t70000\trs_w1\tA\tG,T\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:35\t0/2:80:35\t0/0:70:30
chr22\t140000\trs_w2\tC\tT\t99\tPASS\t.\tGT:GQ:DP\t1/1:90:40\t1/1:90:40\t0/1:85:38
",
    )
    .unwrap();

    let ingest_out = run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--plaintext",
        "--input",
        vcf.to_str().unwrap(),
        "--bulk-load",
        "--karyotype",
        "xx",
    ]);
    assert_eq!(ingest_out["bulk_load"], true);
    assert_eq!(ingest_out["callset_count"], 3);

    // Verify binary Zstd alleles.wmeta was written and neither legacy JSON file exists.
    let meta_dir = store.join("warptile_meta");
    assert!(meta_dir.join("alleles.wmeta").is_file());
    assert!(!meta_dir.join("alleles.json").exists());
    assert!(!meta_dir.join("allele_owners.json").exists());
    let wmeta_bytes = fs::read(meta_dir.join("alleles.wmeta")).unwrap();
    assert!(wmeta_bytes.starts_with(b"WMTA\x02\x00\x00\x00"));

    // Query full region summary across all 3 windows with TSV output.
    let tsv_path = tmp.path().join("region_summary.tsv");
    let sum_all = run_warptile(&[
        "query",
        "--store",
        store_str,
        "--plaintext",
        "--mode",
        "summary",
        "--contig",
        "chr22",
        "--start",
        "0",
        "--end",
        "200000",
        "--out",
        tsv_path.to_str().unwrap(),
    ]);
    assert_eq!(sum_all["mode"], "summary");
    assert_eq!(sum_all["contig"], "chr22");
    assert_eq!(sum_all["site_count"], 4);
    assert_eq!(sum_all["total_ac"], 10);
    assert_eq!(sum_all["total_an_non_star"], 24);
    assert_eq!(sum_all["total_carriers"], 7);
    assert_eq!(sum_all["total_hom_alt"], 3);
    assert!(sum_all["elapsed_ms"].as_f64().unwrap() >= 0.0);

    let tsv_text = fs::read_to_string(&tsv_path).unwrap();
    let lines: Vec<&str> = tsv_text.lines().collect();
    assert_eq!(lines.len(), 5);
    assert_eq!(
        lines[0],
        "CHROM\tPOS\tREF\tALT\tAC\tAN\tAF\tCARRIERS\tHOM_ALT\tHWE_MID_P\tINBREEDING_F\tAN_NON_STAR\tSTAR_AC"
    );
    assert!(lines[1].starts_with("chr22\t100\tA\tG\t3\t6\t0.500000\t2\t1\t"));
    assert_eq!(lines[1].split('\t').count(), 13);
    assert!(lines[1].ends_with("\t6\t0"));
    assert!(lines[4].starts_with("chr22\t140000\tC\tT\t5\t6\t0.833333\t3\t2\t"));
    // Multiallelic window 1 has two rows at POS=70000 (A->G and A->T), each AC=1, AN=6, AF=0.166667.
    let w1_rows: Vec<&str> = lines[2..4].to_vec();
    assert!(
        w1_rows
            .iter()
            .any(|l| l.starts_with("chr22\t70000\tA\tG\t1\t6\t0.166667\t1\t0\t"))
    );
    assert!(
        w1_rows
            .iter()
            .any(|l| l.starts_with("chr22\t70000\tA\tT\t1\t6\t0.166667\t1\t0\t"))
    );

    // Verify sub-range query hits only window 1 [65536, 131072).
    let sum_mid = run_warptile(&[
        "query",
        "--store",
        store_str,
        "--plaintext",
        "--mode",
        "summary",
        "--contig",
        "chr22",
        "--start",
        "65536",
        "--end",
        "131072",
    ]);
    assert_eq!(sum_mid["site_count"], 2);
    assert_eq!(sum_mid["total_ac"], 2);
    assert_eq!(sum_mid["total_an_non_star"], 12);

    // Verify empty range returns site_count=0 and header-only TSV.
    let empty_tsv = tmp.path().join("empty.tsv");
    let sum_empty = run_warptile(&[
        "query",
        "--store",
        store_str,
        "--plaintext",
        "--mode",
        "summary",
        "--contig",
        "chr22",
        "--start",
        "500000",
        "--end",
        "600000",
        "--out",
        empty_tsv.to_str().unwrap(),
    ]);
    assert_eq!(sum_empty["site_count"], 0);
    assert_eq!(
        fs::read_to_string(&empty_tsv).unwrap(),
        "CHROM\tPOS\tREF\tALT\tAC\tAN\tAF\tCARRIERS\tHOM_ALT\tHWE_MID_P\tINBREEDING_F\tAN_NON_STAR\tSTAR_AC\n"
    );

    // Verify `warptile an --allele <hex>` truly uses minimal load (skips alleles.wmeta,
    // headers.whdr, and samples.json completely!).
    let an_first = run_warptile(&[
        "an",
        "--store",
        store_str,
        "--plaintext",
        "--contig",
        "chr22",
        "--pos",
        "99",
    ]);
    assert_eq!(an_first["ac"], 3);
    assert_eq!(an_first["an_non_star"], 6);
    let uid_hex = an_first["allele_uid"].as_str().unwrap().to_owned();

    // Corrupt alleles.wmeta, headers.whdr, and samples.json on disk temporarily;
    // `warptile an --allele <hex>` must still succeed without reading any of them!
    let backup_wmeta = fs::read(meta_dir.join("alleles.wmeta")).unwrap();
    let backup_hdr = fs::read(meta_dir.join("headers.whdr")).unwrap();
    let backup_samples = fs::read(meta_dir.join("samples.json")).unwrap();
    fs::write(meta_dir.join("alleles.wmeta"), b"CORRUPT").unwrap();
    fs::write(meta_dir.join("headers.whdr"), b"CORRUPT").unwrap();
    fs::write(meta_dir.join("samples.json"), b"CORRUPT").unwrap();

    let an_minimal = run_warptile(&[
        "an",
        "--store",
        store_str,
        "--plaintext",
        "--contig",
        "chr22",
        "--pos",
        "99",
        "--allele",
        &uid_hex,
    ]);
    assert_eq!(an_minimal["ac"], 3);
    assert_eq!(an_minimal["an_non_star"], 6);

    // Restore valid sidecars.
    fs::write(meta_dir.join("alleles.wmeta"), backup_wmeta).unwrap();
    fs::write(meta_dir.join("headers.whdr"), backup_hdr).unwrap();
    fs::write(meta_dir.join("samples.json"), backup_samples).unwrap();
}

#[test]
fn cli_legacy_alleles_json_fallback_and_cleanup_on_save() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("legacy_store");
    let store_str = store.to_str().unwrap();

    run_warptile(&["init", "--store", store_str, "--plaintext"]);

    let vcf = tmp.path().join("legacy.vcf");
    fs::write(
        &vcf,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t500\trs_legacy\tG\tA\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:35\t0/0:75:35
",
    )
    .unwrap();

    run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--plaintext",
        "--input",
        vcf.to_str().unwrap(),
        "--callset-id",
        "1",
        "--subject-id",
        "1",
    ]);

    // Simulate a legacy store: remove alleles.wmeta and write legacy alleles.json + allele_owners.json.
    let meta_dir = store.join("warptile_meta");
    fs::remove_file(meta_dir.join("alleles.wmeta")).unwrap();

    let coord = CoordSystemDigest::from_descriptor("GRCh38");
    let anchor = LocusAnchor::Linear {
        contig: ContigId(1),
        pos_0based: 499,
        ref_len: 1,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"G".to_vec(),
        alt_bases: b"A".to_vec(),
    };
    let uid = AlleleUid::compute(coord, &anchor, &payload);
    let site = CohortVariantSite {
        contig: ContigId(1),
        pos_0based: 499,
        ref_bases: b"G".to_vec(),
        alt_bases: b"A".to_vec(),
        allele_uid: uid,
        variant_class: VariantClass::Snv,
        record_id: Some("rs_legacy".to_owned()),
    };
    let mut legacy_map = BTreeMap::new();
    legacy_map.insert(encode_uid_hex(&uid), site);
    fs::write(
        meta_dir.join("alleles.json"),
        serde_json::to_vec(&legacy_map).unwrap(),
    )
    .unwrap();
    fs::write(meta_dir.join("allele_owners.json"), b"{}").unwrap();

    // Read commands seamlessly fall back to legacy alleles.json.
    let insp = run_warptile(&["inspect", "--store", store_str, "--plaintext"]);
    assert_eq!(insp["known_alleles"], 1);
    let sum = run_warptile(&[
        "query",
        "--store",
        store_str,
        "--plaintext",
        "--mode",
        "summary",
        "--contig",
        "chr1",
        "--start",
        "0",
        "--end",
        "1000",
    ]);
    assert_eq!(sum["site_count"], 1);
    assert_eq!(sum["total_ac"], 1);
    assert_eq!(sum["total_an_non_star"], 4);

    // Next save (via delete --shred-subject 1) migrates to alleles.wmeta, prunes the singleton
    // without allele_owners.json, and removes stale alleles.json + allele_owners.json.
    let del = run_warptile(&[
        "delete",
        "--store",
        store_str,
        "--plaintext",
        "--shred-subject",
        "1",
    ]);
    assert_eq!(del["pruned_alleles"], 1);
    assert!(meta_dir.join("alleles.wmeta").is_file());
    assert!(!meta_dir.join("alleles.json").exists());
    assert!(!meta_dir.join("allele_owners.json").exists());

    let insp_after = run_warptile(&["inspect", "--store", store_str, "--plaintext"]);
    assert_eq!(insp_after["known_alleles"], 0);
}

#[test]
fn cli_encrypted_shred_candidate_pruning_annotations_and_idempotent_fallback() {
    let tmp = tempfile::tempdir().unwrap();
    let store = tmp.path().join("enc_shred_store");
    let store_str = store.to_str().unwrap();

    let init_out = run_warptile(&["init", "--store", store_str]);
    assert_eq!(init_out["encrypted"], true);

    // 3 samples across 3 distinct 64 kb windows on chr22:
    // - W0 pos 100 (99):  shared (S1=0/1, S2=1/1, S3=0/0) -> AC=3->2, AN=6->4
    // - W0 pos 200 (199): S1 private singleton -> pruned
    // - W1 pos 70000 (69999): S1 private singleton -> pruned
    // - W1 pos 70500 (70499): S2 private singleton -> untouched (AC=1, AN=4)
    // - W2 pos 140000 (139999): shared (S1=1/1, S2=0/1, S3=0/1) -> AC=4->2, AN=6->4
    let vcf = tmp.path().join("enc_multi.vcf");
    fs::write(
        &vcf,
        "\
##fileformat=VCFv4.5
##contig=<ID=chr22,length=50818468>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3
chr22\t100\trs_shared_w0\tA\tG\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:35\t1/1:85:40\t0/0:70:30
chr22\t200\trs_s1_priv_w0\tC\tT\t95\tPASS\t.\tGT:GQ:DP\t0/1:80:35\t0/0:80:35\t0/0:70:30
chr22\t70000\trs_s1_priv_w1\tG\tA\t95\tPASS\t.\tGT:GQ:DP\t1/1:85:40\t0/0:80:35\t0/0:70:30
chr22\t70500\trs_s2_priv_w1\tT\tC\t95\tPASS\t.\tGT:GQ:DP\t0/0:80:35\t0/1:85:40\t0/0:70:30
chr22\t140000\trs_shared_w2\tC\tA\t99\tPASS\t.\tGT:GQ:DP\t1/1:90:40\t0/1:85:38\t0/1:85:38
",
    )
    .unwrap();

    let ingest_out = run_warptile(&[
        "ingest",
        "--store",
        store_str,
        "--input",
        vcf.to_str().unwrap(),
        "--bulk-load",
        "--karyotype",
        "xx",
    ]);
    assert_eq!(ingest_out["encrypted"], true);
    assert_eq!(ingest_out["callset_count"], 3);

    // Annotate both shared/S2 alleles and S1 private singletons across windows 0 and 1.
    for (pos, cons) in [
        ("99", "missense"),
        ("199", "loss-of-function"),
        ("69999", "loss-of-function"),
        ("70499", "missense"),
    ] {
        let ann = run_warptile(&[
            "annotate",
            "--store",
            store_str,
            "--contig",
            "chr22",
            "--pos",
            pos,
            "--consequence",
            cons,
        ]);
        assert_eq!(ann["annotated_count"], 1);
    }

    let ann_dir = store.join("warptile_meta").join("annotations");
    let ann_files_before: Vec<_> = fs::read_dir(&ann_dir)
        .unwrap()
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| p.extension().and_then(|e| e.to_str()) == Some("ann"))
        .collect();
    assert_eq!(ann_files_before.len(), 2);
    for path in &ann_files_before {
        let table = AlleleAnnotationTable::decode(&fs::read(path).unwrap()).unwrap();
        assert_eq!(table.len(), 2);
    }

    // Capture surviving allele UIDs before shred for exact .wtl.ann verification.
    let shared_w0_uid = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr22", "--pos", "99",
    ])["allele_uid"]
        .as_str()
        .unwrap()
        .to_owned();
    let s2_priv_w1_uid = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr22", "--pos", "70499",
    ])["allele_uid"]
        .as_str()
        .unwrap()
        .to_owned();

    // First shred of Subject 1: uses pre-shred capsule candidate capture + parallel re-compaction.
    let del1 = run_warptile(&["delete", "--store", store_str, "--shred-subject", "1"]);
    assert_eq!(del1["newly_shredded"], true);
    assert_eq!(del1["pruned_alleles"], 2);

    // Verify alleles.wmeta retained shared + S2-private alleles and pruned S1 singletons.
    let wmeta_raw = fs::read(store.join("warptile_meta/alleles.wmeta")).unwrap();
    assert!(wmeta_raw.starts_with(b"WMTA\x02\x00\x00\x00"));
    let wmeta_plain = zstd::stream::decode_all(&wmeta_raw[24..]).unwrap();
    let wmeta_text = String::from_utf8_lossy(&wmeta_plain);
    assert!(wmeta_text.contains("rs_shared_w0"));
    assert!(wmeta_text.contains("rs_s2_priv_w1"));
    assert!(wmeta_text.contains("rs_shared_w2"));
    assert!(!wmeta_text.contains("rs_s1_priv_w0"));
    assert!(!wmeta_text.contains("rs_s1_priv_w1"));

    // Verify .wtl.ann tables scrubbed ONLY S1's private singletons and kept shared/S2 entries.
    let mut surviving_ann_uids = Vec::new();
    for path in &ann_files_before {
        let table = AlleleAnnotationTable::decode(&fs::read(path).unwrap()).unwrap();
        assert_eq!(table.len(), 1);
        surviving_ann_uids.push(encode_uid_hex(&table.allele_uid(0).unwrap()));
    }
    assert!(surviving_ann_uids.contains(&shared_w0_uid));
    assert!(surviving_ann_uids.contains(&s2_priv_w1_uid));

    // Verify exact decremented AC/AN on shared alleles and untouched S2 private singleton.
    let shared_w0_an = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr22", "--pos", "99",
    ]);
    assert_eq!(shared_w0_an["ac"], 2);
    assert_eq!(shared_w0_an["an_non_star"], 4);

    let priv_s2_an = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr22", "--pos", "70499",
    ]);
    assert_eq!(priv_s2_an["ac"], 1);
    assert_eq!(priv_s2_an["an_non_star"], 4);

    let shared_w2_an = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr22", "--pos", "139999",
    ]);
    assert_eq!(shared_w2_an["ac"], 2);
    assert_eq!(shared_w2_an["an_non_star"], 4);

    let summary = run_warptile(&[
        "query", "--store", store_str, "--mode", "summary", "--contig", "chr22", "--start", "0",
        "--end", "200000",
    ]);
    assert_eq!(summary["site_count"], 3);
    assert_eq!(summary["total_ac"], 5);
    assert_eq!(summary["total_an_non_star"], 12);

    // Idempotent second --shred-subject call (capsule is now CryptoShredded / unreadable):
    // must cleanly fall back to full scan and return pruned_alleles == 0 without erroring.
    let del2 = run_warptile(&["delete", "--store", store_str, "--shred-subject", "1"]);
    assert_eq!(del2["newly_shredded"], false);
    assert_eq!(del2["pruned_alleles"], 0);

    let insp = run_warptile(&["inspect", "--store", store_str]);
    assert_eq!(insp["known_alleles"], 3);
    let an_w0_after = run_warptile(&[
        "an", "--store", store_str, "--contig", "chr22", "--pos", "99",
    ]);
    assert_eq!(an_w0_after["ac"], 2);
    assert_eq!(an_w0_after["an_non_star"], 4);
}
