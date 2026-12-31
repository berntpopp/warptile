//! End-to-end tests for tandem repeat (`WTR` v2 / tralala) integration (`v0.6.0`):
//! - Native `tralala` VCF ingest (all 6 bug fixes)
//! - `WTRG\x02` binary format, `WTRG\x01` read compatibility, per-chunk AEAD, trailing directory
//! - Batched `warptile tr ingest --input-list` + duplicate sample rejection
//! - SQL `repeats` table + `keyring` wiring (plaintext, encrypted, fail-closed, GDPR erasure)
//! - CI-aware `warptile tr trios` (reusing `TrioPlan::sources`)
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::{Store, warptile};
use serde_json::Value;

fn run_json(args: &[&str]) -> Value {
    let out = warptile(args);
    assert!(
        out.status.success(),
        "{args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

fn register_cohort(store: &Store, people: &[(&str, &str, &str, &str)]) {
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr4,length=190214555>\n\
         ##contig=<ID=chr9,length=138394717>\n\
         ##contig=<ID=chrX,length=156040895>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for (name, _, _, _) in people {
        vcf.push('\t');
        vcf.push_str(name);
    }
    vcf.push_str("\nchr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT");
    for _ in people {
        vcf.push_str("\t0/1");
    }
    vcf.push('\n');

    let mut samples_tsv = String::from("sample\tsubject_id\tsex\tfather\tmother\n");
    for (idx, (name, sex, dad, mom)) in people.iter().enumerate() {
        let _ = writeln!(samples_tsv, "{name}\t{}\t{sex}\t{dad}\t{mom}", idx + 1);
    }
    let vcf_path = store.write("seed.vcf", &vcf);
    let samples_path = store.write("seed.samples.tsv", &samples_tsv);
    store.run(
        "ingest",
        &["--input", &vcf_path, "--samples", &samples_path],
    );
}

#[test]
fn tralala_ingest_batched_input_list_duplicate_rejection_and_trios() {
    let store = Store::init(&["--plaintext"]);
    let store_path = store.path("store");
    register_cohort(
        &store,
        &[
            ("DAD", "M", ".", "."),
            ("MOM", "F", ".", "."),
            ("SON", "M", "DAD", "MOM"),
        ],
    );

    // Per-sample native `tralala` VCFs for batched `--input-list`:
    // - HD_HTT (autosome): DAD 18/20 (CI 17-19/19-21), MOM 19/22 (CI 18-20/21-23),
    //   SON 19/45 (CI 18-20/42-48, REPCN overrides MC=10/12, <VNTRMUT> attached via VMUT_TRID)
    //   -> CI jump = 42 - 23 = 19 >= 3 -> TRUE de novo expansion!
    // - FXS_FMR1 (chrX non-PAR, SON is XY -> mother-only transmission!):
    //   DAD has 250 (irrelevant for son's X!), MOM has 30/32 (CI 29-31/31-33),
    //   SON has 58 (CI 55-61, FORMAT/METH=0.22) -> CI jump = 55 - 33 = 22 >= 3 -> TRUE de novo!
    // - ATXN1 (autosome): overlapping CIs (MOM hi=32, SON lo=33, jump=1 < 3) -> NOT called!
    // - ATXN2 (autosome): low GQ on SON (GQ=10 < 20) -> NOT called!
    // - ATXN3 (autosome): SECOND_COPY_UNSEEN on MOM -> NOT called!
    let dad_vcf = store.write(
        "dad.tralala.vcf",
        "##fileformat=VCFv4.2\n##source=tralala-0.5\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDAD\n\
         chr4\t3074876\t.\tG\t<TR>\t.\tPASS\tTRID=HD_HTT;END=3074933;MOTIFS=CAG;CLASS=NORMAL\tGT:REPCN:MC:REPCI:AP:METH:SD:GQ\t1|2:18/20:9/9:17-19/19-21:0.98,0.97:0.10,0.11:20,20:45\n\
         chrX\t147912050\t.\tA\t<TR>\t.\tPASS\tTRID=FXS_FMR1;END=147912110;MOTIFS=CGG;CLASS=FULL\tGT:REPCN:REPCI:METH:SD:GQ\t1:250:240-260:0.95:18:45\n\
         chr4\t10000\t.\tG\t<TR>\t.\tPASS\tTRID=ATXN1;END=10060;MOTIFS=CAG\tGT:REPCN:REPCI:GQ\t1/1:28/30:27-29/29-31:40\n\
         chr4\t20000\t.\tG\t<TR>\t.\tPASS\tTRID=ATXN2;END=20060;MOTIFS=CAG\tGT:REPCN:REPCI:GQ\t1/1:22/22:21-23/21-23:40\n\
         chr4\t30000\t.\tG\t<TR>\t.\tPASS\tTRID=ATXN3;END=30060;MOTIFS=CAG\tGT:REPCN:REPCI:GQ\t1/1:20/20:19-21/19-21:40\n",
    );
    let mom_vcf = store.write(
        "mom.tralala.vcf",
        "##fileformat=VCFv4.2\n##source=tralala-0.5\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMOM\n\
         chr4\t3074876\t.\tG\t<TR>\t.\tPASS\tTRID=HD_HTT;END=3074933;MOTIFS=CAG;CLASS=NORMAL\tGT:REPCN:MC:REPCI:AP:METH:SD:GQ\t1|2:19/22:9/9:18-20/21-23:0.99,0.99:0.12,0.13:22,19:48\n\
         chrX\t147912050\t.\tA\t<TR>\t.\tPASS\tTRID=FXS_FMR1;END=147912110;MOTIFS=CGG;CLASS=NORMAL\tGT:REPCN:REPCI:METH:SD:GQ\t1|2:30/32:29-31/31-33:0.10,0.12:18,18:45\n\
         chr4\t10000\t.\tG\t<TR>\t.\tPASS\tTRID=ATXN1;END=10060;MOTIFS=CAG\tGT:REPCN:REPCI:GQ\t1/1:30/31:29-31/30-32:40\n\
         chr4\t20000\t.\tG\t<TR>\t.\tPASS\tTRID=ATXN2;END=20060;MOTIFS=CAG\tGT:REPCN:REPCI:GQ\t1/1:22/22:21-23/21-23:40\n\
         chr4\t30000\t.\tG\t<TR>\t.\tPASS\tTRID=ATXN3;END=30060;MOTIFS=CAG;SECOND_COPY_UNSEEN\tGT:REPCN:REPCI:GQ\t1/.:20/.:19-21/.:40\n",
    );
    let son_vcf = store.write(
        "son.tralala.vcf",
        "##fileformat=VCFv4.2\n##source=tralala-0.5\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSON\n\
         chr4\t3074876\t.\tG\t<TR>\t.\tPASS\tTRID=HD_HTT;END=3074933;MOTIFS=CAG;CLASS=PATHOGENIC\tGT:REPCN:MC:REPCI:AP:METH:SD:GQ\t1|2:19/45:10/12:18-20/42-48:0.96,0.94:0.11,0.89:20,18:50\n\
         chr4\t3074900\t.\tC\t<VNTRMUT>\t.\tPASS\tVMUT_TRID=HD_HTT;MUT=CAA_LOSS\tGT\t0/1\n\
         chrX\t147912050\t.\tA\t<TR>\t.\tPASS\tTRID=FXS_FMR1;END=147912110;MOTIFS=CGG;CLASS=PREMUTATION\tGT:REPCN:REPCI:METH:SD:GQ\t1:58:55-61:0.22:16:40\n\
         chr4\t10000\t.\tG\t<TR>\t.\tPASS\tTRID=ATXN1;END=10060;MOTIFS=CAG\tGT:REPCN:REPCI:GQ\t1/2:30/35:29-31/33-37:40\n\
         chr4\t20000\t.\tG\t<TR>\t.\tPASS\tTRID=ATXN2;END=20060;MOTIFS=CAG\tGT:REPCN:REPCI:GQ\t1/2:22/40:21-23/38-42:10\n\
         chr4\t30000\t.\tG\t<TR>\t.\tPASS\tTRID=ATXN3;END=30060;MOTIFS=CAG\tGT:REPCN:REPCI:GQ\t1/2:20/45:19-21/43-47:40\n",
    );

    // Duplicate sample in `--input-list` must fail closed before writing shards.
    let dup_list = store.write("dup.list", &format!("{dad_vcf}\n{dad_vcf}\n"));
    let dup_out = warptile(&[
        "tr",
        "ingest",
        "--store",
        &store_path,
        "--plaintext",
        "--input-list",
        &dup_list,
    ]);
    assert!(!dup_out.status.success());
    let dup_err = String::from_utf8_lossy(&dup_out.stderr);
    assert!(dup_err.contains("duplicate"), "{dup_err}");

    // Valid batched `--input-list`.
    let list_path = store.write(
        "batch.list",
        &format!("# Trio TR batch\n{dad_vcf}\n\n{mom_vcf}\n{son_vcf}\n"),
    );
    let ing = run_json(&[
        "tr",
        "ingest",
        "--store",
        &store_path,
        "--plaintext",
        "--input-list",
        &list_path,
    ]);
    assert_eq!(ing["ingested_files"], 3);
    // 5 real loci (zero phantom `<VNTRMUT>` locus).
    assert_eq!(ing["total_loci"], 5);

    // Verify `tr query` sees `HD_HTT` pathogenic on SON with REPCN=45, METH=0.89, POS=3074876.
    let q_tsv = store.path("htt.tsv");
    let q = run_json(&[
        "tr",
        "query",
        "--store",
        &store_path,
        "--plaintext",
        "--trid",
        "HD_HTT",
        "--pathogenic-only",
        "--out",
        &q_tsv,
    ]);
    assert_eq!(q["hits"], 1);
    let q_text = fs::read_to_string(&q_tsv).unwrap();
    assert!(
        q_text.contains("HD_HTT\tchr4\t3074876\t3074933\tCAG\tSON\t")
            && q_text.contains("\t45\t")
            && q_text.contains("\t0.890\t")
            && q_text.contains("\tpathogenic\tyes"),
        "{q_text}"
    );

    // Verify CI-aware `warptile tr trios`:
    // Must find BOTH `FXS_FMR1` (jump=22, mother-only source on chrX for XY son!)
    // and `HD_HTT` (jump=19, both parents), and reject ATXN1/ATXN2/ATXN3.
    let ped_path = store.write("trio.fam", "FAM1\tSON\tDAD\tMOM\t1\t0\n");
    let trio_tsv = store.path("tr_trios.tsv");
    let tr_res = run_json(&[
        "tr",
        "trios",
        "--store",
        &store_path,
        "--plaintext",
        "--pedigree",
        &ped_path,
        "--min-jump",
        "3",
        "--min-gq",
        "20",
        "--out",
        &trio_tsv,
    ]);
    assert_eq!(tr_res["trios"], 1);
    assert_eq!(tr_res["hits"], 2);
    let trio_text = fs::read_to_string(&trio_tsv).unwrap();
    assert!(
        trio_text.contains("FXS_FMR1\tchrX\t147912050\t147912110\tCGG\tSON\tDAD\tMOM\t58\t55\t61\t40\t260\t33\t33\t22\tmother"),
        "{trio_text}"
    );
    assert!(
        trio_text.contains("HD_HTT\tchr4\t3074876\t3074933\tCAG\tSON\tDAD\tMOM\t45\t42\t48\t50\t21\t23\t23\t19\tboth"),
        "{trio_text}"
    );
    assert!(!trio_text.contains("ATXN1"), "{trio_text}");
    assert!(!trio_text.contains("ATXN2"), "{trio_text}");
    assert!(!trio_text.contains("ATXN3"), "{trio_text}");
}

#[cfg(feature = "sql")]
#[test]
fn sql_repeats_encrypted_pushdown_fail_closed_and_gdpr_erasure() {
    // Default encrypted store (uses keyring + per-chunk AEAD WTRG\x02).
    let store = Store::init(&[]);
    let store_path = store.path("store");
    register_cohort(
        &store,
        &[("PROBAND", "F", ".", "."), ("CTRL1", "F", ".", ".")],
    );

    let vcf = store.write(
        "enc.tralala.vcf",
        "##fileformat=VCFv4.2\n##source=tralala-0.5\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\tCTRL1\n\
         chr4\t3074876\t.\tG\t<TR>\t.\tPASS\tTRID=HD_HTT;END=3074933;MOTIFS=CAG;CLASS=PATHOGENIC\tGT:REPCN:REPCI:AP:METH:SD:GQ\t1|2:18/45:17-19/43-47:0.95,0.98:0.12,0.88:20,18:45\t1|1:17/19:16-18/18-20:0.99,0.99:0.10,0.11:22,20:50\n\
         chr4\t39350044\t.\tT\t<TR>\t.\tPASS\tTRID=CANVAS_RFC1;END=39350100;MOTIFS=AAAAG;RUS=AAGGG\tGT:REPCN:REPCI:GQ\t1/1:500/500:490-510/490-510:42\t1/1:11/11:10-12/10-12:42\n\
         chrX\t147912050\t.\tA\t<TR>\t.\tSECOND_COPY_UNSEEN\tTRID=FXS_FMR1;END=147912110;MOTIFS=CGG;CLASS=FULL\tGT:REPCN:REPCI:METH:GQ\t1|.:260/.:250-270/.:0.94/.:35\t1|1:30/30:29-31/29-31:0.09/0.10:40\n",
    );
    let ing = run_json(&["tr", "ingest", "--store", &store_path, "--input", &vcf]);
    assert_eq!(ing["encrypted"], true);
    assert_eq!(ing["total_loci"], 3);

    // SQL query over encrypted `repeats` with contig + trid pushdown works seamlessly via keyring!
    let sql_res = run_json(&[
        "sql",
        "--store",
        &store_path,
        "--format",
        "json",
        "SELECT trid, contig, start_0based, sample_name, hap2_units, hap2_ci_lo, hap2_ci_hi, hap2_meth, gq, filter_pass, clinical_class, tralala_meta FROM repeats WHERE contig = 'chr4' AND trid = 'HD_HTT' ORDER BY subject_id",
    ]);
    assert_eq!(sql_res["row_count"], 2);
    let rows = sql_res["rows"].as_array().unwrap();
    assert_eq!(rows[0]["sample_name"], "PROBAND");
    assert_eq!(rows[0]["start_0based"], 3_074_876);
    assert_eq!(rows[0]["hap2_units"], 45);
    assert_eq!(rows[0]["hap2_ci_lo"], 43);
    assert_eq!(rows[0]["hap2_ci_hi"], 47);
    assert_eq!(rows[0]["gq"], 45);
    assert_eq!(rows[0]["filter_pass"], true);
    assert_eq!(rows[0]["clinical_class"], "pathogenic");
    assert_eq!(rows[0]["tralala_meta"], "CLASS=PATHOGENIC");
    assert_eq!(rows[1]["sample_name"], "CTRL1");
    assert_eq!(rows[1]["clinical_class"], "benign");

    // Verify motif_switch & second_copy_unseen columns in SQL.
    let flags_res = run_json(&[
        "sql",
        "--store",
        &store_path,
        "--format",
        "json",
        "SELECT trid, second_copy_unseen, motif_switch FROM repeats WHERE sample_name = 'PROBAND' ORDER BY trid",
    ]);
    let frows = flags_res["rows"].as_array().unwrap();
    assert_eq!(frows.len(), 3);
    assert_eq!(frows[0]["trid"], "CANVAS_RFC1");
    assert_eq!(frows[0]["motif_switch"], true);
    assert_eq!(frows[1]["trid"], "FXS_FMR1");
    assert_eq!(frows[1]["second_copy_unseen"], true);

    // Fail-closed encryption check: opening encrypted store with `--plaintext` MUST fail on `repeats`.
    let fail_out = warptile(&[
        "sql",
        "--store",
        &store_path,
        "--plaintext",
        "--format",
        "json",
        "SELECT * FROM repeats",
    ]);
    assert!(
        !fail_out.status.success(),
        "encrypted repeats query without keyring must fail closed"
    );

    // GDPR erasure of PROBAND (subject_id=1) must remove PROBAND from SQL `repeats`!
    store.run("delete", &["--shred-subject", "1"]);
    let after_erase = run_json(&[
        "sql",
        "--store",
        &store_path,
        "--format",
        "json",
        "SELECT DISTINCT sample_name FROM repeats ORDER BY sample_name",
    ]);
    let erows = after_erase["rows"].as_array().unwrap();
    assert_eq!(erows.len(), 1);
    assert_eq!(erows[0]["sample_name"], "CTRL1");
}
