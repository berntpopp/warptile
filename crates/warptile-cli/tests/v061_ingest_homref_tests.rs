//! Regression tests for GitHub Issue #83 (items 1, 2, 4, 5) in Wave 3 (`v0.6.1`):
//! - #83.1: `ingest` default `--subject-id` auto-increment & forbid silent `SampleTable` overwrite
//! - #83.2: `--prune-superseded` immediate superseded-blob cleanup on cohort append
//! - #83.4: Explicit `./.` on normal VCF variant lines stored as `Band0Uncallable` so
//!   `--assume-hom-ref` / `--assume-hom-ref-bed` / `--assume-hom-ref-coverage` never promotes `./.`
//! - #83.5: Multi-kit `srs-wes` `AssayScope` union & per-subject `--assume-hom-ref-coverage`
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::process::Command;

use serde_json::Value;
use warptile_catalog::{AssumeHomRef, EngineConfig, WarptileEngine};
use warptile_core::{ContigId, VariantClass};

struct Store(tempfile::TempDir);

impl Store {
    fn init(extra: &[&str]) -> Self {
        let s = Self(tempfile::tempdir().unwrap());
        let mut args = vec!["--plaintext"];
        args.extend_from_slice(extra);
        let (ok, _, stderr) = s.run_raw("init", &args);
        assert!(ok, "init failed: {stderr}");
        s
    }

    fn path(&self, name: &str) -> String {
        self.0.path().join(name).display().to_string()
    }

    fn write(&self, name: &str, text: &str) -> String {
        let p = self.0.path().join(name);
        std::fs::write(&p, text).unwrap();
        p.display().to_string()
    }

    fn run_raw(&self, command: &str, args: &[&str]) -> (bool, Value, String) {
        let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
            .arg(command)
            .arg("--store")
            .arg(self.path("store"))
            .args(args)
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        let val = serde_json::from_slice(&out.stdout).unwrap_or(Value::Null);
        (out.status.success(), val, stderr)
    }

    fn run(&self, command: &str, args: &[&str]) -> (Value, String) {
        let (ok, val, stderr) = self.run_raw(command, args);
        assert!(ok, "{command} {args:?}: {stderr}");
        (val, stderr)
    }
}

fn header(samples: &[&str]) -> String {
    format!(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=240000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
        samples.join("\t")
    )
}

#[test]
fn ingest_auto_increments_subject_id_and_forbids_sample_name_overwrite() {
    let store = Store::init(&[]);
    let c1 = store.write(
        "c1.vcf",
        &format!(
            "{}chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t0/0:50:30\n",
            header(&["C1_A", "C1_B"])
        ),
    );
    let c2 = store.write(
        "c2.vcf",
        &format!(
            "{}chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:30\t0/1:50:30\n",
            header(&["C2_A", "C2_B"])
        ),
    );
    let c3 = store.write(
        "c3.vcf",
        &format!(
            "{}chr1\t2000\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            header(&["C3_A"])
        ),
    );
    let c1_other_mod_conflict = store.write(
        "conflict.vcf",
        &format!(
            "{}chr1\t2000\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            header(&["WRONG_NAME"])
        ),
    );
    let c1_other_mod_ok = store.write(
        "match.vcf",
        &format!(
            "{}chr1\t2000\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            header(&["C1_A"])
        ),
    );

    let (r1, _) = store.run("ingest", &["--input", &c1, "--modality", "srs-wes"]);
    assert_eq!(r1["callsets"][0]["subject_id"], 1);
    assert_eq!(r1["callsets"][1]["subject_id"], 2);

    // Appending Cohort 2 without `--subject-id` auto-increments to 3, 4 (no collision!).
    let (r2, _) = store.run("ingest", &["--input", &c2, "--modality", "srs-wes"]);
    assert_eq!(r2["callsets"][0]["subject_id"], 3);
    assert_eq!(r2["callsets"][1]["subject_id"], 4);

    // Different modality without `--subject-id` also auto-increments to 5 instead of attaching to 1.
    let (r3, _) = store.run(
        "ingest",
        &["--input", &c3, "--modality", "targeted-amplicon"],
    );
    assert_eq!(r3["callsets"][0]["subject_id"], 5);

    // Explicit `--subject-id 1` with conflicting sample name must error instead of overwriting.
    let (ok, _, err) = store.run_raw(
        "ingest",
        &[
            "--input",
            &c1_other_mod_conflict,
            "--modality",
            "targeted-amplicon",
            "--subject-id",
            "1",
        ],
    );
    assert!(!ok, "conflicting sample name on subject 1 must be rejected");
    assert!(
        err.contains("refusing to overwrite") && err.contains("C1_A"),
        "unexpected error: {err}"
    );

    // Re-ingesting Cohort 1 without `--subject-id` must refuse duplicate active sample names
    // (both same-modality and cross-modality) instead of creating a duplicate copy under new
    // subject IDs (audit HIGH #1).
    let (ok_dup_same, _, err_dup_same) =
        store.run_raw("ingest", &["--input", &c1, "--modality", "srs-wes"]);
    assert!(
        !ok_dup_same && err_dup_same.contains("C1_A"),
        "same-modality duplicate must be rejected, got: {err_dup_same}"
    );
    let (ok_dup_mod, _, err_dup_mod) =
        store.run_raw("ingest", &["--input", &c1, "--modality", "ont-wgs"]);
    assert!(
        !ok_dup_mod
            && err_dup_mod.contains("refusing to ingest a duplicate copy")
            && err_dup_mod.contains("C1_A"),
        "cross-modality duplicate without --subject-id must be rejected, got: {err_dup_mod}"
    );

    // Explicit `--subject-id 1` with matching sample name succeeds and attaches second modality.
    let (r4, _) = store.run(
        "ingest",
        &[
            "--input",
            &c1_other_mod_ok,
            "--modality",
            "targeted-amplicon",
            "--subject-id",
            "1",
        ],
    );
    assert_eq!(r4["callsets"][0]["subject_id"], 1);
}

#[tokio::test]
async fn explicit_missing_genotype_stays_missing_under_assume_hom_ref() {
    for profile in ["clinical-dual", "locus-bcf"] {
        let store = Store::init(&["--profile", profile]);
        // Cohort 1 (joint-called): J1=0/1, J2=./. at pos 1000; J1=0/0, J2=./. at pos 2000.
        let joint = store.write(
            "joint.vcf",
            &format!(
                "{}\
                 chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t./.:0:0\n\
                 chr1\t2000\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:30\t./.:0:0\n",
                header(&["J1", "J2"])
            ),
        );
        // Cohort 2 (variant-only): V1 carries pos 2000; V2 carries pos 3000 (absent at 1000/2000).
        let v1 = store.write(
            "v1.vcf",
            &format!(
                "{}chr1\t2000\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
                header(&["V1"])
            ),
        );
        let v2 = store.write(
            "v2.vcf",
            &format!(
                "{}chr1\t3000\t.\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
                header(&["V2"])
            ),
        );
        store.run("ingest", &["--input", &joint, "--bulk-load"]);
        store.run("ingest", &["--input", &v1]);
        store.run("ingest", &["--input", &v2]);

        let bed = store.write("all.bed", "chr1\t0\t5000\n");
        // CLI `an --assume-hom-ref` at pos 999 (1-based 1000):
        // J1=0/1 (+2), V1=absent->0/0 (+2), V2=absent->0/0 (+2), J2=explicit ./. (MUST stay missing)
        // => AC=1, AN=6 (NOT 8!).
        for extra in [
            vec!["--assume-hom-ref"],
            vec!["--assume-hom-ref-bed", bed.as_str()],
        ] {
            let mut args = vec!["--plaintext", "--contig", "chr1", "--pos", "999"];
            args.extend(extra);
            let (an, _) = store.run("an", &args);
            assert_eq!(an["ac"], 1, "profile={profile}");
            assert_eq!(
                an["an_non_star"], 6,
                "profile={profile}: explicit ./. must stay missing, got {an}"
            );
        }

        // Engine-level `query_region_summary` with `AssumeHomRef::genome_wide()`:
        let mut engine =
            WarptileEngine::open_existing(&store.path("store"), EngineConfig::default())
                .await
                .unwrap();
        engine.set_assume_hom_ref(Some(AssumeHomRef::genome_wide()));
        let rows = engine
            .query_region_summary(ContigId(1), 0, 5000, VariantClass::Snv)
            .unwrap();
        let r1000 = rows.iter().find(|r| r.pos_0based == 999).unwrap();
        let r2000 = rows.iter().find(|r| r.pos_0based == 1999).unwrap();
        assert_eq!(
            (r1000.ac, r1000.an_non_star, r1000.hwe_hom_ref),
            (1, 6, 2),
            "profile={profile} pos 1000"
        );
        assert_eq!(
            (r2000.ac, r2000.an_non_star, r2000.hwe_hom_ref),
            (1, 6, 2),
            "profile={profile} pos 2000"
        );
    }
}

#[tokio::test]
#[allow(clippy::too_many_lines)]
async fn multi_kit_srs_wes_and_assume_hom_ref_coverage() {
    let store = Store::init(&["--profile", "locus-bcf"]);
    let kit1_bed = store.write("kit1.bed", "chr1\t0\t2000\n");
    let kit2_bed = store.write("kit2.bed", "chr1\t4000\t6000\n");

    let k1_a = store.write(
        "k1_a.vcf",
        &format!(
            "{}chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            header(&["K1_A"])
        ),
    );
    let k1_b = store.write(
        "k1_b.vcf",
        &format!(
            "{}chr1\t1500\t.\tG\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            header(&["K1_B"])
        ),
    );
    let k2_a = store.write(
        "k2_a.vcf",
        &format!(
            "{}chr1\t5000\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            header(&["K2_A"])
        ),
    );
    let k2_b = store.write(
        "k2_b.vcf",
        &format!(
            "{}chr1\t5500\t.\tT\tA\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            header(&["K2_B"])
        ),
    );

    // Two distinct capture kits under `srs-wes` succeed and union their AssayScope (#83.5).
    store.run(
        "ingest",
        &[
            "--input",
            &k1_a,
            "--modality",
            "srs-wes",
            "--assay-scope",
            &kit1_bed,
        ],
    );
    store.run(
        "ingest",
        &[
            "--input",
            &k1_b,
            "--modality",
            "srs-wes",
            "--assay-scope",
            &kit1_bed,
        ],
    );
    store.run(
        "ingest",
        &[
            "--input",
            &k2_a,
            "--modality",
            "srs-wes",
            "--assay-scope",
            &kit2_bed,
        ],
    );
    store.run(
        "ingest",
        &[
            "--input",
            &k2_b,
            "--modality",
            "srs-wes",
            "--assay-scope",
            &kit2_bed,
        ],
    );

    // Register per-kit `.wcov` target tracks.
    store.run(
        "coverage",
        &[
            "--plaintext",
            "--targets",
            "--input",
            &kit1_bed,
            "--sample",
            "K1_A",
            "--sample",
            "K1_B",
        ],
    );
    store.run(
        "coverage",
        &[
            "--plaintext",
            "--targets",
            "--input",
            &kit2_bed,
            "--sample",
            "K2_A",
            "--sample",
            "K2_B",
        ],
    );

    // Per-subject coverage mask via `AssumeHomRef::with_subject_coverage`:
    // - At pos 999 (inside kit1 only): K1_A=0/1, K1_B promoted to 0/0, K2_A/K2_B stay missing -> AN=4.
    // - At pos 4999 (inside kit2 only): K2_A=0/1, K2_B promoted to 0/0, K1_A/K1_B stay missing -> AN=4.
    let mut engine = WarptileEngine::open_existing(&store.path("store"), EngineConfig::default())
        .await
        .unwrap();
    let policy = AssumeHomRef::genome_wide().with_subject_coverage(|stripe, _contig, pos, mask| {
        if stripe.0 == 0 {
            if pos < 2000 {
                // Subjects 1 and 2 (Kit 1)
                mask[0] |= (1_u64 << 1) | (1_u64 << 2);
            } else if (4000..6000).contains(&pos) {
                // Subjects 3 and 4 (Kit 2)
                mask[0] |= (1_u64 << 3) | (1_u64 << 4);
            }
        }
        Ok(())
    });
    engine.set_assume_hom_ref(Some(policy));
    let rows = engine
        .query_region_summary(ContigId(1), 0, 6000, VariantClass::Snv)
        .unwrap();
    let r1000 = rows.iter().find(|r| r.pos_0based == 999).unwrap();
    let r5000 = rows.iter().find(|r| r.pos_0based == 4999).unwrap();
    assert_eq!((r1000.ac, r1000.an_non_star, r1000.hwe_hom_ref), (1, 4, 1));
    assert_eq!((r5000.ac, r5000.an_non_star, r5000.hwe_hom_ref), (1, 4, 1));

    // Coverage callback errors must propagate instead of silently treating sites as uncovered
    // (audit HIGH #3).
    let failing = AssumeHomRef::genome_wide().with_subject_coverage(|_, _, _, _| {
        Err(warptile_core::CoreError::Storage(
            "simulated wcov corruption".to_owned(),
        ))
    });
    engine.set_assume_hom_ref(Some(failing));
    let err = engine
        .query_region_summary(ContigId(1), 0, 6000, VariantClass::Snv)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("simulated wcov corruption"),
        "expected propagated wcov error, got: {err}"
    );

    // FullGenome + BED mismatch on `srs-wes` must be refused instead of silently absorbed
    // (audit HIGH #4).
    let fg_store = Store::init(&["--profile", "locus-bcf"]);
    let fg_a = fg_store.write(
        "fg_a.vcf",
        &format!(
            "{}chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            header(&["FG_A"])
        ),
    );
    let fg_b = fg_store.write(
        "fg_b.vcf",
        &format!(
            "{}chr1\t5000\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            header(&["FG_B"])
        ),
    );
    let fg_bed = fg_store.write("fg.bed", "chr1\t4000\t6000\n");
    fg_store.run("ingest", &["--input", &fg_a, "--modality", "srs-wes"]);
    let (ok_fg, _, err_fg) = fg_store.run_raw(
        "ingest",
        &[
            "--input",
            &fg_b,
            "--modality",
            "srs-wes",
            "--assay-scope",
            &fg_bed,
        ],
    );
    assert!(
        !ok_fg && err_fg.contains("without --assay-scope"),
        "FullGenome + BED mismatch on srs-wes must fail, got ok={ok_fg}: {err_fg}"
    );

    // Also verify CLI `--assume-hom-ref-coverage` flag is accepted and reports scoped status
    // (on a store without `.wcov` tracks, it must fail with a clear error).
    let empty_cov = Store::init(&["--profile", "locus-bcf"]);
    let empty_vcf = empty_cov.write(
        "s.vcf",
        &format!(
            "{}chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            header(&["S1"])
        ),
    );
    empty_cov.run("ingest", &["--input", &empty_vcf]);
    let (ok, _, err) = empty_cov.run_raw(
        "sex-check",
        &[
            "--plaintext",
            "--no-genotype-depth",
            "--assume-hom-ref-coverage",
        ],
    );
    assert!(
        !ok,
        "sex-check --assume-hom-ref-coverage without .wcov must fail"
    );
    assert!(err.contains("--assume-hom-ref-coverage"), "got: {err}");
}

#[test]
fn ingest_prune_superseded_cleans_old_blobs() {
    let store = Store::init(&["--profile", "locus-bcf"]);
    let c1 = store.write(
        "c1.vcf",
        &format!(
            "{}chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            header(&["S1"])
        ),
    );
    let c2 = store.write(
        "c2.vcf",
        &format!(
            "{}chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:30\n",
            header(&["S2"])
        ),
    );
    store.run("ingest", &["--input", &c1, "--bulk-load"]);
    let (r2, _) = store.run(
        "ingest",
        &["--input", &c2, "--bulk-load", "--prune-superseded"],
    );
    assert!(
        r2.get("pruned_superseded_files").is_some(),
        "expected pruned_superseded_files receipt field, got {r2}"
    );
    let (an, _) = store.run("an", &["--plaintext", "--contig", "chr1", "--pos", "999"]);
    assert_eq!(an["ac"], 1);
    assert_eq!(an["an_non_star"], 4);
}
