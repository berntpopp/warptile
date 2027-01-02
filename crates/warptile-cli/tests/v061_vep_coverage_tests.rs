//! Regression tests for v0.6.1 Track 3:
//! - #83.3a: Refuse silent full-refresh fallback on VEP config changes; require `--force-full-refresh`
//! - #83.3b: 10ms pre-flight validation of VEP binary, `--custom` files + `.tbi`/`.csi`, and plugins
//! - #83.3c: Allow incremental `--vep` after `annotate --merge` preserving existing merged columns
//! - #82.4: `warptile coverage` bigWig failure diagnostics (sample name, path, `min/max/mean`)
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fs;
use std::path::PathBuf;
#[cfg(unix)]
use std::process::{Command, Stdio};
#[cfg(unix)]
use std::time::Duration;

use common::Store;

#[cfg(unix)]
fn make_executable(path: &str) {
    use std::os::unix::fs::PermissionsExt as _;
    fs::set_permissions(path, fs::Permissions::from_mode(0o755)).unwrap();
}

#[cfg(unix)]
fn mock_vep_script(store: &Store, filename: &str, log_file: &str) -> String {
    // Reads the spooled --input_file VCF and emits VEP CSQ annotations for each variant line.
    let script = format!(
        r#"#!/bin/sh
echo "$@" >> "{log_file}"
in=""
while [ $# -gt 0 ]; do
    if [ "$1" = "--input_file" ]; then
        shift
        in="$1"
        break
    fi
    shift
done
cat <<'HDR'
##fileformat=VCFv4.2
##INFO=<ID=SCORE,Number=A,Type=Float,Description="Score">
##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|NOTE">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
HDR
awk -F '\t' '!/^#/ {{
    pos = $2
    alt = $5
    if (pos == 100) {{
        printf "%s\t%s\t.\t%s\t%s\t.\t.\tSCORE=1.5;CSQ=%s|missense_variant|MODERATE|G1|ENSG00000000001|note_one\n", $1, pos, $4, alt, alt
    }} else if (pos == 200) {{
        printf "%s\t%s\t.\t%s\t%s\t.\t.\tSCORE=2.5;CSQ=%s|stop_gained|HIGH|G2|ENSG00000000002|note_two\n", $1, pos, $4, alt, alt
    }}
}}' "$in"
"#
    );
    let path = store.write(filename, &script);
    make_executable(&path);
    path
}

fn cohort1_vcf() -> &'static str {
    "##fileformat=VCFv4.2\n\
     ##contig=<ID=chr1,length=1000000>\n\
     ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
     #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
     chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
}

fn cohort2_vcf() -> &'static str {
    "##fileformat=VCFv4.2\n\
     ##contig=<ID=chr1,length=1000000>\n\
     ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
     #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n\
     chr1\t200\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n"
}

#[cfg(unix)]
#[test]
fn vep_config_change_refuses_silent_full_refresh_and_succeeds_with_force_full_refresh() {
    let store = Store::init(&["--plaintext"]);
    let vcf1 = store.write("c1.vcf", cohort1_vcf());
    store.run("ingest", &["--input", &vcf1, "--subject-id", "1"]);

    let custom_a = store.write("custom_a.vcf.gz", "fake_bgz");
    store.write("custom_a.vcf.gz.tbi", "fake_tbi");
    let custom_b = store.write("custom_b.vcf.gz", "fake_bgz");
    store.write("custom_b.vcf.gz.tbi", "fake_tbi");

    let log_file = store.path("vep_invocations.log");
    let vep = mock_vep_script(&store, "mock_vep.sh", &log_file);

    let first_custom = format!("{custom_a},CustomA,vcf,exact,0,AF");
    let second_custom = format!("{custom_b},CustomB,vcf,exact,0,AF");

    // Initial VEP run succeeds.
    let r1 = store.run(
        "annotate",
        &[
            "--vep",
            &vep,
            "--fields",
            "SCORE",
            "--text-fields",
            "NOTE",
            "--",
            "--cache",
            "--custom",
            &first_custom,
        ],
    );
    assert_eq!(r1["vep_alleles_sent"], 1);
    let invocations_before = fs::read_to_string(&log_file).unwrap().lines().count();
    assert_eq!(invocations_before, 1);

    // Changing --custom WITHOUT --force-full-refresh MUST fail immediately and NOT invoke VEP.
    let err = store.fail(
        "annotate",
        &[
            "--vep",
            &vep,
            "--fields",
            "SCORE",
            "--text-fields",
            "NOTE",
            "--",
            "--cache",
            "--custom",
            &second_custom,
        ],
    );
    assert!(
        err.contains("--force-full-refresh") && err.contains("VEP arguments changed"),
        "expected actionable silent-refresh refusal, got: {err}"
    );
    let invocations_after_refusal = fs::read_to_string(&log_file).unwrap().lines().count();
    assert_eq!(
        invocations_after_refusal, 1,
        "VEP must not be invoked when silent full-refresh is refused"
    );

    // Passing --force-full-refresh explicitly rebuilds all alleles cleanly.
    let r2 = store.run(
        "annotate",
        &[
            "--vep",
            &vep,
            "--force-full-refresh",
            "--fields",
            "SCORE",
            "--text-fields",
            "NOTE",
            "--",
            "--cache",
            "--custom",
            &second_custom,
        ],
    );
    assert_eq!(r2["vep_alleles_sent"], 1);
    assert_eq!(r2["vep_retained_alleles"], 0);
    let invocations_after_force = fs::read_to_string(&log_file).unwrap().lines().count();
    assert_eq!(invocations_after_force, 2);
}

#[cfg(unix)]
#[test]
fn vep_preflight_fails_before_spooling_on_missing_custom_index_or_plugin() {
    let store = Store::init(&["--plaintext"]);
    let vcf1 = store.write("c1.vcf", cohort1_vcf());
    store.run("ingest", &["--input", &vcf1, "--subject-id", "1"]);

    let sentinel = store.path("vep_was_started.flag");
    let vep = store.write("sentinel_vep.sh", &format!("#!/bin/sh\ntouch {sentinel}\n"));
    make_executable(&vep);

    // 1. Existing --custom .vcf.gz WITHOUT .tbi or .csi must fail before starting VEP.
    let unindexed = store.write("unindexed.vcf.gz", "fake_bgz");
    let spec_unindexed = format!("{unindexed},NoIdx,vcf,exact,0,AF");
    let err = store.fail(
        "annotate",
        &["--vep", &vep, "--", "--custom", &spec_unindexed],
    );
    assert!(
        err.contains(".tbi") && err.contains(".csi"),
        "expected missing tabix/CSI index error, got: {err}"
    );
    assert!(!PathBuf::from(&sentinel).exists());

    // 2. Missing --custom file must fail before starting VEP.
    let missing_custom = store.path("does_not_exist.vcf.gz");
    let spec_missing = format!("{missing_custom},Missing,vcf,exact,0,AF");
    let err = store.fail(
        "annotate",
        &["--vep", &vep, "--", "--custom", &spec_missing],
    );
    assert!(
        err.contains("--custom") && err.contains("does not exist"),
        "expected missing --custom file error, got: {err}"
    );
    assert!(!PathBuf::from(&sentinel).exists());

    // 3. Missing --plugin data path must fail before starting VEP.
    let missing_plugin_data = store.path("missing_dbnsfp.txt.gz");
    let plugin_spec = format!("dbNSFP,{missing_plugin_data},REVEL_score");
    let err = store.fail("annotate", &["--vep", &vep, "--", "--plugin", &plugin_spec]);
    assert!(
        err.contains("--plugin") && err.contains("dbNSFP"),
        "expected missing --plugin path error, got: {err}"
    );
    assert!(!PathBuf::from(&sentinel).exists());

    // 4. Missing --dir_plugins directory must fail before starting VEP.
    let missing_dir = store.path("no_such_plugins_dir");
    let err = store.fail(
        "annotate",
        &["--vep", &vep, "--", "--dir_plugins", &missing_dir],
    );
    assert!(
        err.contains("--dir_plugins"),
        "expected missing --dir_plugins error, got: {err}"
    );
    assert!(!PathBuf::from(&sentinel).exists());
}

#[cfg(unix)]
#[test]
fn vep_preflight_handles_loftee_colon_chr_template_and_skip_preflight() {
    let store = Store::init(&["--plaintext"]);
    let vcf1 = store.write("c1.vcf", cohort1_vcf());
    store.run("ingest", &["--input", &vcf1, "--subject-id", "1"]);

    let sentinel = store.path("vep_loftee_started.flag");
    let vep = store.write(
        "sentinel_loftee.sh",
        &format!("#!/bin/sh\ntouch {sentinel}\n"),
    );
    make_executable(&vep);

    // 1. LOFTEE colon syntax (`loftee_path:/missing/dir`) must extract the path and fail.
    let missing_loftee = store.path("missing_loftee_dir");
    let loftee_bad = format!("LoF,loftee_path:{missing_loftee},human_ancestor_fa:false");
    let err = store.fail("annotate", &["--vep", &vep, "--", "--plugin", &loftee_bad]);
    assert!(
        err.contains("--plugin LoF") && err.contains("missing_loftee_dir"),
        "expected LOFTEE colon-path error, got: {err}"
    );
    assert!(!PathBuf::from(&sentinel).exists());

    // 2. Valid LOFTEE colon path + `###CHR###` template custom path pass pre-flight cleanly.
    let loftee_dir = PathBuf::from(store.path("loftee_ok"));
    fs::create_dir_all(&loftee_dir).unwrap();
    let loftee_good = format!(
        "LoF,loftee_path:{},human_ancestor_fa:false",
        loftee_dir.display()
    );
    let chr_template = "/nonexistent/gnomad.chr###CHR###.vcf.gz,gnomAD,vcf,exact,0,AF";
    let log_file = store.path("preflight_ok.log");
    let ok_vep = mock_vep_script(&store, "ok_vep.sh", &log_file);
    let r_ok = store.run(
        "annotate",
        &[
            "--name",
            "preflight_ok",
            "--vep",
            &ok_vep,
            "--fields",
            "SCORE",
            "--text-fields",
            "NOTE",
            "--",
            "--plugin",
            &loftee_good,
            "--custom",
            chr_template,
        ],
    );
    assert_eq!(r_ok["vep_alleles_sent"], 1);

    // 3. `--skip-preflight` bypasses container-only paths not visible on the host.
    let r_skip = store.run(
        "annotate",
        &[
            "--name",
            "container_skip",
            "--vep",
            &ok_vep,
            "--skip-preflight",
            "--fields",
            "SCORE",
            "--text-fields",
            "NOTE",
            "--",
            "--custom",
            "/container_only/data.vcf.gz,Cont,vcf,exact,0,AF",
            "--plugin",
            "LoF,loftee_path:/container_only/loftee",
        ],
    );
    assert_eq!(r_skip["vep_alleles_sent"], 1);
}

#[cfg(unix)]
#[test]
fn incremental_vep_works_after_annotate_merge_preserving_merged_columns() {
    let store = Store::init(&["--plaintext"]);
    let vcf1 = store.write("c1.vcf", cohort1_vcf());
    store.run("ingest", &["--input", &vcf1, "--subject-id", "1"]);

    let log_file = store.path("vep_merge.log");
    let vep = mock_vep_script(&store, "mock_vep.sh", &log_file);

    // 1. Initial VEP annotation on Cohort 1 (chr1:100 A>G).
    let r1 = store.run(
        "annotate",
        &[
            "--vep",
            &vep,
            "--fields",
            "SCORE",
            "--text-fields",
            "NOTE",
            "--",
            "--cache",
        ],
    );
    assert_eq!(r1["vep_alleles_sent"], 1);

    // 2. Attach external columns via `annotate --merge`.
    let ext_tsv = store.write(
        "ext.tsv",
        "CHROM\tPOS\tREF\tALT\tEXT_SCORE\tEXT_TIER\n\
         chr1\t100\tA\tG\t9.25\tTIER1\n",
    );
    let m1 = store.run(
        "annotate",
        &[
            "--merge",
            "--input",
            &ext_tsv,
            "--fields",
            "EXT_SCORE",
            "--text-fields",
            "EXT_TIER",
        ],
    );
    assert_eq!(m1["alleles_matched"], 1);

    // 3. Append Cohort 2 (chr1:200 C>T).
    let vcf2 = store.write("c2.vcf", cohort2_vcf());
    store.run("ingest", &["--input", &vcf2, "--subject-id", "2"]);

    // 4. Incremental `--vep` (same args, NO `--force-full-refresh`) MUST succeed,
    //    send ONLY the 1 new allele, and preserve EXT_SCORE + EXT_TIER on allele 1!
    let r2 = store.run(
        "annotate",
        &[
            "--vep",
            &vep,
            "--fields",
            "SCORE",
            "--text-fields",
            "NOTE",
            "--",
            "--cache",
        ],
    );
    assert_eq!(
        r2["vep_alleles_sent"], 1,
        "only new allele should be sent: {r2}"
    );
    assert_eq!(
        r2["vep_retained_alleles"], 1,
        "existing allele should be retained: {r2}"
    );
    assert_eq!(r2["alleles_annotated"], 2);

    // 5. Verify via `query --mode summary --annotation default`:
    //    - chr1:100 keeps SCORE=1.5, EXT_SCORE=9.25, NOTE=note_one, EXT_TIER=TIER1
    //    - chr1:200 has SCORE=2.5, EXT_SCORE=NA, NOTE=note_two, EXT_TIER=.
    let out = store.path("summary.tsv");
    store.run(
        "query",
        &[
            "--mode",
            "summary",
            "--annotation",
            "default",
            "--out",
            &out,
        ],
    );
    let text = fs::read_to_string(&out).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 3, "header + 2 variants expected:\n{text}");
    assert!(
        lines[0].contains("EXT_SCORE") && lines[0].contains("EXT_TIER"),
        "merged columns missing from header: {}",
        lines[0]
    );
    let row_100 = lines.iter().find(|l| l.contains("\t100\t")).unwrap();
    assert!(
        row_100.contains("1.5")
            && row_100.contains("9.25")
            && row_100.contains("note_one")
            && row_100.contains("TIER1"),
        "allele 100 lost preserved merged columns: {row_100}"
    );
    let row_200 = lines.iter().find(|l| l.contains("\t200\t")).unwrap();
    assert!(
        row_200.contains("2.5") && row_200.contains("note_two") && row_200.contains("\tNA\t"),
        "allele 200 missing new VEP annotation or expected NA for unmerged column: {row_200}"
    );
}

/// Builds a minimal valid uncompressed bigWig file with a `totalSummary` section recording
/// all-zero depth (`min=0, max=0, mean=0`).
fn write_all_zero_bigwig(path: &str) {
    let mut bytes = Vec::new();
    // 64-byte bigWig header
    let summary_offset: u64 = 64;
    let chrom_tree_offset: u64 = 104;
    let data_offset: u64 = 104 + 32 + 4 + 16; // 156
    let data_section_len: u64 = 24 + 12; // 36 (1 bedGraph item)
    let index_offset: u64 = data_offset + 4 + data_section_len; // 196
    bytes.extend_from_slice(&0x888F_FC26_u32.to_le_bytes()); // magic
    bytes.extend_from_slice(&4_u16.to_le_bytes()); // version
    bytes.extend_from_slice(&0_u16.to_le_bytes()); // zoomLevels
    bytes.extend_from_slice(&chrom_tree_offset.to_le_bytes()); // chromTreeOffset
    bytes.extend_from_slice(&data_offset.to_le_bytes()); // fullDataOffset
    bytes.extend_from_slice(&index_offset.to_le_bytes()); // fullIndexOffset
    bytes.extend_from_slice(&0_u16.to_le_bytes()); // fieldCount
    bytes.extend_from_slice(&0_u16.to_le_bytes()); // definedFieldCount
    bytes.extend_from_slice(&0_u64.to_le_bytes()); // autoSqlOffset
    bytes.extend_from_slice(&summary_offset.to_le_bytes()); // totalSummaryOffset
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // uncompressBufSize (0 = uncompressed)
    bytes.extend_from_slice(&0_u64.to_le_bytes()); // reserved
    assert_eq!(bytes.len(), 64);

    // 40-byte totalSummary at offset 64: bases=1000, min=0.0, max=0.0, sum=0.0, sumSq=0.0
    bytes.extend_from_slice(&1000_u64.to_le_bytes());
    bytes.extend_from_slice(&0.0_f64.to_bits().to_le_bytes());
    bytes.extend_from_slice(&0.0_f64.to_bits().to_le_bytes());
    bytes.extend_from_slice(&0.0_f64.to_bits().to_le_bytes());
    bytes.extend_from_slice(&0.0_f64.to_bits().to_le_bytes());
    assert_eq!(bytes.len(), 104);

    // 32-byte chrom B+ tree header at offset 104
    bytes.extend_from_slice(&0x78CA_8C91_u32.to_le_bytes()); // magic
    bytes.extend_from_slice(&1_u32.to_le_bytes()); // blockSize
    bytes.extend_from_slice(&8_u32.to_le_bytes()); // keySize
    bytes.extend_from_slice(&8_u32.to_le_bytes()); // valSize
    bytes.extend_from_slice(&1_u64.to_le_bytes()); // itemCount
    bytes.extend_from_slice(&0_u64.to_le_bytes()); // reserved
    // Leaf node (4-byte header + 16-byte item)
    bytes.push(1); // isLeaf
    bytes.push(0); // reserved
    bytes.extend_from_slice(&1_u16.to_le_bytes()); // count
    bytes.extend_from_slice(b"chr1\0\0\0\0"); // key (8 bytes)
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // chromId = 0
    bytes.extend_from_slice(&1_000_000_u32.to_le_bytes()); // chromSize
    assert_eq!(bytes.len(), usize::try_from(data_offset).unwrap());

    // Data count (4 bytes) + 1 uncompressed bedGraph section (24 + 12 bytes)
    bytes.extend_from_slice(&1_u32.to_le_bytes());
    let block_offset = u64::try_from(bytes.len()).unwrap();
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // chromId
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // chromStart
    bytes.extend_from_slice(&1000_u32.to_le_bytes()); // chromEnd
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // itemStep
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // itemSpan
    bytes.push(1); // type = bedGraph
    bytes.push(0); // reserved
    bytes.extend_from_slice(&1_u16.to_le_bytes()); // itemCount = 1
    // 12-byte bedGraph item: [0, 1000) -> 0.0
    bytes.extend_from_slice(&0_u32.to_le_bytes());
    bytes.extend_from_slice(&1000_u32.to_le_bytes());
    bytes.extend_from_slice(&0.0_f32.to_bits().to_le_bytes());
    assert_eq!(bytes.len(), usize::try_from(index_offset).unwrap());

    // 48-byte R-tree index header at index_offset
    bytes.extend_from_slice(&0x2468_ACE0_u32.to_le_bytes()); // magic
    bytes.extend_from_slice(&1_u32.to_le_bytes()); // blockSize
    bytes.extend_from_slice(&1_u64.to_le_bytes()); // nItems
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // startChromIx
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // startBase
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // endChromIx
    bytes.extend_from_slice(&1000_u32.to_le_bytes()); // endBase
    bytes.extend_from_slice(&index_offset.to_le_bytes()); // endFileOffset
    bytes.extend_from_slice(&1_u32.to_le_bytes()); // itemsPerSlot
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // reserved
    // Leaf node (4-byte header + 32-byte item)
    bytes.push(1); // isLeaf
    bytes.push(0); // reserved
    bytes.extend_from_slice(&1_u16.to_le_bytes()); // count
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // startChromIx
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // startBase
    bytes.extend_from_slice(&0_u32.to_le_bytes()); // endChromIx
    bytes.extend_from_slice(&1000_u32.to_le_bytes()); // endBase
    bytes.extend_from_slice(&block_offset.to_le_bytes()); // dataOffset
    bytes.extend_from_slice(&data_section_len.to_le_bytes()); // dataSize

    fs::write(path, bytes).unwrap();
}

#[test]
fn coverage_bigwig_failure_reports_sample_path_and_summary_stats() {
    let store = Store::init(&["--plaintext"]);
    let vcf1 = store.write("c1.vcf", cohort1_vcf());
    store.run("ingest", &["--input", &vcf1, "--subject-id", "1"]);

    // 1. All-zero bigWig fails with sample name, path, and min=0, max=0, mean=0.
    let zero_bw = store.path("all_zero.bw");
    write_all_zero_bigwig(&zero_bw);
    let err = store.fail(
        "coverage",
        &["--sample", "S1", "--input", &zero_bw, "--levels", "10"],
    );
    assert!(
        err.contains("S1")
            && err.contains("all_zero.bw")
            && err.contains("no base reaches a depth of 10")
            && err.contains("min=0.0000")
            && err.contains("max=0.0000")
            && err.contains("mean=0.0000"),
        "expected sample, path, and bigWig summary stats in error, got: {err}"
    );

    // 2. Real pyBigWig fixture with impossible threshold reports non-zero summary stats.
    let fixture_bw = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/bigwig/depth.bw")
        .to_string_lossy()
        .into_owned();
    let err2 = store.fail(
        "coverage",
        &[
            "--sample",
            "S1",
            "--input",
            &fixture_bw,
            "--levels",
            "99999",
        ],
    );
    assert!(
        err2.contains("S1")
            && err2.contains("depth.bw")
            && err2.contains("no base reaches a depth of 99999")
            && err2.contains("bigWig summary:")
            && err2.contains("min=")
            && err2.contains("max=")
            && err2.contains("mean="),
        "expected sample, path, and bigWig summary stats in error, got: {err2}"
    );
}

#[cfg(unix)]
#[test]
fn a_killed_annotate_leaves_neither_its_sites_nor_vep() {
    let store = Store::init(&["--plaintext"]);
    let vcf1 = store.write("c1.vcf", cohort1_vcf());
    store.run("ingest", &["--input", &vcf1, "--subject-id", "1"]);
    let pid_file = PathBuf::from(store.path("vep.pid"));
    let script = format!(
        "#!/bin/sh\necho $$ > {0}.new; mv {0}.new {0}; exec sleep 300\n",
        pid_file.display()
    );
    let vep = store.write("slow_vep.sh", &script);
    make_executable(&vep);
    let temp = store.path("temp");
    fs::create_dir(&temp).unwrap();
    let wait_until = |what: &str, done: &dyn Fn() -> bool| {
        for _ in 0..200 {
            if done() {
                return;
            }
            std::thread::sleep(Duration::from_millis(50));
        }
        panic!("{what}");
    };
    for signal in ["-INT", "-TERM", "-KILL"] {
        let mut command = store.command("annotate", &["--vep", &vep, "--fields", "SCORE"]);
        let mut annotate = command.env("TMPDIR", &temp).spawn().unwrap();
        wait_until("VEP did not start", &|| pid_file.exists());
        assert_eq!(fs::read_dir(&temp).unwrap().count(), 1, "the sites");
        let pid = fs::read_to_string(&pid_file).unwrap();
        let kill = |args: &[&str]| {
            let mut kill = Command::new("kill");
            kill.args(args).stderr(Stdio::null());
            kill.status().unwrap().success()
        };
        assert!(kill(&[signal, &annotate.id().to_string()]));
        annotate.wait().unwrap();
        wait_until(&format!("{signal}: the sites are left"), &|| {
            fs::read_dir(&temp).unwrap().count() == 0
        });
        wait_until(&format!("{signal}: VEP still runs"), &|| {
            !kill(&["-0", pid.trim()])
        });
        fs::remove_file(&pid_file).unwrap();
    }
}

#[cfg(unix)]
#[test]
fn the_warning_on_alleles_without_annotation_says_how_to_send_them_again() {
    let store = Store::init(&["--plaintext"]);
    let more = cohort1_vcf().replace("0/1\n", "0/1\nchr1\t300\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n");
    let vcf = store.write("c1.vcf", &more);
    store.run("ingest", &["--input", &vcf, "--subject-id", "1"]);
    let vep = mock_vep_script(&store, "vep.sh", &store.path("vep.log"));
    let out = store.output("annotate", &["--vep", &vep, "--fields", "SCORE"]);
    let text = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{text}");
    assert!(text.contains("1 of 2 alleles"), "{text}");
    assert!(text.contains("unless with --force-full-refresh"), "{text}");
}
