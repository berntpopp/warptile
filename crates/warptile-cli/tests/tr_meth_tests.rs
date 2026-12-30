//! Integration tests for #33 long-read clinical tier:
//! * `warptile tr` (`TRGT`, `ExpansionHunter` `ADSP`, `GangSTR`, per-motif/recessive thresholds,
//!   FMR1 premutation/full, encrypted `0600` shards, GDPR erasure, 1-based inclusive `--region`)
//! * `warptile meth` (haplotype-resolved `bedMethyl` `modkit`/`pb-CpG-tools` `5mC`/`5hmC`,
//!   shared-CpG Fisher exact ASM, sex-matched `chrX` epi-outliers, contig replace, GDPR erasure)
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::similar_names
)]

mod common;

use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;

use common::{Store, warptile};
use flate2::Compression;
use flate2::write::GzEncoder;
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

fn register_samples(store: &Store, names: &[(&str, &str)]) {
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr4,length=190214555>\n\
         ##contig=<ID=chr9,length=138394717>\n\
         ##contig=<ID=chr15,length=101991189>\n\
         ##contig=<ID=chrX,length=156040895>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for (name, _) in names {
        vcf.push('\t');
        vcf.push_str(name);
    }
    vcf.push_str("\nchr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT");
    for _ in names {
        vcf.push_str("\t0/1");
    }
    vcf.push('\n');
    let mut sex_tsv = String::from("sample\tsubject_id\tsex\n");
    for (idx, (name, sex)) in names.iter().enumerate() {
        let _ = writeln!(sex_tsv, "{name}\t{}\t{sex}", idx + 1);
    }
    let vcf_path = store.write("seed.vcf", &vcf);
    let sex_path = store.write("seed.sex", &sex_tsv);
    store.run("ingest", &["--input", &vcf_path, "--samples", &sex_path]);
}

const TRGT_VCF: &str = "\
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCTRL1\tCTRL2\tCTRL3\tCTRL4\tCTRL5\tPROBAND
chrX\t147912051\t.\tCGG\t<STR30>,<STR280>\t.\tPASS\tTRID=FMR1_CGG;END=147912110;MOTIFS=CGG\tGT:AL:MC:SD:AM\t1|1:90,93:30,31:18,16:0.08,0.09\t1|1:87,90:29,30:14,15:0.09,0.07\t1|1:90,96:30,32:20,19:0.11,0.12\t1|1:93,93:31,31:17,15:0.10,0.09\t1|1:90,540:30,180:16,14:0.08,0.11\t1|2:90,840:30,280:15,12:0.10,0.94
chr4\t3074877\t.\tCAG\t<STR30>,<STR48>\t.\tPASS\tTRID=HTT;END=3074933;MOTIFS=CAG,CCG\tGT:AL:MC:SD:AM\t1|1:120,120:30_10,30_10:22,20:0.15,0.14\t1|1:114,120:28_10,30_10:19,18:0.13,0.15\t1|1:120,120:30_10,30_10:21,20:0.14,0.16\t1|1:117,120:29_10,30_10:18,17:0.12,0.13\t1|1:120,120:30_10,30_10:20,19:0.14,0.14\t1|2:120,174:30_10,48_10:18,16:0.15,0.18
chr4\t3074950\t.\tCCG\t<STR50>\t.\tPASS\tTRID=HTT_CCG;END=3074990;MOTIFS=CCG\tGT:AL:MC:SD:AM\t1|1:150,150:50,50:15,15:0.1,0.1\t1|1:150,150:50,50:15,15:0.1,0.1\t1|1:150,150:50,50:15,15:0.1,0.1\t1|1:150,150:50,50:15,15:0.1,0.1\t1|1:150,150:50,50:15,15:0.1,0.1\t1|1:150,150:50,50:15,15:0.1,0.1
chr4\t39350045\t.\tAAAAG\t<STR500>\t.\tPASS\tTRID=RFC1;END=39350100;MOTIFS=AAAAG,AAGGG\tGT:AL:MC:SD:AM\t1|1:2500,2500:500_0,500_0:15,15:0.1,0.1\t1|1:50,2500:10_0,0_500:15,15:0.1,0.1\t1|1:50,50:10_0,10_0:15,15:0.1,0.1\t1|1:50,50:10_0,10_0:15,15:0.1,0.1\t1|1:50,50:10_0,10_0:15,15:0.1,0.1\t1|1:2500,2500:0_500,0_500:15,15:0.1,0.1
";

const EH_AND_GANGSTR_VCF: &str = "\
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCTRL1\tCTRL2\tCTRL3\tPROBAND
chr9\t27573529\t.\tGGGGCC\t<STR8>,<STR120>\t.\tPASS\tVARID=C9orf72_GGGGCC;END=27573546;RU=GGGGCC\tGT:REPCN:ADSP\t1/1:8/8:12/14\t1/1:7/9:11/12\t1/1:8/10:15/14\t1/2:8/120:14/11
chr1\t50000\t.\tCAG\t<STR12>\t.\tPASS\tEND=50036;RU=CAG\tGT:REPCN\t1/1:12/12\t1/1:12/12\t1/1:12/12\t1/1:12/12
";

#[test]
fn trgt_per_motif_recessive_premutation_gangstr_and_region_contract() {
    let store = Store::init(&["--plaintext"]);
    let store_path = store.path("store");
    register_samples(
        &store,
        &[
            ("CTRL1", "F"),
            ("CTRL2", "F"),
            ("CTRL3", "F"),
            ("CTRL4", "F"),
            ("CTRL5", "F"),
            ("PROBAND", "F"),
        ],
    );

    let trgt_path = store.write("cohort.trgt.vcf", TRGT_VCF);
    let eh_gz_path = store.path("cohort.eh.vcf.gz");
    let mut enc = GzEncoder::new(Vec::new(), Compression::default());
    enc.write_all(EH_AND_GANGSTR_VCF.as_bytes()).unwrap();
    fs::write(&eh_gz_path, enc.finish().unwrap()).unwrap();

    let s1 = run_json(&[
        "tr",
        "ingest",
        "--store",
        &store_path,
        "--plaintext",
        "--input",
        &trgt_path,
    ]);
    assert_eq!(s1["ingested_loci"], 4);
    let s2 = run_json(&[
        "tr",
        "ingest",
        "--store",
        &store_path,
        "--plaintext",
        "--input",
        &eh_gz_path,
    ]);
    assert_eq!(s2["total_loci"], 6);

    // Pathogenic query: FMR1 (280), HTT (48 CAG), RFC1 (hom 500 AAGGG), C9orf72 (120) -> ONLY PROBAND!
    // Must NOT flag CTRL1..CTRL5 HTT (30 CAG + 10 CCG = 30), HTT_CCG, RFC1 benign AAAAG (CTRL1),
    // RFC1 het carrier AAGGG (CTRL2), or FMR1 premutation (CTRL5 = 180).
    let out_tsv = store.path("tr_outliers.tsv");
    let q = run_json(&[
        "tr",
        "query",
        "--store",
        &store_path,
        "--plaintext",
        "--pathogenic-only",
        "--min-sd",
        "10",
        "--out",
        &out_tsv,
    ]);
    assert_eq!(q["hits"], 4, "{}", fs::read_to_string(&out_tsv).unwrap());
    let text = fs::read_to_string(&out_tsv).unwrap();
    for row in text.lines().skip(1) {
        let cols: Vec<&str> = row.split('\t').collect();
        assert_eq!(cols[5], "PROBAND", "{text}");
        assert_eq!(cols[18], "pathogenic", "{text}");
        assert_eq!(cols[19], "yes", "{text}");
    }

    // Verify FMR1 premutation (CTRL5=180) and RFC1 recessive carrier (CTRL2 het AAGGG=500).
    let all_tsv = store.path("tr_all.tsv");
    run_json(&[
        "tr",
        "query",
        "--store",
        &store_path,
        "--plaintext",
        "--out",
        &all_tsv,
    ]);
    let all_text = fs::read_to_string(&all_tsv).unwrap();
    assert!(
        all_text.lines().any(|l| l.starts_with("FMR1_CGG\t")
            && l.contains("\tCTRL5\t")
            && l.contains("\tpremutation\tno")),
        "CTRL5 FMR1 180 must be premutation: {all_text}"
    );
    assert!(
        all_text.lines().any(|l| l.starts_with("RFC1\t")
            && l.contains("\tCTRL2\t")
            && l.contains("\tcarrier\tno")),
        "CTRL2 RFC1 het AAGGG must be carrier: {all_text}"
    );
    assert!(
        all_text.lines().any(|l| l.starts_with("RFC1\t")
            && l.contains("\tCTRL1\t")
            && l.contains("\tbenign\tno")),
        "CTRL1 RFC1 benign AAAAG=500 must be benign: {all_text}"
    );
    assert!(
        all_text.contains("chr1:49999-50036:CAG"),
        "GangSTR without TRID must use coordinate+motif fallback: {all_text}"
    );

    // A-H9: 1-based inclusive `--region` boundary check on FMR1 (0-based [147912050, 147912110)).
    let reg_tsv = store.path("tr_region.tsv");
    let qr = run_json(&[
        "tr",
        "query",
        "--store",
        &store_path,
        "--plaintext",
        "--region",
        "chrX:147912051-147912051",
        "--min-units",
        "200",
        "--out",
        &reg_tsv,
    ]);
    assert_eq!(qr["hits"], 1);

    // A-M8: unknown sample must fail closed on ingest AND query.
    let bad_vcf = store.write(
        "bad.vcf",
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tUNKNOWN_PERSON\n\
         chrX\t100\t.\tCGG\t<STR30>\t.\tPASS\tTRID=X;END=130;MOTIFS=CGG\tGT:AL\t1|1:90,90\n",
    );
    let bad_out = warptile(&[
        "tr",
        "ingest",
        "--store",
        &store_path,
        "--plaintext",
        "--input",
        &bad_vcf,
    ]);
    assert!(!bad_out.status.success());
    let err = String::from_utf8_lossy(&bad_out.stderr);
    assert!(err.contains("UNKNOWN_PERSON"), "{err}");

    let bad_q = warptile(&[
        "tr",
        "query",
        "--store",
        &store_path,
        "--plaintext",
        "--samples",
        "GHOST_SAMPLE",
        "--out",
        &store.path("ghost.tsv"),
    ]);
    assert!(!bad_q.status.success());

    // Contig alias ingest (`X` instead of `chrX`) queried via `--region chrX:...`.
    let alias_vcf = store.write(
        "alias.vcf",
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\n\
         X\t67545317\t.\tCAG\t<STR45>\t.\tPASS\tTRID=AR;END=67545385;MOTIFS=CAG\tGT:AL:MC\t1|2:66,135:22,45\n",
    );
    run_json(&[
        "tr",
        "ingest",
        "--store",
        &store_path,
        "--plaintext",
        "--input",
        &alias_vcf,
    ]);
    let ar_tsv = store.path("ar_alias.tsv");
    let qr_ar = run_json(&[
        "tr",
        "query",
        "--store",
        &store_path,
        "--plaintext",
        "--region",
        "chrX:67545300-67545400",
        "--out",
        &ar_tsv,
    ]);
    assert_eq!(qr_ar["hits"], 1);
    let ar_text = fs::read_to_string(&ar_tsv).unwrap();
    // PROBAND is female (XX), heterozygous for AR (22/45) -> X-linked recessive `carrier`, NOT pathogenic!
    assert!(
        ar_text.contains("AR\tchrX\t") && ar_text.contains("\tcarrier\tno"),
        "{ar_text}"
    );
}

#[test]
fn bedmethyl_fisher_asm_encrypted_0600_shards_and_gdpr_erasure() {
    // Default encrypted store (NO `--plaintext`!) to test A-B6 encryption + 0600 + GDPR erasure!
    let store = Store::init(&[]);
    let store_path = store.path("store");
    register_samples(
        &store,
        &[
            ("PROBAND", "F"),
            ("CTRL1", "F"),
            ("CTRL2", "F"),
            ("CTRL3", "F"),
            ("CTRL4", "F"),
            ("MALE1", "M"),
        ],
    );

    // 3 shared CpGs at SNRPN (strong ASM) + 1 weak CpG (3/5 vs 1/5 reads) on chr1 (must NOT flag ASM).
    let hp1 = "\
chr15 25200100 25200101 m,CG,0 24 + 25200100 25200101 255,0,0 24 95.83 23 1 0 0 0 0 0
chr15\t25200120\t25200121\tm\t20\t+\t25200120\t25200121\t255,0,0\t20\t90.00\t18\t2\t0\t0\t0\t0\t0
chr15\t25200140\t25200141\tm\t20\t+\t25200140\t25200141\t255,0,0\t20\t95.00\t19\t1\t0\t0\t0\t0\t0
chr15\t25200120\t25200121\th,CG,0\t20\t+\t25200120\t25200121\t255,0,0\t20\t25.00\t5\t15\t0\t0\t0\t0\t0
chr1\t50010\t50011\tm\t5\t+\t50010\t50011\t0,0,0\t5\t60.00\t3\t2\t0\t0\t0\t0\t0
chrX\t147912010\t147912011\tm\t22\t+\t147912010\t147912011\t255,0,0\t22\t90.91\t20\t2\t0\t0\t0\t0\t0
";
    let hp2 = "\
chr15\t25200100\t25200101\tm\t22\t+\t25200100\t25200101\t255,0,0\t22\t4.55\t1\t21\t0\t0\t0\t0\t0
chr15\t25200120\t25200121\tm\t18\t+\t25200120\t25200121\t255,0,0\t18\t5.56\t1\t17\t0\t0\t0\t0\t0
chr15\t25200140\t25200141\tm\t20\t+\t25200140\t25200141\t255,0,0\t20\t5.00\t1\t19\t0\t0\t0\t0\t0
chr1\t50010\t50011\tm\t5\t+\t50010\t50011\t0,0,0\t5\t20.00\t1\t4\t0\t0\t0\t0\t0
chrX\t147912010\t147912011\tm\t20\t+\t147912010\t147912011\t255,0,0\t20\t85.00\t17\t3\t0\t0\t0\t0\t0
";
    // 9-col pb-CpG-tools format for controls.
    let ctrl_pb =
        |pct: &str| format!("chrX\t147912010\t147912011\t{pct}\tcombined\t25\t2\t23\t0.1\n");

    let p1 = store.write("p.hp1.bed", hp1);
    let p2 = store.write("p.hp2.bed", hp2);
    let tr_vcf = store.write(
        "enc.tr.vcf",
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\tCTRL1\n\
         chrX\t147912051\t.\tCGG\t<STR30>,<STR280>\t.\tPASS\tTRID=FMR1_CGG;END=147912110;MOTIFS=CGG\tGT:AL:MC:SD\t1|2:90,840:30,280:15,12\t1|1:90,90:30,30:15,15\n",
    );
    let tr_ing = run_json(&["tr", "ingest", "--store", &store_path, "--input", &tr_vcf]);
    assert_eq!(tr_ing["encrypted"], true);

    let m_ing = run_json(&[
        "meth",
        "ingest",
        "--store",
        &store_path,
        "--input",
        &p1,
        "--sample",
        "PROBAND",
        "--haplotype",
        "hap1",
    ]);
    assert_eq!(m_ing["encrypted"], true);
    run_json(&[
        "meth",
        "ingest",
        "--store",
        &store_path,
        "--input",
        &p2,
        "--sample",
        "PROBAND",
        "--haplotype",
        "hap2",
    ]);
    for (name, pct) in [
        ("CTRL1", "8.0"),
        ("CTRL2", "10.0"),
        ("CTRL3", "9.0"),
        ("CTRL4", "11.0"),
    ] {
        let cp = store.write(&format!("{name}.bed"), &ctrl_pb(pct));
        run_json(&[
            "meth",
            "ingest",
            "--store",
            &store_path,
            "--input",
            &cp,
            "--sample",
            name,
            "--haplotype",
            "unphased",
        ]);
    }

    // A-B6 + H8: verify encrypted `0600` shard files (with per-(contig,subject) `c*_s*.wmeth`
    // naming) contain NO plaintext `PROBAND` string.
    for sub in ["tr", "meth"] {
        let dir = std::path::PathBuf::from(&store_path)
            .join("warptile_meta")
            .join(sub);
        let files: Vec<_> = fs::read_dir(&dir)
            .unwrap()
            .map(|e| e.unwrap().path())
            .collect();
        assert!(!files.is_empty(), "expected shards in {}", dir.display());
        if sub == "meth" {
            let v2_files: Vec<_> = files
                .iter()
                .filter(|f| f.file_name().unwrap().to_str().unwrap() != "c0.wmeth")
                .collect();
            assert!(
                !v2_files.is_empty(),
                "expected s<sid>.wmeth files: {files:?}"
            );
            assert!(
                v2_files
                    .iter()
                    .all(|f| f.file_name().unwrap().to_str().unwrap().starts_with('s')),
                "meth shards must be per-person s<sid>.wmeth: {files:?}"
            );
        }
        for f in files {
            let name = f.file_name().unwrap().to_str().unwrap();
            let bytes = fs::read(&f).unwrap();
            if sub == "tr" {
                assert!(
                    bytes.starts_with(b"WTRG\x02\x00\x00\x00")
                        && (u32::from_le_bytes(bytes[12..16].try_into().unwrap()) & 1) != 0,
                    "TR shard {} must be WTRG v2 per-chunk AEAD encrypted",
                    f.display()
                );
            } else if sub == "meth" {
                assert!(
                    bytes.starts_with(b"WMTH\x02\x00\x00\x00"),
                    "meth file {} must be WMTHv2 (or v2 sentinel)",
                    f.display()
                );
                if name != "c0.wmeth" {
                    let flags = u32::from_le_bytes(bytes[8..12].try_into().unwrap());
                    assert_ne!(
                        flags & 1,
                        0,
                        "WMTHv2 file {} must be encrypted",
                        f.display()
                    );
                }
            } else {
                assert!(
                    bytes.starts_with(b"WTCE\x01\x00\x00\x00"),
                    "shard {} must be envelope-encrypted",
                    f.display()
                );
            }
            assert!(
                !bytes.windows(7).any(|w| w == b"PROBAND"),
                "encrypted shard {} must not contain plaintext sample name",
                f.display()
            );
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt as _;
                let mode = fs::metadata(&f).unwrap().permissions().mode() & 0o777;
                assert_eq!(mode, 0o600, "shard {} must be 0600", f.display());
            }
        }
    }

    // Verify SNRPN ASM=yes, weak chr1 ASM=no, and FMR1 female-matched chrX Z-score > 10.
    let bed = store.write(
        "regions.bed",
        "chr15\t25200000\t25200200\tSNRPN_IC\nchr1\t50000\t50050\tWEAK_ASM\nchrX\t147911950\t147912100\tFMR1_PROM\n",
    );
    let out_5mc = store.path("meth_5mc.tsv");
    let q = run_json(&[
        "meth",
        "query",
        "--store",
        &store_path,
        "--bed",
        &bed,
        "--mod-kind",
        "m5mc",
        "--out",
        &out_5mc,
    ]);
    assert_eq!(q["asm_hits"], 1);
    let tsv = fs::read_to_string(&out_5mc).unwrap();
    let snrpn: Vec<&str> = tsv
        .lines()
        .find(|l| l.starts_with("SNRPN_IC\t"))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(snrpn[14], "yes");
    assert_eq!(snrpn[12], "3");
    let weak: Vec<&str> = tsv
        .lines()
        .find(|l| l.starts_with("WEAK_ASM\t"))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(weak[14], "no", "3/5 vs 1/5 must NOT flag ASM: {weak:?}");
    let fmr1_p: Vec<&str> = tsv
        .lines()
        .find(|l| l.starts_with("FMR1_PROM\t") && l.contains("\tPROBAND\t"))
        .unwrap()
        .split('\t')
        .collect();
    assert!(fmr1_p[15].parse::<f64>().unwrap() > 10.0, "{fmr1_p:?}");

    // Contig alias methylation ingest (`15` instead of `chr15`) replaces/matches `chr15` BED query,
    // and unknown `--samples` fails closed.
    let alias_bed = store.write(
        "ctrl1_alias.bed",
        "15\t25200100\t25200101\t80.0\tcombined\t20\t16\t4\t0.1\n",
    );
    run_json(&[
        "meth",
        "ingest",
        "--store",
        &store_path,
        "--input",
        &alias_bed,
        "--sample",
        "CTRL1",
        "--haplotype",
        "unphased",
    ]);
    let alias_q = store.path("meth_alias.tsv");
    run_json(&[
        "meth",
        "query",
        "--store",
        &store_path,
        "--region",
        "chr15:25200050-25200150",
        "--samples",
        "CTRL1",
        "--out",
        &alias_q,
    ]);
    assert!(
        fs::read_to_string(&alias_q)
            .unwrap()
            .contains("\tchr15\t25200049\t25200150\t5mC\tCTRL1\t1\t")
    );
    let bad_meth_q = warptile(&[
        "meth",
        "query",
        "--store",
        &store_path,
        "--region",
        "chr15:25200050-25200150",
        "--samples",
        "NO_SUCH_SAMPLE",
        "--out",
        &store.path("bad_meth.tsv"),
    ]);
    assert!(!bad_meth_q.status.success());

    // B1 (set-aside retention): give CTRL1 (subject 2) a set-aside callset 99 (`--keep-current`),
    // then delete its active callset 2. CTRL1 is now set-aside only (hidden from queries, NOT in
    // `live_subjects`), yet its TR/meth rows MUST be retained and reappear once CTRL1 is active again!
    let ctrl1_v2_vcf = store.write(
        "ctrl1_v2.vcf",
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCTRL1\nchr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n",
    );
    store.run(
        "ingest",
        &[
            "--input",
            &ctrl1_v2_vcf,
            "--subject-id",
            "2",
            "--callset-id",
            "99",
            "--keep-current",
        ],
    );
    store.run("delete", &["--callset-id", "2"]);
    let hidden_tr = store.path("hidden_tr.tsv");
    run_json(&["tr", "query", "--store", &store_path, "--out", &hidden_tr]);
    assert!(!fs::read_to_string(&hidden_tr).unwrap().contains("CTRL1"));
    store.run("callsets", &["--use", "99"]);
    let restored_tr = store.path("restored_tr.tsv");
    run_json(&["tr", "query", "--store", &store_path, "--out", &restored_tr]);
    assert!(
        fs::read_to_string(&restored_tr)
            .unwrap()
            .contains("\tCTRL1\t"),
        "set-aside subject CTRL1 must retain TR data after restore"
    );
    let restored_meth = store.path("restored_meth.tsv");
    run_json(&[
        "meth",
        "query",
        "--store",
        &store_path,
        "--region",
        "chr15:25200050-25200150",
        "--out",
        &restored_meth,
    ]);
    assert!(
        fs::read_to_string(&restored_meth)
            .unwrap()
            .contains("\tCTRL1\t"),
        "set-aside subject CTRL1 must retain meth data after restore"
    );

    // A-B6 GDPR erasure: crypto-shred PROBAND (subject_id 1) and confirm PROBAND disappears from both `tr` and `meth`.
    store.run("delete", &["--shred-subject", "1"]);
    let post_tr = store.path("post_tr.tsv");
    run_json(&["tr", "query", "--store", &store_path, "--out", &post_tr]);
    assert!(!fs::read_to_string(&post_tr).unwrap().contains("PROBAND"));

    let post_meth = store.path("post_meth.tsv");
    run_json(&[
        "meth",
        "query",
        "--store",
        &store_path,
        "--bed",
        &bed,
        "--out",
        &post_meth,
    ]);
    assert!(!fs::read_to_string(&post_meth).unwrap().contains("PROBAND"));
}
