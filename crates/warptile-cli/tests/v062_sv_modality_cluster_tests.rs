//! End-to-end regression tests for SV modality clustering (`v0.6.2`):
//! - `#87.1`: Non-masking `sv-rd` / `sv-sr` SV modalities coexisting with `srs-wes` SNVs in ONE
//!   store for native SNV+CNV `compound-het`, `diagnose`, and `gene-test`.
//! - `#87.2`: Deterministic ingest-time reciprocal-overlap cohort SV clustering (`--sv-cluster-ro`).
//! - `#86.2`: Bounded `Fact::Star` expansion (`--max-spanning-del-bp`) on giant multi-Mb `<DEL>`s.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::{Command, Output};

use serde_json::Value;

fn warptile(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args(args)
        .output()
        .unwrap()
}

fn run_json(args: &[&str]) -> Value {
    let out = warptile(args);
    assert!(
        out.status.success(),
        "warptile {:?} failed:\nstdout: {}\nstderr: {}",
        args,
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

fn init_store(store: &Path) {
    let out = warptile(&["init", "--store", store.to_str().unwrap(), "--plaintext"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn sv_rd_and_sv_sr_coexist_with_srs_wes_snvs_for_native_compound_het_diagnose_and_gene_test() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("store");
    init_store(&store);
    let store_s = store.to_str().unwrap();

    let samples_tsv = dir.path().join("samples.tsv");
    fs::write(
        &samples_tsv,
        "sample\tsubject_id\tsex\nP1\t1\tF\nP2\t2\tM\nP3\t3\tF\nP4\t4\tM\n",
    )
    .unwrap();
    let samples_s = samples_tsv.to_str().unwrap();

    // 1. Primary SRS-WES SNVs:
    // - P1: het GENEA missense (chr2:50505000 G>A)
    // - P2: hom/hemizygous GENEB missense (chr2:120020000 C>T)
    let snv_vcf = dir.path().join("wes_snvs.vcf");
    fs::write(
        &snv_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr2,length=242193529>
##contig=<ID=chr4,length=190214555>
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\tP3\tP4
chr2\t50505000\t.\tG\tA\t99\tPASS\tCSQ=A|missense_variant|MODERATE|GENEA|ENSG_GENEA\tGT:GQ:DP\t0/1:90:40\t0/0:90:40\t0/0:90:40\t0/0:90:40
chr2\t120020000\t.\tC\tT\t99\tPASS\tCSQ=T|missense_variant|MODERATE|GENEB|ENSG_GENEB\tGT:GQ:DP\t0/0:90:40\t1/1:90:40\t0/0:90:40\t0/0:90:40
",
    )
    .unwrap();
    let snv_s = snv_vcf.to_str().unwrap();

    run_json(&[
        "ingest",
        "--store",
        store_s,
        "--input",
        snv_s,
        "--modality",
        "srs-wes",
        "--samples",
        samples_s,
        "--plaintext",
    ]);

    // Baseline SNV AN/AC before SV overlay ingests.
    let base_an = run_json(&[
        "an",
        "--store",
        store_s,
        "--contig",
        "chr2",
        "--pos",
        "50504999",
        "--plaintext",
    ]);
    assert_eq!(base_an["an_total_with_star"], 8);

    // 2. Read-depth CNV overlay (`--modality sv-rd`, e.g., GATK gCNV) for the SAME subjects:
    // - P1: het GENEA exon duplication (<DUP>) -> trans compound-het candidate with a missense variant
    // - P2: het GENEB <DEL> -> trans compound-het (genotype) unmasking hemizygous C>T
    let sv_rd_vcf = dir.path().join("gcnv.vcf");
    fs::write(
        &sv_rd_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr2,length=242193529>
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SV length\">
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\tP3\tP4
chr2\t50500000\t.\tN\t<DUP>\t99\tPASS\tSVTYPE=DUP;END=50525000;SVLEN=25000;CSQ=duplication|frameshift_variant|HIGH|GENEA|ENSG_GENEA\tGT:GQ\t0/1:90\t0/0:90\t0/0:90\t0/0:90
chr2\t120000000\t.\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=120050000;SVLEN=-50000;CSQ=deletion|transcript_ablation|HIGH|GENEB|ENSG_GENEB\tGT:GQ\t0/0:90\t0/1:90\t0/0:90\t0/0:90
",
    )
    .unwrap();
    let sv_rd_s = sv_rd_vcf.to_str().unwrap();

    run_json(&[
        "ingest",
        "--store",
        store_s,
        "--input",
        sv_rd_s,
        "--modality",
        "sv-rd",
        "--samples",
        samples_s,
        "--plaintext",
    ]);

    // 3. Split-read SV overlay (`--modality sv-sr`, e.g., Manta/Delly2) for the SAME subjects:
    let sv_sr_vcf = dir.path().join("manta.vcf");
    fs::write(
        &sv_sr_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr4,length=190214555>
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SV length\">
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\tP3\tP4
chr4\t60000000\t.\tN\t<INV>\t99\tPASS\tSVTYPE=INV;END=60020000;SVLEN=20000;CSQ=inversion|transcript_ablation|HIGH|GENEH|ENSG_GENEH\tGT:GQ\t0/0:90\t0/0:90\t0/1:90\t0/0:90
",
    )
    .unwrap();
    let sv_sr_s = sv_sr_vcf.to_str().unwrap();

    run_json(&[
        "ingest",
        "--store",
        store_s,
        "--input",
        sv_sr_s,
        "--modality",
        "sv-sr",
        "--samples",
        samples_s,
        "--plaintext",
    ]);

    // Unified VEP annotation across all SNVs + SVs in the store.
    let ann_vcf = dir.path().join("unified_vep.vcf");
    fs::write(
        &ann_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr2,length=242193529>
##contig=<ID=chr4,length=190214555>
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SV length\">
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr2\t50500000\t.\tN\t<DUP>\t99\tPASS\tSVTYPE=DUP;END=50525000;SVLEN=25000;CSQ=duplication|frameshift_variant|HIGH|GENEA|ENSG_GENEA
chr2\t50505000\t.\tG\tA\t99\tPASS\tCSQ=A|missense_variant|MODERATE|GENEA|ENSG_GENEA
chr2\t120000000\t.\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=120050000;SVLEN=-50000;CSQ=deletion|transcript_ablation|HIGH|GENEB|ENSG_GENEB
chr2\t120020000\t.\tC\tT\t99\tPASS\tCSQ=T|missense_variant|MODERATE|GENEB|ENSG_GENEB
chr4\t60000000\t.\tN\t<INV>\t99\tPASS\tSVTYPE=INV;END=60020000;SVLEN=20000;CSQ=inversion|transcript_ablation|HIGH|GENEH|ENSG_GENEH
",
    )
    .unwrap();
    run_json(&[
        "annotate",
        "--store",
        store_s,
        "--input",
        ann_vcf.to_str().unwrap(),
        "--plaintext",
    ]);

    // Duplicate `sv-rd` for the same subjects MUST still be rejected.
    let dup_rd = warptile(&[
        "ingest",
        "--store",
        store_s,
        "--input",
        sv_rd_s,
        "--modality",
        "sv-rd",
        "--samples",
        samples_s,
        "--plaintext",
    ]);
    assert!(
        !dup_rd.status.success(),
        "second active sv-rd callset for same subjects must be rejected"
    );

    // Verify SNV AN/genotypes are 100% unmasked after sv-rd + sv-sr overlays.
    let post_an = run_json(&[
        "an",
        "--store",
        store_s,
        "--contig",
        "chr2",
        "--pos",
        "50504999",
        "--plaintext",
    ]);
    assert_eq!(
        post_an["an_total_with_star"], 8,
        "GENEA SNV AN must remain 8: {post_an}"
    );

    // 4. Native `warptile compound-het` detects BOTH GENEA (<DUP>+missense) and GENEB (<DEL>+hemizygous missense)!
    let ch_out = dir.path().join("comp_het.tsv");
    let ch_pairs = dir.path().join("comp_het_pairs.tsv");
    run_json(&[
        "compound-het",
        "--store",
        store_s,
        "--where",
        "impact >= MODERATE",
        "--out",
        ch_out.to_str().unwrap(),
        "--pairs",
        ch_pairs.to_str().unwrap(),
        "--plaintext",
    ]);
    let ch_text = fs::read_to_string(&ch_out).unwrap();
    let mut rows: BTreeMap<(String, String), Vec<String>> = BTreeMap::new();
    for line in ch_text.lines().skip(1) {
        let cols: Vec<String> = line.split('\t').map(str::to_owned).collect();
        rows.insert((cols[0].clone(), cols[1].clone()), cols);
    }
    assert!(
        rows.contains_key(&("P1".to_owned(), "GENEA".to_owned())),
        "expected P1 GENEA SNV+<DUP> compound-het in:\n{ch_text}"
    );
    assert!(
        rows.contains_key(&("P2".to_owned(), "GENEB".to_owned())),
        "expected P2 GENEB SNV+<DEL> compound-het in:\n{ch_text}"
    );
    let geneb = &rows[&("P2".to_owned(), "GENEB".to_owned())];
    assert_eq!(geneb[6], "trans", "GENEB <DEL>+1/1 missense must be trans");
    assert_eq!(geneb[7], "genotype");

    // 5. Native `warptile diagnose` prioritizes P2's GENEB trans SNV+<DEL> compound-het.
    let diag_out = dir.path().join("diagnose_p2.tsv");
    run_json(&[
        "diagnose",
        "--store",
        store_s,
        "--proband",
        "P2",
        "--out",
        diag_out.to_str().unwrap(),
        "--plaintext",
    ]);
    let diag_text = fs::read_to_string(&diag_out).unwrap();
    assert!(
        diag_text.contains("120020000")
            && diag_text.contains("120000000")
            && diag_text.contains("<DEL>"),
        "expected GENEB <DEL> + SNV in diagnose output:\n{diag_text}"
    );

    // 6. Native `warptile gene-test` scores GENEA, GENEB, and GENEH from the unified store.
    let pheno = dir.path().join("pheno.tsv");
    fs::write(&pheno, "sample\tcase\nP1\t1\nP2\t1\nP3\t0\nP4\t0\n").unwrap();
    let gt_out = dir.path().join("gene_test.tsv");
    run_json(&[
        "gene-test",
        "--store",
        store_s,
        "--phenotypes",
        pheno.to_str().unwrap(),
        "--where",
        "impact >= MODERATE",
        "--max-af",
        "0.5",
        "--out",
        gt_out.to_str().unwrap(),
        "--plaintext",
    ]);
    let gt_text = fs::read_to_string(&gt_out).unwrap();
    assert!(
        gt_text.contains("GENEA") && gt_text.contains("GENEB"),
        "expected GENEA and GENEB in unified gene-test output:\n{gt_text}"
    );

    // 7. Deleting an `sv-rd` callset leaves the `srs-wes` callset of the same subject and its AN.
    run_json(&[
        "delete",
        "--store",
        store_s,
        "--callset-id",
        "5",
        "--plaintext",
    ]);
    let after_del = run_json(&[
        "an",
        "--store",
        store_s,
        "--contig",
        "chr2",
        "--pos",
        "50504999",
        "--plaintext",
    ]);
    assert_eq!(after_del["an_total_with_star"], 8);
}

#[test]
fn sv_cluster_ro_collapses_jittered_cnvs_and_keeps_low_ro_or_different_type_distinct() {
    let dir = tempfile::tempdir().unwrap();
    let vcf = dir.path().join("cohort_sv.vcf");
    // - S1: chr1:196750000-196830000 <DEL> (80 kb)  [cluster rep]
    // - S2: chr1:196755000-196828000 <DEL> (73 kb, 91% RO with S1 -> collapses into rep)
    // - S3: chr1:196760000-196840000 <DEL> (80 kb, 87.5% RO with S1 -> collapses into rep)
    // - S4: chr1:196750000-196770000 <DEL> (20 kb, 25% RO with S1 -> stays distinct)
    // - S5: chr1:196750000-196830000 <DUP> (80 kb, different SVTYPE -> stays distinct)
    fs::write(
        &vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SV length\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\tS5
chr1\t196750000\t.\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=196830000;SVLEN=-80000\tGT:GQ\t0/1:90\t0/0:90\t0/0:90\t0/0:90\t0/0:90
chr1\t196750000\t.\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=196770000;SVLEN=-20000\tGT:GQ\t0/0:90\t0/0:90\t0/0:90\t0/1:90\t0/0:90
chr1\t196750000\t.\tN\t<DUP>\t99\tPASS\tSVTYPE=DUP;END=196830000;SVLEN=80000\tGT:GQ\t0/0:90\t0/0:90\t0/0:90\t0/0:90\t0/1:90
chr1\t196755000\t.\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=196828000;SVLEN=-73000\tGT:GQ\t0/0:90\t0/1:90\t0/0:90\t0/0:90\t0/0:90
chr1\t196760000\t.\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=196840000;SVLEN=-80000\tGT:GQ\t0/0:90\t0/0:90\t0/1:90\t0/0:90\t0/0:90
",
    )
    .unwrap();
    let vcf_s = vcf.to_str().unwrap();

    // Invalid thresholds must fail cleanly.
    for bad in ["0", "-0.2", "1.5"] {
        let bad_store = dir.path().join(format!("bad_{bad}"));
        let out = warptile(&[
            "ingest",
            "--store",
            bad_store.to_str().unwrap(),
            "--input",
            vcf_s,
            "--sv-cluster-ro",
            bad,
            "--plaintext",
        ]);
        assert!(
            !out.status.success(),
            "--sv-cluster-ro {bad} must be rejected"
        );
    }

    // Store A: default exact (POS, END) -> 5 distinct alleles (AC=1 each).
    let store_exact = dir.path().join("store_exact");
    init_store(&store_exact);
    run_json(&[
        "ingest",
        "--store",
        store_exact.to_str().unwrap(),
        "--input",
        vcf_s,
        "--modality",
        "sv-rd",
        "--plaintext",
    ]);
    let q_exact = dir.path().join("q_exact.tsv");
    run_json(&[
        "query",
        "--store",
        store_exact.to_str().unwrap(),
        "--where",
        "type == symbolic",
        "--out",
        q_exact.to_str().unwrap(),
        "--plaintext",
    ]);
    let exact_lines: Vec<String> = fs::read_to_string(&q_exact)
        .unwrap()
        .lines()
        .skip(1)
        .map(str::to_owned)
        .collect();
    assert_eq!(exact_lines.len(), 5, "exact ingest must keep 5 alleles");

    // Store B (default ingest) & Store C (--bulk-load): --sv-cluster-ro 0.5 -> 3 alleles, with
    // the clustered CFHR3-CFHR1 <DEL> summing to AC=3!
    for (name, bulk) in [("store_ro_default", false), ("store_ro_bulk", true)] {
        let store_ro = dir.path().join(name);
        init_store(&store_ro);
        let mut args = vec![
            "ingest",
            "--store",
            store_ro.to_str().unwrap(),
            "--input",
            vcf_s,
            "--modality",
            "sv-rd",
            "--sv-cluster-ro",
            "0.5",
            "--plaintext",
        ];
        if bulk {
            args.push("--bulk-load");
        }
        run_json(&args);

        let q_ro = dir.path().join(format!("q_{name}.tsv"));
        run_json(&[
            "query",
            "--store",
            store_ro.to_str().unwrap(),
            "--where",
            "type == symbolic",
            "--out",
            q_ro.to_str().unwrap(),
            "--plaintext",
        ]);
        let ro_text = fs::read_to_string(&q_ro).unwrap();
        let ro_lines: Vec<&str> = ro_text.lines().skip(1).collect();
        assert_eq!(
            ro_lines.len(),
            3,
            "{name}: expected 3 clustered alleles (1 shared <DEL> AC=3 + 20kb <DEL> AC=1 + <DUP> AC=1), got:\n{ro_text}"
        );
        // Header: CHROM POS REF ALT AC AN AF ...
        let mut acs: Vec<u64> = ro_lines
            .iter()
            .map(|l| l.split('\t').nth(4).unwrap().parse::<u64>().unwrap())
            .collect();
        acs.sort_unstable();
        assert_eq!(
            acs,
            vec![1, 1, 3],
            "{name}: expected sorted AC=[1, 1, 3], got:\n{ro_text}"
        );
    }
}

#[test]
fn max_spanning_del_bp_prevents_star_window_blowup_while_preserving_full_del_span() {
    let dir = tempfile::tempdir().unwrap();
    let vcf = dir.path().join("giant_del.vcf");
    // 20 Mb <DEL> (chr1:1,000,000-21,000,000) + 50 kb <DEL> (chr1:25,000,000-25,050,000).
    fs::write(
        &vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SV length\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1000000\t.\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=21000000;SVLEN=-20000000\tGT:GQ\t0/1:90
chr1\t25000000\t.\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=25050000;SVLEN=-50000\tGT:GQ\t0/1:90
",
    )
    .unwrap();
    let vcf_s = vcf.to_str().unwrap();

    // Default --max-spanning-del-bp = 1,000,000:
    // - 20 Mb <DEL> does NOT emit Fact::Star (would otherwise explode across 312+ windows)
    // - 50 kb <DEL> DOES emit 1 SpanningDeletionInterval
    let store_def = dir.path().join("store_def");
    init_store(&store_def);
    let rec_def = run_json(&[
        "ingest",
        "--store",
        store_def.to_str().unwrap(),
        "--input",
        vcf_s,
        "--modality",
        "sv-rd",
        "--plaintext",
    ]);
    assert_eq!(
        rec_def["callsets"][0]["spanning_deletions"], 1,
        "only the 50 kb <DEL> should emit a spanning deletion under default 1 Mb cap: {rec_def}"
    );

    // Full 20 Mb <DEL> span is still preserved: interior in_bed within the anchor window matches
    // via symbolic_span, and VCF export preserves END=21000000!
    let mid_bed = dir.path().join("mid_20kb.bed");
    fs::write(&mid_bed, "chr1\t1020000\t1021000\n").unwrap();
    let q_mid = dir.path().join("q_mid.tsv");
    let expr = format!("in_bed(@{}) and type == symbolic", mid_bed.display());
    run_json(&[
        "query",
        "--store",
        store_def.to_str().unwrap(),
        "--where",
        &expr,
        "--out",
        q_mid.to_str().unwrap(),
        "--plaintext",
    ]);
    let q_mid_text = fs::read_to_string(&q_mid).unwrap();
    assert!(
        q_mid_text.contains("1000000") && q_mid_text.contains("<DEL>"),
        "expected full 20 Mb <DEL> allele preserved for interior in_bed query:\n{q_mid_text}"
    );
    let exp_vcf = dir.path().join("exp.vcf");
    run_json(&[
        "export",
        "--store",
        store_def.to_str().unwrap(),
        "--format",
        "vcf",
        "--output",
        exp_vcf.to_str().unwrap(),
        "--plaintext",
    ]);
    let exp_text = fs::read_to_string(&exp_vcf).unwrap();
    assert!(
        exp_text.contains("END=21000000"),
        "expected full END=21000000 preserved in exported VCF:\n{exp_text}"
    );

    // With --max-spanning-del-bp 0, neither symbolic <DEL> emits spanning deletions.
    let store_zero = dir.path().join("store_zero");
    init_store(&store_zero);
    let rec_zero = run_json(&[
        "ingest",
        "--store",
        store_zero.to_str().unwrap(),
        "--input",
        vcf_s,
        "--modality",
        "sv-rd",
        "--max-spanning-del-bp",
        "0",
        "--plaintext",
    ]);
    assert_eq!(
        rec_zero["callsets"][0]["spanning_deletions"], 0,
        "--max-spanning-del-bp 0 must suppress symbolic <DEL> spanning deletions: {rec_zero}"
    );
}

/// `AC` and `AN` of an SNV of one person do not change if another person's deletion over it is
/// replaced by the same file, however it was imported.
#[test]
fn replace_keeps_the_limit_of_spanning_deletions() {
    let header = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    for profile in ["clinical-dual", "locus-bcf"] {
        for both_at_once in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let path = |name: &str| dir.path().join(name).display().to_string();
            let (store, del, snv) = (path("store"), path("del.vcf"), path("snv.vcf"));
            let line = "chr1\t10000\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=12000\tGT\t0/1";
            fs::write(&del, format!("{header}\tS1\n{line}\n")).unwrap();
            let line = "chr1\t11000\t.\tA\tG\t.\tPASS\t.\tGT\t0/1";
            fs::write(&snv, format!("{header}\tS2\n{line}\n")).unwrap();
            let at = ["--store", &store, "--plaintext"];
            run_json(&[&["init"], &at[..], &["--profile", profile]].concat());
            let limit = ["--max-spanning-del-bp", "0"];
            let inputs = [["--input", &del], ["--input", &snv]];
            if both_at_once {
                run_json(&[&["ingest"], &at[..], &limit, &inputs.concat()].concat());
            } else {
                for input in &inputs {
                    run_json(&[&["ingest"], &at[..], &limit, input].concat());
                }
            }
            let summary = || {
                let out = path("summary.tsv");
                let args = [
                    "query", "--mode", "summary", "--start", "10999", "--contig", "chr1",
                ];
                run_json(&[&args, &at[..], &["--out", &out]].concat());
                fs::read_to_string(&out).unwrap()
            };
            let before = summary();
            assert!(before.contains("\t11000\tA\tG\t1\t2\t"), "{before}");
            // The second time shows that the new callset has the limit, too.
            for (old, new) in [("1", "3"), ("3", "4")] {
                let ids = ["--old-callset-id", old, "--new-callset-id", new];
                run_json(&[&["replace"], &at[..], &ids, &inputs[0]].concat());
                assert_eq!(summary(), before, "{profile} {both_at_once}");
            }
        }
    }
}
