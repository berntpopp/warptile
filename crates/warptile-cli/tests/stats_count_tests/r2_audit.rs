use std::fs;

use super::{run_json, run_ok};

#[test]
fn stats_exact_star_subsets_unified_precedence_and_multiallelic_gq_rejection() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("stats_r2_store");
    let wgs_s1_path = dir.path().join("wgs_s1.g.vcf");
    let wgs_s23_path = dir.path().join("wgs_s23.vcf");
    let exome_s1_path = dir.path().join("wes_s1.g.vcf");
    let samp_s1 = dir.path().join("s1.tsv");
    let samp_s23 = dir.path().join("s23.tsv");

    // 3 subjects: S1 (id 1), S2 (id 2), S3 (id 3):
    // - chr1:101 (`T -> C,*`, H-5 mixed 0/* + */* + 1/*): S1=0/2 (0/*, AN=1), S2=2/2 (*/*, AN=0), S3=1/2 (1/*, AC=1, AN=1)
    // - chr1:300..310 WGS gVCF passing hom-ref block (DP=30, GQ=40) for S1, while WES calls failing LowQual ALT at chr1:305 (H-3 dir 1)
    // - chr1:350 WGS explicit passing 0/0 record (DP=30, GQ=40) for S1, while WES has low-DP ref block 345..355 DP=3 (H-3 dir 2)
    // - chr1:400 multiallelic C->A,T (M-1): S1=0/1 (A, GQ=10 fails --min-gq 20), S2=0/2 (T, GQ=40 passes), S3=0/0 (GQ=40)
    let wgs_s1 = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000000>
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"MIN_DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t100\t.\tATG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:40
chr1\t101\t.\tT\tC,*\t50\tPASS\t.\tGT:DP:GQ\t0/2:30:40
chr1\t150\t.\tATGCG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:40
chr1\t152\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:40
chr1\t152\t.\tG\tT\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:40
chr1\t152\t.\tG\tC,*\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:40
chr1\t300\t.\tA\t<NON_REF>\t.\tPASS\tEND=310\tGT:DP:GQ:MIN_DP\t0/0:30:40:30
chr1\t350\t.\tC\tG\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:40
chr1\t400\t.\tC\tA,T\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:10
";
    let wgs_s23 = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\tS3
chr1\t100\t.\tATG\tA\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:40\t0/1:30:40
chr1\t101\t.\tT\tC,*\t50\tPASS\t.\tGT:DP:GQ\t2/2:30:40\t1/2:30:40
chr1\t150\t.\tATGCG\tA\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:40\t0/0:30:40
chr1\t152\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t./.:0:0\t0/0:30:40
chr1\t152\t.\tG\tT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:40\t0/0:30:40
chr1\t152\t.\tG\tC,*\t50\tPASS\t.\tGT:DP:GQ\t2/2:30:40\t0/1:30:40
chr1\t305\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:40\t0/0:30:40
chr1\t350\t.\tC\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:40\t0/0:30:40
chr1\t400\t.\tC\tA,T\t50\tPASS\t.\tGT:DP:GQ\t0/2:30:40\t0/0:30:40
";
    let exome_s1 = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000000>
##FILTER=<ID=LowQual,Description=\"LowQual\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"MIN_DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t305\t.\tG\tA\t10\tLowQual\t.\tGT:DP:GQ\t0/1:3:5
chr1\t308\t.\tT\tA\t10\tLowQual\t.\tGT:DP:GQ\t0/1:3:5
chr1\t345\t.\tA\t<NON_REF>\t.\tPASS\tEND=355\tGT:DP:GQ:MIN_DP\t0/0:3:5:3
";
    fs::write(&wgs_s1_path, wgs_s1).unwrap();
    fs::write(&wgs_s23_path, wgs_s23).unwrap();
    fs::write(&exome_s1_path, exome_s1).unwrap();
    fs::write(&samp_s1, "sample\tsubject_id\tsex\nS1\t1\tF\n").unwrap();
    fs::write(&samp_s23, "sample\tsubject_id\tsex\nS2\t2\tM\nS3\t3\tF\n").unwrap();
    let s_str = store.to_str().unwrap();
    run_ok(&[
        "init",
        "--store",
        s_str,
        "--coord-system",
        "GRCh38",
        "--plaintext",
    ]);
    for (vcf, samp, modality) in [
        (&wgs_s1_path, &samp_s1, "srs-wgs"),
        (&wgs_s23_path, &samp_s23, "srs-wgs"),
        (&exome_s1_path, &samp_s1, "srs-wes"),
    ] {
        run_ok(&[
            "ingest",
            "--store",
            s_str,
            "--input",
            vcf.to_str().unwrap(),
            "--samples",
            samp.to_str().unwrap(),
            "--modality",
            modality,
            "--plaintext",
        ]);
    }

    // H-5: exact per-subject 0/* (AN=1) vs */* (AN=0) vs 1/* (AC=1, AN=1) on subsets
    // (`--class snv` selects `chr1:101 T->C,*`, excluding overlapping spanning deletion `chr1:100 ATG->A`).
    let sub_zero = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr1:101",
        "--class",
        "snv",
        "--samples",
        "S1,S3",
        "--format",
        "json",
        "--plaintext",
    ]);
    let sub_hom = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr1:101",
        "--class",
        "snv",
        "--samples",
        "S2,S3",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(sub_zero["cohort"]["total_ac"], 1);
    assert_eq!(
        sub_zero["cohort"]["total_an"], 2,
        "0/* + 1/* => AN=2: {sub_zero}"
    );
    assert_eq!(sub_hom["cohort"]["total_ac"], 1);
    assert_eq!(
        sub_hom["cohort"]["total_an"], 1,
        "*/* + 1/* => AN=1: {sub_hom}"
    );

    // #90 M-1: split-line multiallelic position under a spanning deletion (chr1:152):
    // S2 has `1/1` spanning del at chr1:150 (`ATGCG->A`), `./.` on `G->A` (own-missing clears
    // `star_two` on A), `0/1` on `G->T` (carrier clears `star_two` on T), and `2/2` (`*/*`) on `G->C,*`.
    // Per-allele `WindowStarTwoCache` keyed by `AlleleUid` keeps S2 `AN=0` on `G->C`!
    let split_s2 = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr1:152",
        "--class",
        "snv",
        "--samples",
        "S2",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(
        split_s2["cohort"]["records"], 1,
        "only G->T has AN>0 for S2: {split_s2}"
    );
    assert_eq!(
        split_s2["cohort"]["total_ac"], 1,
        "S2 carries G->T: {split_s2}"
    );
    assert_eq!(
        split_s2["cohort"]["total_an"], 1,
        "S2 has AN=0 on G->A (./.) and G->C (*/*), AN=1 on G->T (1/*): {split_s2}"
    );
    let split_s23 = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr1:152",
        "--class",
        "snv",
        "--samples",
        "S2,S3",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(split_s23["cohort"]["records"], 3, "split_s23={split_s23}");
    assert_eq!(split_s23["cohort"]["total_ac"], 2, "split_s23={split_s23}");
    assert_eq!(
        split_s23["cohort"]["total_an"], 7,
        "A(AN=2) + T(AN=3) + C(AN=2, NOT 3!): {split_s23}"
    );

    // H-3 dir 1 & 2: passing WGS hom-ref block (305) & passing WGS 0/0 record (350) beat failing WES.
    let r305 = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr1:305",
        "--pass-only",
        "--min-dp",
        "10",
        "--format",
        "json",
        "--plaintext",
    ]);
    let r350 = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr1:350",
        "--min-dp",
        "10",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(
        r305["cohort"]["total_an"], 6,
        "H-3 dir 1 WGS ref block beats failing WES: {r305}"
    );
    assert_eq!(
        r350["cohort"]["total_an"], 6,
        "H-3 dir 2 WGS 0/0 record beats failing WES block: {r350}"
    );

    // #78 M-1: chr1:308 has ONLY a WES LowQual call on S1 (covered by WGS hom-ref block 300..310)
    // and zero PASS carriers anywhere -> `--pass-only` MUST exclude it (records == 0)!
    let r308 = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr1:308",
        "--pass-only",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(
        r308["cohort"]["records"], 0,
        "M-1 site with zero PASS carriers must be excluded under --pass-only: {r308}"
    );

    // M-1: S1's failing 0/1 (GQ=10) at multiallelic chr1:400 masks BOTH allele A and allele T -> T has AN=4.
    let r400 = run_json(&[
        "stats",
        "--store",
        s_str,
        "--regions",
        "chr1:400",
        "--min-gq",
        "20",
        "--min-ac",
        "1",
        "--format",
        "json",
        "--plaintext",
    ]);
    assert_eq!(
        r400["cohort"]["records"], 1,
        "only allele T survives: {r400}"
    );
    assert_eq!(
        r400["cohort"]["total_an"], 4,
        "M-1 S1 masked on allele T too: {r400}"
    );
}
