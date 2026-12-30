use warptile_core::{ContigId, GlobalSubjectId};

use crate::analytics_tr::{TrCatalog, TrClinicalClass, TrOutlierQuery, parse_trgt_vcf};

const SAMPLE_TRGT: &str = "\
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tPROBAND
chrX\t147912051\t.\tCGG\t<STR30>,<STR260>\t.\tPASS\tTRID=FMR1_CGG;END=147912110;MOTIFS=CGG\tGT:AL:MC:SD:AM\t1|1:90,90:30,30:18,16:0.08,0.10\t1|1:90,90:30,30:14,15:0.09,0.07\t1|1:90,90:30,30:20,19:0.11,0.12\t1|2:90,780:30,260:15,12:0.11,0.92
chr4\t3074877\t.\tCAG\t<STR30>\t.\tPASS\tTRID=HTT;END=3074933;MOTIFS=CAG,CCG\tGT:AL:MC:SD:AM\t1|1:120,120:30_10,30_10:15,15:0.1,0.1\t1|1:120,120:30_10,30_10:15,15:0.1,0.1\t1|1:120,120:30_10,30_10:15,15:0.1,0.1\t1|1:120,120:30_10,30_10:15,15:0.1,0.1
chr4\t39350045\t.\tAAAAG\t<STR500>\t.\tPASS\tTRID=RFC1;END=39350100;MOTIFS=AAAAG,AAGGG\tGT:AL:MC:SD:AM\t1|1:2500,2500:500_0,500_0:15,15:0.1,0.1\t1|1:50,2500:10_0,0_500:15,15:0.1,0.1\t1|1:2500,2500:0_500,0_500:15,15:0.1,0.1\t.|1:.,100:.,20_0:.,12:.,0.85
";

#[test]
fn trgt_per_motif_recessive_missing_alignment_and_wire_safety() {
    let cat = parse_trgt_vcf(
        SAMPLE_TRGT,
        &|name| Ok(GlobalSubjectId(u64::from(crc32fast::hash(name.as_bytes())))),
        &|_| Ok(ContigId(1)),
    )
    .unwrap();
    let bytes = cat.encode().unwrap();
    let dec = TrCatalog::decode(&bytes).unwrap();
    assert_eq!(cat, dec);

    let htt = dec.query_outliers(&TrOutlierQuery {
        trid: Some("HTT".to_owned()),
        ..TrOutlierQuery::default()
    });
    assert!(htt.iter().all(|h| !h.pathogenic_flag && h.max_units == 30));

    let rfc = dec.query_outliers(&TrOutlierQuery {
        trid: Some("RFC1".to_owned()),
        ..TrOutlierQuery::default()
    });
    let s1 = rfc.iter().find(|h| h.sample_name == "S1").unwrap();
    let s2 = rfc.iter().find(|h| h.sample_name == "S2").unwrap();
    let s3 = rfc.iter().find(|h| h.sample_name == "S3").unwrap();
    let pr = rfc.iter().find(|h| h.sample_name == "PROBAND").unwrap();
    assert_eq!(s1.clinical_class, TrClinicalClass::Benign);
    assert_eq!(s2.clinical_class, TrClinicalClass::Carrier);
    assert!(!s2.pathogenic_flag);
    assert_eq!(s3.clinical_class, TrClinicalClass::Pathogenic);
    assert!(s3.pathogenic_flag);
    assert_eq!(pr.hap1_bp, None);
    assert_eq!(pr.hap2_bp, Some(100));
    assert!((pr.hap2_meth.unwrap() - 0.85).abs() < 1e-3);

    let fmr1 = dec.query_outliers(&TrOutlierQuery {
        trid: Some("FMR1_CGG".to_owned()),
        min_z_score: Some(5.0),
        ..TrOutlierQuery::default()
    });
    assert_eq!(fmr1.len(), 1);
    assert_eq!(fmr1[0].sample_name, "PROBAND");
    assert!(fmr1[0].z_score > 100.0);

    let mut flipped = bytes.clone();
    let last = flipped.len() - 1;
    flipped[last] ^= 0xFF;
    assert!(TrCatalog::decode(&flipped).is_err());
    assert!(TrCatalog::decode(&bytes[..4]).is_err());

    // Multi-chunk roundtrip (small target bytes -> >= 2 chunks).
    let multi = cat.encode_with_target_chunk_bytes(64).unwrap();
    assert!(u32::from_le_bytes(multi[8..12].try_into().unwrap()) >= 2);
    assert_eq!(TrCatalog::decode(&multi).unwrap(), cat);
}

#[test]
fn tr_cross_caller_merge_x_linked_recessive_ar_and_unknown_locus() {
    let mut eh = parse_trgt_vcf(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr9\t69037287\t.\tGAA\t<STR80>\t.\tPASS\tTRID=FXN;END=69037304;RU=GAA\tGT:REPCN\t1/1:80/80\n\
         chr4\t39350045\t.\tAAAAG\t<STR500>\t.\tPASS\tTRID=RFC1;END=39350100;RU=AAAAG\tGT:REPCN\t1/1:500/500\n\
         chr1\t1000\t.\tAT\t<STR20>\t.\tPASS\tTRID=NOVEL_LOCUS;END=1040;RU=AT\tGT:REPCN\t1/1:20/20\n",
        &|_| Ok(GlobalSubjectId(1)),
        &|_| Ok(ContigId(1)),
    )
    .unwrap();
    let trgt = parse_trgt_vcf(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\tS3\n\
         chr9\t69037287\t.\tA\t<STR80>\t.\tPASS\tTRID=FXN;END=69037304;MOTIFS=A,GAA\tGT:AL:MC\t1|1:260,260:20_80,20_80\t1|1:100,100:80_6,80_6\n\
         chr4\t39350045\t.\tAAAAG\t<STR500>\t.\tPASS\tTRID=RFC1;END=39350100;MOTIFS=AAAAG,AAGGG\tGT:AL:MC\t1|1:2500,2500:0_500,0_500\t1|1:2500,2500:500_0,500_0\n\
         chrX\t67545317\t.\tCAG\t<STR45>\t.\tPASS\tTRID=AR;END=67545385;MOTIFS=CAG\tGT:AL:MC\t1|2:66,135:22,45\t1|1:135,135:45,45\n",
        &|name| Ok(GlobalSubjectId(if name == "S2" { 2 } else { 3 })),
        &|_| Ok(ContigId(1)),
    )
    .unwrap();
    eh.merge(trgt);

    // FXN: S1 (EH GAA=80/80) & S2 (TRGT A=20,GAA=80) pathogenic; S3 (TRGT A=80,GAA=6) benign!
    let fxn = eh.query_outliers(&TrOutlierQuery {
        trid: Some("FXN".to_owned()),
        ..TrOutlierQuery::default()
    });
    assert_eq!(
        fxn.iter()
            .find(|h| h.sample_name == "S1")
            .unwrap()
            .clinical_class,
        TrClinicalClass::Pathogenic
    );
    assert_eq!(
        fxn.iter()
            .find(|h| h.sample_name == "S2")
            .unwrap()
            .clinical_class,
        TrClinicalClass::Pathogenic
    );
    assert_eq!(
        fxn.iter()
            .find(|h| h.sample_name == "S3")
            .unwrap()
            .clinical_class,
        TrClinicalClass::Benign
    );

    // RFC1: S1 (EH AAAAG=500 only, no AAGGG measured) -> Unknown (NOT Pathogenic!);
    // S2 (AAGGG=500/500) -> Pathogenic; S3 (AAAAG=500/500, AAGGG=0/0) -> Benign.
    let rfc = eh.query_outliers(&TrOutlierQuery {
        trid: Some("RFC1".to_owned()),
        ..TrOutlierQuery::default()
    });
    assert_eq!(
        rfc.iter()
            .find(|h| h.sample_name == "S1")
            .unwrap()
            .clinical_class,
        TrClinicalClass::Unknown
    );
    assert_eq!(
        rfc.iter()
            .find(|h| h.sample_name == "S2")
            .unwrap()
            .clinical_class,
        TrClinicalClass::Pathogenic
    );
    assert_eq!(
        rfc.iter()
            .find(|h| h.sample_name == "S3")
            .unwrap()
            .clinical_class,
        TrClinicalClass::Benign
    );

    // Unmatched locus reports Unknown (not Benign).
    let novel = eh.query_outliers(&TrOutlierQuery {
        trid: Some("NOVEL_LOCUS".to_owned()),
        ..TrOutlierQuery::default()
    });
    assert_eq!(novel[0].clinical_class, TrClinicalClass::Unknown);

    // X-linked recessive AR: female het S2 (22/45) -> Carrier; male S3 (is_one_x=true) -> Pathogenic.
    let mut one_x = std::collections::BTreeMap::new();
    one_x.insert(GlobalSubjectId(2), false);
    one_x.insert(GlobalSubjectId(3), true);
    let ar = eh.query_outliers(&TrOutlierQuery {
        trid: Some("AR".to_owned()),
        subject_is_one_x: Some(one_x),
        ..TrOutlierQuery::default()
    });
    assert_eq!(
        ar.iter()
            .find(|h| h.sample_name == "S2")
            .unwrap()
            .clinical_class,
        TrClinicalClass::Carrier
    );
    assert_eq!(
        ar.iter()
            .find(|h| h.sample_name == "S3")
            .unwrap()
            .clinical_class,
        TrClinicalClass::Pathogenic
    );

    // H1: same-caller merge on `CA,TG` (revcomp pair) preserves [25, 15].
    let mut ca = parse_trgt_vcf(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr1\t5000\t.\tCA\t<STR40>\t.\tPASS\tTRID=CA_TG;END=5080;MOTIFS=CA,TG\tGT:AL:MC\t1|1:80,80:30_10,30_10\n",
        &|_| Ok(GlobalSubjectId(1)), &|_| Ok(ContigId(1)),
    ).unwrap();
    ca.merge(parse_trgt_vcf(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n\
         chr1\t5000\t.\tCA\t<STR40>\t.\tPASS\tTRID=CA_TG;END=5080;MOTIFS=CA,TG\tGT:AL:MC\t1|1:80,80:25_15,25_15\n",
        &|_| Ok(GlobalSubjectId(2)), &|_| Ok(ContigId(1)),
    ).unwrap());
    let s2c = ca.loci["CA_TG"]
        .calls
        .iter()
        .find(|c| c.subject_id == GlobalSubjectId(2))
        .unwrap();
    assert_eq!(
        (
            s2c.hap1().unwrap().units_for(0),
            s2c.hap1().unwrap().units_for(1)
        ),
        (Some(25), Some(15))
    );

    // H2: merging EH `AAAAG`-only into `[AAGGG, AAAAG]` leaves AAGGG unmeasured (`Unknown`).
    let mut rfc2 = parse_trgt_vcf(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n\
         chr4\t39350045\t.\tAAGGG\t<STR500>\t.\tPASS\tTRID=RFC1;END=39350100;MOTIFS=AAGGG,AAAAG\tGT:AL:MC\t1|1:2500,2500:500_0,500_0\n",
        &|_| Ok(GlobalSubjectId(2)), &|_| Ok(ContigId(1)),
    ).unwrap();
    rfc2.merge(parse_trgt_vcf(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr4\t39350045\t.\tAAAAG\t<STR500>\t.\tPASS\tTRID=RFC1;END=39350100;RU=AAAAG\tGT:REPCN\t1/1:500/500\n",
        &|_| Ok(GlobalSubjectId(1)), &|_| Ok(ContigId(1)),
    ).unwrap());
    let h_s1 = rfc2.query_outliers(&TrOutlierQuery {
        trid: Some("RFC1".to_owned()),
        ..TrOutlierQuery::default()
    });
    assert_eq!(
        h_s1.iter()
            .find(|h| h.sample_name == "S1")
            .unwrap()
            .clinical_class,
        TrClinicalClass::Unknown
    );

    // M1: XX female (`is_one_x=Some(false)`) with 1 missing + 1 expanded AR allele -> Carrier.
    let ar_p = parse_trgt_vcf(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF1\n\
         chrX\t67545317\t.\tCAG\t<STR45>\t.\tPASS\tTRID=AR;END=67545385;MOTIFS=CAG\tGT:AL:MC\t.|1:.,135:.,45\n",
        &|_| Ok(GlobalSubjectId(9)), &|_| Ok(ContigId(1)),
    ).unwrap();
    let f_map = std::collections::BTreeMap::from([(GlobalSubjectId(9), false)]);
    let ar_f = ar_p.query_outliers(&TrOutlierQuery {
        trid: Some("AR".to_owned()),
        subject_is_one_x: Some(f_map),
        ..TrOutlierQuery::default()
    });
    assert_eq!(ar_f[0].clinical_class, TrClinicalClass::Carrier);
}

#[test]
fn tralala_six_bugs_wtr_v2_directory_and_v1_compat() {
    use crate::analytics_tr::{
        MAGIC_TR_V2, TrCallFlags, match_clinical_threshold, peek_wtr_v2_header,
    };

    // Bug 1: Pack locus names `HD_HTT`, `FXS_FMR1`, `ALS_C9ORF72`, `CANVAS_RFC1`, `FRDA_FXN`, `SBMA_AR`.
    for (trid, motif) in [
        ("HD_HTT", "CAG"),
        ("FXS_FMR1", "CGG"),
        ("ALS_C9ORF72", "GGGGCC"),
        ("CANVAS_RFC1", "AAGGG"),
        ("FRDA_FXN", "GAA"),
        ("SBMA_AR", "CAG"),
        ("DM1_DMPK", "CTG"),
    ] {
        assert!(
            match_clinical_threshold(trid, &[motif.to_owned()]).is_some(),
            "expected clinical match for {trid} ({motif})"
        );
    }
    assert!(match_clinical_threshold("HTT_CCG", &["CCG".to_owned()]).is_none());
    assert!(match_clinical_threshold("FXN_A", &["A".to_owned()]).is_none());

    // Bugs 2-6 in a native `tralala` VCF:
    // - POS is 1-bp anchor base -> start_0based == POS (no off-by-1)
    // - REPCN overrides MC on single-motif HD_HTT (REPCN=18/45 vs MC=10/12)
    // - FORMAT/METH fallback (no AM)
    // - <VNTRMUT> attached via VMUT_TRID (zero phantom loci)
    // - FILTER, REPCI, AP, GQ, CLASS, RUS (motif switch), SECOND_COPY_UNSEEN preserved
    let vcf = "\
##fileformat=VCFv4.2
##source=tralala-0.4.0
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\tCTRL
chr4\t3074876\t.\tG\t<TR>\t.\tPASS\tTRID=HD_HTT;END=3074933;MOTIFS=CAG;CLASS=PATHOGENIC\tGT:REPCN:MC:REPCI:AP:METH:SD:GQ\t1|2:18/45:10/12:17-19/43-47:0.95,0.98:0.12,0.88:20,18:45\t1|1:17/19:10/10:16-18/18-20:0.99,0.99:0.10,0.11:22,20:50
chr4\t3074900\t.\tC\t<VNTRMUT>\t.\tPASS\tVMUT_TRID=HD_HTT;MUT=CAA_LOSS\tGT\t0/1\t0/0
chrX\t147912050\t.\tA\t<TR>\t.\tSECOND_COPY_UNSEEN\tTRID=FXS_FMR1;END=147912110;MOTIFS=CGG;CLASS=FULL_MUTATION\tGT:REPCN:REPCI:METH:GQ\t1|.:260/.:250-270/.:0.94/.:35\t1|1:30/30:29-31/29-31:0.09/0.10:40
chr4\t39350044\t.\tT\t<TR>\t.\tPASS\tTRID=CANVAS_RFC1;END=39350100;MOTIFS=AAAAG;RUS=AAGGG\tGT:REPCN:REPCI:GQ\t1/1:500/500:490-510/490-510:42\t1/1:11/11:10-12/10-12:42
";
    let cat = parse_trgt_vcf(
        vcf,
        &|name| Ok(GlobalSubjectId(if name == "PROBAND" { 1 } else { 2 })),
        &|c| Ok(ContigId(if c == "chr4" { 4 } else { 23 })),
    )
    .unwrap();

    // Bug 3: Only 3 real loci, zero phantom `<VNTRMUT>` locus.
    assert_eq!(cat.len(), 3);
    let htt = &cat.loci["HD_HTT"];
    // Bug 6: POS off-by-1 fixed (`3074876`, not `3074875`).
    assert_eq!(htt.start_0based, 3_074_876);
    assert_eq!(htt.end_0based_excl, 3_074_933);
    // Bug 3: `<VNTRMUT>` attached to HD_HTT for PROBAND only.
    assert_eq!(htt.vntr_muts.len(), 1);
    assert_eq!(htt.vntr_muts[0].subject_id, GlobalSubjectId(1));

    let proband_htt = htt
        .calls
        .iter()
        .find(|c| c.subject_id == GlobalSubjectId(1))
        .unwrap();
    // Bug 2: REPCN (18, 45) NOT overridden by MC (10, 12).
    assert_eq!(proband_htt.hap1().unwrap().repcn, Some(18));
    assert_eq!(proband_htt.hap2().unwrap().repcn, Some(45));
    assert_eq!(proband_htt.hap2().unwrap().units_for(0), Some(45));
    assert_eq!(proband_htt.hap2().unwrap().ci_lo, Some(43));
    assert_eq!(proband_htt.hap2().unwrap().ci_hi, Some(47));
    assert_eq!(proband_htt.hap2().unwrap().ap_bps, Some(9800));
    // Bug 4: FORMAT/METH preserved when AM absent.
    assert_eq!(proband_htt.hap1().unwrap().meth_bps, Some(1200));
    assert_eq!(proband_htt.hap2().unwrap().meth_bps, Some(8800));
    assert_eq!(proband_htt.gq, Some(45));
    assert!(proband_htt.flags.contains(TrCallFlags::PASS));
    assert!(proband_htt.flags.contains(TrCallFlags::HAS_VNTR_MUT));
    assert!(proband_htt.tralala_meta.contains("CLASS=PATHOGENIC"));

    // Bug 5: SECOND_COPY_UNSEEN + non-PASS preserved on FXS_FMR1.
    let fmr1 = &cat.loci["FXS_FMR1"];
    assert_eq!(fmr1.start_0based, 147_912_050);
    let proband_fmr1 = fmr1
        .calls
        .iter()
        .find(|c| c.subject_id == GlobalSubjectId(1))
        .unwrap();
    assert!(!proband_fmr1.flags.contains(TrCallFlags::PASS));
    assert!(proband_fmr1.flags.contains(TrCallFlags::SECOND_COPY_UNSEEN));
    assert!(
        proband_fmr1
            .tralala_meta
            .contains("FILTER=SECOND_COPY_UNSEEN")
    );
    assert!(proband_fmr1.tralala_meta.contains("CLASS=FULL_MUTATION"));

    // Bug 5: RUS motif switch detected on CANVAS_RFC1.
    let rfc1 = &cat.loci["CANVAS_RFC1"];
    let proband_rfc1 = rfc1
        .calls
        .iter()
        .find(|c| c.subject_id == GlobalSubjectId(1))
        .unwrap();
    assert!(proband_rfc1.flags.contains(TrCallFlags::MOTIF_SWITCH));
    assert!(proband_rfc1.tralala_meta.contains("RUS=AAGGG"));

    // WTRG v2 multi-chunk roundtrip + O(1) trailing directory lookup + header peek.
    let bytes_v2 = cat.encode_with_target_chunk_bytes(64).unwrap();
    assert!(bytes_v2.starts_with(&MAGIC_TR_V2));
    let hdr = peek_wtr_v2_header(&bytes_v2).unwrap();
    assert_eq!(hdr.locus_count, 3);
    assert_eq!(hdr.call_count, 6);
    assert!(!hdr.encrypted);
    assert_eq!(TrCatalog::decode(&bytes_v2).unwrap(), cat);
    let only_htt = TrCatalog::decode_locus_with_cryptor(&bytes_v2, "HD_HTT", b"", None)
        .unwrap()
        .unwrap();
    assert_eq!(only_htt, *htt);
    assert!(
        TrCatalog::decode_locus_with_cryptor(&bytes_v2, "NO_SUCH_LOCUS", b"", None)
            .unwrap()
            .is_none()
    );

    // WTRG v1 backwards-compatible read.
    let bytes_v1 = cat.encode_v1().unwrap();
    let from_v1 = TrCatalog::decode(&bytes_v1).unwrap();
    assert_eq!(from_v1.len(), 3);
    assert_eq!(from_v1.loci["HD_HTT"].start_0based, 3_074_876);

    // M2 regression: re-ingesting PROBAND without `<VNTRMUT>` must drop PROBAND's stale VNTRMUT.
    let corrected_proband = parse_trgt_vcf(
        "##fileformat=VCFv4.2\n##source=tralala-0.4.0\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\n\
         chr4\t3074876\t.\tG\t<TR>\t.\tPASS\tTRID=HD_HTT;END=3074933;MOTIFS=CAG\tGT:REPCN\t1|2:18/45\n",
        &|_| Ok(GlobalSubjectId(1)),
        &|_| Ok(ContigId(4)),
    )
    .unwrap();
    let mut merged = cat.clone();
    merged.merge(corrected_proband);
    assert!(
        merged.loci["HD_HTT"].vntr_muts.is_empty(),
        "re-ingested subject must drop stale VNTRMUT entries"
    );

    // M1 regression: `append_batch` + `finalize_batch` sorts once and preserves all calls.
    let s1 = parse_trgt_vcf(
        "##fileformat=VCFv4.2\n##source=tralala-0.4.0\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n\
         chr4\t3074876\t.\tG\t<TR>\t.\tPASS\tTRID=HD_HTT;END=3074933;MOTIFS=CAG\tGT:REPCN\t1|1:20/20\n",
        &|_| Ok(GlobalSubjectId(2)),
        &|_| Ok(ContigId(4)),
    )
    .unwrap();
    let s2 = parse_trgt_vcf(
        "##fileformat=VCFv4.2\n##source=tralala-0.4.0\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr4\t3074876\t.\tG\t<TR>\t.\tPASS\tTRID=HD_HTT;END=3074933;MOTIFS=CAG\tGT:REPCN\t1|1:18/18\n",
        &|_| Ok(GlobalSubjectId(1)),
        &|_| Ok(ContigId(4)),
    )
    .unwrap();
    let mut batch = TrCatalog::new();
    batch.append_batch(s1);
    batch.append_batch(s2);
    batch.finalize_batch();
    let ids: Vec<u64> = batch.loci["HD_HTT"]
        .calls
        .iter()
        .map(|c| c.subject_id.0)
        .collect();
    assert_eq!(ids, vec![1, 2]);
}
