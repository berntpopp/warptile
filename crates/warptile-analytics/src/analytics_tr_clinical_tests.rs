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
