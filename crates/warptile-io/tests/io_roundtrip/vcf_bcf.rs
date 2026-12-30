//! `VCFv4.2`/`v4.5`, `GVCF`, `BCFv2.2`, and end-to-end `WarptileEngine` cohort export tests.

use std::io::Cursor;

use noodles::{bcf, vcf};
use warptile_capsule::{CapsuleDiffer, HeaderTemplateStore, WarpCapsuleReader, reconstruct_header};
use warptile_catalog::{CompactionOptions, EngineConfig, LocusQuery, WarptileEngine};
use warptile_core::{
    AllelePayload, CallabilityBand, CallsetId, ContigId, ExtTagValue, GlobalSubjectId, LocusAnchor,
    ModalitySlot, PartitionKind, SubjectStripeId, VariantClass,
};
use warptile_io::{
    AdPlMode, CohortVariantSite, ContigRegistry, VcfExportOptions, VcfIngestOptions,
    capsule_to_delete_deltas, capsule_to_insert_deltas, capsule_to_replace_deltas,
    export_capsule_bcf, export_capsule_vcf_to_string, export_cohort_summary_bcf,
    export_cohort_summary_vcf_to_string, ingest_bcf_reader, ingest_into_engine, ingest_vcf_str,
    to_callset_submission,
};

const VCF42_GVCF_SAMPLE: &str = "\
##fileformat=VCFv4.2
##fileDate=20260101
##source=WarptileTestCaller-1.0
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrM,length=16569>
##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of reference block\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total Depth\">
##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description=\"Somatic mutation\">
##INFO=<ID=VENDOR_TAG,Number=1,Type=String,Description=\"Vendor annotation\">
##INFO=<ID=CUSTOM_FLAG,Number=0,Type=Flag,Description=\"Custom vendor flag\">
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP in GVCF block\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods\">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">
##FORMAT=<ID=M5mC,Number=1,Type=Integer,Description=\"5mC score\">
##FORMAT=<ID=M5hmC,Number=1,Type=Integer,Description=\"5hmC score\">
##FORMAT=<ID=VAF,Number=1,Type=Float,Description=\"Variant allele fraction\">
##FORMAT=<ID=VQ,Number=1,Type=Integer,Description=\"Vendor format quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878
chr1\t100\t.\tA\t<NON_REF>\t.\tPASS\tEND=150\tGT:GQ:DP:MIN_DP\t0/0:45:32:28
chr1\t200\trs42\tA\tG,T\t99.5\tPASS\tDP=50;VENDOR_TAG=abc;CUSTOM_FLAG\tGT:GQ:DP:AD:PL:PS:M5mC:M5hmC:VQ\t0|2:85:50:25,0,25:500,500,1000,0,500,800:1000:210:15:77
chr1\t300\t.\tC\tT\t.\tPASS\t.\tGT:GQ:DP:AD\t0/0:60:43:40,3
chr1\t400\tdel1\tATGC\tA\t80\tPASS\t.\tGT:GQ:DP:AD\t0/1:70:40:20,20
chr1\t500\tsom1\tG\tA\t50\tPASS\tSOMATIC\tGT:GQ:DP:AD:VAF\t0/1:40:100:95,5:0.05
chrM\t165\tmt1\tT\tC\t60\tPASS\t.\tGT:GQ:DP:AD\t1:55:100:25,75
";

const VCF45_LOCAL_SAMPLE: &str = "\
##fileformat=VCFv4.5
##fileDate=20260202
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">
##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"Reference block length\">
##FORMAT=<ID=LAA,Number=.,Type=Integer,Description=\"Local alt allele indices\">
##FORMAT=<ID=LAD,Number=LR,Type=Integer,Description=\"Local allelic depths\">
##FORMAT=<ID=LPL,Number=LG,Type=Integer,Description=\"Local genotype likelihoods\">
##FORMAT=<ID=PSL,Number=P,Type=String,Description=\"Phase set list\">
##FORMAT=<ID=PSO,Number=P,Type=Integer,Description=\"Phase set ordinals\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002
chr1\t10\t.\tA\t<*>\t.\tPASS\t.\tGT:GQ:DP:LEN\t0/0:50:35:25
chr1\t100\trs99\tA\tC,G,T\t95\tPASS\t.\tGT:GQ:DP:LAA:LAD:LPL:PSL:PSO\t0|3:90:40:3:20,20:400,0,450:100,200:1,2
";

#[test]
fn vcf42_gvcf_warp_vcf_and_bcf_lossless_roundtrip() {
    let mut header_store = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let opts = VcfIngestOptions::default();

    let callsets = ingest_vcf_str(
        VCF42_GVCF_SAMPLE,
        &opts,
        &mut header_store,
        &mut contigs,
        None,
    )
    .unwrap();
    assert_eq!(callsets.len(), 1);
    let ingested = &callsets[0];
    assert_eq!(ingested.sample_name, "NA12878");

    // Verify .warp serialization & deserialization round-trip.
    let reader = WarpCapsuleReader::open(&ingested.capsule_bytes, None).unwrap();
    let decoded = reader.read_all().unwrap();

    // 1. GVCF <NON_REF> ref block via INFO/END (1-based 100..=150 -> 0-based [99, 150)).
    assert_eq!(decoded.ref_blocks.len(), 1);
    let rb = decoded.ref_blocks[0];
    assert_eq!(rb.start_0based, 99);
    assert_eq!(rb.end_0based_excl, 150);
    assert_eq!(rb.min_dp, 28);
    assert_eq!(rb.min_gq, 45);
    assert_eq!(rb.band, CallabilityBand::Band3HighPass);

    // 2. Multi-allelic record at pos 199 (1-based 200): LAA/LAD/LPL + residual PL lossless reconstruction.
    let pos199: Vec<_> = decoded
        .records
        .iter()
        .filter(|r| {
            matches!(
                r.anchor,
                LocusAnchor::Linear {
                    pos_0based: 199,
                    ..
                }
            )
        })
        .collect();
    assert_eq!(pos199.len(), 2);
    let alt2 = pos199[1];
    assert_eq!(alt2.record_id.as_deref(), Some("rs42"));
    assert_eq!(alt2.qual, Some(99.5));
    assert_eq!(alt2.phase.phase_set, Some(1000));
    assert_eq!(alt2.m5mc, Some(210));
    assert_eq!(alt2.m5hmc, Some(15));
    let proj = alt2.local_alleles.as_ref().unwrap();
    assert_eq!(proj.laa, vec![2]);
    assert_eq!(proj.lad, vec![25, 25]);
    assert_eq!(proj.lpl, vec![500, 0, 800]);
    let (re_ad, re_pl) = proj.reconstruct_global(2).unwrap();
    assert_eq!(re_ad, vec![25, 0, 25]);
    assert_eq!(re_pl, vec![500, 500, 1000, 0, 500, 800]);
    assert!(alt2.ext_tags.contains(&(
        "INFO:VENDOR_TAG".to_owned(),
        ExtTagValue::Str("abc".to_owned())
    )));
    assert!(
        alt2.ext_tags
            .contains(&("INFO:CUSTOM_FLAG".to_owned(), ExtTagValue::Flag))
    );
    assert!(
        alt2.ext_tags
            .contains(&("FORMAT:VQ".to_owned(), ExtTagValue::Int(77)))
    );

    // 3. SubthresholdWitness captured on 0/0 call with AD=40,3 (vaf_bps = 697 >= 300).
    assert_eq!(decoded.witnesses.len(), 1);
    assert_eq!(decoded.witnesses[0].pos_0based, 299);
    assert_eq!(decoded.witnesses[0].ad_alt, 3);
    assert_eq!(decoded.witnesses[0].dp, 43);

    // 4. SpanningDeletionInterval captured for 3-bp deletion (REF=ATGC, ALT=A).
    assert_eq!(decoded.spanning_deletions.len(), 1);
    let span = decoded.spanning_deletions[0];
    assert_eq!(span.start_0based, 400);
    assert_eq!(span.end_0based_excl, 403);
    assert!(!span.is_hom);

    // 5. SomaticDisjoint routing & LogMicroVaf.
    let som = decoded
        .records
        .iter()
        .find(|r| r.record_id.as_deref() == Some("som1"))
        .unwrap();
    assert_eq!(som.partition, PartitionKind::SomaticDisjoint);
    assert!(som.somatic_vaf.is_some());

    // 6. Mitochondrial chrM LogHeteroplasmy.
    let mt = decoded
        .records
        .iter()
        .find(|r| r.record_id.as_deref() == Some("mt1"))
        .unwrap();
    let hf = mt.heteroplasmy.unwrap().to_fraction();
    assert!(
        (hf - 0.75).abs() < 0.05,
        "expected ~0.75 heteroplasmy, got {hf}"
    );

    // 7. Lossless VCF export -> exact header match + re-ingest semantic match.
    let template = header_store.get(&decoded.header_template_sha256).unwrap();
    let orig_header = VCF42_GVCF_SAMPLE
        .lines()
        .take_while(|l| l.starts_with('#'))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    assert_eq!(
        reconstruct_header(template, &decoded.provenance),
        orig_header
    );

    let exported_vcf =
        export_capsule_vcf_to_string(&decoded, template, &contigs, &VcfExportOptions::default())
            .unwrap();
    // The source does not define `HF`, which the export writes for chrM.
    let hf = "##FORMAT=<ID=HF,Number=1,Type=Float,Description=\"Format float\">\n#CHROM";
    assert!(exported_vcf.starts_with(&orig_header.replace("#CHROM", hf)));

    let mut hs2 = HeaderTemplateStore::new();
    let mut c2 = ContigRegistry::new();
    let reingested = ingest_vcf_str(&exported_vcf, &opts, &mut hs2, &mut c2, None).unwrap();
    assert_eq!(reingested[0].data.ref_blocks, decoded.ref_blocks);
    assert_eq!(reingested[0].data.witnesses.len(), decoded.witnesses.len());
    assert_eq!(
        reingested[0].data.spanning_deletions.len(),
        decoded.spanning_deletions.len()
    );
    let re_alt2 = reingested[0]
        .data
        .records
        .iter()
        .find(|r| r.record_id.as_deref() == Some("rs42") && r.source_alt_index == 2)
        .unwrap();
    assert_eq!(re_alt2.gt, alt2.gt);
    assert_eq!(re_alt2.phase, alt2.phase);
    assert_eq!(re_alt2.m5mc, alt2.m5mc);
    assert_eq!(re_alt2.m5hmc, alt2.m5hmc);
    assert_eq!(
        re_alt2
            .local_alleles
            .as_ref()
            .unwrap()
            .reconstruct_global(2)
            .unwrap(),
        (vec![25, 0, 25], vec![500, 500, 1000, 0, 500, 800])
    );
    assert!(re_alt2.ext_tags.contains(&(
        "INFO:VENDOR_TAG".to_owned(),
        ExtTagValue::Str("abc".to_owned())
    )));
    assert!(
        re_alt2
            .ext_tags
            .contains(&("FORMAT:VQ".to_owned(), ExtTagValue::Int(77)))
    );

    // 8. BCFv2.2 export & re-ingest round-trip.
    let mut bcf_bytes = Vec::new();
    export_capsule_bcf(
        &mut bcf_bytes,
        &decoded,
        template,
        &contigs,
        &VcfExportOptions::default(),
    )
    .unwrap();
    let mut hs3 = HeaderTemplateStore::new();
    let mut c3 = ContigRegistry::new();
    let from_bcf =
        ingest_bcf_reader(Cursor::new(&bcf_bytes), &opts, &mut hs3, &mut c3, None).unwrap();
    assert_eq!(from_bcf[0].sample_name, "NA12878");
    assert_eq!(from_bcf[0].data.ref_blocks, decoded.ref_blocks);
    assert_eq!(from_bcf[0].data.records.len(), decoded.records.len());
}

#[test]
fn vcf45_format_len_local_alleles_and_psl_pso_roundtrip() {
    let mut header_store = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let opts = VcfIngestOptions::default();

    let callsets = ingest_vcf_str(
        VCF45_LOCAL_SAMPLE,
        &opts,
        &mut header_store,
        &mut contigs,
        None,
    )
    .unwrap();
    let data = &callsets[0].data;

    // FORMAT/LEN=25 starting at 0-based 9 -> [9, 34).
    assert_eq!(data.ref_blocks.len(), 1);
    assert_eq!(data.ref_blocks[0].start_0based, 9);
    assert_eq!(data.ref_blocks[0].end_0based_excl, 34);

    let alt3 = data
        .records
        .iter()
        .find(|r| r.source_alt_index == 3)
        .unwrap();
    assert_eq!(alt3.phase.psl, vec![100, 200]);
    assert_eq!(alt3.phase.pso, vec![1, 2]);
    let proj = alt3.local_alleles.as_ref().unwrap();
    assert_eq!(proj.laa, vec![3]);
    assert_eq!(proj.lad, vec![20, 20]);
    assert_eq!(proj.lpl, vec![400, 0, 450]);

    let template = header_store.get(&data.header_template_sha256).unwrap();
    let exported = export_capsule_vcf_to_string(
        data,
        template,
        &contigs,
        &VcfExportOptions {
            ad_pl_mode: AdPlMode::LocalVcf45,
        },
    )
    .unwrap();
    assert!(exported.contains("LAA:LAD:LPL"));
    assert!(exported.contains("PSL:PSO"));
    assert!(exported.contains("LEN"));

    let mut hs2 = HeaderTemplateStore::new();
    let mut c2 = ContigRegistry::new();
    let reingested = ingest_vcf_str(&exported, &opts, &mut hs2, &mut c2, None).unwrap();
    assert_eq!(reingested[0].data.ref_blocks, data.ref_blocks);
    let re_alt3 = reingested[0]
        .data
        .records
        .iter()
        .find(|r| r.source_alt_index == 3)
        .unwrap();
    assert_eq!(re_alt3.phase.psl, vec![100, 200]);
    assert_eq!(re_alt3.phase.pso, vec![1, 2]);
    assert_eq!(re_alt3.local_alleles, alt3.local_alleles);

    // Also round-trip VCFv4.5 (FORMAT/LEN + LAA/LAD/LPL + PSL/PSO) through BCFv2.2!
    let mut bcf_buf = Vec::new();
    export_capsule_bcf(
        &mut bcf_buf,
        data,
        template,
        &contigs,
        &VcfExportOptions {
            ad_pl_mode: AdPlMode::LocalVcf45,
        },
    )
    .unwrap();
    let mut hs3 = HeaderTemplateStore::new();
    let mut c3 = ContigRegistry::new();
    let from_bcf =
        ingest_bcf_reader(Cursor::new(&bcf_buf), &opts, &mut hs3, &mut c3, None).unwrap();
    assert_eq!(from_bcf[0].data.ref_blocks, data.ref_blocks);
    let bcf_alt3 = from_bcf[0]
        .data
        .records
        .iter()
        .find(|r| r.source_alt_index == 3)
        .unwrap();
    assert_eq!(bcf_alt3.phase.psl, vec![100, 200]);
    assert_eq!(bcf_alt3.phase.pso, vec![1, 2]);
    assert_eq!(bcf_alt3.local_alleles, alt3.local_alleles);
}

#[test]
fn ingest_path_autodetects_vcf_bgzf_and_bcf() {
    use std::io::Write as _;

    let tmp = tempfile::tempdir().unwrap();
    let vcf_gz_path = tmp.path().join("sample.vcf.gz");
    {
        let file = std::fs::File::create(&vcf_gz_path).unwrap();
        let mut gz = noodles::bgzf::io::Writer::new(file);
        gz.write_all(VCF42_GVCF_SAMPLE.as_bytes()).unwrap();
        gz.try_finish().unwrap();
    }

    let mut hs = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let opts = VcfIngestOptions::default();
    let from_gz =
        warptile_io::ingest_vcf_or_bcf_path(&vcf_gz_path, &opts, &mut hs, &mut contigs, None)
            .unwrap();
    assert_eq!(from_gz.len(), 1);
    assert_eq!(from_gz[0].sample_name, "NA12878");

    let bcf_path = tmp.path().join("sample.bcf");
    let template = hs.get(&from_gz[0].header_template_sha256).unwrap();
    let bcf_file = std::fs::File::create(&bcf_path).unwrap();
    export_capsule_bcf(
        bcf_file,
        &from_gz[0].data,
        template,
        &contigs,
        &VcfExportOptions::default(),
    )
    .unwrap();

    let mut hs2 = HeaderTemplateStore::new();
    let mut contigs2 = ContigRegistry::new();
    let from_bcf =
        warptile_io::ingest_vcf_or_bcf_path(&bcf_path, &opts, &mut hs2, &mut contigs2, None)
            .unwrap();
    assert_eq!(from_bcf.len(), 1);
    assert_eq!(from_bcf[0].data.ref_blocks, from_gz[0].data.ref_blocks);
    assert_eq!(
        from_bcf[0].data.records.len(),
        from_gz[0].data.records.len()
    );
}

#[tokio::test]
async fn end_to_end_engine_lifecycle_and_cohort_vcf45_export() {
    let cohort_vcf = "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"Ref block len\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3
chr1\t100\tdel_up\tATGC\tA\t90\tPASS\t.\tGT:GQ:DP\t0/0:50:30\t0/0:50:30\t0/1:60:30
chr1\t102\tsnv_down\tT\tG\t95\tPASS\t.\tGT:GQ:DP\t0/1:70:35\t1/1:80:40\t0/0:45:30
";

    let mut header_store = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let opts = VcfIngestOptions {
        base_callset_id: CallsetId(10),
        base_subject_id: GlobalSubjectId(1),
        modality: ModalitySlot::HiFiWgs,
        ..VcfIngestOptions::default()
    };
    let ingested =
        ingest_vcf_str(cohort_vcf, &opts, &mut header_store, &mut contigs, None).unwrap();
    assert_eq!(ingested.len(), 3);
    // All 3 samples deduplicate onto 1 shared VcfHeaderTemplate!
    assert_eq!(header_store.len(), 1);
    assert_eq!(header_store.registrations(), 3);

    // Check delta helpers satisfy algebraic cancellation: insert(v1) + delete(v1) == 0.
    let ins = capsule_to_insert_deltas(&ingested[0].data).unwrap();
    let del = capsule_to_delete_deltas(&ingested[0].data).unwrap();
    assert!(CapsuleDiffer::net_multiplicity([ins.as_slice(), del.as_slice()]).is_empty());

    let mut engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    let receipts = ingest_into_engine(&mut engine, &ingested).await.unwrap();
    assert_eq!(receipts.len(), 3);

    let snv_rec = ingested[0]
        .data
        .records
        .iter()
        .find(|r| r.record_id.as_deref() == Some("snv_down"))
        .unwrap();
    let chr1 = contigs.id_of("chr1").unwrap();
    let query = LocusQuery::at(chr1, 101, VariantClass::Snv).with_allele(snv_rec.allele_uid);

    // Before replace: S1=0/1 (+1), S2=1/1 (+2), S3=0/0. S3 also carries an
    // upstream deletion over 101, but its written genotype wins, so nothing is inferred as `*`.
    let before = engine.query_locus_an(&query).unwrap();
    assert_eq!(before.ac, 3);
    assert_eq!(before.hom_alt_subjects, 1);
    assert_eq!(before.an.star_ac, 0);
    assert_eq!(before.an.an_non_star, 6);
    assert_eq!(before.an.an_total_with_star, 6);

    // Replace S1 (callset 10 -> 20): upgrade S1 from 0/1 to 1/1.
    let s1_v2_vcf = "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t100\tdel_up\tATGC\tA\t90\tPASS\t.\tGT:GQ:DP\t0/0:50:30
chr1\t102\tsnv_down\tT\tG\t95\tPASS\t.\tGT:GQ:DP\t1/1:85:40
";
    let v2_opts = VcfIngestOptions {
        base_callset_id: CallsetId(20),
        base_subject_id: GlobalSubjectId(1),
        modality: ModalitySlot::HiFiWgs,
        ..VcfIngestOptions::default()
    };
    let s1_v2 = ingest_vcf_str(s1_v2_vcf, &v2_opts, &mut header_store, &mut contigs, None).unwrap();
    let rep_deltas = capsule_to_replace_deltas(&ingested[0].data, &s1_v2[0].data).unwrap();
    assert_ne!(rep_deltas.len(), 0);
    engine
        .replace_callset(CallsetId(10), to_callset_submission(&s1_v2[0]))
        .await
        .unwrap();
    let after_replace = engine.query_locus_an(&query).unwrap();
    assert_eq!(after_replace.ac, 4);
    assert_eq!(after_replace.hom_alt_subjects, 2);

    // Delete S2 (callset 11 -> 1/3 = 33.3% tombstones >= 5%) and compact stripe 0.
    engine.delete_callset(CallsetId(11)).unwrap();
    let compacted = engine
        .compact_stripe(SubjectStripeId(0), CompactionOptions { force: false })
        .await
        .unwrap()
        .unwrap();
    assert_eq!(compacted.generation, 1);
    assert_eq!(compacted.purged_subjects, vec![GlobalSubjectId(2)]);

    let after_compact = engine.query_locus_an(&query).unwrap();
    assert_eq!(after_compact.ac, 2);
    assert_eq!(after_compact.hom_alt_subjects, 1);
    assert_eq!(after_compact.an.star_ac, 0);
    assert_eq!(after_compact.an.an_non_star, 4);
    assert_eq!(after_compact.an.an_total_with_star, 4);

    // Export cohort summary VCFv4.5 and verify INFO fields via noodles::vcf reader.
    let AllelePayload::LinearAlt {
        ref_bases,
        alt_bases,
    } = &snv_rec.payload
    else {
        panic!("expected linear alt");
    };
    let site = CohortVariantSite {
        contig: ContigId(chr1.0),
        pos_0based: 101,
        ref_bases: ref_bases.clone(),
        alt_bases: alt_bases.clone(),
        allele_uid: snv_rec.allele_uid,
        variant_class: VariantClass::Snv,
        record_id: Some("snv_down".to_owned()),
        svlen: None,
    };

    let cohort_vcf_out =
        export_cohort_summary_vcf_to_string(&engine, std::slice::from_ref(&site), &contigs)
            .unwrap();
    assert!(cohort_vcf_out.starts_with("##fileformat=VCFv4.5\n"));

    let mut vcf_reader = vcf::io::Reader::new(Cursor::new(cohort_vcf_out.as_bytes()));
    let hdr = vcf_reader.read_header().unwrap();
    let recs: Vec<_> = vcf_reader
        .record_bufs(&hdr)
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(recs.len(), 1);
    let info = recs[0].info();
    assert_eq!(
        format!("{:?}", info.get("AN_NON_STAR")),
        "Some(Some(Integer(4)))"
    );
    assert_eq!(
        format!("{:?}", info.get("STAR_AC")),
        "Some(Some(Integer(0)))"
    );
    assert_eq!(format!("{:?}", info.get("AN")), "Some(Some(Integer(4)))");

    // Also verify cohort summary BCFv2.2 export parses cleanly via noodles::bcf::io::Reader.
    let mut cohort_bcf_bytes = Vec::new();
    export_cohort_summary_bcf(&mut cohort_bcf_bytes, &engine, &[site], &contigs).unwrap();
    let mut bcf_reader = bcf::io::Reader::new(Cursor::new(&cohort_bcf_bytes));
    let bcf_hdr = bcf_reader.read_header().unwrap();
    let bcf_recs: Vec<_> = bcf_reader
        .record_bufs(&bcf_hdr)
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(bcf_recs.len(), 1);
    assert_eq!(bcf_recs[0].reference_sequence_name(), "chr1");
}
