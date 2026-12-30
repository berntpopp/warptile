//! `GVCF` co-listed `<NON_REF>`/`<*>`, haploid `PL`, `LAA=.` on `0/0`, `INFO` (`END`/`SVLEN`/`DP`/`AF`),
//! symbolic SV `StructuralClaim` `AlleleUid` distinctness, `BND` case preservation,
//! `NovelAssemblySeq` export, `0/0` collapsing, bounded headers, and contig aliasing tests.

use std::io::{BufReader, Cursor, Read};

use warptile_capsule::{CapsuleMode, HeaderTemplateStore, WarpCapsuleReader, WarpCapsuleWriter};
use warptile_core::{
    AlleleFlags, AllelePayload, CallabilityBand, ContigPloidyKind, CoordSystemDigest, CoreError,
    GenotypeCall, LocusAnchor, SvClaim,
};
use warptile_io::{
    AdPlMode, ContigRegistry, MAX_VCF_HEADER_BYTES, VcfExportOptions, VcfIngestOptions,
    collapse_hom_ref_blocks, export_capsule_bcf, export_capsule_vcf_to_string, ingest_bcf_reader,
    ingest_vcf_reader, ingest_vcf_str, ingest_vcf_str_collapsing, novel_assembly_record,
};

/// Trailing missing values can be left out. That a file has them must make no difference.
#[test]
fn a_missing_laa_does_not_make_ad_inexact() {
    let depth = |sample: &str| {
        let vcf = format!(
            "##fileformat=VCFv4.5\n##contig=<ID=chr1,length=1000>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
             ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
             ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
             ##FORMAT=<ID=LAA,Number=.,Type=Integer,Description=\"l\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
             chr1\t100\t.\tA\tC\t.\tPASS\t.\tGT:AD:DP:LAA\t{sample}\n"
        );
        let (mut headers, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::new());
        let options = VcfIngestOptions::default();
        let callsets = ingest_vcf_str(&vcf, &options, &mut headers, &mut contigs, None).unwrap();
        callsets[0].data.records[0].alt_depth
    };
    assert_eq!(depth("0/1:5,15:20"), Some(15));
    assert_eq!(depth("0/1:5,15:20:."), Some(15));
}

#[test]
fn gvcf_colisted_non_ref_and_haploid_pl_and_laa_dot_roundtrip() {
    let gvcf = "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrX,length=156040895>
##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total Depth\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency\">
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1
chr1\t150\trs_gvcf\tA\tG,<NON_REF>\t99\tPASS\tDP=40;AF=0.5\tGT:GQ:DP:AD:PL\t0/1:99:40:20,19,1:450,0,500,480,30,900
chr1\t250\trs_homref\tC\tT\t.\tPASS\tDP=30\tGT:GQ:DP:AD:PL\t0/0:60:30:30,0:0,90,900
chrX\t5000000\trs_hap\tT\tC,G\t95\tPASS\tDP=50\tGT:GQ:DP:AD:PL\t1:95:50:2,48,0:420,0,510
";

    let mut hs = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let opts = VcfIngestOptions::default();
    let callsets = ingest_vcf_str(gvcf, &opts, &mut hs, &mut contigs, None).unwrap();
    let data = &callsets[0].data;
    let template = hs.get(&data.header_template_sha256).unwrap();

    // 1. Export with GlobalAdPl (and Auto): co-listed `<NON_REF>` + haploid `PL` MUST NOT crash
    //    and MUST preserve `G,<NON_REF>`, `AD=20,19,1`, `PL=450,0,500,480,30,900`, `DP=40`, `AF=0.5`,
    //    and haploid `PL=420,0,510`!
    let vcf_global =
        export_capsule_vcf_to_string(data, template, &contigs, &VcfExportOptions::default())
            .unwrap();
    assert!(
        vcf_global.contains("chr1\t150\trs_gvcf\tA\tG,<NON_REF>"),
        "expected co-listed G,<NON_REF> preserved in:\n{vcf_global}"
    );
    assert!(vcf_global.contains("20,19,1:450,0,500,480,30,900"));
    assert!(vcf_global.contains("DP=40") && vcf_global.contains("AF=0.5"));
    assert!(
        vcf_global.contains("1:95:50:2,48,0:420,0,510"),
        "expected haploid linear PL=420,0,510 preserved in:\n{vcf_global}"
    );

    // 2. Export with LocalVcf45: `0/0` record at chr1:250 MUST emit `LAA=.` (`0/0:60:30:.:30:0`),
    //    and haploid chrX:5000000 MUST emit `LAA=1`, `LAD=2,48`, `LPL=420,0` (length 2, not diploid 3)!
    let vcf_local = export_capsule_vcf_to_string(
        data,
        template,
        &contigs,
        &VcfExportOptions {
            ad_pl_mode: AdPlMode::LocalVcf45,
        },
    )
    .unwrap();
    assert!(
        vcf_local.contains("GT:GQ:DP:LAA:LAD:LPL\t0/0:60:30:.:30:0"),
        "expected VCFv4.5 §1.6.2 LAA=. on 0/0 record in:\n{vcf_local}"
    );
    assert!(
        vcf_local.contains("GT:GQ:DP:LAA:LAD:LPL\t1:95:50:1:2,48:420,0"),
        "expected haploid LPL=420,0 in:\n{vcf_local}"
    );

    // Re-ingest both VCFv4.5 local and BCFv2.2 exports cleanly!
    let mut hs2 = HeaderTemplateStore::new();
    let mut c2 = ContigRegistry::new();
    let re_local = ingest_vcf_str(&vcf_local, &opts, &mut hs2, &mut c2, None).unwrap();
    assert_eq!(re_local[0].data.records.len(), data.records.len());

    let mut bcf_bytes = Vec::new();
    export_capsule_bcf(
        &mut bcf_bytes,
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
        ingest_bcf_reader(Cursor::new(&bcf_bytes), &opts, &mut hs3, &mut c3, None).unwrap();
    assert_eq!(from_bcf[0].data.records.len(), data.records.len());

    // 3. Also test QuantizedBiobank mode on co-listed `<NON_REF>` + multi-allelic `1|2` (`OTHER_ALT`)!
    let multi_het_vcf = "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t500\t.\tA\tC,T,<NON_REF>\t90\tPASS\t.\tGT:GQ:DP:AD\t1|2:99:40:0,20,20,0
";
    let q_opts = VcfIngestOptions {
        mode: CapsuleMode::QuantizedBiobank,
        ..VcfIngestOptions::default()
    };
    let mut hs_q = HeaderTemplateStore::new();
    let mut c_q = ContigRegistry::new();
    let q_ingested = ingest_vcf_str(multi_het_vcf, &q_opts, &mut hs_q, &mut c_q, None).unwrap();
    let q_decoded = WarpCapsuleReader::open(&q_ingested[0].capsule_bytes, None)
        .unwrap()
        .read_all()
        .unwrap();
    let q_tmpl = hs_q.get(&q_decoded.header_template_sha256).unwrap();
    let q_exported =
        export_capsule_vcf_to_string(&q_decoded, q_tmpl, &c_q, &VcfExportOptions::default())
            .unwrap();
    assert!(
        q_exported.contains("chr1\t500\t.\tA\tC,T") && q_exported.contains("1|2:"),
        "expected quantized multi-allelic 1|2 preserved instead of degrading to 1|0:\n{q_exported}"
    );
}

#[test]
fn symbolic_sv_distinct_allele_uids_bnd_case_and_novel_assembly_export() {
    let sv_vcf = "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of variant\">
##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Difference in length between REF and ALT\">
##INFO=<ID=SVCLAIM,Number=A,Type=String,Description=\"Claim type\">
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1000\tdel_50bp\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=1050;SVLEN=-50;SVCLAIM=J\tGT:GQ:DP\t0/1:90:35
chr1\t1000\tdel_5mbp\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=5001000;SVLEN=-5000000;SVCLAIM=DJ\tGT:GQ:DP\t0/1:95:40
chr1\t1000\tdup_5kbp\tN\t<DUP>\t99\tPASS\tSVTYPE=DUP;END=6000;SVLEN=5000;SVCLAIM=D\tGT:GQ:DP\t0/1:85:30
chr1\t2000\tbnd_mate\tg\tg]chr1_Alt:100]\t99\tPASS\tSVTYPE=BND\tGT:GQ:DP\t0/1:80:30
";

    let mut hs = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let opts = VcfIngestOptions::default();
    let ingested = ingest_vcf_str(sv_vcf, &opts, &mut hs, &mut contigs, None).unwrap();
    let mut data = ingested[0].data.clone();
    assert_eq!(data.records.len(), 4);

    let rec_small_del = &data.records[0];
    let rec_huge_del = &data.records[1];
    let r_dup5k = &data.records[2];
    let r_bnd = &data.records[3];

    // 1. 50 bp `<DEL>`, 5 Mbp `<DEL>`, and 5 kbp `<DUP>` at the EXACT same `POS=1000` MUST have
    //    distinct `AlleleUid`s and `StructuralClaim` payloads!
    assert_ne!(rec_small_del.allele_uid, rec_huge_del.allele_uid);
    assert_ne!(rec_small_del.allele_uid, r_dup5k.allele_uid);
    assert_ne!(rec_huge_del.allele_uid, r_dup5k.allele_uid);

    assert!(matches!(
        rec_small_del.payload,
        AllelePayload::StructuralClaim {
            claim: SvClaim::Junction,
            length_bp: -50,
            ..
        }
    ));
    assert!(matches!(
        rec_huge_del.payload,
        AllelePayload::StructuralClaim {
            claim: SvClaim::AbundanceAndJunction,
            length_bp: -5_000_000,
            ..
        }
    ));
    assert!(
        !rec_small_del
            .flags
            .contains(AlleleFlags::IS_BOUNDARY_CROSSING)
    );
    assert!(
        rec_huge_del
            .flags
            .contains(AlleleFlags::IS_BOUNDARY_CROSSING),
        "5 Mbp <DEL> spans 76 64-kb windows and MUST carry IS_BOUNDARY_CROSSING"
    );

    // 2. BND mate contig casing preserved (`chr1_Alt:100` NOT uppercased to `CHR1_ALT:100`),
    //    while leading anchor base `g` is normalized to `G`!
    assert_eq!(
        r_bnd.payload,
        AllelePayload::LinearAlt {
            ref_bases: b"G".to_vec(),
            alt_bases: b"G]chr1_Alt:100]".to_vec(),
        }
    );

    // 3. Append a `NovelAssemblySeq` record (`length_bp = 120 > 32` -> exports as `<INS>` with `END`/`SVLEN`)
    //    and a short `NovelAssemblySeq` (`length_bp = 8 == inline_preview.len()` -> exports inline)!
    let chr1 = contigs.id_of("chr1").unwrap();
    let novel_large = novel_assembly_record(
        CoordSystemDigest::from_descriptor("GRCh38"),
        LocusAnchor::Linear {
            contig: chr1,
            pos_0based: 2999,
            ref_len: 1,
        },
        &[b'A'; 120],
        GenotypeCall::haploid(Some(1)),
        99,
        30,
        Some("asm_ins_120".to_owned()),
    )
    .unwrap();
    let novel_inline = novel_assembly_record(
        CoordSystemDigest::from_descriptor("GRCh38"),
        LocusAnchor::Linear {
            contig: chr1,
            pos_0based: 3999,
            ref_len: 1,
        },
        b"ACGTACGT",
        GenotypeCall::haploid(Some(1)),
        99,
        30,
        Some("asm_ins_8".to_owned()),
    )
    .unwrap();
    data.records.push(novel_large);
    data.records.push(novel_inline);

    // Round-trip through `.warp` binary serialization + VCF & BCF export!
    let warp_bytes = WarpCapsuleWriter::write(&data, None).unwrap();
    let decoded = WarpCapsuleReader::open(&warp_bytes, None)
        .unwrap()
        .read_all()
        .unwrap();
    let tmpl = hs.get(&decoded.header_template_sha256).unwrap();
    let exported =
        export_capsule_vcf_to_string(&decoded, tmpl, &contigs, &VcfExportOptions::default())
            .unwrap();

    // Co-located `<DEL>` 50 bp and `<DEL>` 5 Mbp stayed separate lines with their exact END & SVLEN!
    assert!(exported.contains("chr1\t1000\tdel_50bp\tN\t<DEL>"));
    assert!(exported.contains("END=1050") && exported.contains("SVLEN=-50"));
    assert!(exported.contains("chr1\t1000\tdel_5mbp\tN\t<DEL>"));
    assert!(exported.contains("END=5001000") && exported.contains("SVLEN=-5000000"));
    assert!(exported.contains("G]chr1_Alt:100]"));
    assert!(
        exported.contains("chr1\t3000\tasm_ins_120\tN\t<INS>") && exported.contains("SVLEN=120"),
        "expected NovelAssemblySeq exported as <INS> with SVLEN=120 in:\n{exported}"
    );
    assert!(
        exported.contains("chr1\t4000\tasm_ins_8\tN\tNACGTACGT") && exported.contains("SVLEN=8"),
        "expected short NovelAssemblySeq exported inline with SVLEN=8 in:\n{exported}"
    );

    let mut bcf_buf = Vec::new();
    export_capsule_bcf(
        &mut bcf_buf,
        &decoded,
        tmpl,
        &contigs,
        &VcfExportOptions::default(),
    )
    .unwrap();
    assert_ne!(bcf_buf.len(), 0);
}

struct EndlessHeaderReader {
    emitted: u64,
}

impl Read for EndlessHeaderReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let line = b"##comment=aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa\n";
        let mut written = 0;
        while written + line.len() <= buf.len() {
            buf[written..written + line.len()].copy_from_slice(line);
            written += line.len();
            self.emitted += line.len() as u64;
        }
        if written == 0 && !buf.is_empty() {
            buf[0] = b'#';
            written = 1;
            self.emitted += 1;
        }
        Ok(written)
    }
}

#[test]
fn lossless_hom_ref_collapsing_contig_aliasing_and_header_cap() {
    // 1. Contig name aliasing (`1 <-> chr1`, `MT <-> chrM`, `X <-> chrX`, `Y <-> chrY`, case-insensitive `chr`).
    let mut reg = ContigRegistry::grch38_default();
    let chr1 = reg.id_of("chr1").unwrap();
    assert_eq!(reg.id_of("1"), Some(chr1));
    assert_eq!(reg.id_of("CHR1"), Some(chr1));
    assert_eq!(reg.id_of("Chr1"), Some(chr1));
    assert_eq!(reg.register("1").unwrap(), chr1);
    assert_eq!(reg.len(), 25);

    let mito_id = reg.id_of("chrM").unwrap();
    assert_eq!(reg.id_of("MT"), Some(mito_id));
    assert_eq!(reg.id_of("M"), Some(mito_id));
    assert_eq!(reg.id_of("chrMT"), Some(mito_id));
    assert_eq!(reg.register("MT").unwrap(), mito_id);
    assert_eq!(
        reg.ploidy_kind(reg.id_of("X").unwrap()),
        ContigPloidyKind::ChrX
    );
    assert_eq!(
        reg.ploidy_kind(reg.id_of("Y").unwrap()),
        ContigPloidyKind::ChrY
    );

    // 2. Streaming `ingest_vcf_str_collapsing` & post-hoc `collapse_hom_ref_blocks`:
    let dense_homref_vcf = "\
##fileformat=VCFv4.5
##contig=<ID=1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
1\t100\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP:AD\t0/0:45:30:30,0
1\t101\t.\tC\tT\t.\tPASS\t.\tGT:GQ:DP:AD\t0/0:40:28:27,1
1\t102\t.\tG\tA\t.\tPASS\t.\tGT:GQ:DP:AD\t0/0:50:40:37,3
1\t103\t.\tT\tC\t.\tPASS\t.\tGT:GQ:DP:AD\t0/1:80:35:18,17
";
    let mut hs = HeaderTemplateStore::new();
    let opts = VcfIngestOptions::default();

    let collapsed_stream =
        ingest_vcf_str_collapsing(dense_homref_vcf, &opts, &mut hs, &mut reg, None).unwrap();
    // The called reference covers 100, 101 and 102; the last two also stay as records because of
    // their ALT reads. POS 100 collapsed (`ad_alt=0, vaf=0`); POS 101 (`vaf_bps=357 >= 300`), POS 102 (`ad_alt=3`), POS 103 (`0/1`) kept!
    assert_eq!(collapsed_stream[0].data.records.len(), 3);
    assert_eq!(collapsed_stream[0].data.ref_blocks.len(), 1);
    assert_eq!(collapsed_stream[0].data.ref_blocks[0].start_0based, 99);
    assert_eq!(collapsed_stream[0].data.ref_blocks[0].end_0based_excl, 102);
    assert_eq!(
        collapsed_stream[0].data.ref_blocks[0].band,
        CallabilityBand::Band3HighPass
    );
    assert_eq!(collapsed_stream[0].data.witnesses.len(), 2);

    // Adjacent pure `0/0` records coalesce via `collapse_hom_ref_blocks`:
    let adj_vcf = "\
##fileformat=VCFv4.5
##contig=<ID=chr1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t10\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP:AD\t0/0:45:50:50,0
chr1\t11\t.\tC\tT\t.\tPASS\t.\tGT:GQ:DP:AD\t0/0:40:50:49,1
chr1\t12\t.\tG\tA\t.\tPASS\t.\tGT:GQ:DP:AD\t0/0:50:50:50,0
";
    let mut uncollapsed = ingest_vcf_str(adj_vcf, &opts, &mut hs, &mut reg, None).unwrap();
    assert_eq!(uncollapsed[0].data.records.len(), 3);
    let n_collapsed = collapse_hom_ref_blocks(&mut uncollapsed[0].data, opts.min_dp);
    assert_eq!(n_collapsed, 3);
    assert_eq!(uncollapsed[0].data.records.len(), 0);
    // Coalesced into ONE contiguous ReferenceBlockInterval `[9, 12)` with `min_gq = 40, min_dp = 50`!
    assert_eq!(uncollapsed[0].data.ref_blocks.len(), 1);
    assert_eq!(uncollapsed[0].data.ref_blocks[0].start_0based, 9);
    assert_eq!(uncollapsed[0].data.ref_blocks[0].end_0based_excl, 12);
    assert_eq!(uncollapsed[0].data.ref_blocks[0].min_gq, 40);

    // 3. Synthetic infinite `##comment=...` header stream exceeding `MAX_VCF_HEADER_BYTES` (64 MiB)
    //    is rejected cleanly without unbounded OOM!
    let bomb_reader = BufReader::new(EndlessHeaderReader { emitted: 0 });
    let err = ingest_vcf_reader(bomb_reader, &opts, &mut hs, &mut reg, None).unwrap_err();
    assert!(
        matches!(err, CoreError::Codec(ref msg) if msg.contains(&MAX_VCF_HEADER_BYTES.to_string())),
        "expected MAX_VCF_HEADER_BYTES rejection, got {err:?}"
    );
}

#[tokio::test]
async fn bulk_vcf_collapsing_missing_holes_and_ac_an_parity() {
    use warptile_catalog::{CompactionOptions, EngineConfig, LocusQuery, WarptileEngine};
    use warptile_core::{AllelePayload, LocusAnchor, SubjectStripeId, VariantClass};
    use warptile_io::ingest_owned_into_engine;

    let cohort_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr22,length=50818468>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##INFO=<ID=AC_afr,Number=A,Type=Integer,Description=\"Cohort AFR AC\">
##INFO=<ID=VQSLOD,Number=1,Type=Float,Description=\"Cohort VQSLOD\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4
chr22\t100\trs1\tA\tG\t99\tPASS\tAC_afr=1;VQSLOD=5.2\tGT:AD:DP:GQ:PL\t0/0:30,0:30:90:0,90,900\t0/1:15,15:30:99:300,0,300\t./.:0,0:0:0:0,0,0\t0/0:25,0:25:75:0,75,750
chr22\t150\trs2\tC\tT\t99\tPASS\tAC_afr=2;VQSLOD=4.8\tGT:AD:DP:GQ:PL\t0/0:32,0:32:96:0,96,960\t0/0:28,0:28:84:0,84,840\t0/0:20,0:20:60:0,60,600\t./.:0,0:0:0:0,0,0
chr22\t200\trs3\tG\tA\t99\tPASS\tAC_afr=3;VQSLOD=6.1\tGT:AD:DP:GQ:PL\t0/0:35,0:35:99:0,99,990\t1/1:0,30:30:90:900,90,0\t0/0:22,0:22:66:0,66,660\t0/0:26,0:26:78:0,78,780
";
    let mut hs_full = HeaderTemplateStore::new();
    let mut reg_full = ContigRegistry::grch38_default();
    let full_opts = VcfIngestOptions::default();
    let full_ingested =
        ingest_vcf_str(cohort_vcf, &full_opts, &mut hs_full, &mut reg_full, None).unwrap();

    let mut hs_bulk = HeaderTemplateStore::new();
    let mut reg_bulk = ContigRegistry::grch38_default();
    let bulk_opts = VcfIngestOptions {
        strip_cohort_info: true,
        ..VcfIngestOptions::default()
    };
    let bulk_ingested =
        ingest_vcf_str_collapsing(cohort_vcf, &bulk_opts, &mut hs_bulk, &mut reg_bulk, None)
            .unwrap();

    let starts = |sample: usize| -> Vec<(u32, u32)> {
        let blocks = &bulk_ingested[sample].data.ref_blocks;
        let span = |b: &warptile_core::ReferenceBlockInterval| (b.start_0based, b.end_0based_excl);
        blocks.iter().map(span).collect()
    };
    // S1 is 0/0 at 100, 150 and 200; S4 is 0/0 at 100/200 and explicit ./. at 150 (stored as
    // 1-bp Band0Uncallable so --assume-hom-ref never promotes explicit missing calls, #83.4).
    assert_eq!(bulk_ingested[0].data.records.len(), 0);
    assert_eq!(starts(0), [(99, 100), (149, 150), (199, 200)]);
    assert_eq!(starts(3), [(99, 100), (149, 150), (199, 200)]);
    assert_eq!(bulk_ingested[3].data.records.len(), 0);
    assert_eq!(bulk_ingested[3].data.ref_blocks.len(), 3);
    assert_eq!(
        bulk_ingested[3].data.ref_blocks[1].band,
        warptile_core::CallabilityBand::Band0Uncallable
    );
    // Cohort INFO tags stripped on S2's ALT records!
    assert_eq!(bulk_ingested[1].data.records[0].ext_tags.len(), 0);

    let mut eng_full = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    let mut eng_bulk = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    ingest_owned_into_engine(&mut eng_full, full_ingested)
        .await
        .unwrap();
    ingest_owned_into_engine(&mut eng_bulk, bulk_ingested)
        .await
        .unwrap();
    eng_full
        .compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
        .await
        .unwrap();
    eng_bulk
        .compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
        .await
        .unwrap();

    let chr22 = reg_bulk.id_of("chr22").unwrap();
    for (pos_0b, ref_b, alt_b, exp_ac, exp_an) in [
        (99_u32, b"A".as_slice(), b"G".as_slice(), 1_u64, 6_u64),
        (149_u32, b"C".as_slice(), b"T".as_slice(), 0_u64, 6_u64),
        (199_u32, b"G".as_slice(), b"A".as_slice(), 2_u64, 8_u64),
    ] {
        let uid = warptile_core::AlleleUid::compute(
            bulk_opts.coord_system,
            &LocusAnchor::Linear {
                contig: chr22,
                pos_0based: pos_0b,
                ref_len: 1,
            },
            &AllelePayload::LinearAlt {
                ref_bases: ref_b.to_vec(),
                alt_bases: alt_b.to_vec(),
            },
        );
        let q = LocusQuery::at(chr22, pos_0b, VariantClass::Snv).with_allele(uid);
        let r_full = eng_full.query_locus_an(&q).unwrap();
        let r_bulk = eng_bulk.query_locus_an(&q).unwrap();
        assert_eq!(r_bulk.ac, exp_ac, "pos {pos_0b} AC");
        assert_eq!(r_bulk.an.an_non_star, exp_an, "pos {pos_0b} AN");
        assert_eq!(r_bulk.ac, r_full.ac);
        assert_eq!(r_bulk.an, r_full.an);
    }
}
