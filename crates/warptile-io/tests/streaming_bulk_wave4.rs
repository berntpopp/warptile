//! Integration tests for Wave 4 streaming bulk ingest upgrades:
//! - Zero-recompression multi-chunk sealing & stitching (`raw_sections_for_pack: true/false`)
//! - Automatic `raw_sections = false` enforcement when `EnvelopeCryptor` is active
//! - `LosslessClinical` and `QuantizedBiobank` capsule mode preservation
//! - Multi-batch (> 64 lines) reusable line buffer, parallel tab splitting, and biallelic ALT fast
//!   path equivalence against monolithic `ingest_vcf_str_collapsing`.

use std::fmt::Write as _;
use std::io::Cursor;

use warptile_capsule::{
    CapsuleMode, ChaCha20EnvelopeCryptor, HeaderTemplateStore, WarpCapsuleReader,
};
use warptile_catalog::{EngineConfig, LocusQuery, WarptileEngine};
use warptile_core::{
    CoreError, EnvelopeCryptor, GlobalSubjectId, ReferenceBlockInterval, SexKaryotype, VariantClass,
};
use warptile_io::{
    ContigRegistry, StreamedCallsetMeta, StreamedCapsule, StreamingBulkConfig, VcfIngestOptions,
    ingest_vcf_str_collapsing, into_callset_submission, stream_vcf_reader_bulk_collapsing,
};

/// A streamed capsule bridges the gaps between records, so its blocks are fewer and longer: every
/// exact block must lie inside a streamed one of equal quality.
fn assert_blocks_cover(streamed: &[ReferenceBlockInterval], exact: &[ReferenceBlockInterval]) {
    assert!(streamed.len() <= exact.len());
    for want in exact {
        assert!(
            streamed.iter().any(|b| {
                b.contig == want.contig
                    && b.start_0based <= want.start_0based
                    && b.end_0based_excl >= want.end_0based_excl
                    && b.band == want.band
                    && b.attrs.missing == want.attrs.missing
                    && b.attrs.ploidy == want.attrs.ploidy
            }),
            "{want:?} is lost"
        );
    }
}

fn build_multi_batch_vcf(n_samples: usize, n_sites_per_contig: usize) -> String {
    let mut out = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=5000000>\n\
         ##contig=<ID=chr2,length=5000000>\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred likelihoods\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for s in 0..n_samples {
        let _ = write!(out, "\tS{s}");
    }
    out.push('\n');

    let gts = ["0/0", "0/1", "1/0", "1/1", "0|1", "1|0", "1|1", "./."];
    for chrom in ["chr1", "chr2"] {
        for i in 0..n_sites_per_contig {
            // Spread across multiple 64 kb windows (step 2,500 bp => 80 sites spans ~200 kb = 4 windows)
            let pos = 1_000 + i * 2_500;
            if i % 19 == 5 {
                // Spanning deletion line
                let _ = write!(
                    out,
                    "{chrom}\t{pos}\tdel_{chrom}_{i}\tACGTACGTAC\tA\t90\tPASS\tDP=30\tGT:AD:DP:GQ:PL"
                );
                for s in 0..n_samples {
                    if (s + i) % 5 == 0 {
                        out.push_str("\t0/1:15,15:30:45:120,0,150");
                    } else {
                        out.push_str("\t0/0:30,0:30:40:0,90,900");
                    }
                }
                out.push('\n');
                continue;
            }
            if i % 23 == 7 {
                // Multi-allelic site (falls back cleanly from fast biallelic ALT path)
                let _ = write!(
                    out,
                    "{chrom}\t{pos}\tma_{chrom}_{i}\tA\tG,T\t95\tPASS\tDP=32\tGT:AD:DP:GQ:PL"
                );
                for s in 0..n_samples {
                    match (s + i) % 4 {
                        0 => out.push_str("\t0/1:16,16,0:32:45:120,0,150,200,200,400"),
                        1 => out.push_str("\t1/2:0,15,17:32:50:400,150,180,140,0,160"),
                        2 => out.push_str("\t0/0:32,0,0:32:40:0,90,900,90,900,900"),
                        _ => out.push_str("\t./.:0,0,0:0:0:0,0,0,0,0,0"),
                    }
                }
                out.push('\n');
                continue;
            }
            // Standard biallelic SNV exercising fast path for 0/0, ./., and all 6 ALT GTs + witnesses
            let _ = write!(
                out,
                "{chrom}\t{pos}\trs_{chrom}_{i}\tC\tT\t99\tPASS\tDP=30\tGT:AD:DP:GQ:PL"
            );
            for s in 0..n_samples {
                if (s + i) % 17 == 0 {
                    // Sub-threshold ALT witness on hom-ref
                    out.push_str("\t0/0:27,3:30:40:0,60,600");
                    continue;
                }
                let gt = gts.get((s + i) % gts.len()).copied().unwrap_or("0/0");
                match gt {
                    "0/0" => out.push_str("\t0/0:30,0:30:40:0,90,900"),
                    "./." => out.push_str("\t./.:0,0:0:0:0,0,0"),
                    "1/1" | "1|1" => {
                        let _ = write!(out, "\t{gt}:0,32:32:50:900,96,0");
                    }
                    _ => {
                        let _ = write!(out, "\t{gt}:14,16:30:45:140,0,120");
                    }
                }
            }
            out.push('\n');
        }
    }
    out
}

async fn verify_streaming_case(
    vcf: &str,
    n_samples: usize,
    mode: CapsuleMode,
    raw_pack: bool,
    crypt_opt: Option<&dyn EnvelopeCryptor>,
) -> Result<(), CoreError> {
    let eng_cfg = EngineConfig {
        durable_wal: false,
        ..EngineConfig::default()
    };
    let encrypted = crypt_opt.is_some();
    let opts = VcfIngestOptions {
        mode,
        strip_cohort_info: matches!(mode, CapsuleMode::QuantizedBiobank),
        ..VcfIngestOptions::default()
    };

    let mut mh = HeaderTemplateStore::new();
    let mut mc = ContigRegistry::new();
    let mono_in = ingest_vcf_str_collapsing(vcf, &opts, &mut mh, &mut mc, crypt_opt)?;
    let mono_decoded: Vec<_> = mono_in
        .iter()
        .map(|c| WarpCapsuleReader::open(&c.capsule_bytes, crypt_opt)?.read_all())
        .collect::<Result<_, _>>()?;

    let mut mono_eng = WarptileEngine::init_in_memory(eng_cfg.clone()).await?;
    let mono_subs = mono_in.into_iter().map(into_callset_submission).collect();
    let _ = mono_eng
        .ingest_bulk_and_compact(mono_subs, SexKaryotype::XX)
        .await?;

    let mut sh = HeaderTemplateStore::new();
    let mut sc = ContigRegistry::new();
    let mut chunks = Vec::new();
    let scfg = StreamingBulkConfig {
        chunk_windows: 2,
        raw_sections_for_pack: raw_pack,
        ..StreamingBulkConfig::default()
    };
    let out = stream_vcf_reader_bulk_collapsing(
        Cursor::new(vcf.as_bytes()),
        &opts,
        &mut sh,
        &mut sc,
        crypt_opt,
        scfg,
        |chunk| {
            chunks.push(chunk);
            Ok(())
        },
    )?;

    assert!(out.chunks_emitted >= 4);
    assert_eq!(out.capsules.len(), n_samples);

    let expected_raw = raw_pack && !encrypted;
    for (streamed, expected) in out.capsules.iter().zip(&mono_decoded) {
        let reader = WarpCapsuleReader::open(&streamed.capsule_bytes, crypt_opt)?;
        assert_eq!(reader.header().is_raw_sections(), expected_raw);
        assert_eq!(reader.header().is_encrypted(), encrypted);
        let mut decoded = reader.read_all()?;
        assert_eq!(decoded.mode, mode);
        assert_eq!(decoded.records, expected.records);
        assert_blocks_cover(&decoded.ref_blocks, &expected.ref_blocks);
        decoded.ref_blocks.clone_from(&expected.ref_blocks);
        assert_eq!(decoded.spanning_deletions, expected.spanning_deletions);
        assert_eq!(decoded.witnesses, expected.witnesses);
        assert_eq!(decoded, *expected);
    }

    let mut stream_eng = WarptileEngine::init_in_memory(eng_cfg).await?;
    let meta = out
        .callsets_meta
        .iter()
        .map(StreamedCallsetMeta::as_meta_tuple);
    let mut sess = stream_eng.begin_bulk_window_ingest(meta, SexKaryotype::XX)?;
    for ch in chunks {
        sess.record_counts(ch.record_count, ch.ref_block_count);
        let _ = sess
            .compact_and_upload_window_chunk(&mut stream_eng, ch.facts_by_stripe_window)
            .await?;
    }
    let caps = out
        .capsules
        .into_iter()
        .map(StreamedCapsule::into_payload_tuple);
    let _ = sess.finish_with_capsules(&mut stream_eng, caps).await?;

    assert_eq!(
        stream_eng.current_snapshot().counts,
        mono_eng.current_snapshot().counts
    );
    for site in out.unique_sites.iter().take(20) {
        let q = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
            .with_allele(site.allele_uid);
        assert_eq!(stream_eng.query_locus_an(&q)?, mono_eng.query_locus_an(&q)?);
        assert_eq!(stream_eng.query_carriers(&q)?, mono_eng.query_carriers(&q)?);
    }
    for name in ["chr1", "chr2"] {
        let c = sc.register(name)?;
        assert_eq!(
            stream_eng.query_region_summary(c, 0, 262_144, VariantClass::Snv)?,
            mono_eng.query_region_summary(c, 0, 262_144, VariantClass::Snv)?
        );
    }
    Ok(())
}

#[tokio::test]
async fn streaming_bulk_matches_monolithic_across_modes_raw_and_encrypted() -> Result<(), CoreError>
{
    let n_samples = 12_usize;
    let vcf = build_multi_batch_vcf(n_samples, 80);

    let cryptor = ChaCha20EnvelopeCryptor::new();
    for i in 0..n_samples {
        let subj =
            GlobalSubjectId(
                u64::try_from(i + 1).map_err(|_| CoreError::IntegerOverflow {
                    context: "subject id",
                })?,
            );
        cryptor.keyring().provision_subject(subj)?;
    }

    let cases: &[(CapsuleMode, bool, bool)] = &[
        (CapsuleMode::LosslessClinical, true, false),
        (CapsuleMode::LosslessClinical, false, false),
        (CapsuleMode::LosslessClinical, true, true),
        (CapsuleMode::QuantizedBiobank, true, false),
        (CapsuleMode::QuantizedBiobank, true, true),
    ];

    for &(mode, raw_pack, encrypted) in cases {
        let crypt_opt: Option<&dyn EnvelopeCryptor> =
            encrypted.then_some(&cryptor as &dyn EnvelopeCryptor);
        let case = verify_streaming_case(&vcf, n_samples, mode, raw_pack, crypt_opt);
        Box::pin(case).await?;
    }
    Ok(())
}
