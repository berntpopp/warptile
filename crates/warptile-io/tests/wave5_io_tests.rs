//! Integration tests for Wave 5 streaming bulk IO upgrades:
//! - Default `chunk_windows = 1` and `StorageProfile` (`LocusBcf` / `LocusGt`) support
//! - Zero `.blob` packs for locus-only modes and zero `.wtl.col` sidecars for `LocusGt`
//! - Exact `AN`/`AC`/`carriers` parity between `ClinicalDual`, `LocusBcf`, and `LocusGt`
//! - Gapless consecutive-site band-transition bridging without bridging across `./.` or `Band0`
//! - Non-spanning short indel bridging (`REF=A/ALT=ATG`, `REF=CT/ALT=C`)
//! - Batch KEK provisioning via `FileEnvelopeKeyring` before streaming encryption

use std::io::Cursor;
use std::path::Path;

use tempfile::TempDir;
use warptile_capsule::{FileEnvelopeKeyring, HeaderTemplateStore, WarpCapsuleReader};
use warptile_catalog::{EngineConfig, LocusQuery, WarptileEngine};
use warptile_core::{
    CallabilityBand, CoreError, EnvelopeCryptor, SexKaryotype, StorageProfile, VariantClass,
};
use warptile_io::{
    ContigRegistry, StreamedCallsetMeta, StreamedCapsule, StreamingBulkConfig, VcfIngestOptions,
    ingest_vcf_str_collapsing, stream_vcf_reader_bulk_collapsing,
};

fn count_files_with_suffix(dir: &Path, suffix: &str) -> Result<usize, CoreError> {
    fn walk(path: &Path, suffix: &str, total: &mut usize) -> Result<(), CoreError> {
        let entries = std::fs::read_dir(path)
            .map_err(|e| CoreError::Storage(format!("read_dir {}: {e}", path.display())))?;
        for entry in entries {
            let entry = entry.map_err(|e| CoreError::Storage(e.to_string()))?;
            let p = entry.path();
            if p.is_dir() {
                walk(&p, suffix, total)?;
            } else if p
                .file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|name| name.ends_with(suffix))
            {
                *total = total.saturating_add(1);
            }
        }
        Ok(())
    }
    let mut total = 0_usize;
    walk(dir, suffix, &mut total)?;
    Ok(total)
}

const MULTI_WINDOW_COHORT_VCF: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=500000>
##contig=<ID=chr2,length=500000>
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1\tS2\tS3\tS4\tS5
chr1\t1000\trs1\tA\tG\t99\tPASS\tDP=30\tGT:AD:DP:GQ:PL\t0/0:30,0:30:45:0,90,900\t0/1:15,15:30:45:120,0,150\t1/1:0,30:30:50:900,90,0\t./.:0,0:0:0:0,0,0\t0/0:20,0:20:24:0,60,600\t0/0:0,0:0:0:0,0,0
chr1\t1200\trs2\tC\tT\t95\tPASS\tDP=30\tGT:AD:DP:GQ:PL\t0/0:24,0:24:25:0,60,600\t0/0:27,3:30:40:0,60,600\t0|1:14,16:30:44:140,0,120\t0/0:30,0:30:40:0,90,900\t1|0:15,15:30:42:130,0,140\t1|1:0,32:32:50:900,96,0
chr1\t1500\tins1\tG\tGAT\t90\tPASS\tDP=30\tGT:AD:DP:GQ:PL\t0/1:15,15:30:45:120,0,150\t0/0:30,0:30:40:0,90,900\t0/0:30,0:30:40:0,90,900\t0/0:30,0:30:40:0,90,900\t0/0:30,0:30:40:0,90,900\t0/0:30,0:30:40:0,90,900
chr1\t65531\tdel1\tACGTACGTAC\tA\t90\tPASS\tDP=30\tGT:AD:DP:GQ:PL\t0/1:15,15:30:45:120,0,150\t0/0:30,0:30:40:0,90,900\t0/0:30,0:30:40:0,90,900\t1/1:0,30:30:48:900,90,0\t0/0:30,0:30:40:0,90,900\t./.:0,0:0:0:0,0,0
chr1\t70000\tma1\tT\tC,G\t95\tPASS\tDP=32\tGT:AD:DP:GQ:PL\t0/1:16,16,0:32:45:120,0,150,200,200,400\t1/2:0,15,17:32:50:400,150,180,140,0,160\t0/0:32,0,0:32:40:0,90,900,90,900,900\t./.:0,0,0:0:0:0,0,0,0,0,0\t0/0:20,0,0:20:25:0,60,600,60,600,600\t0/2:16,0,16:32:45:200,200,400,0,150,180
chr2\t2000\trs3\tG\tA\t99\tPASS\tDP=30\tGT:AD:DP:GQ:PL\t1/1:0,30:30:50:900,90,0\t0/0:30,0:30:40:0,90,900\t0/1:15,15:30:45:120,0,150\t0/0:30,0:30:40:0,90,900\t./.:0,0:0:0:0,0,0\t0/0:30,0:30:40:0,90,900
chr2\t72000\trs4\tC\tG\t99\tPASS\tDP=30\tGT:AD:DP:GQ:PL\t0/0:30,0:30:40:0,90,900\t0/1:15,15:30:45:120,0,150\t./.:0,0:0:0:0,0,0\t1/1:0,30:30:50:900,90,0\t0/0:30,0:30:40:0,90,900\t0/1:15,15:30:45:120,0,150
";

#[test]
fn default_configs_use_single_window_chunks_and_clinical_dual() {
    let scfg = StreamingBulkConfig::default();
    assert_eq!(scfg.chunk_windows, 1);
    assert!(scfg.raw_sections_for_pack);
    assert_eq!(scfg.storage_profile, StorageProfile::ClinicalDual);

    let opts = VcfIngestOptions::default();
    assert_eq!(opts.storage_profile, StorageProfile::ClinicalDual);
}

async fn ingest_profile_into_local_dir(
    dir: &Path,
    vcf: &str,
    profile: StorageProfile,
) -> Result<
    (
        WarptileEngine,
        ContigRegistry,
        Vec<warptile_io::CohortVariantSite>,
    ),
    CoreError,
> {
    let opts = VcfIngestOptions {
        storage_profile: profile,
        ..VcfIngestOptions::default()
    };
    let scfg = StreamingBulkConfig {
        storage_profile: profile,
        ..StreamingBulkConfig::default()
    };
    let mut headers = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let mut chunks = Vec::new();
    let out = stream_vcf_reader_bulk_collapsing(
        Cursor::new(vcf.as_bytes()),
        &opts,
        &mut headers,
        &mut contigs,
        None,
        scfg,
        |ch| {
            chunks.push(ch);
            Ok(())
        },
    )?;

    if profile.is_locus_only() {
        assert_eq!(
            out.capsules.len(),
            0,
            "profile {profile:?} must skip Axis 1 capsule assembly"
        );
    } else {
        assert_eq!(out.capsules.len(), out.callsets_meta.len());
    }
    assert!(out.chunks_emitted >= 4);

    let cfg = EngineConfig {
        storage_profile: profile,
        durable_wal: false,
        ..EngineConfig::default()
    };
    let mut eng = WarptileEngine::open_local(dir, cfg).await?;
    let meta = out
        .callsets_meta
        .iter()
        .map(StreamedCallsetMeta::as_meta_tuple);
    let mut sess = eng.begin_bulk_window_ingest(meta, SexKaryotype::XX)?;
    for ch in chunks {
        sess.record_counts(ch.record_count, ch.ref_block_count);
        let _ = sess
            .compact_and_upload_window_chunk(&mut eng, ch.facts_by_stripe_window)
            .await?;
    }
    if profile.is_locus_only() {
        let _ = sess.finish_locus_only(&mut eng).await?;
    } else {
        let caps = out
            .capsules
            .into_iter()
            .map(StreamedCapsule::into_payload_tuple);
        let _ = sess.finish_with_capsules(&mut eng, caps).await?;
    }
    Ok((eng, contigs, out.unique_sites))
}

#[tokio::test]
async fn locus_bcf_and_locus_gt_match_dual_axis_and_omit_blobs_and_aux() -> Result<(), CoreError> {
    let io_e = |e: std::io::Error| CoreError::Storage(e.to_string());
    let dir_dual = TempDir::new().map_err(io_e)?;
    let dir_bcf = TempDir::new().map_err(io_e)?;
    let dir_gt = TempDir::new().map_err(io_e)?;

    let (eng_dual, mut contigs, sites) = ingest_profile_into_local_dir(
        dir_dual.path(),
        MULTI_WINDOW_COHORT_VCF,
        StorageProfile::ClinicalDual,
    )
    .await?;
    let (eng_bcf, _, sites_bcf) = ingest_profile_into_local_dir(
        dir_bcf.path(),
        MULTI_WINDOW_COHORT_VCF,
        StorageProfile::LocusBcf,
    )
    .await?;
    let (eng_gt, _, sites_gt) = ingest_profile_into_local_dir(
        dir_gt.path(),
        MULTI_WINDOW_COHORT_VCF,
        StorageProfile::LocusGt,
    )
    .await?;

    assert_eq!(sites.len(), sites_bcf.len());
    assert_eq!(sites.len(), sites_gt.len());

    // On-disk artifact verification:
    // - ClinicalDual writes `.blob` packs AND `.wtl.col` sidecars.
    // - LocusBcf writes 0 `.blob` packs AND keeps `.wtl.col` sidecars.
    // - LocusGt writes 0 `.blob` packs AND 0 `.wtl.col` sidecars.
    assert!(count_files_with_suffix(dir_dual.path(), ".blob")? > 0);
    assert!(count_files_with_suffix(dir_dual.path(), ".wtl.col")? > 0);
    assert_eq!(count_files_with_suffix(dir_bcf.path(), ".blob")?, 0);
    assert!(count_files_with_suffix(dir_bcf.path(), ".wtl.col")? > 0);
    assert_eq!(count_files_with_suffix(dir_gt.path(), ".blob")?, 0);
    assert_eq!(count_files_with_suffix(dir_gt.path(), ".wtl.col")?, 0);
    assert!(count_files_with_suffix(dir_gt.path(), ".wtl")? > 0);

    // Exact AN, AC, and carrier parity across every site!
    for site in &sites {
        let q = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
            .with_allele(site.allele_uid);
        let r_dual = eng_dual.query_locus_an(&q)?;
        let r_bcf = eng_bcf.query_locus_an(&q)?;
        let r_gt = eng_gt.query_locus_an(&q)?;
        assert_eq!(r_bcf.an, r_dual.an, "LocusBcf AN mismatch at {site:?}");
        assert_eq!(r_bcf.ac, r_dual.ac, "LocusBcf AC mismatch at {site:?}");
        assert_eq!(r_gt.an, r_dual.an, "LocusGt AN mismatch at {site:?}");
        assert_eq!(r_gt.ac, r_dual.ac, "LocusGt AC mismatch at {site:?}");

        let c_dual = eng_dual.query_carriers(&q)?;
        let c_bcf = eng_bcf.query_carriers(&q)?;
        let c_gt = eng_gt.query_carriers(&q)?;
        assert_eq!(c_bcf, c_dual, "LocusBcf carriers mismatch at {site:?}");
        assert_eq!(
            c_gt.len(),
            c_dual.len(),
            "LocusGt carrier count mismatch at {site:?}"
        );
        for (got, exp) in c_gt.iter().zip(&c_dual) {
            assert_eq!(got.subject, exp.subject);
            assert_eq!(got.dosage, exp.dosage);
            assert_eq!(got.hom, exp.hom);
            assert_eq!(got.phased, exp.phased);
            assert_eq!(got.pass, exp.pass);
        }
    }

    for name in ["chr1", "chr2"] {
        let c = contigs.register(name)?;
        assert_eq!(
            eng_bcf.query_region_summary(c, 0, 131_072, VariantClass::Snv)?,
            eng_dual.query_region_summary(c, 0, 131_072, VariantClass::Snv)?
        );
        assert_eq!(
            eng_gt.query_region_summary(c, 0, 131_072, VariantClass::Snv)?,
            eng_dual.query_region_summary(c, 0, 131_072, VariantClass::Snv)?
        );
    }
    Ok(())
}

#[test]
fn locus_gt_collapses_callable_bands_to_band3_and_keeps_missing_uncallable() -> Result<(), CoreError>
{
    let band_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0
chr1\t100\t.\tA\tG\t90\tPASS\t.\tGT:DP:GQ\t0/0:20:10
chr1\t200\t.\tC\tT\t90\tPASS\t.\tGT:DP:GQ\t0/0:20:25
chr1\t300\t.\tG\tA\t90\tPASS\t.\tGT:DP:GQ\t0/0:20:45
chr1\t400\t.\tT\tC\t90\tPASS\t.\tGT:DP:GQ\t0/0:0:0
chr1\t500\t.\tA\tT\t90\tPASS\t.\tGT:DP:GQ\t./.:0:0
chr1\t600\t.\tC\tG\t90\tPASS\t.\tGT:DP:GQ\t0/0:15:12
";
    let mut h_gt = HeaderTemplateStore::new();
    let mut c_gt = ContigRegistry::new();
    let gt_opts = VcfIngestOptions {
        storage_profile: StorageProfile::LocusGt,
        ..VcfIngestOptions::default()
    };
    let collapsed = ingest_vcf_str_collapsing(band_vcf, &gt_opts, &mut h_gt, &mut c_gt, None)?;
    let rbs: Vec<_> = collapsed
        .first()
        .map(|c| {
            c.data
                .ref_blocks
                .iter()
                .map(|b| (b.start_0based, b.end_0based_excl, b.band))
                .collect()
        })
        .unwrap_or_default();
    // POS 100 (Band1), 200 (Band2), 300 (Band3) all collapse to Band3HighPass and coalesce into ONE
    // run [99, 300), while POS 400 (Band0) and POS 500 (./.) remain strictly uncallable, followed
    // by [599, 600) Band3HighPass!
    assert_eq!(
        rbs,
        vec![
            (99, 300, CallabilityBand::Band3HighPass),
            (599, 600, CallabilityBand::Band3HighPass),
        ]
    );
    Ok(())
}

#[tokio::test]
async fn gapless_band_transition_bridging_preserves_exact_missing_and_band0()
-> Result<(), CoreError> {
    let vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1\tS2
chr1\t100\ts1\tA\tG\t90\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:45:30,0\t0/0:30:45:30,0\t0/0:30:45:30,0
chr1\t250\ts2\tA\tATG\t90\tPASS\t.\tGT:DP:GQ:AD\t0/0:20:24:20,0\t./.:0:0:0,0\t0/1:30:45:15,15
chr1\t400\ts3\tCT\tC\t90\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:45:30,0\t0/0:20:24:20,0\t0/1:30:45:15,15
chr1\t550\ts4\tG\tA\t90\tPASS\t.\tGT:DP:GQ:AD\t0/1:20:24:10,10\t0/0:0:0:0,0\t0/0:30:45:30,0
chr1\t700\ts5\tT\tC\t90\tPASS\t.\tGT:DP:GQ:AD\t0/0:20:24:20,0\t0/0:30:45:30,0\t0/0:30:45:30,0
";
    let opts = VcfIngestOptions::default();
    let mut headers = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::new();
    let ingested = ingest_vcf_str_collapsing(vcf, &opts, &mut headers, &mut contigs, None)?;

    let block_tuples = |idx: usize| -> Vec<(u32, u32, CallabilityBand)> {
        ingested
            .get(idx)
            .map(|c| {
                c.data
                    .ref_blocks
                    .iter()
                    .map(|b| (b.start_0based, b.end_0based_excl, b.band))
                    .collect()
            })
            .unwrap_or_default()
    };

    // S0: Band3 at 99 -> Band2 at 249 -> Band3 at 399 -> Band2 ALT at 549 -> Band2 at 699.
    // Inter-site gaps [100, 249), [250, 399), [401, 549) are closed seamlessly (zero Band0 holes)!
    assert_eq!(
        block_tuples(0),
        vec![
            (99, 249, CallabilityBand::Band3HighPass),
            (249, 399, CallabilityBand::Band2Medium),
            (399, 549, CallabilityBand::Band3HighPass),
            (699, 700, CallabilityBand::Band2Medium),
        ]
    );

    // S1: Band3 at 99, ./. at 249, Band2 at 399, Band0 at 549, Band3 at 699.
    // MUST NOT bridge across ./. (249) or Band0 (549)!
    assert_eq!(
        block_tuples(1),
        vec![
            (99, 100, CallabilityBand::Band3HighPass),
            (399, 401, CallabilityBand::Band2Medium),
            (699, 700, CallabilityBand::Band3HighPass),
        ]
    );

    // S2: Band3 0/0 at 99 -> Band3 short insertion (A->ATG) at 249 -> Band3 1-bp del (CT->C) at
    // 399 -> Band3 0/0 at 549 -> Band3 0/0 at 699 => bridged into ONE single [99, 700) Band3 block!
    assert_eq!(
        block_tuples(2),
        vec![(99, 700, CallabilityBand::Band3HighPass)]
    );

    // Verify exact AN at every single VCF site after compacting into WarptileEngine!
    let mut eng = WarptileEngine::init_in_memory(EngineConfig {
        durable_wal: false,
        ..EngineConfig::default()
    })
    .await?;
    let subs = ingested
        .into_iter()
        .map(warptile_io::into_callset_submission)
        .collect();
    let _ = eng.ingest_bulk_and_compact(subs, SexKaryotype::XX).await?;
    let chr1 = contigs.register("chr1")?;
    for (pos_0based, expected_an) in [
        (99_u32, 6_u64),  // S0(B3), S1(B3), S2(B3)
        (249_u32, 4_u64), // S0(B2), S1(./.), S2(ALT)
        (399_u32, 6_u64), // S0(B3), S1(B2), S2(ALT)
        (549_u32, 4_u64), // S0(ALT), S1(Band0), S2(B3)
        (699_u32, 6_u64), // S0(B2), S1(B3), S2(B3)
    ] {
        let q = LocusQuery::at(chr1, pos_0based, VariantClass::Snv);
        let res = eng.query_locus_an(&q)?;
        assert_eq!(
            res.an.an_non_star, expected_an,
            "exact AN at pos {pos_0based}"
        );
    }
    Ok(())
}

#[test]
fn encrypted_streaming_ingest_provisions_file_keyring_in_batch() -> Result<(), CoreError> {
    use warptile_core::GlobalSubjectId;

    let io_e = |e: std::io::Error| CoreError::Storage(e.to_string());
    let dir = TempDir::new().map_err(io_e)?;
    let keyring_path = dir.path().join("batch.keyring");
    let keyring = FileEnvelopeKeyring::open(&keyring_path)?;
    for id in 1_u64..=6 {
        assert!(!keyring.has_active_kek(GlobalSubjectId(id)));
    }

    let opts = VcfIngestOptions::default();
    let mut mh = HeaderTemplateStore::new();
    let mut mc = ContigRegistry::new();
    let mono = ingest_vcf_str_collapsing(MULTI_WINDOW_COHORT_VCF, &opts, &mut mh, &mut mc, None)?;

    let mut sh = HeaderTemplateStore::new();
    let mut sc = ContigRegistry::new();
    let crypt_opt: Option<&dyn EnvelopeCryptor> = Some(&keyring);
    let out = stream_vcf_reader_bulk_collapsing(
        Cursor::new(MULTI_WINDOW_COHORT_VCF.as_bytes()),
        &opts,
        &mut sh,
        &mut sc,
        crypt_opt,
        StreamingBulkConfig::default(),
        |_chunk| Ok(()),
    )?;
    assert_eq!(out.capsules.len(), 6);
    for id in 1_u64..=6 {
        assert!(keyring.has_active_kek(GlobalSubjectId(id)));
    }

    // Re-open the persisted keyring from disk and verify every capsule decrypts to exact parity!
    let reopened = FileEnvelopeKeyring::open(&keyring_path)?;
    for id in 1_u64..=6 {
        assert!(reopened.has_active_kek(GlobalSubjectId(id)));
    }
    for (streamed, expected) in out.capsules.iter().zip(&mono) {
        let reader = WarpCapsuleReader::open(&streamed.capsule_bytes, Some(&reopened))?;
        assert!(reader.header().is_encrypted());
        assert!(!reader.header().is_raw_sections());
        assert_eq!(reader.read_all()?, expected.data);
    }

    // Verify locus-only mode does NOT touch the keyring or emit capsules even when a cryptor is passed.
    let locus_keyring_path = dir.path().join("locus_unused.keyring");
    let locus_keyring = FileEnvelopeKeyring::open(&locus_keyring_path)?;
    let mut lh = HeaderTemplateStore::new();
    let mut lc = ContigRegistry::new();
    let locus_out = stream_vcf_reader_bulk_collapsing(
        Cursor::new(MULTI_WINDOW_COHORT_VCF.as_bytes()),
        &opts,
        &mut lh,
        &mut lc,
        Some(&locus_keyring),
        StreamingBulkConfig {
            storage_profile: StorageProfile::LocusBcf,
            ..StreamingBulkConfig::default()
        },
        |_chunk| Ok(()),
    )?;
    assert_eq!(locus_out.capsules.len(), 0);
    for id in 1_u64..=6 {
        assert!(!locus_keyring.has_active_kek(GlobalSubjectId(id)));
    }
    Ok(())
}
