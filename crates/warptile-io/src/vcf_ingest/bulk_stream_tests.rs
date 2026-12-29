//! Streaming bulk ingest against the monolithic collapsing path.

use super::*;
use crate::vcf_ingest::{ingest_vcf_or_bcf_path_collapsing, into_callset_submission};
use noodles::bgzf;
use std::fs::File;
use std::io::Write;
use tempfile::TempDir;
use warptile_capsule::WarpCapsuleReader;
use warptile_catalog::{EngineConfig, LocusQuery, WarptileEngine};
use warptile_core::ReferenceBlockInterval;
use warptile_core::{SexKaryotype, VariantClass};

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

/// Capsules are the same if their parts go to a temporary file after every window, and records are
/// packed after every batch of lines.
fn assert_same_with_file(
    path: &Path,
    config: StreamingBulkConfig,
    expected: &[StreamedCapsule],
) -> Result<(), CoreError> {
    let (mut headers, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let config = StreamingBulkConfig {
        max_held_bytes: 0,
        max_open_records: 0,
        ..config
    };
    let (rest, mut held) = stream_vcf_bulk(
        path,
        &VcfIngestOptions::default(),
        &mut headers,
        &mut contigs,
        None,
        config,
        path.parent().unwrap_or(path),
        |_| Ok(()),
    )?;
    assert_eq!(rest.capsules, []);
    assert_eq!(held.next_capsules(None)?, expected);
    assert_eq!(held.next_capsules(None)?, []);
    Ok(())
}

#[tokio::test]
async fn streaming_vcf_and_bgzf_match_monolithic_bulk_exactly() -> Result<(), CoreError> {
    let vcf = concat!(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=500000>\n##contig=<ID=chr2,length=500000>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"G\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"D\">\n",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Q\">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"A\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1\tS2\tS3\n",
        "chr1\t1000\trs1\tA\tG\t90\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:45:15,15\t0/0:30:40:30,0\t1/1:32:50:0,32\t./.:0:0:0,0\n",
        "chr1\t65531\tdel1\tACGTACGTACGTACGTACGTACGTAC\tA\t90\tPASS\t.\tGT:DP:GQ:AD\t0/1:28:42:14,14\t0/0:30:40:30,0\t0/0:30:40:30,0\t1/1:30:48:0,30\n",
        "chr1\t65541\trs2\tC\tT\t90\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:40:27,3\t0/1:30:45:15,15\t0/0:30:40:30,0\t0/0:30:40:30,0\n",
        "chr1\t70000\trs3\tG\tA\t90\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:40:30,0\t1/1:35:50:0,35\t0/1:30:44:15,15\t0/0:30:40:30,0\n",
        "chr1\t132000\trs4\tT\tC\t90\tPASS\t.\tGT:DP:GQ:AD\t1/1:30:50:0,30\t0/0:30:40:30,0\t0/1:30:45:15,15\t0/1:30:42:15,15\n",
        "chr1\t200000\trs5\tA\tT\t90\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:40:30,0\t0/1:30:45:15,15\t0/0:30:40:30,0\t1/1:30:50:0,30\n",
        "chr2\t2000\trs6\tC\tG\t90\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:45:15,15\t0/1:30:45:15,15\t0/0:30:40:30,0\t0/0:30:40:30,0\n",
        "chr2\t72000\trs7\tG\tT\t90\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:40:30,0\t0/0:30:40:30,0\t1/1:30:50:0,30\t0/1:30:44:15,15\n",
        "chr2\t135000\trs8\tT\tA\t90\tPASS\t.\tGT:DP:GQ:AD\t1/1:30:50:0,30\t0/0:30:40:30,0\t0/0:30:40:30,0\t0/1:30:45:15,15\n",
    );
    let io_e = |e: std::io::Error| CoreError::Storage(e.to_string());
    let dir = TempDir::new().map_err(io_e)?;
    let (plain, gz) = (dir.path().join("c.vcf"), dir.path().join("c.vcf.gz"));
    std::fs::write(&plain, vcf).map_err(io_e)?;
    let mut w = bgzf::io::Writer::new(File::create(&gz).map_err(io_e)?);
    w.write_all(vcf.as_bytes()).map_err(io_e)?;
    let _ = w.finish().map_err(io_e)?;

    let opts = VcfIngestOptions::default();
    let (mut mh, mut mc) = (HeaderTemplateStore::new(), ContigRegistry::new());
    let mono_in = ingest_vcf_or_bcf_path_collapsing(&plain, &opts, &mut mh, &mut mc, None)?;
    let mono_data: Vec<_> = mono_in.iter().map(|c| c.data.clone()).collect();
    let cfg = EngineConfig {
        durable_wal: false,
        ..EngineConfig::default()
    };
    let mut mono = WarptileEngine::init_in_memory(cfg.clone()).await?;
    let subs = mono_in.into_iter().map(into_callset_submission).collect();
    let _ = mono.ingest_bulk_and_compact(subs, SexKaryotype::XX).await?;

    for (path, cw, raw_pack) in [(&plain, 1_usize, true), (&gz, 2_usize, false)] {
        let mut sh = HeaderTemplateStore::new();
        let mut sc = ContigRegistry::new();
        let mut chunks = Vec::new();
        let scfg = StreamingBulkConfig {
            chunk_windows: cw,
            raw_sections_for_pack: raw_pack,
            ..StreamingBulkConfig::default()
        };
        let out = stream_vcf_bulk_collapsing(path, &opts, &mut sh, &mut sc, None, scfg, |c| {
            chunks.push(c);
            Ok(())
        })?;
        assert!(out.chunks_emitted >= 4 && out.unique_sites.len() == 9);
        assert_same_with_file(path, scfg, &out.capsules)?;
        for (streamed, expected) in out.capsules.iter().zip(&mono_data) {
            let reader = WarpCapsuleReader::open(&streamed.capsule_bytes, None)?;
            assert_eq!(reader.header().is_raw_sections(), raw_pack);
            let mut decoded = reader.read_all()?;
            assert_blocks_cover(&decoded.ref_blocks, &expected.ref_blocks);
            decoded.ref_blocks.clone_from(&expected.ref_blocks);
            assert_eq!(decoded, *expected);
        }

        let mut eng = WarptileEngine::init_in_memory(cfg.clone()).await?;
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
        let caps = out
            .capsules
            .into_iter()
            .map(StreamedCapsule::into_payload_tuple);
        let _ = sess.finish_with_capsules(&mut eng, caps).await?;
        assert_eq!(
            eng.current_snapshot().counts,
            mono.current_snapshot().counts
        );
        for s in &out.unique_sites {
            let q =
                LocusQuery::at(s.contig, s.pos_0based, s.variant_class).with_allele(s.allele_uid);
            assert_eq!(eng.query_locus_an(&q)?, mono.query_locus_an(&q)?);
            assert_eq!(eng.query_carriers(&q)?, mono.query_carriers(&q)?);
        }
        for (name, end) in [("chr1", 262_144_u32), ("chr2", 196_608_u32)] {
            let c = sc.register(name)?;
            let got = eng.query_region_summary(c, 0, end, VariantClass::Snv)?;
            let exp = mono.query_region_summary(c, 0, end, VariantClass::Snv)?;
            assert_eq!(got, exp);
        }
    }
    Ok(())
}

mod chunk_window_tests {
    #![allow(clippy::unwrap_used)]

    use std::fmt::Write as _;
    use std::io::Cursor;

    use super::super::*;

    #[test]
    fn columnar_gvcf_respects_chunk_windows_and_open_row_bound() {
        assert_eq!(StreamingBulkConfig::default().chunk_windows, 1);

        let mut gvcf = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=500000>\n\
             ##ALT=<ID=NON_REF,Description=\"Non-ref\">\n\
             ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"G\">\n\
             ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"D\">\n\
             ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Q\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\n",
        );
        for win in 0_u32..5 {
            let start = win * 65_536 + 100;
            writeln!(
                gvcf,
                "chr1\t{start}\t.\tA\t<NON_REF>\t.\t.\tEND={}\tGT:DP:GQ\t0/0:30:40",
                start + 1_000
            )
            .unwrap();
        }
        let opts = VcfIngestOptions {
            storage_profile: StorageProfile::LocusGt,
            ..VcfIngestOptions::default()
        };
        let cfg = StreamingBulkConfig {
            chunk_windows: 4,
            storage_profile: StorageProfile::LocusGt,
            columnar: true,
            ..StreamingBulkConfig::default()
        };
        let run = |c: StreamingBulkConfig| {
            let (mut hs, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::new());
            stream_vcf_reader_bulk_collapsing(
                Cursor::new(gvcf.as_bytes()),
                &opts,
                &mut hs,
                &mut contigs,
                None,
                c,
                |_| Ok(()),
            )
            .unwrap()
            .chunks_emitted
        };
        assert_eq!(run(cfg), 2);
        // Hitting `max_open_records` flushes before `chunk_windows` to bound memory.
        assert_eq!(
            run(StreamingBulkConfig {
                max_open_records: 2,
                ..cfg
            }),
            3
        );
    }
}
