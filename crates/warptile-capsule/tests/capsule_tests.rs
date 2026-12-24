//! Integration tests: `.warp` round-trips, seekable reads, header dedup, and envelopes.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::missing_panics_doc,
    clippy::assert_is_empty
)]

mod common;

use common::{basic_record, coord, empty_capsule, ref_block, rich_record, span, witness};
use warptile_capsule::crypto::{envelope_subject, open_envelope, seal_envelope};
use warptile_capsule::format::WARP_FOOTER_LEN;
use warptile_capsule::{
    CapsuleMode, ChaCha20EnvelopeCryptor, HeaderLinePatch, HeaderTemplateStore, QuantizedCall,
    WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter, reconstruct_header, split_vcf_header,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CapsuleVariantRecord, ContigId,
    CoreError, EnvelopeCryptor, GenotypeCall, GlobalSubjectId, LocusAnchor, OrientedNodeStep,
    PartitionKind, sha512t24u,
};

fn lossless_fixture() -> WarpCapsuleData {
    let mut data = empty_capsule(CapsuleMode::LosslessClinical);
    data.partition = PartitionKind::SomaticDisjoint;
    let snv = basic_record(
        1,
        10_000,
        b"C",
        b"T",
        GenotypeCall::diploid(Some(0), Some(1), false),
    );
    let del = basic_record(
        1,
        20_000,
        b"ACGTT",
        b"A",
        GenotypeCall::diploid(Some(1), Some(1), true),
    );
    let rich = rich_record(1, 2_100_000, 7);
    let mut novel = basic_record(2, 5, b"G", b"G", GenotypeCall::haploid(Some(1)));
    novel.payload = AllelePayload::NovelAssemblySeq {
        seq_vrs_digest: sha512t24u(b"ACGTACGTACGT"),
        length_bp: 12,
        inline_preview: b"ACGT".to_vec(),
    };
    novel.flags = AlleleFlags::IS_NOVEL_SEQ;
    novel.allele_uid = AlleleUid::compute(coord(), &novel.anchor, &novel.payload);
    let mut repeat = basic_record(
        2,
        900,
        b"A",
        b"T",
        GenotypeCall::diploid(Some(1), None, false),
    );
    repeat.anchor = LocusAnchor::RegionRepeat {
        contig: ContigId(2),
        start_0based: 900,
        end_0based: 960,
        motif_digest: [9; 8],
    };
    repeat.payload = AllelePayload::RepeatDiplotype {
        repeat_unit_counts: vec![12, 40],
        star_allele_tag: Some("*1/*4".to_owned()),
    };
    repeat.allele_uid = AlleleUid::compute(coord(), &repeat.anchor, &repeat.payload);
    let mut graph = basic_record(
        0,
        0,
        b"A",
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), true),
    );
    graph.anchor = LocusAnchor::GraphSnarl {
        start_node_id: u64::MAX - 3,
        start_orient_rev: true,
        end_node_id: 77,
        end_orient_rev: false,
    };
    graph.payload = AllelePayload::GraphWalk {
        steps: vec![
            OrientedNodeStep {
                node_id: u64::MAX,
                reverse: true,
            },
            OrientedNodeStep {
                node_id: 5,
                reverse: false,
            },
        ],
    };
    // Deliberately non-derivable identifier exercises the explicit-UID escape path.
    graph.allele_uid = AlleleUid::compute(coord(), &snv.anchor, &graph.payload);
    data.records = vec![snv.clone(), del.clone(), rich, novel, repeat, graph];
    data.ref_blocks = vec![
        ref_block(1, 0, 9_999, CallabilityBand::Band3HighPass),
        ref_block(1, 10_001, 19_999, CallabilityBand::Band1Low),
        ref_block(2, 0, 5, CallabilityBand::Band0Uncallable),
    ];
    data.spanning_deletions = vec![
        warptile_core::SpanningDeletionInterval {
            called_ploidy: Some(1),
            is_hom: true,
            ..span(1, 20_001, 20_005, del.allele_uid)
        },
        span(1, 30_000, 30_010, snv.anchor_uid_variant()),
    ];
    data.witnesses = vec![
        witness(1, 15_000, snv.allele_uid),
        witness(2, 3, [1; 64].into_uid()),
    ];
    data
}

trait UidExt {
    fn anchor_uid_variant(&self) -> AlleleUid;
}
impl UidExt for warptile_core::CapsuleVariantRecord {
    fn anchor_uid_variant(&self) -> AlleleUid {
        let mut uid = self.allele_uid;
        uid.vrs_digest[0] ^= 0xFF;
        uid
    }
}
trait IntoUid {
    fn into_uid(self) -> AlleleUid;
}
impl IntoUid for [u8; 64] {
    fn into_uid(self) -> AlleleUid {
        AlleleUid::from_bytes(self).unwrap()
    }
}

#[test]
fn lossless_clinical_round_trip_preserves_every_field() {
    let data = lossless_fixture();
    let bytes = WarpCapsuleWriter::write(&data, None).unwrap();
    let reader = WarpCapsuleReader::open(&bytes, None).unwrap();
    assert_eq!(reader.mode(), CapsuleMode::LosslessClinical);
    assert_eq!(reader.partition(), PartitionKind::SomaticDisjoint);
    assert!(!reader.header().is_encrypted());
    assert_eq!(reader.header().header_template_sha256, [0xAB; 32]);
    assert_eq!(reader.provenance(), &data.provenance);
    assert_eq!(
        reader.list_contigs(),
        vec![ContigId(1), ContigId(2), warptile_capsule::GRAPH_CONTIG]
    );
    let back = reader.read_all().unwrap();
    assert_eq!(back, data.canonicalized());
    let rich = back.records.iter().find(|r| r.record_id.is_some()).unwrap();
    let la = rich.local_alleles.as_ref().unwrap();
    assert_eq!(la.laa, vec![2, 3]);
    assert!(!la.residual_pl.is_empty());
    assert_eq!(rich.phase.pso, vec![0, 1]);
    assert_eq!((rich.m5mc, rich.m5hmc), (Some(17), Some(3)));
    assert_eq!(rich.ext_tags.len(), 6);
    assert_eq!(reader.footer().record_count, 6);
    assert_eq!(reader.footer().ref_block_count, 3);
}

#[test]
fn empty_capsule_round_trips() {
    let data = empty_capsule(CapsuleMode::QuantizedBiobank);
    let bytes = WarpCapsuleWriter::write(&data, None).unwrap();
    let reader = WarpCapsuleReader::open(&bytes, None).unwrap();
    assert!(reader.list_contigs().is_empty());
    assert_eq!(reader.read_all().unwrap(), data);
    assert!(reader.read_contig(ContigId(3)).unwrap().records.is_empty());
}

fn biobank_fixture(mode: CapsuleMode, n: u32) -> WarpCapsuleData {
    let mut data = empty_capsule(mode);
    for i in 0..n {
        let contig = u16::try_from(1 + i % 3).unwrap();
        let pos = 1_000 + i * 997;
        let mut rec = if i % 5 == 0 {
            rich_record(contig, pos, i)
        } else {
            let alt: &[u8] = [b"A", b"C", b"G"][usize::try_from(i % 3).unwrap()];
            let gt = GenotypeCall::diploid(Some(u16::from(i % 2 == 0)), Some(1), i % 4 == 0);
            basic_record(contig, pos, b"T", alt, gt)
        };
        rec.gq = u8::try_from(i % 100).unwrap();
        rec.dp = 10 + i % 300;
        data.records.push(rec);
    }
    data.records.sort_by_key(warptile_capsule::record_contig);
    data
}

#[test]
fn quantized_biobank_round_trip_is_smaller_than_lossless() {
    let lossless = biobank_fixture(CapsuleMode::LosslessClinical, 3_000);
    let mut quantized = lossless.clone();
    quantized.mode = CapsuleMode::QuantizedBiobank;
    let lossless_bytes = WarpCapsuleWriter::write(&lossless, None).unwrap();
    let quantized_bytes = WarpCapsuleWriter::write(&quantized, None).unwrap();
    assert!(
        quantized_bytes.len() < lossless_bytes.len(),
        "quantized {} >= lossless {}",
        quantized_bytes.len(),
        lossless_bytes.len()
    );
    let reader = WarpCapsuleReader::open(&quantized_bytes, None).unwrap();
    assert_eq!(reader.mode(), CapsuleMode::QuantizedBiobank);
    assert_eq!(reader.header().mode_flags & 0x01, 0x01);
    for contig in reader.list_contigs() {
        let calls = reader.read_quantized_contig(contig).unwrap();
        let here = |r: &&CapsuleVariantRecord| warptile_capsule::record_contig(r) == contig;
        let sources = lossless.records.iter().filter(here);
        let expected: Vec<QuantizedCall> =
            sources.clone().map(QuantizedCall::from_record).collect();
        assert_eq!(calls, expected);
        let records = reader.read_contig(contig).unwrap().records;
        for ((call, rec), source) in calls.iter().zip(&records).zip(sources) {
            assert_eq!(rec.allele_uid, call.allele_uid);
            assert_eq!(rec.gt.alleles, source.gt.alleles);
            assert_eq!(rec.source_alt_index, source.source_alt_index);
            assert_eq!(rec.dp, u32::from(call.quality.dp));
        }
    }
    // Lossless capsules can also be viewed as quantized on the fly.
    let lossless_reader = WarpCapsuleReader::open(&lossless_bytes, None).unwrap();
    assert_eq!(
        lossless_reader.read_quantized_contig(ContigId(1)).unwrap(),
        reader.read_quantized_contig(ContigId(1)).unwrap()
    );
    let packed = QuantizedCall::from_record(&lossless.records[0])
        .quality
        .to_bytes();
    assert_eq!(packed.len(), 7);
    let first = &lossless.records[0];
    let q = QuantizedCall::from_record(first).quality;
    assert_eq!(
        warptile_capsule::PackedQuality::from_bytes(packed).unwrap(),
        q
    );
    assert!(q.gq() <= first.gq);
}

#[test]
fn seekable_contig_read_decodes_only_requested_group() {
    let data = biobank_fixture(CapsuleMode::LosslessClinical, 600);
    let mut bytes = WarpCapsuleWriter::write(&data, None).unwrap();
    {
        let reader = WarpCapsuleReader::open(&bytes, None).unwrap();
        assert_eq!(reader.groups_decoded(), 0);
        let part = reader.read_contig(ContigId(2)).unwrap();
        assert_eq!(reader.groups_decoded(), 1);
        assert_eq!(part.records.len(), 200);
        assert!(
            part.records
                .iter()
                .all(|r| warptile_capsule::record_contig(r) == ContigId(2))
        );
    }
    // Corrupt contig 3's stored Zstd group and re-seal the whole-file CRC32.
    let entry = WarpCapsuleReader::open(&bytes, None).unwrap().directory()[2];
    assert_eq!(entry.contig, ContigId(3));
    let target = usize::try_from(entry.offset.0).unwrap() + 5;
    bytes[target] ^= 0x5A;
    let body_end = bytes.len() - WARP_FOOTER_LEN;
    let crc = crc32fast::hash(&bytes[..body_end]).to_le_bytes();
    bytes[body_end + 20..body_end + 24].copy_from_slice(&crc);
    let reader = WarpCapsuleReader::open(&bytes, None).unwrap();
    assert_eq!(reader.read_contig(ContigId(1)).unwrap().records.len(), 200);
    assert!(matches!(
        reader.read_contig(ContigId(3)),
        Err(CoreError::ChecksumMismatch { .. })
    ));
    assert!(reader.read_all().is_err());

    // Without re-sealing, the whole-file CRC32 rejects the capsule at open time.
    let mut corrupt = WarpCapsuleWriter::write(&data, None).unwrap();
    corrupt[100] ^= 1;
    assert!(matches!(
        WarpCapsuleReader::open(&corrupt, None),
        Err(CoreError::ChecksumMismatch { .. })
    ));
    let mut bad_magic = WarpCapsuleWriter::write(&data, None).unwrap();
    let last = bad_magic.len() - 1;
    bad_magic[last] = b'X';
    assert!(matches!(
        WarpCapsuleReader::open(&bad_magic, None),
        Err(CoreError::InvalidMagic { .. })
    ));
    assert!(WarpCapsuleReader::open(&bad_magic[..40], None).is_err());
}

const HEADER_A: &str = "##fileformat=VCFv4.5\n##fileDate=20260101\n##source=DeepVariant-1.6\n\
##contig=<ID=chr1,length=248956422>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##DeepVariantCommandLine=run --sample HG002\n##reference=GRCh38.fa\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n";
const HEADER_B: &str = "##fileformat=VCFv4.5\n##fileDate=20260417\n##source=DeepVariant-1.6\n\
##contig=<ID=chr1,length=248956422>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##DeepVariantCommandLine=run --sample HG003\n##reference=GRCh38.fa\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG003\n";

#[test]
fn header_templates_deduplicate_and_reconstruct_losslessly() {
    let mut store = HeaderTemplateStore::new();
    let (digest_a, diff_a) = store.ingest_vcf_header(HEADER_A).unwrap();
    let (digest_b, diff_b) = store.ingest_vcf_header(HEADER_B).unwrap();
    assert_eq!(digest_a, digest_b);
    assert_eq!(store.len(), 1);
    assert_eq!(store.registrations(), 2);
    assert!(store.contains(&digest_a));
    assert_eq!(diff_a.sample_name, "HG002");
    assert_eq!(diff_a.header_version, "VCFv4.5");
    assert_eq!(
        diff_a.caller_metadata,
        vec![("source".to_owned(), "DeepVariant-1.6".to_owned())]
    );
    assert_eq!(store.reconstruct(&digest_a, &diff_a).unwrap(), HEADER_A);
    assert_eq!(store.reconstruct(&digest_b, &diff_b).unwrap(), HEADER_B);
    let template = store.get(&digest_a).unwrap();
    assert_eq!(template.sha256(), digest_a);
    assert_eq!(template.meta_lines().len(), 3);

    // Override lines replace template lines in place.
    let mut diff_override = diff_a.clone();
    diff_override.override_header_lines.push(HeaderLinePatch {
        position: 2,
        line: "##reference=GRCh38_noalt.fa".to_owned(),
    });
    let patched = reconstruct_header(template, &diff_override);
    assert_eq!(patched, HEADER_A.replace("GRCh38.fa", "GRCh38_noalt.fa"));

    // A different shared line yields a distinct template.
    let other = HEADER_A.replace("GRCh38.fa", "CHM13.fa");
    let (digest_c, _) = store.ingest_vcf_header(&other).unwrap();
    assert_ne!(digest_c, digest_a);
    assert_eq!(store.len(), 2);

    // Store and diff serialization round-trips.
    let encoded = store.wire_encode().unwrap();
    let decoded = HeaderTemplateStore::wire_decode(&encoded).unwrap();
    assert_eq!(decoded, store);
    let mut tampered = encoded.clone();
    tampered[20] ^= 1;
    assert!(HeaderTemplateStore::wire_decode(&tampered).is_err());
    let json = diff_b.to_json().unwrap();
    assert_eq!(
        warptile_capsule::CallsetProvenanceDiff::from_json(&json).unwrap(),
        diff_b
    );

    // Sites-only headers and multi-sample rejection.
    let sites = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let (t, d) = split_vcf_header(sites).unwrap();
    assert_eq!(reconstruct_header(&t, &d), sites);
    let multi = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";
    assert!(split_vcf_header(multi).is_err());
    assert!(split_vcf_header("##fileformat=VCFv4.5\n").is_err());
}

#[test]
fn envelope_round_trip_rejects_tampering_and_truncation() {
    let kek = [0x11; 32];
    let subject = GlobalSubjectId(99);
    let plaintext: Vec<u8> = (0..200_000_u32).map(|i| (i % 251) as u8).collect();
    let env = seal_envelope(&kek, subject, &plaintext).unwrap();
    assert_eq!(&env[..8], b"WARPENC1");
    assert_eq!(envelope_subject(&env).unwrap(), subject);
    assert_eq!(open_envelope(&kek, subject, &env).unwrap(), plaintext);
    let again = seal_envelope(&kek, subject, &plaintext).unwrap();
    assert_ne!(env, again, "fresh DEK and nonces per envelope");
    for idx in [30, 100, 200, 70_000, env.len() - 1] {
        let mut bad = env.clone();
        bad[idx] ^= 0x01;
        assert!(
            open_envelope(&kek, subject, &bad).is_err(),
            "tamper at {idx}"
        );
    }
    assert!(open_envelope(&kek, subject, &env[..env.len() - 16]).is_err());
    assert!(matches!(
        open_envelope(&[0x22; 32], subject, &env),
        Err(CoreError::DecryptionFailed(_))
    ));
    assert!(open_envelope(&kek, GlobalSubjectId(100), &env).is_err());
    let empty = seal_envelope(&kek, subject, &[]).unwrap();
    assert!(open_envelope(&kek, subject, &empty).unwrap().is_empty());
    for exact_len in [65_535_usize, 65_536, 65_537, 131_072] {
        let buf: Vec<u8> = (0..exact_len).map(|i| (i % 251) as u8).collect();
        let sealed = seal_envelope(&kek, subject, &buf).unwrap();
        assert_eq!(open_envelope(&kek, subject, &sealed).unwrap(), buf);
    }
}

fn reseal_footer_crc(bytes: &mut [u8]) {
    let body_end = bytes.len() - WARP_FOOTER_LEN;
    let crc = crc32fast::hash(&bytes[..body_end]).to_le_bytes();
    bytes[body_end + 20..body_end + 24].copy_from_slice(&crc);
}

#[test]
fn encrypted_capsule_round_trip_and_gdpr_shredding() {
    let data = lossless_fixture();
    let cryptor = ChaCha20EnvelopeCryptor::new();
    assert!(matches!(
        WarpCapsuleWriter::write(&data, Some(&cryptor)),
        Err(CoreError::NotFound(_))
    ));
    cryptor.keyring().provision_subject(data.subject).unwrap();
    cryptor.keyring().provision_subject(data.subject).unwrap();
    let bytes = WarpCapsuleWriter::write(&data, Some(&cryptor)).unwrap();
    // On-disk cleartext header conceals contig_count (`0`) when encrypted.
    assert_eq!(
        warptile_capsule::CapsuleHeader::decode(&bytes)
            .unwrap()
            .contig_count,
        0
    );
    let reader = WarpCapsuleReader::open(&bytes, Some(&cryptor)).unwrap();
    assert!(reader.header().is_encrypted());
    assert_eq!(reader.header().contig_count, 3);
    assert_eq!(reader.read_all().unwrap(), data.canonicalized());
    assert!(matches!(
        WarpCapsuleReader::open(&bytes, None),
        Err(CoreError::DecryptionFailed(_))
    ));
    // Plaintext sample names must not leak into the encrypted capsule.
    assert!(!bytes.windows(7).any(|w| w == b"NA12878"));

    // Tampering inside the encrypted directory is rejected by AEAD even with a re-sealed footer CRC.
    let mut tampered = bytes.clone();
    let dir_off = usize::try_from(reader.footer().directory_offset.0).unwrap();
    tampered[dir_off + 40] ^= 0x80;
    reseal_footer_crc(&mut tampered);
    assert!(matches!(
        WarpCapsuleReader::open(&tampered, Some(&cryptor)),
        Err(CoreError::DecryptionFailed(_))
    ));

    cryptor.shred_subject(data.subject).unwrap();
    assert!(cryptor.is_shredded(data.subject));
    assert!(!cryptor.keyring().has_active_kek(data.subject));
    assert!(matches!(
        WarpCapsuleReader::open(&bytes, Some(&cryptor)),
        Err(CoreError::CryptoShredded(s)) if s == data.subject
    ));
    assert!(matches!(
        cryptor.encrypt(data.subject, b"x"),
        Err(CoreError::CryptoShredded(_))
    ));
    assert!(matches!(
        cryptor.keyring().provision_subject(data.subject),
        Err(CoreError::CryptoShredded(_))
    ));
    assert!(matches!(
        cryptor.keyring().import_kek(data.subject, [7; 32]),
        Err(CoreError::CryptoShredded(_))
    ));
    // Other subjects are unaffected.
    let other = GlobalSubjectId(5);
    cryptor.keyring().import_kek(other, [3; 32]).unwrap();
    let env = cryptor.encrypt(other, b"payload").unwrap();
    assert_eq!(cryptor.decrypt(other, &env).unwrap(), b"payload");
    assert!(format!("{cryptor:?}").contains("shredded_subjects: 1"));
}

#[test]
fn quantized_biobank_preserves_multiallelic_other_alt_and_crlf_headers_dedup() {
    // 1) Multi-allelic `1/2` and `1|2` records preserve `OTHER_ALT` instead of degrading to `1/0`.
    let mut cap = empty_capsule(CapsuleMode::QuantizedBiobank);
    let mut rec_alt1 = basic_record(
        1,
        5_000,
        b"A",
        b"C",
        GenotypeCall::diploid(Some(1), Some(2), false),
    );
    rec_alt1.source_alt_index = 1;
    let mut rec_alt2 = basic_record(
        1,
        5_000,
        b"A",
        b"G",
        GenotypeCall::diploid(Some(1), Some(2), true),
    );
    rec_alt2.source_alt_index = 2;
    cap.records = vec![rec_alt1, rec_alt2];

    let bytes = WarpCapsuleWriter::write(&cap, None).unwrap();
    let reader = WarpCapsuleReader::open(&bytes, None).unwrap();
    let qcalls = reader.read_quantized_contig(ContigId(1)).unwrap();
    assert_eq!(qcalls.len(), 2);
    assert!(qcalls[0].has_other_alt());
    assert!(qcalls[1].has_other_alt());
    assert_eq!(
        qcalls[0].quality.genotype(),
        GenotypeCall::diploid(Some(1), Some(2), false)
    );
    assert_eq!(
        qcalls[1].quality.genotype(),
        GenotypeCall::diploid(Some(2), Some(1), true)
    );
    let recs = reader.read_contig(ContigId(1)).unwrap().records;
    assert_eq!(recs[0].gt, GenotypeCall::diploid(Some(1), Some(2), false));
    assert_eq!(recs[1].gt, GenotypeCall::diploid(Some(1), Some(2), true));
    assert_eq!(recs[1].source_alt_index, 2);

    // 2) Windows CRLF VCF headers deduplicate identically to Unix LF headers.
    let mut store = HeaderTemplateStore::new();
    let (digest_lf, _) = store.ingest_vcf_header(HEADER_A).unwrap();
    let crlf_header = HEADER_A.replace('\n', "\r\n");
    let (digest_crlf, diff_crlf) = store.ingest_vcf_header(&crlf_header).unwrap();
    assert_eq!(digest_lf, digest_crlf);
    assert_eq!(store.len(), 1);
    assert_eq!(diff_crlf.sample_name, "HG002");
    assert_eq!(diff_crlf.header_version, "VCFv4.5");
    assert_eq!(
        store.reconstruct(&digest_crlf, &diff_crlf).unwrap(),
        HEADER_A
    );
}
