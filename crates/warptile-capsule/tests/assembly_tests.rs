//! Integration tests: `PafGafAssemblyCapsule` `cg:Z:` CIGAR projection and QV intervals.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::missing_panics_doc,
    clippy::assert_is_empty
)]

mod common;

use common::{coord, empty_capsule, pseudo_random_bases};
use warptile_capsule::{
    AlignmentFormat, CapsuleMode, PafGafAssemblyCapsule, WarpCapsuleReader, WarpCapsuleWriter,
    parse_alignment_line,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AssemblyCapsule, CallabilityBand, CapsuleVariantRecord, ContigId,
    FlaggerState, GenotypeCall, HaploidQvInterval, LocusAnchor, ModalitySlot, PloidyException,
    sha512t24u,
};

struct Fixture {
    reference: Vec<u8>,
    query: Vec<u8>,
    cigar: String,
    inserted: Vec<u8>,
}

fn other_base(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// Builds a haplotype from `reference[100..1900)` with known edits and its `cg:Z:` CIGAR.
fn fixture() -> Fixture {
    let reference = pseudo_random_bases(2_000, 42);
    let inserted = pseudo_random_bases(60, 7);
    let mut query = pseudo_random_bases(50, 99);
    let r = |a: usize, b: usize| reference[a..b].to_vec();
    query.extend(r(100, 300));
    query.push(other_base(reference[300]));
    query.extend(r(301, 501));
    query.extend_from_slice(b"GA");
    query.extend(r(501, 801));
    query.extend(&inserted);
    query.extend(r(801, 1_000));
    query.extend(r(1_001, 1_200));
    let mut m_block = r(1_205, 1_500);
    m_block[1_400 - 1_205] = other_base(reference[1_400]);
    query.extend(m_block);
    query.extend(r(1_560, 1_900));
    query.extend(pseudo_random_bases(30, 5));
    let cigar = "cg:Z:200=1X200M2I300=60I199=1D199=5D295M60D340=".to_owned();
    Fixture {
        reference,
        query,
        cigar,
        inserted,
    }
}

fn paf_line(f: &Fixture, strand: &str, qstart: usize, qend: usize, target: &str) -> String {
    format!(
        "hap1#ctg1\t{}\t{qstart}\t{qend}\t{strand}\t{target}\t2000\t100\t1900\t1700\t1800\t60\ttp:A:P\t{}",
        f.query.len(),
        f.cigar
    )
}

fn build(f: &Fixture, contig_seq: Vec<u8>) -> PafGafAssemblyCapsule {
    let mut capsule = PafGafAssemblyCapsule::from_contig_sequences(
        "hap1",
        coord(),
        &[("hap1#ctg1".to_owned(), contig_seq)],
    )
    .unwrap();
    capsule.add_reference_sequence("chr1", ContigId(1), &f.reference);
    capsule
}

fn strip_ext(records: &[CapsuleVariantRecord]) -> Vec<CapsuleVariantRecord> {
    records
        .iter()
        .cloned()
        .map(|mut r| {
            r.ext_tags.clear();
            r
        })
        .collect()
}

fn pos_of(rec: &CapsuleVariantRecord) -> (u32, u32) {
    match rec.anchor {
        LocusAnchor::Linear {
            pos_0based,
            ref_len,
            ..
        } => (pos_0based, ref_len),
        _ => panic!("expected linear anchor"),
    }
}

#[test]
fn cigar_projection_emits_snv_indel_novel_and_spanning_deletions() {
    let f = fixture();
    let mut capsule = build(&f, f.query.clone());
    let qend = f.query.len() - 30;
    capsule
        .add_alignment_line(&paf_line(&f, "+", 50, qend, "chr1"), AlignmentFormat::Paf)
        .unwrap();
    assert_eq!(capsule.haplotype_name(), "hap1");
    assert_eq!(capsule.contig_blocks().len(), 1);
    assert!(capsule.contig_blocks()[0].zstd_payload.len() < f.query.len());
    assert_eq!(capsule.contig_sequence("hap1#ctg1").unwrap(), f.query);

    let (records, spans) = capsule.project_variants().unwrap();
    let summary: Vec<(u32, u32)> = records.iter().map(pos_of).collect();
    assert_eq!(
        summary,
        vec![
            (300, 1),
            (500, 1),
            (800, 1),
            (999, 2),
            (1_199, 6),
            (1_400, 1),
            (1_499, 61)
        ]
    );
    let snv = &records[0];
    assert_eq!(
        snv.payload,
        AllelePayload::LinearAlt {
            ref_bases: vec![f.reference[300]],
            alt_bases: vec![other_base(f.reference[300])],
        }
    );
    assert!(snv.flags.contains(AlleleFlags::IS_SNV));
    assert!(
        records[5].flags.contains(AlleleFlags::IS_SNV),
        "M-op mismatch detected"
    );
    assert_eq!(snv.gt, GenotypeCall::haploid(Some(1)));
    assert_eq!(snv.ploidy_override, Some(PloidyException::Haploid));
    assert_eq!(
        records[1].payload,
        AllelePayload::LinearAlt {
            ref_bases: vec![f.reference[500]],
            alt_bases: vec![f.reference[500], b'G', b'A'],
        }
    );
    match &records[2].payload {
        AllelePayload::NovelAssemblySeq {
            seq_vrs_digest,
            length_bp,
            inline_preview,
        } => {
            assert_eq!(*seq_vrs_digest, sha512t24u(&f.inserted));
            assert_eq!(*length_bp, 60);
            assert_eq!(inline_preview.as_slice(), &f.inserted[..16]);
        }
        other => panic!("expected novel sequence, got {other:?}"),
    }
    assert!(
        records[2]
            .flags
            .contains(AlleleFlags::IS_NOVEL_SEQ | AlleleFlags::IS_SV)
    );
    assert_eq!(
        records[3].payload,
        AllelePayload::LinearAlt {
            ref_bases: f.reference[999..1_001].to_vec(),
            alt_bases: vec![f.reference[999]],
        }
    );
    assert_eq!(
        records[6].payload,
        AllelePayload::LinearAlt {
            ref_bases: vec![f.reference[1_499]],
            alt_bases: b"<DEL>".to_vec(),
        }
    );
    assert!(records[6].flags.contains(AlleleFlags::IS_SV));
    let span_bounds: Vec<(u32, u32, bool)> = spans
        .iter()
        .map(|s| (s.start_0based, s.end_0based_excl, s.is_hom))
        .collect();
    assert_eq!(
        span_bounds,
        vec![
            (1_000, 1_001, true),
            (1_200, 1_205, true),
            (1_500, 1_560, true)
        ]
    );
    assert_eq!(spans[0].origin_allele, records[3].allele_uid);
    assert_eq!(spans[1].origin_allele, records[4].allele_uid);
    assert_eq!(spans[2].origin_allele, records[6].allele_uid);
    for rec in &records {
        let recomputed = warptile_core::AlleleUid::compute(coord(), &rec.anchor, &rec.payload);
        assert_eq!(rec.allele_uid, recomputed);
        assert_eq!(rec.filter, vec!["PASS".to_owned()]);
    }
}

#[test]
fn reverse_strand_gaf_projects_identically() {
    let f = fixture();
    let qend = f.query.len() - 30;
    let mut forward = build(&f, f.query.clone());
    forward
        .add_alignment_line(&paf_line(&f, "+", 50, qend, "chr1"), AlignmentFormat::Paf)
        .unwrap();
    let revcomp: Vec<u8> = f
        .query
        .iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect();
    let len = f.query.len();
    let mut reverse = build(&f, revcomp);
    let line = paf_line(&f, "-", len - qend, len - 50, ">chr1");
    reverse
        .add_alignment_line(&line, AlignmentFormat::Gaf)
        .unwrap();
    assert!(reverse.alignments()[0].reverse);
    let (fwd, fwd_spans) = forward.project_variants().unwrap();
    let (rev, rev_spans) = reverse.project_variants().unwrap();
    assert_eq!(strip_ext(&fwd), strip_ext(&rev));
    assert_eq!(fwd_spans, rev_spans);
}

#[test]
fn malformed_alignments_are_rejected() {
    let f = fixture();
    let qend = f.query.len() - 30;
    let mut capsule = build(&f, f.query.clone());
    let short = paf_line(&f, "+", 50, qend - 1, "chr1");
    assert!(
        capsule
            .add_alignment_line(&short, AlignmentFormat::Paf)
            .is_err()
    );
    let unknown = paf_line(&f, "+", 50, qend, "chr9");
    assert!(
        capsule
            .add_alignment_line(&unknown, AlignmentFormat::Paf)
            .is_err()
    );
    let no_cg = "q\t10\t0\t10\t+\tchr1\t2000\t0\t10\t10\t10\t60";
    assert!(parse_alignment_line(no_cg, AlignmentFormat::Paf).is_err());
    let walk = paf_line(&f, "+", 50, qend, ">chr1>chr2");
    assert!(parse_alignment_line(&walk, AlignmentFormat::Gaf).is_err());
}

#[test]
fn flagger_qv_intervals_annotate_calls_and_become_reference_blocks() {
    let f = fixture();
    let mut capsule = build(&f, f.query.clone());
    let qend = f.query.len() - 30;
    capsule
        .add_alignment_line(&paf_line(&f, "+", 50, qend, "chr1"), AlignmentFormat::Paf)
        .unwrap();
    let iv = |start, end, qv, state| HaploidQvInterval {
        contig_name: "chr1".to_owned(),
        start_0based: start,
        end_0based_excl: end,
        merqury_qv: qv,
        flagger_state: state,
    };
    capsule
        .add_qv_interval(iv(0, 1_000, 45, FlaggerState::Callable))
        .unwrap();
    capsule
        .add_qv_interval(iv(1_000, 1_300, 20, FlaggerState::Collapsed))
        .unwrap();
    capsule
        .add_qv_interval(iv(1_300, 2_000, 32, FlaggerState::Callable))
        .unwrap();
    assert!(
        capsule
            .add_qv_interval(iv(10, 5, 1, FlaggerState::Callable))
            .is_err()
    );
    assert_eq!(capsule.flagger_qv_intervals().len(), 3);
    assert!(capsule.flagger_qv_intervals()[0].is_callable(40));

    let (records, spans) = capsule.project_variants().unwrap();
    let annotations: Vec<(u32, u8, String)> = records
        .iter()
        .map(|r| (pos_of(r).0, r.gq, r.filter[0].clone()))
        .collect();
    assert_eq!(annotations[0], (300, 45, "PASS".to_owned()));
    assert_eq!(annotations[4], (1_199, 20, "FlaggerCollapsed".to_owned()));
    assert_eq!(annotations[5], (1_400, 32, "PASS".to_owned()));

    let blocks = capsule.to_reference_blocks().unwrap();
    let bands: Vec<CallabilityBand> = blocks.iter().map(|b| b.band).collect();
    assert_eq!(
        bands,
        vec![
            CallabilityBand::Band3HighPass,
            CallabilityBand::Band0Uncallable,
            CallabilityBand::Band2Medium
        ]
    );
    assert!(blocks.iter().all(|b| b.contig == ContigId(1)));
    assert!(
        blocks
            .iter()
            .all(|b| b.attrs.ploidy == Some(PloidyException::Haploid))
    );

    // Projected assembly data round-trips through a lossless `.warp` capsule.
    let mut data = empty_capsule(CapsuleMode::LosslessClinical);
    data.modality = ModalitySlot::DeNovoAssembly;
    data.records = records;
    data.spanning_deletions = spans;
    data.ref_blocks = blocks;
    let bytes = WarpCapsuleWriter::write(&data, None).unwrap();
    let back = WarpCapsuleReader::open(&bytes, None)
        .unwrap()
        .read_all()
        .unwrap();
    assert_eq!(back, data);

    let mut bad = build(&f, f.query.clone());
    bad.add_qv_interval(HaploidQvInterval {
        contig_name: "chrUn".to_owned(),
        ..iv(0, 10, 50, FlaggerState::Callable)
    })
    .unwrap();
    assert!(bad.to_reference_blocks().is_err());
}

#[test]
fn pos_zero_indels_right_anchor_and_reverse_gaf_path_projects() {
    let reference = b"ACGTACGTAC".to_vec();
    // Insertion of "TT" at pos 0 -> REF="A", ALT="TTA" at pos 0.
    let mut ins_cap = PafGafAssemblyCapsule::from_contig_sequences(
        "hap1",
        coord(),
        &[("c1".to_owned(), b"TTACGTACGTAC".to_vec())],
    )
    .unwrap();
    ins_cap.add_reference_sequence("chr1", ContigId(1), &reference);
    ins_cap
        .add_alignment_line(
            "c1\t12\t0\t12\t+\tchr1\t10\t0\t10\t10\t12\t60\tcg:Z:2I10=",
            AlignmentFormat::Paf,
        )
        .unwrap();
    let (recs, spans) = ins_cap.project_variants().unwrap();
    assert_eq!(recs.len(), 1);
    assert!(spans.is_empty());
    assert_eq!(pos_of(&recs[0]), (0, 1));
    assert_eq!(
        recs[0].payload,
        AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: b"TTA".to_vec(),
        }
    );

    // Deletion of 2 bases ("AC") at pos 0 -> right-anchored on 'G': REF="ACG", ALT="G", span [0, 2).
    let mut del_cap = PafGafAssemblyCapsule::from_contig_sequences(
        "hap1",
        coord(),
        &[("c2".to_owned(), b"GTACGTAC".to_vec())],
    )
    .unwrap();
    del_cap.add_reference_sequence("chr1", ContigId(1), &reference);
    del_cap
        .add_alignment_line(
            "c2\t8\t0\t8\t+\tchr1\t10\t0\t10\t8\t10\t60\tcg:Z:2D8=",
            AlignmentFormat::Paf,
        )
        .unwrap();
    let (recs, spans) = del_cap.project_variants().unwrap();
    assert_eq!(recs.len(), 1);
    assert_eq!(pos_of(&recs[0]), (0, 3));
    assert_eq!(
        recs[0].payload,
        AllelePayload::LinearAlt {
            ref_bases: b"ACG".to_vec(),
            alt_bases: b"G".to_vec(),
        }
    );
    assert_eq!(spans.len(), 1);
    assert_eq!((spans[0].start_0based, spans[0].end_0based_excl), (0, 2));

    // Same deletion expressed as a reverse GAF path `<chr1` (path len 10, target [0, 10), revcomp query).
    let rev_q = b"GTACGTAC".to_vec(); // revcomp("GTACGTAC") == "GTACGTAC"!
    let mut gaf_cap =
        PafGafAssemblyCapsule::from_contig_sequences("hap1", coord(), &[("c2".to_owned(), rev_q)])
            .unwrap();
    gaf_cap.add_reference_sequence("chr1", ContigId(1), &reference);
    gaf_cap
        .add_alignment_line(
            "c2\t8\t0\t8\t+\t<chr1\t10\t0\t10\t8\t10\t60\tcg:Z:8=2D",
            AlignmentFormat::Gaf,
        )
        .unwrap();
    let (gaf_recs, gaf_spans) = gaf_cap.project_variants().unwrap();
    assert_eq!(strip_ext(&gaf_recs), strip_ext(&recs));
    assert_eq!(gaf_spans, spans);
}

#[test]
fn reverse_strand_asm_pos_and_soft_hard_clips_project_accurately() {
    let f = fixture();
    // Wrap the aligned slice in explicit soft (`50S`, `30S`) and hard (`11H`, `7H`) clips across
    // the full query `[0, query.len())` on BOTH `+` and `-` strands.
    let clipped_cigar = format!("cg:Z:11H50S{}30S7H", f.cigar.strip_prefix("cg:Z:").unwrap());
    let qlen = f.query.len();

    let mut fwd_cap = build(&f, f.query.clone());
    let fwd_line = format!(
        "hap1#ctg1\t{qlen}\t0\t{qlen}\t+\tchr1\t2000\t100\t1900\t1700\t1800\t60\t{clipped_cigar}"
    );
    fwd_cap
        .add_alignment_line(&fwd_line, AlignmentFormat::Paf)
        .unwrap();

    let rev_contig = warptile_capsule::reverse_complement(&f.query);
    let mut rev_cap = build(&f, rev_contig.clone());
    let rev_line = format!(
        "hap1#ctg1\t{qlen}\t0\t{qlen}\t-\t>chr1\t2000\t100\t1900\t1700\t1800\t60\t{clipped_cigar}"
    );
    rev_cap
        .add_alignment_line(&rev_line, AlignmentFormat::Gaf)
        .unwrap();

    let (fwd_recs, fwd_spans) = fwd_cap.project_variants().unwrap();
    let (rev_recs, rev_spans) = rev_cap.project_variants().unwrap();
    assert_eq!(strip_ext(&fwd_recs), strip_ext(&rev_recs));
    assert_eq!(fwd_spans, rev_spans);

    // Verify `-`-strand `ASM_POS` points to the exact 0-based start of the 60-bp novel insertion
    // (`op.query_len() - 1` shift fixed) and 2-bp small insertion on `rev_contig`.
    let asm_pos_of = |rec: &CapsuleVariantRecord| -> usize {
        rec.ext_tags
            .iter()
            .find_map(|(k, v)| match (k.as_str(), v) {
                ("ASM_POS", warptile_core::ExtTagValue::Int(p)) => usize::try_from(*p).ok(),
                _ => None,
            })
            .unwrap()
    };
    let rev_small_ins = &rev_recs[1]; // 2-bp `"GA"` insertion
    let p_small = asm_pos_of(rev_small_ins);
    assert_eq!(
        warptile_capsule::reverse_complement(&rev_contig[p_small..p_small + 2]),
        b"GA"
    );
    let rev_novel_ins = &rev_recs[2]; // 60-bp `f.inserted` novel sequence
    let p_novel = asm_pos_of(rev_novel_ins);
    let sliced_revcomp = warptile_capsule::reverse_complement(&rev_contig[p_novel..p_novel + 60]);
    assert_eq!(sliced_revcomp, f.inserted);
    assert_eq!(sha512t24u(&sliced_revcomp), sha512t24u(&f.inserted));
}

#[test]
fn forged_assembly_contig_uncompressed_len_fails_safely() {
    let payload = zstd::bulk::compress(b"ACGTACGT", 3).unwrap();
    for bad_len in [u64::MAX, 512 * 1024 * 1024] {
        let cap = PafGafAssemblyCapsule::from_compressed_blocks(
            "hap1",
            coord(),
            vec![warptile_core::CompressedContigBlock {
                contig_name: "ctg_bomb".to_owned(),
                uncompressed_len: bad_len,
                zstd_payload: payload.clone(),
            }],
        )
        .unwrap();
        assert!(matches!(
            cap.contig_sequence("ctg_bomb"),
            Err(warptile_core::CoreError::Codec(_))
        ));
    }
}
