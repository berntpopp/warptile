//! Criterion benchmarks for streaming `CapsuleDiffer` ($O(|E_{v1}| + |E_{v2}|)$)
//! and `.warp` v1 Lossless Clinical vs Quantized Biobank write/read throughput.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use std::collections::BTreeMap;
use std::hint::black_box;
use std::sync::Once;

use criterion::{BatchSize, BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use warptile_capsule::{
    CallsetProvenanceDiff, CapsuleDiffer, CapsuleMode, SealedContigChunk, WarpCapsuleData,
    WarpCapsuleReader, WarpCapsuleWriter, record_contig,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    CatalogEpochId, ContigId, CoordSystemDigest, GenotypeCall, GlobalSubjectId,
    LocalAlleleProjection, LocusAnchor, ModalitySlot, PartitionKind, PhaseInfo,
    ReferenceBlockInterval, SpanningDeletionInterval, SubthresholdWitness,
};

#[derive(Clone)]
struct SplitMix64(u64);

impl SplitMix64 {
    const fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_u32(&mut self, bound: u32) -> u32 {
        (self.next_u64() % u64::from(bound)) as u32
    }
}

fn ratio_bytes_per_record(bytes: usize, records: usize) -> f64 {
    let b = f64::from(u32::try_from(bytes).unwrap_or(u32::MAX));
    let n = f64::from(u32::try_from(records.max(1)).unwrap_or(u32::MAX));
    b / n
}

fn make_record(
    coord: CoordSystemDigest,
    contig: ContigId,
    pos_0based: u32,
    is_indel: bool,
    rng: &mut SplitMix64,
) -> CapsuleVariantRecord {
    let bases = *b"ACGT";
    let (ref_bases, alt_bases, flags) = if is_indel {
        if rng.next_u32(2) == 0 {
            (b"ACGT".to_vec(), b"A".to_vec(), AlleleFlags::empty())
        } else {
            (b"G".to_vec(), b"GTCAG".to_vec(), AlleleFlags::empty())
        }
    } else {
        let r = (rng.next_u32(4)) as usize;
        let a = (r + 1 + (rng.next_u32(3)) as usize) % 4;
        (vec![bases[r]], vec![bases[a]], AlleleFlags::IS_SNV)
    };
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len: ref_bases.len() as u32,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases,
        alt_bases,
    };
    let allele_uid = AlleleUid::compute(coord, &anchor, &payload);
    let hom_alt = rng.next_u32(4) == 0;
    let phased = rng.next_u32(5) != 0;
    let dp = 24 + rng.next_u32(36);
    let alt_depth = if hom_alt { dp - 1 } else { dp / 2 };
    let gt = if hom_alt {
        GenotypeCall::diploid(Some(1), Some(1), phased)
    } else {
        GenotypeCall::diploid(Some(0), Some(1), phased)
    };
    let lpl = if hom_alt {
        vec![990, 90, 0]
    } else {
        vec![420, 0, 480]
    };
    CapsuleVariantRecord {
        allele_uid,
        anchor,
        payload,
        flags,
        partition: PartitionKind::GermlineDiploid,
        gt,
        phase: PhaseInfo {
            phased,
            phase_set: phased.then_some(pos_0based & !0xFFFF),
            psl: Vec::new(),
            pso: Vec::new(),
        },
        filter: vec!["PASS".to_owned()],
        gq: 40 + (rng.next_u32(59) as u8),
        dp,
        alt_depth: Some(alt_depth),
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: Some(LocalAlleleProjection {
            laa: vec![1],
            lad: vec![dp.saturating_sub(alt_depth), alt_depth],
            lpl,
            residual_pl: Vec::new(),
        }),
        source_alt_index: 1,
        record_id: None,
        qual: Some(120.5),
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: warptile_core::MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

fn build_synthetic_callset(
    callset_id: u64,
    record_count: usize,
    contig_count: u16,
    mode: CapsuleMode,
    seed: u64,
) -> WarpCapsuleData {
    let mut rng = SplitMix64(seed);
    let coord = CoordSystemDigest::from_descriptor("GRCh38.p14");
    let mut data = WarpCapsuleData::new(
        CallsetId(callset_id),
        GlobalSubjectId(42_000),
        ModalitySlot::HiFiWgs,
        mode,
    );
    data.catalog_epoch = CatalogEpochId(1);
    data.provenance = CallsetProvenanceDiff {
        sample_name: format!("NA12878_cs{callset_id}"),
        header_version: "VCFv4.5".to_owned(),
        ..CallsetProvenanceDiff::default()
    };

    let per_contig = record_count / usize::from(contig_count);
    for c_idx in 1..=contig_count {
        let contig = ContigId(c_idx);
        let mut pos = 10_000_u32;
        for i in 0..per_contig {
            pos += 80 + rng.next_u32(450);
            let is_indel = i.is_multiple_of(7);
            let rec = make_record(coord, contig, pos, is_indel, &mut rng);
            if is_indel && i.is_multiple_of(49) {
                data.spanning_deletions.push(SpanningDeletionInterval {
                    contig,
                    start_0based: pos + 1,
                    end_0based_excl: pos + 500,
                    is_hom: false,
                    origin_allele: rec.allele_uid,
                    called_ploidy: None,
                });
            }
            if i.is_multiple_of(50) {
                data.witnesses.push(SubthresholdWitness {
                    allele_uid: rec.allele_uid,
                    contig,
                    pos_0based: pos + 15,
                    ad_alt: 3,
                    dp: 40,
                    vaf_bps: 750,
                });
            }
            data.records.push(rec);
        }
        // Reblocked reference intervals spanning multiple 64 kb windows.
        let ref_blocks = (per_contig / 5).max(1);
        let mut r_pos = 1_000_u32;
        for b_idx in 0..ref_blocks {
            let len = 4_000 + rng.next_u32(8_000);
            let band = if b_idx % 20 == 0 {
                CallabilityBand::Band2Medium
            } else {
                CallabilityBand::Band3HighPass
            };
            data.ref_blocks.push(ReferenceBlockInterval {
                contig,
                start_0based: r_pos,
                end_0based_excl: r_pos + len,
                band,
                min_dp: 25,
                min_gq: 30,
                attrs: warptile_core::RefBlockAttrs::default(),
            });
            r_pos += len + 100;
        }
    }
    data.canonicalized()
}

/// Produces `v2` from `v1` with `1%` of variant calls mutated (re-called genotype/quality).
fn mutate_one_percent(v1: &WarpCapsuleData, new_callset_id: u64) -> WarpCapsuleData {
    let mut v2 = v1.clone();
    v2.callset_id = CallsetId(new_callset_id);
    for (idx, rec) in v2.records.iter_mut().enumerate() {
        if idx.is_multiple_of(100) {
            rec.gt = if rec.gt.is_hom_alt(1) {
                GenotypeCall::diploid(Some(0), Some(1), rec.gt.phased)
            } else {
                GenotypeCall::diploid(Some(1), Some(1), rec.gt.phased)
            };
            rec.gq = rec.gq.saturating_sub(5).max(20);
        }
    }
    for (idx, block) in v2.ref_blocks.iter_mut().enumerate() {
        if idx.is_multiple_of(100) {
            block.band = if block.band == CallabilityBand::Band3HighPass {
                CallabilityBand::Band2Medium
            } else {
                CallabilityBand::Band3HighPass
            };
        }
    }
    v2
}

struct DiffCase {
    label: &'static str,
    records: u64,
    contigs: u16,
    before: WarpCapsuleData,
    after: WarpCapsuleData,
    before_wire: Vec<u8>,
    after_wire: Vec<u8>,
}

impl DiffCase {
    fn build(label: &'static str, records: usize, contigs: u16, seed: u64, base_id: u64) -> Self {
        let before = build_synthetic_callset(
            base_id,
            records,
            contigs,
            CapsuleMode::LosslessClinical,
            seed,
        );
        let after = mutate_one_percent(&before, base_id + 1);
        let before_wire = WarpCapsuleWriter::write(&before, None).unwrap();
        let after_wire = WarpCapsuleWriter::write(&after, None).unwrap();
        Self {
            label,
            records: records as u64,
            contigs,
            before,
            after,
            before_wire,
            after_wire,
        }
    }
}

fn bench_capsule_differ(c: &mut Criterion) {
    static SUMMARY_ONCE: Once = Once::new();

    let cases = [
        DiffCase::build("1k_1pct", 1_000, 4, 0xA101, 1),
        DiffCase::build("10k_1pct", 10_000, 8, 0xA102, 3),
    ];

    SUMMARY_ONCE.call_once(|| {
        eprintln!("\n=== CapsuleDiffer Streaming Cancellation Summary (1% mutated) ===");
        for case in &cases {
            let replaced = CapsuleDiffer::diff_replace(&case.before, &case.after).unwrap();
            let deleted = CapsuleDiffer::diff_delete(&case.before).unwrap();
            eprintln!(
                "  {:>6} records ({} contigs): diff_delete={} events, diff_replace={} deltas",
                case.records,
                case.contigs,
                deleted.len(),
                replaced.len(),
            );
        }
        eprintln!();
    });

    let mut group = c.benchmark_group("capsule_differ");
    for case in &cases {
        group.throughput(Throughput::Elements(case.records));
        group.bench_with_input(
            BenchmarkId::new("diff_replace", case.label),
            &(&case.before, &case.after),
            |b, &(a, next)| {
                b.iter(|| CapsuleDiffer::diff_replace(black_box(a), black_box(next)).unwrap());
            },
        );
        group.bench_with_input(
            BenchmarkId::new("diff_delete", case.label),
            &case.before,
            |b, a| {
                b.iter(|| CapsuleDiffer::diff_delete(black_box(a)).unwrap());
            },
        );
        group.bench_with_input(
            BenchmarkId::new("diff_readers", case.label),
            &(&case.before_wire, &case.after_wire),
            |b, &(x, y)| {
                b.iter(|| {
                    let r1 = WarpCapsuleReader::open(black_box(x), None).unwrap();
                    let r2 = WarpCapsuleReader::open(black_box(y), None).unwrap();
                    CapsuleDiffer::diff_readers(&r1, &r2).unwrap()
                });
            },
        );
    }
    group.finish();
}

struct IoCase {
    label: &'static str,
    records: usize,
    data: WarpCapsuleData,
    wire: Vec<u8>,
}

impl IoCase {
    fn build(
        label: &'static str,
        records: usize,
        contigs: u16,
        mode: CapsuleMode,
        seed: u64,
        callset_id: u64,
    ) -> Self {
        let data = build_synthetic_callset(callset_id, records, contigs, mode, seed);
        let wire = WarpCapsuleWriter::write(&data, None).unwrap();
        Self {
            label,
            records,
            data,
            wire,
        }
    }
}

fn bench_warp_io(c: &mut Criterion) {
    static SUMMARY_ONCE: Once = Once::new();

    let cases = [
        IoCase::build(
            "lossless_1k",
            1_000,
            4,
            CapsuleMode::LosslessClinical,
            0xB101,
            11,
        ),
        IoCase::build(
            "quantized_1k",
            1_000,
            4,
            CapsuleMode::QuantizedBiobank,
            0xB101,
            12,
        ),
        IoCase::build(
            "lossless_10k",
            10_000,
            8,
            CapsuleMode::LosslessClinical,
            0xB102,
            13,
        ),
        IoCase::build(
            "quantized_10k",
            10_000,
            8,
            CapsuleMode::QuantizedBiobank,
            0xB102,
            14,
        ),
    ];

    SUMMARY_ONCE.call_once(|| {
        eprintln!("=== .warp v1 Lossless Clinical vs Quantized Biobank Size Summary ===");
        for case in &cases {
            eprintln!(
                "  {:<14} ({:>5} recs): {:>7} B ({:.2} B/rec)",
                case.label,
                case.records,
                case.wire.len(),
                ratio_bytes_per_record(case.wire.len(), case.records),
            );
        }
        eprintln!();
    });

    let mut group = c.benchmark_group("warp_capsule_io");
    group.sample_size(10);
    for case in &cases {
        group.throughput(Throughput::Elements(case.records as u64));
        group.bench_with_input(
            BenchmarkId::new("write", case.label),
            &case.data,
            |b, cap| {
                b.iter(|| WarpCapsuleWriter::write(black_box(cap), None).unwrap());
            },
        );
        group.bench_with_input(
            BenchmarkId::new("read_all", case.label),
            &case.wire,
            |b, bytes| {
                b.iter(|| {
                    let reader = WarpCapsuleReader::open(black_box(bytes), None).unwrap();
                    reader.read_all().unwrap()
                });
            },
        );
        group.bench_with_input(
            BenchmarkId::new("read_contig_1", case.label),
            &case.wire,
            |b, bytes| {
                b.iter(|| {
                    let reader = WarpCapsuleReader::open(black_box(bytes), None).unwrap();
                    reader.read_contig(ContigId(1)).unwrap()
                });
            },
        );
    }
    group.finish();
}

fn slice_partition<T: Clone>(items: &[T], part_idx: usize, parts: usize) -> Vec<T> {
    let n = items.len();
    let start = (n * part_idx) / parts;
    let end = (n * (part_idx + 1)) / parts;
    items[start..end].to_vec()
}

fn split_into_chunk_batches(
    full: &WarpCapsuleData,
    contigs: u16,
    chunks_per_contig: usize,
) -> (WarpCapsuleData, Vec<WarpCapsuleData>) {
    let mut template =
        WarpCapsuleData::new(full.callset_id, full.subject, full.modality, full.mode);
    template.catalog_epoch = full.catalog_epoch;
    template.provenance = full.provenance.clone();
    template.header_template_sha256 = full.header_template_sha256;

    let mut batches: Vec<WarpCapsuleData> =
        (0..chunks_per_contig).map(|_| template.clone()).collect();

    for c_idx in 1..=contigs {
        let contig = ContigId(c_idx);
        let recs: Vec<_> = full
            .records
            .iter()
            .filter(|r| record_contig(r) == contig)
            .cloned()
            .collect();
        let blocks: Vec<_> = full
            .ref_blocks
            .iter()
            .filter(|b| b.contig == contig)
            .copied()
            .collect();
        let spans: Vec<_> = full
            .spanning_deletions
            .iter()
            .filter(|s| s.contig == contig)
            .copied()
            .collect();
        let wits: Vec<_> = full
            .witnesses
            .iter()
            .filter(|w| w.contig == contig)
            .copied()
            .collect();

        for (part_idx, batch) in batches.iter_mut().enumerate() {
            batch
                .records
                .extend(slice_partition(&recs, part_idx, chunks_per_contig));
            batch
                .ref_blocks
                .extend(slice_partition(&blocks, part_idx, chunks_per_contig));
            batch
                .spanning_deletions
                .extend(slice_partition(&spans, part_idx, chunks_per_contig));
            batch
                .witnesses
                .extend(slice_partition(&wits, part_idx, chunks_per_contig));
        }
    }
    (template, batches)
}

fn seal_all_batches(batches: &[WarpCapsuleData], raw_sections: bool) -> Vec<SealedContigChunk> {
    let mut next_ord = BTreeMap::new();
    let mut sealed = Vec::with_capacity(batches.len() * 4);
    for batch in batches {
        sealed.extend(
            WarpCapsuleWriter::seal_chunks_from_data(batch, None, raw_sections, &mut next_ord)
                .unwrap(),
        );
    }
    sealed
}

fn bench_chunk_seal_stitch(c: &mut Criterion) {
    static SUMMARY_ONCE: Once = Once::new();
    const RECORDS: usize = 8_000;
    const CONTIGS: u16 = 4;
    const CHUNKS_PER_CONTIG: usize = 4;

    let full = build_synthetic_callset(21, RECORDS, CONTIGS, CapsuleMode::LosslessClinical, 0xC401);
    let (template, batches) = split_into_chunk_batches(&full, CONTIGS, CHUNKS_PER_CONTIG);

    let full_wire = WarpCapsuleWriter::write(&full, None).unwrap();
    let sealed_zstd = seal_all_batches(&batches, false);
    let stitched_zstd =
        WarpCapsuleWriter::stitch_chunks(&template, sealed_zstd.clone(), None, false).unwrap();
    let sealed_raw = seal_all_batches(&batches, true);
    let stitched_raw =
        WarpCapsuleWriter::stitch_chunks(&template, sealed_raw.clone(), None, true).unwrap();

    // Verify lossless multi-chunk round-trip parity outside timed loops.
    let roundtrip_zstd = WarpCapsuleReader::open(&stitched_zstd, None)
        .unwrap()
        .read_all()
        .unwrap();
    let roundtrip_raw = WarpCapsuleReader::open(&stitched_raw, None)
        .unwrap()
        .read_all()
        .unwrap();
    assert_eq!(roundtrip_zstd.records.len(), full.records.len());
    assert_eq!(roundtrip_raw.records.len(), full.records.len());

    SUMMARY_ONCE.call_once(|| {
        eprintln!(
            "=== Multi-Chunk .warp Seal+Stitch ({RECORDS} recs, {CONTIGS} contigs x {CHUNKS_PER_CONTIG} chunks) ==="
        );
        eprintln!(
            "  full_write_zstd: {:>7} B ({:.2} B/rec) | seal+stitch_zstd: {:>7} B ({:.2} B/rec) | seal+stitch_raw: {:>7} B ({:.2} B/rec)\n",
            full_wire.len(),
            ratio_bytes_per_record(full_wire.len(), RECORDS),
            stitched_zstd.len(),
            ratio_bytes_per_record(stitched_zstd.len(), RECORDS),
            stitched_raw.len(),
            ratio_bytes_per_record(stitched_raw.len(), RECORDS),
        );
    });

    let mut group = c.benchmark_group("warp_chunk_seal_stitch");
    group.sample_size(10);
    group.throughput(Throughput::Elements(RECORDS as u64));
    group.bench_function("full_write_zstd", |b| {
        b.iter(|| WarpCapsuleWriter::write(black_box(&full), None).unwrap());
    });
    group.bench_function("seal_and_stitch_zstd", |b| {
        b.iter(|| {
            let chunks = seal_all_batches(black_box(&batches), false);
            WarpCapsuleWriter::stitch_chunks(black_box(&template), chunks, None, false).unwrap()
        });
    });
    group.bench_function("seal_and_stitch_raw", |b| {
        b.iter(|| {
            let chunks = seal_all_batches(black_box(&batches), true);
            WarpCapsuleWriter::stitch_chunks(black_box(&template), chunks, None, true).unwrap()
        });
    });
    group.bench_function("stitch_only_zstd", |b| {
        b.iter_batched(
            || sealed_zstd.clone(),
            |chunks| {
                WarpCapsuleWriter::stitch_chunks(black_box(&template), chunks, None, false).unwrap()
            },
            BatchSize::SmallInput,
        );
    });
    group.bench_function("stitch_only_raw", |b| {
        b.iter_batched(
            || sealed_raw.clone(),
            |chunks| {
                WarpCapsuleWriter::stitch_chunks(black_box(&template), chunks, None, true).unwrap()
            },
            BatchSize::SmallInput,
        );
    });
    group.finish();
}

criterion_group!(
    benches,
    bench_capsule_differ,
    bench_warp_io,
    bench_chunk_seal_stitch,
);
criterion_main!(benches);
