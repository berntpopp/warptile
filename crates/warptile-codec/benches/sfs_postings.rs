//! Criterion benchmarks for `warptile-codec` SFS postings, 3-byte SNV keys,
//! `EpochDeltaStream`, pure-Rust FSST indels, and Complement-BSI `AN` queries.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use std::hint::black_box;
use std::sync::Once;

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{
    AlleleSnvCodec, CommonPlaneBlock, CommonSitePosting, ComplementBsiBuilder, ComplementBsiWindow,
    EpochDeltaStreamDecoder, EpochDeltaStreamEncoder, FsstSymbolTable, PostingEncoding,
    RareCarrierCall, RarePlaneCodec, RareSiteEntry, bitround_f32_slice, byte_shuffle,
    byte_unshuffle,
};
use warptile_core::{
    AssayScope, CallabilityBand, CatalogEpochId, ContigId, LocalSubjectId, STRIPE_WIDTH,
    WINDOW_SIZE_BP, WindowId,
};

/// Deterministic `SplitMix64` PRNG for reproducible synthetic genomics fixtures.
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

    fn next_u16(&mut self) -> u16 {
        (self.next_u64() >> 48) as u16
    }
}

fn ratio_bytes_per_item(bytes: usize, items: usize) -> f64 {
    let b = f64::from(u32::try_from(bytes).unwrap_or(u32::MAX));
    let n = f64::from(u32::try_from(items.max(1)).unwrap_or(u32::MAX));
    b / n
}

fn build_rare_regime(seed: u64, site_count: usize, k_per_site: usize) -> Vec<RareSiteEntry> {
    let mut rng = SplitMix64(seed);
    let mut entries = Vec::with_capacity(site_count);
    for site_idx in 0..site_count {
        let mut subjects: Vec<u16> = Vec::with_capacity(k_per_site);
        while subjects.len() < k_per_site {
            let candidate = rng.next_u16();
            if !subjects.contains(&candidate) {
                subjects.push(candidate);
            }
        }
        subjects.sort_unstable();
        let calls: Vec<RareCarrierCall> = subjects
            .into_iter()
            .enumerate()
            .map(|(i, s)| RareCarrierCall {
                subject: LocalSubjectId(s),
                hom_alt: i % 32 == 0 && k_per_site >= 10,
                phased: i % 5 != 0,
                pass: i % 50 != 49,
                gq: 30 + ((i % 7) as u8) * 10,
            })
            .collect();
        let site_key = ((site_idx + 1) * 137) as u32;
        entries.push(RareSiteEntry::new(site_key, &calls).unwrap());
    }
    entries
}

fn build_site_attributes(
    carriers: &Bitmap,
    hom_stride: u32,
    rng: &mut SplitMix64,
) -> (Bitmap, Bitmap, Bitmap) {
    let mut hom = Bitmap::new();
    let mut phased = Bitmap::new();
    let mut pass = Bitmap::new();
    for (idx, subject) in carriers.iter().enumerate() {
        let i = idx as u32;
        if i.is_multiple_of(hom_stride) {
            hom.add(subject);
        }
        if rng.next_u32(100) < 85 {
            phased.add(subject);
        }
        if rng.next_u32(100) < 98 {
            pass.add(subject);
        }
    }
    (hom, phased, pass)
}

fn build_common_ld_block(
    seed: u64,
    site_count: usize,
    k_target: usize,
    flip_count: usize,
) -> CommonPlaneBlock {
    let mut rng = SplitMix64(seed);
    let mut anchor_ids: Vec<u32> = Vec::with_capacity(k_target);
    let stride = (STRIPE_WIDTH as usize) / k_target;
    for i in 0..k_target {
        let jitter = rng.next_u32(stride.max(1) as u32);
        let id = ((i * stride) as u32 + jitter).min(STRIPE_WIDTH - 1);
        anchor_ids.push(id);
    }
    anchor_ids.sort_unstable();
    anchor_ids.dedup();
    while anchor_ids.len() < k_target {
        let candidate = rng.next_u32(STRIPE_WIDTH);
        if anchor_ids.binary_search(&candidate).is_err() {
            anchor_ids.push(candidate);
            anchor_ids.sort_unstable();
        }
    }
    let anchor = Bitmap::of(&anchor_ids);
    let mut sites = Vec::with_capacity(site_count);
    for site_idx in 0..site_count {
        let mut carriers = anchor.clone();
        if site_idx > 0 {
            for _ in 0..flip_count {
                let s = rng.next_u32(STRIPE_WIDTH);
                if carriers.contains(s) {
                    carriers.remove(s);
                } else {
                    carriers.add(s);
                }
            }
        }
        let (hom_alt, phased, pass) = build_site_attributes(&carriers, 12, &mut rng);
        sites.push(CommonSitePosting {
            site_key: ((site_idx + 1) * 421) as u32,
            carriers,
            hom_alt,
            phased,
            pass,
        });
    }
    CommonPlaneBlock {
        universe: STRIPE_WIDTH,
        sites,
    }
}

/// Dense (`k ≈ 20,000`) multi-founder LD haplotype block exercising PBWT, LD-difflist, and Roaring.
fn build_common_dense_block(seed: u64, site_count: usize) -> CommonPlaneBlock {
    let mut rng = SplitMix64(seed);
    let mut founder_of = vec![0_u8; STRIPE_WIDTH as usize];
    let mut block_pos = 0_usize;
    while block_pos < STRIPE_WIDTH as usize {
        let founder = (rng.next_u32(8)) as u8;
        let run_len = 256 + (rng.next_u32(768) as usize);
        let end = (block_pos + run_len).min(STRIPE_WIDTH as usize);
        founder_of[block_pos..end].fill(founder);
        block_pos = end;
    }
    // Founder allele masks selecting ~2–3 of 8 founders per site (~16k–24k carriers).
    let founder_masks: [u8; 8] = [0x07, 0x07, 0x1C, 0x1C, 0x26, 0x26, 0xC1, 0x54];
    let mut sites = Vec::with_capacity(site_count);
    for site_idx in 0..site_count {
        let mut carriers = Bitmap::new();
        if site_idx + 1 == site_count {
            // Unlinked common site (~20k carriers) exercises portable Roaring fallback.
            for subj in 0..STRIPE_WIDTH {
                if rng.next_u32(1000) < 305 {
                    carriers.add(subj);
                }
            }
        } else {
            let mask = founder_masks[site_idx % founder_masks.len()];
            for (subj, &founder) in founder_of.iter().enumerate() {
                let has_alt = (mask >> founder) & 1 == 1;
                if has_alt ^ (rng.next_u32(2000) == 0) {
                    carriers.add(subj as u32);
                }
            }
        }
        let (hom_alt, phased, pass) = build_site_attributes(&carriers, 5, &mut rng);
        sites.push(CommonSitePosting {
            site_key: ((site_idx + 1) * 503) as u32,
            carriers,
            hom_alt,
            phased,
            pass,
        });
    }
    CommonPlaneBlock {
        universe: STRIPE_WIDTH,
        sites,
    }
}

fn summarize_encodings(encodings: &[PostingEncoding]) -> String {
    let count = |kind| encodings.iter().filter(|&&e| e == kind).count();
    format!(
        "PBWT={},LD={},Roaring={}",
        count(PostingEncoding::PbwtRle),
        count(PostingEncoding::LdDifflist),
        count(PostingEncoding::Roaring),
    )
}

fn carrier_only_bytes(block: &CommonPlaneBlock) -> usize {
    let sites = block
        .sites
        .iter()
        .map(|s| CommonSitePosting::new(s.site_key, s.carriers.clone()))
        .collect();
    CommonPlaneBlock {
        universe: block.universe,
        sites,
    }
    .encode()
    .unwrap()
    .bytes
    .len()
}

fn print_sfs_summary(
    rare_rows: &[(&str, usize, usize, usize)],
    common_rows: &[(&str, &CommonPlaneBlock, &warptile_codec::EncodedCommonBlock)],
) {
    eprintln!("\n=== Warptile SFS Postings Compression Summary (W = 65,536) ===");
    eprintln!(
        "{:<22} {:>6} {:>10} {:>10} {:>12} {:>14}  Encodings",
        "Regime", "Sites", "Carriers", "Wire(B)", "Total B/car", "Carrier B/car"
    );
    for &(name, sites, carriers, wire) in rare_rows {
        let bpc = ratio_bytes_per_item(wire, carriers);
        eprintln!(
            "{name:<22} {sites:>6} {carriers:>10} {wire:>10} {bpc:>12.3} {:>14}  RareMiniBlock",
            "incl. attrs",
        );
    }
    for &(name, block, enc) in common_rows {
        let carriers: usize = block.sites.iter().map(|s| s.carrier_count() as usize).sum();
        let total_bpc = ratio_bytes_per_item(enc.bytes.len(), carriers);
        let car_bpc = ratio_bytes_per_item(carrier_only_bytes(block), carriers);
        let kinds = summarize_encodings(&enc.encodings);
        eprintln!(
            "{name:<22} {:>6} {carriers:>10} {:>10} {total_bpc:>12.3} {car_bpc:>14.3}  {kinds}",
            block.sites.len(),
            enc.bytes.len(),
        );
    }
    eprintln!();
}

fn bench_sfs_postings(c: &mut Criterion) {
    static SUMMARY_ONCE: Once = Once::new();

    let singleton = build_rare_regime(0x1001, 256, 1);
    let ultra_rare = build_rare_regime(0x1002, 128, 10);
    let rare = build_rare_regime(0x1003, 32, 250);
    let common_ld = build_common_ld_block(0x1004, 16, 2_000, 40);
    let common_dense = build_common_dense_block(0x1005, 8);

    let singleton_wire = RarePlaneCodec::encode(&singleton).unwrap();
    let ultra_rare_wire = RarePlaneCodec::encode(&ultra_rare).unwrap();
    let rare_wire = RarePlaneCodec::encode(&rare).unwrap();
    let common_ld_enc = common_ld.encode().unwrap();
    let common_dense_enc = common_dense.encode().unwrap();

    // Verify lossless round-trip outside timed loops.
    assert_eq!(RarePlaneCodec::decode(&singleton_wire).unwrap(), singleton);
    assert_eq!(
        CommonPlaneBlock::decode_wire(&common_ld_enc.bytes).unwrap(),
        common_ld
    );
    assert_eq!(
        CommonPlaneBlock::decode_wire(&common_dense_enc.bytes).unwrap(),
        common_dense
    );

    SUMMARY_ONCE.call_once(|| {
        print_sfs_summary(
            &[
                ("Singleton (k=1)", 256, 256, singleton_wire.len()),
                ("Ultra-Rare (k=10)", 128, 1_280, ultra_rare_wire.len()),
                ("Rare (k=250)", 32, 8_000, rare_wire.len()),
            ],
            &[
                ("Common LD (k=2,000)", &common_ld, &common_ld_enc),
                ("Common Dense (k~20k)", &common_dense, &common_dense_enc),
            ],
        );
    });

    let mut rare_group = c.benchmark_group("sfs_rare_plane");
    for (name, entries, wire, carriers) in [
        ("singleton_k1", &singleton, &singleton_wire, 256_u64),
        ("ultra_rare_k10", &ultra_rare, &ultra_rare_wire, 1_280_u64),
        ("rare_k250", &rare, &rare_wire, 8_000_u64),
    ] {
        rare_group.throughput(Throughput::Elements(carriers));
        rare_group.bench_with_input(BenchmarkId::new("encode", name), entries, |b, data| {
            b.iter(|| RarePlaneCodec::encode(black_box(data)).unwrap());
        });
        rare_group.bench_with_input(BenchmarkId::new("decode", name), wire, |b, data| {
            b.iter(|| RarePlaneCodec::decode(black_box(data)).unwrap());
        });
    }
    rare_group.finish();

    let mut common_group = c.benchmark_group("sfs_common_plane");
    common_group.sample_size(10);
    for (name, block, wire) in [
        ("common_ld_k2000", &common_ld, &common_ld_enc.bytes),
        (
            "common_dense_k20000",
            &common_dense,
            &common_dense_enc.bytes,
        ),
    ] {
        let carriers: u64 = block
            .sites
            .iter()
            .map(CommonSitePosting::carrier_count)
            .sum();
        common_group.throughput(Throughput::Elements(carriers));
        common_group.bench_with_input(BenchmarkId::new("encode", name), block, |b, blk| {
            b.iter(|| black_box(blk).encode().unwrap());
        });
        common_group.bench_with_input(BenchmarkId::new("decode", name), wire, |b, bytes| {
            b.iter(|| CommonPlaneBlock::decode_wire(black_box(bytes)).unwrap());
        });
    }
    common_group.finish();
}

fn bench_snv_and_epoch_delta(c: &mut Criterion) {
    static SUMMARY_ONCE: Once = Once::new();
    const COUNT: usize = 10_000;
    let bases = *b"ACGT";
    let mut rng = SplitMix64(0x2001);
    let snv_inputs: Vec<(u32, u8, u8)> = (0..COUNT)
        .map(|i| {
            let offset = ((i * 97) % 1_000_000) as u32;
            let r_idx = (rng.next_u32(4)) as usize;
            let a_idx = (r_idx + 1 + (rng.next_u32(3)) as usize) % 4;
            (offset, bases[r_idx], bases[a_idx])
        })
        .collect();
    let encoded_snvs: Vec<AlleleSnvCodec> = snv_inputs
        .iter()
        .map(|&(off, r, a)| AlleleSnvCodec::encode_snv(off, r, a).unwrap())
        .collect();

    let mut coords_by_epoch: Vec<(CatalogEpochId, Vec<u64>)> = Vec::with_capacity(4);
    for epoch in 0_u16..4 {
        let mut pos = 10_000_u64;
        let mut coords = Vec::with_capacity(COUNT / 4);
        for _ in 0..(COUNT / 4) {
            pos += 1 + u64::from(rng.next_u32(250));
            coords.push(pos);
        }
        coords_by_epoch.push((CatalogEpochId(epoch), coords));
    }
    let delta_wire = encode_epochs(&coords_by_epoch);
    assert_eq!(
        EpochDeltaStreamDecoder::new(&delta_wire)
            .decode_all()
            .unwrap(),
        coords_by_epoch
    );

    SUMMARY_ONCE.call_once(|| {
        eprintln!(
            "=== SNV & EpochDelta Summary: AlleleSnvCodec = 3.000 B/site; \
             EpochDeltaStream = {} B for {} coords ({:.3} B/coord) ===",
            delta_wire.len(),
            COUNT,
            ratio_bytes_per_item(delta_wire.len(), COUNT),
        );
    });

    let mut group = c.benchmark_group("snv_and_epoch_delta");
    group.throughput(Throughput::Elements(COUNT as u64));
    group.bench_function("allele_snv_encode_10k", |b| {
        b.iter(|| {
            let mut acc = 0_u32;
            for &(off, r, a) in black_box(&snv_inputs) {
                let code = AlleleSnvCodec::encode_snv(off, r, a).unwrap();
                acc = acc.wrapping_add(u32::from(code.0[2]));
            }
            acc
        });
    });
    group.bench_function("allele_snv_decode_10k", |b| {
        b.iter(|| {
            let mut acc = 0_u32;
            for &key in black_box(&encoded_snvs) {
                let (off, r, a) = key.decode_snv().unwrap();
                acc = acc.wrapping_add(off ^ u32::from(r) ^ u32::from(a));
            }
            acc
        });
    });
    group.bench_function("epoch_delta_encode_10k", |b| {
        b.iter(|| encode_epochs(black_box(&coords_by_epoch)));
    });
    group.bench_function("epoch_delta_decode_10k", |b| {
        b.iter(|| {
            EpochDeltaStreamDecoder::new(black_box(&delta_wire))
                .decode_all()
                .unwrap()
        });
    });
    group.finish();
}

fn encode_epochs(segments: &[(CatalogEpochId, Vec<u64>)]) -> Vec<u8> {
    let mut enc = EpochDeltaStreamEncoder::new();
    for (epoch, coords) in segments {
        enc.begin_epoch(*epoch).unwrap();
        for &c in coords {
            enc.push(c).unwrap();
        }
    }
    enc.finish().unwrap()
}

fn build_dna_indels(seed: u64, count: usize) -> Vec<Vec<u8>> {
    const MOTIFS: &[&[u8]] = &[
        b"CA", b"TG", b"GATA", b"TTAGGG", b"CGG", b"A", b"T", b"ACAG", b"CTCT", b"GGA",
    ];
    let bases = *b"ACGT";
    let mut rng = SplitMix64(seed);
    let mut strings = Vec::with_capacity(count);
    for _ in 0..count {
        let motif = MOTIFS[(rng.next_u32(MOTIFS.len() as u32)) as usize];
        let copies = 4 + (rng.next_u32(16) as usize);
        let mut seq = Vec::with_capacity(motif.len() * copies + 12);
        seq.extend((0..4).map(|_| bases[(rng.next_u32(4)) as usize]));
        for _ in 0..copies {
            seq.extend_from_slice(motif);
        }
        seq.extend((0..4).map(|_| bases[(rng.next_u32(4)) as usize]));
        strings.push(seq);
    }
    strings
}

fn bench_fsst_indels(c: &mut Criterion) {
    static SUMMARY_ONCE: Once = Once::new();
    let indels = build_dna_indels(0x3001, 2_000);
    let sample_refs: Vec<&[u8]> = indels.iter().map(Vec::as_slice).collect();
    let table = FsstSymbolTable::train(&sample_refs);
    let compressed: Vec<Vec<u8>> = indels.iter().map(|s| table.compress(s)).collect();
    let raw_bytes: usize = indels.iter().map(Vec::len).sum();
    let comp_bytes: usize = compressed.iter().map(Vec::len).sum();
    for (orig, comp) in indels.iter().zip(&compressed) {
        assert_eq!(table.decompress(comp).unwrap(), *orig);
    }

    SUMMARY_ONCE.call_once(|| {
        let ratio = ratio_bytes_per_item(raw_bytes, comp_bytes);
        eprintln!(
            "=== Pure-Rust FSST DNA Indels ({} strings, {} symbols): \
             {} B -> {} B ({ratio:.2}x compression) ===",
            indels.len(),
            table.len(),
            raw_bytes,
            comp_bytes,
        );
    });

    let mut group = c.benchmark_group("fsst_dna_indels");
    group.throughput(Throughput::Bytes(raw_bytes as u64));
    group.bench_function("compress_2k_indels", |b| {
        let mut scratch = Vec::with_capacity(256);
        b.iter(|| {
            let mut total = 0_usize;
            for s in black_box(&indels) {
                scratch.clear();
                table.compress_into(s, &mut scratch);
                total += scratch.len();
            }
            total
        });
    });
    group.bench_function("decompress_2k_indels", |b| {
        let mut scratch = Vec::with_capacity(256);
        b.iter(|| {
            let mut total = 0_usize;
            for c_bytes in black_box(&compressed) {
                scratch.clear();
                table.decompress_into(c_bytes, &mut scratch).unwrap();
                total += scratch.len();
            }
            total
        });
    });
    group.finish();
}

fn build_bsi_window() -> (ComplementBsiWindow, Bitmap) {
    let window = WindowId {
        contig: ContigId(1),
        window_idx: 0,
    };
    let active: Bitmap = (0..STRIPE_WIDTH).collect();
    let mut builder =
        ComplementBsiBuilder::new(window, &AssayScope::FullGenome, active.clone()).unwrap();
    let half = WINDOW_SIZE_BP / 2;
    // Sub-blocks 0..8: well-covered WGS (~96% Band3HighPass -> uncallable polarity, is_complement = false).
    // Sub-blocks 8..16: low-mappability region (~5% Band3HighPass -> flipped polarity, is_complement = true).
    for subj in 0..STRIPE_WIDTH {
        let local = LocalSubjectId(subj as u16);
        if !subj.is_multiple_of(25) {
            let end = if subj.is_multiple_of(128) {
                half - ((subj % 32) * 64 + 64)
            } else {
                half
            };
            builder
                .add_offsets(local, 0, end, CallabilityBand::Band3HighPass)
                .unwrap();
        } else if subj.is_multiple_of(50) {
            builder
                .add_offsets(local, 0, half, CallabilityBand::Band2Medium)
                .unwrap();
        }
        if subj.is_multiple_of(20) {
            let start = half + ((subj % 16) * 128);
            builder
                .add_offsets(local, start, WINDOW_SIZE_BP, CallabilityBand::Band3HighPass)
                .unwrap();
        }
    }
    (builder.build().unwrap(), active)
}

fn bench_complement_bsi(c: &mut Criterion) {
    static SUMMARY_ONCE: Once = Once::new();
    let (bsi, active) = build_bsi_window();
    let wire = bsi.encode_wire().unwrap();

    let high_cov_flip = (bsi.is_complement(2, 0), bsi.is_complement(2, 1));
    let low_cov_flip = (bsi.is_complement(10, 0), bsi.is_complement(10, 1));
    assert_eq!(high_cov_flip, (Some(false), Some(false)));
    assert_eq!(low_cov_flip, (Some(true), Some(true)));

    SUMMARY_ONCE.call_once(|| {
        let high_cnt = bsi
            .callable_bitmap_at(10_000, CallabilityBand::Band3HighPass, &active)
            .cardinality();
        let low_cnt = bsi
            .callable_bitmap_at(43_000, CallabilityBand::Band3HighPass, &active)
            .cardinality();
        eprintln!(
            "=== Complement-BSI 64kb Window (65,536 subjects): wire = {} B ({:.3} B/subject), \
             high-cov subblock flip={high_cov_flip:?} (callable={high_cnt}), \
             low-cov subblock flip={low_cov_flip:?} (callable={low_cnt}) ===",
            wire.len(),
            ratio_bytes_per_item(wire.len(), STRIPE_WIDTH as usize),
        );
    });

    let mut group = c.benchmark_group("complement_bsi_point_query");
    group.throughput(Throughput::Elements(u64::from(STRIPE_WIDTH)));
    for (name, offset) in [
        ("high_coverage_uncallable_polarity", 10_000_u16),
        ("low_mappability_complement_flipped", 43_000_u16),
    ] {
        group.bench_with_input(BenchmarkId::from_parameter(name), &offset, |b, &pos| {
            b.iter(|| {
                bsi.callable_bitmap_at(
                    black_box(pos),
                    CallabilityBand::Band3HighPass,
                    black_box(&active),
                )
                .cardinality()
            });
        });
    }
    group.finish();
}

fn bench_precompression_filters(c: &mut Criterion) {
    const N: usize = STRIPE_WIDTH as usize;
    let mut rng = SplitMix64(0x4001);
    let u16_bytes: Vec<u8> = (0..N).flat_map(|_| rng.next_u16().to_le_bytes()).collect();
    let floats: Vec<f32> = (0..N)
        .map(|_| f32::from(rng.next_u16()) / 32_768.0_f32)
        .collect();
    let f32_bytes: Vec<u8> = floats.iter().flat_map(|v| v.to_le_bytes()).collect();

    let shuf_2b = byte_shuffle(&u16_bytes, 2).unwrap();
    let shuf_4b = byte_shuffle(&f32_bytes, 4).unwrap();
    assert_eq!(byte_unshuffle(&shuf_2b, 2).unwrap(), u16_bytes);
    assert_eq!(byte_unshuffle(&shuf_4b, 4).unwrap(), f32_bytes);

    let mut group = c.benchmark_group("precompression_filters");
    for (lane, raw, shuf) in [
        (2_usize, &u16_bytes, &shuf_2b),
        (4_usize, &f32_bytes, &shuf_4b),
    ] {
        group.throughput(Throughput::Bytes(raw.len() as u64));
        group.bench_with_input(BenchmarkId::new("byte_shuffle", lane), raw, |b, src| {
            b.iter(|| byte_shuffle(black_box(src), lane).unwrap());
        });
        group.bench_with_input(BenchmarkId::new("byte_unshuffle", lane), shuf, |b, src| {
            b.iter(|| byte_unshuffle(black_box(src), lane).unwrap());
        });
    }
    group.throughput(Throughput::Bytes(f32_bytes.len() as u64));
    group.bench_with_input(
        BenchmarkId::new("bitround_f32_slice", "keep8_65k"),
        &floats,
        |b, vals| b.iter(|| bitround_f32_slice(black_box(vals), 8)),
    );
    group.finish();
}

criterion_group!(
    benches,
    bench_sfs_postings,
    bench_snv_and_epoch_delta,
    bench_fsst_indels,
    bench_complement_bsi,
    bench_precompression_filters,
);
criterion_main!(benches);
