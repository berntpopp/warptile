//! Hostile-input and wire-invariant unit tests for native VG `.gbz` decoding (B1, H-4, H-12, H-13, M-4).

#![allow(clippy::expect_used, clippy::unwrap_used, clippy::similar_names)]

use super::bwt::{GbwtRecord, MAX_TOTAL_BWT_EDGES, MAX_TOTAL_BWT_RUNS};
use super::{VG_GBWT_MAGIC_U32, decode_vg_gbz};
use crate::gbz::VG_GBZ_MAGIC_U32;
use crate::gbz_vg_sds::{BitVector, SdsCursor, decode_dedup_string_array};

fn push_u32(buf: &mut Vec<u8>, v: u32) {
    buf.extend_from_slice(&v.to_le_bytes());
}

fn push_u64(buf: &mut Vec<u8>, v: u64) {
    buf.extend_from_slice(&v.to_le_bytes());
}

fn push_int_vec(buf: &mut Vec<u8>, width: u64, vals: &[u64]) {
    let len = u64::try_from(vals.len()).unwrap_or(0);
    push_u64(buf, len);
    push_u64(buf, width);
    let total_bits = len.saturating_mul(width);
    let words_n = usize::try_from(total_bits.div_ceil(64)).unwrap_or(0);
    let mut words = vec![0_u64; words_n];
    for (i, &val) in vals.iter().enumerate() {
        let bit_pos = u64::try_from(i).unwrap_or(0).saturating_mul(width);
        let wi = usize::try_from(bit_pos / 64).unwrap_or(0);
        let off = u32::try_from(bit_pos % 64).unwrap_or(0);
        let mask = if width == 64 {
            u64::MAX
        } else {
            (1_u64 << width) - 1
        };
        let v = val & mask;
        if let Some(slot) = words.get_mut(wi) {
            *slot |= v << off;
        }
        if off > 0
            && u64::from(off) + width > 64
            && let Some(next) = words.get_mut(wi + 1)
        {
            *next |= v >> (64 - off);
        }
    }
    push_u64(buf, total_bits);
    push_u64(buf, u64::try_from(words.len()).unwrap_or(0));
    for w in words {
        push_u64(buf, w);
    }
}

fn push_byte_vec(buf: &mut Vec<u8>, bytes: &[u8]) {
    push_u64(buf, u64::try_from(bytes.len()).unwrap_or(0));
    buf.extend_from_slice(bytes);
    let pad = (8 - (bytes.len() % 8)) % 8;
    buf.resize(buf.len() + pad, 0);
}

#[test]
fn hostile_bitvector_popcount_mismatch_rejected_before_alloc() {
    let mut buf = Vec::new();
    // Claim `ones = 1` over 128 bits, but fill both u64 words with `u64::MAX` (128 actual ones).
    push_u64(&mut buf, 1);
    push_u64(&mut buf, 128);
    push_u64(&mut buf, 2);
    push_u64(&mut buf, u64::MAX);
    push_u64(&mut buf, u64::MAX);
    // 3 absent optional support structures
    push_u64(&mut buf, 0);
    push_u64(&mut buf, 0);
    push_u64(&mut buf, 0);

    let mut cur = SdsCursor::new(&buf);
    let bv = BitVector::decode(&mut cur).expect("bitvector header decodes");
    let err = bv
        .ones_positions()
        .expect_err("popcount mismatch must fail")
        .to_string();
    assert!(err.contains("popcount"), "got: {err}");
}

#[test]
fn hostile_v5_overlapping_dedup_string_array_oom_blocked() {
    // 100 strings each pointing at offset 0 with length 4_000_000 over a 4 MiB Zstd buffer ->
    // 400_000_000 bytes > MAX_GBZ_DECOMPRESSED_BYTES (256 MiB) -> MUST fail cleanly (H-4)!
    let raw_data = vec![b'A'; 4_000_000];
    let comp = zstd::bulk::compress(&raw_data, 1).expect("zstd compress");
    let mut buf = Vec::new();
    // DeduplicatedStringArray header: total_length, linearized_length, data_array_length, flags
    push_u64(&mut buf, 400_000_000);
    push_u64(&mut buf, 4_000_000);
    push_u64(&mut buf, 4_000_000);
    push_u64(&mut buf, 0);
    // 101 offsets = all 0 (width 8), 100 lengths = all 4_000_000 (width 24), then Zstd data
    push_int_vec(&mut buf, 8, &vec![0_u64; 101]);
    push_int_vec(&mut buf, 24, &vec![4_000_000_u64; 100]);
    push_byte_vec(&mut buf, &comp);

    let mut cur = SdsCursor::new(&buf);
    let err = decode_dedup_string_array(&mut cur)
        .expect_err("overlapping dedup string bomb must fail")
        .to_string();
    assert!(err.contains("cumulative output"), "got: {err}");
}

#[test]
fn hostile_bwt_record_edge_cap_sigma_bound_ascending_and_run_cap() {
    // 1. sigma > max_records rejected (M-4).
    let mut te = 0_u64;
    let mut tr = 0_u64;
    let slice_big_sigma = [5_u8]; // sigma = 5 > max_records = 3
    assert!(GbwtRecord::decode(&slice_big_sigma, 3, &mut te, &mut tr).is_err());

    // 2. Non-ascending outgoing edge destinations (delta == 0 for edge_i > 0) rejected (M-4).
    // sigma = 2, edge0=(dest=1, rank=0), edge1=(delta=0 -> dest=1, rank=0)
    let slice_non_asc = [2_u8, 1, 0, 0, 0];
    te = 0;
    tr = 0;
    let err = GbwtRecord::decode(&slice_non_asc, 10, &mut te, &mut tr)
        .expect_err("non-ascending edges must fail")
        .to_string();
    assert!(err.contains("ascending"), "got: {err}");

    // 3. Global edge cap enforced (M-4).
    let mut te_at_cap = MAX_TOTAL_BWT_EDGES;
    tr = 0;
    let valid_one_edge = [1_u8, 1, 0, 0]; // sigma=1, edge(1,0), 1 run
    let err = GbwtRecord::decode(&valid_one_edge, 10, &mut te_at_cap, &mut tr)
        .expect_err("exceeding edge cap must fail")
        .to_string();
    assert!(err.contains("edge count"), "got: {err}");

    // 4. Global run cap enforced (H-13).
    te = 0;
    let mut tr_at_cap = MAX_TOTAL_BWT_RUNS;
    let err = GbwtRecord::decode(&valid_one_edge, 10, &mut te, &mut tr_at_cap)
        .expect_err("exceeding run cap must fail")
        .to_string();
    assert!(err.contains("run count"), "got: {err}");
}

#[test]
fn hostile_gbz_forged_size_and_record_count_rejected() {
    // Minimal GBZ v1 header + empty tags + GBWT v5 header claiming size=999_999 over 0 BWT entries.
    let mut buf = Vec::new();
    push_u32(&mut buf, VG_GBZ_MAGIC_U32);
    push_u32(&mut buf, 1);
    push_u64(&mut buf, 0);
    let write_empty_sparse = |b: &mut Vec<u8>| {
        // SparseVector(len=0): len=0, BitVector(ones=0, RawVector(0,0), 3 opt=0), IntVector(0,1,0,0)
        push_u64(b, 0);
        push_u64(b, 0);
        push_u64(b, 0);
        push_u64(b, 0);
        push_u64(b, 0);
        push_u64(b, 0);
        push_u64(b, 0);
        push_int_vec(b, 1, &[]);
    };
    let write_empty_tags = |b: &mut Vec<u8>| {
        // StringArray: SparseVector + alphabet byte_vec + strings IntVector(0, width=1)
        write_empty_sparse(b);
        push_byte_vec(b, &[]);
        push_int_vec(b, 1, &[]);
    };
    write_empty_tags(&mut buf);
    // GBWT v5 header: sequences=0, forged size=999_999, offset=0, alphabet_size=0, flags=SIMPLE_SDS
    push_u32(&mut buf, VG_GBWT_MAGIC_U32);
    push_u32(&mut buf, 5);
    push_u64(&mut buf, 0);
    push_u64(&mut buf, 999_999);
    push_u64(&mut buf, 0);
    push_u64(&mut buf, 0);
    push_u64(&mut buf, 0x0004);
    write_empty_tags(&mut buf);
    // Empty BWT: SparseVector(0 records) + empty byte_vec
    write_empty_sparse(&mut buf);
    push_byte_vec(&mut buf, &[]);

    let err = decode_vg_gbz(&buf)
        .expect_err("forged header.size must be rejected")
        .to_string();
    assert!(
        err.contains("entry count") || err.contains("header size"),
        "got: {err}"
    );
}
