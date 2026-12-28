//! Mutated input must never panic a capsule decoder or exceed the decode limits.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::ptr_arg
)]

#[path = "../../warptile-core/tests/support/mutate.rs"]
mod mutate;

use warptile_core::ContigId;

use crate::decode_limit::DecodeBudget;
use crate::format::{CapsuleMode, WARP_FOOTER_LEN, record_contig};
use crate::group::{GroupInput, decode_group, encode_group, encode_group_v1};
use crate::{HeaderTemplateStore, WarpCapsuleData, WarpCapsuleReader};
use mutate::{check_never_panics, crc32, fix_trailing_crc, no_repair};

const LOSSLESS: &[u8] = include_bytes!("../tests/golden/group_v2_lossless.golden");
const LOSSLESS_RAW: &[u8] = include_bytes!("../tests/golden/group_v2_lossless_raw.golden");
const LOSSLESS_V1_RAW: &[u8] = include_bytes!("../tests/golden/group_v1_lossless_raw.golden");
const QUANTIZED: &[u8] = include_bytes!("../tests/golden/group_v2_quantized.golden");

fn contig_one(d: &WarpCapsuleData) -> GroupInput<'_> {
    let one = ContigId(1);
    GroupInput {
        records: d
            .records
            .iter()
            .filter(|r| record_contig(r) == one)
            .collect(),
        ref_blocks: d.ref_blocks.iter().filter(|b| b.contig == one).collect(),
        spanning: d
            .spanning_deletions
            .iter()
            .filter(|s| s.contig == one)
            .collect(),
        witnesses: d.witnesses.iter().filter(|w| w.contig == one).collect(),
        packed: Vec::new(),
        shared: Vec::new(),
    }
}

#[test]
fn group_decoders_survive_mutation() {
    for (mode, seed) in [
        (CapsuleMode::LosslessClinical, LOSSLESS),
        (CapsuleMode::QuantizedBiobank, QUANTIZED),
    ] {
        let data = WarpCapsuleReader::open(seed, None)
            .unwrap()
            .read_all()
            .unwrap();
        let input = contig_one(&data);
        for (name, bytes) in [
            ("group v1", encode_group_v1(&input, mode).unwrap()),
            ("group v2", encode_group(&input, mode).unwrap()),
        ] {
            check_never_panics(name, &bytes, no_repair, |b| {
                decode_group(b, ContigId(1), mode, &mut DecodeBudget::new(None)).is_ok()
            });
        }
    }
}

#[test]
fn capsule_container_survives_mutation() {
    let fix_body_crc = |bytes: &mut Vec<u8>| {
        if let Some(body) = bytes.len().checked_sub(WARP_FOOTER_LEN) {
            let crc = crc32(&bytes[..body]).to_le_bytes();
            bytes[body + 20..body + 24].copy_from_slice(&crc);
        }
    };
    for seed in [LOSSLESS, LOSSLESS_RAW, LOSSLESS_V1_RAW, QUANTIZED] {
        check_never_panics("capsule", seed, fix_body_crc, |b| {
            WarpCapsuleReader::open(b, None)
                .and_then(|r| {
                    r.read_quantized_contig(ContigId(1))?;
                    r.read_all()
                })
                .is_ok()
        });
    }
}

#[test]
fn header_store_survives_mutation() {
    let seed = include_bytes!("../tests/golden/header_store_v1.golden");
    check_never_panics("header store", seed, fix_trailing_crc, |b| {
        HeaderTemplateStore::wire_decode(b).is_ok()
    });
}
