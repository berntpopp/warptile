//! Structure-of-Arrays (`SoA`) `64 kb` block encoder/decoder for `WMTH\x02`.

use std::collections::BTreeMap;
use std::io::Read as _;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, GlobalSubjectId};

use super::{
    INDEX_ENTRY_LEN, METH_BLOCK_SIZE_BP, MethV2BlockIndexEntry, MethV2Haplotype, MethV2Metadata,
    MethV2ModKind, MethV2Site, len_u32,
};

const MAX_BLOCK_RAW_BYTES: u64 = 16 * 1024 * 1024;

pub(super) type ParsedHeaderMeta = (MethV2Metadata, Vec<String>, BTreeMap<String, u32>);

pub(super) fn parse_header_meta(meta_bytes: &[u8]) -> Result<ParsedHeaderMeta, CoreError> {
    let mut mcur = WireCursor::new(meta_bytes);
    let caller = mcur.read_str_u32()?;
    let model = mcur.read_str_u32()?;
    let chemistry = mcur.read_str_u32()?;
    let strand_normalized = mcur.read_u8()? != 0;
    let contig_count = mcur.read_u32()?;
    let mut contigs = Vec::with_capacity(
        usize::try_from(contig_count)
            .unwrap_or(0)
            .min(mcur.remaining() / 4),
    );
    let mut contig_lookup = BTreeMap::new();
    for idx in 0..contig_count {
        let name = mcur.read_str_u32()?;
        contig_lookup.insert(name.clone(), idx);
        contigs.push(name);
    }
    if mcur.remaining() != 0 {
        return Err(CoreError::Codec(
            "trailing bytes in WMTHv2 header metadata".to_owned(),
        ));
    }
    Ok((
        MethV2Metadata {
            caller,
            model,
            chemistry,
            strand_normalized,
        },
        contigs,
        contig_lookup,
    ))
}

pub(super) fn parse_index_bytes(
    idx_bytes: &[u8],
    index_offset: u64,
) -> Result<Vec<MethV2BlockIndexEntry>, CoreError> {
    let mut icur = WireCursor::new(idx_bytes);
    let entry_count = icur.read_u32()?;
    let cap = usize::try_from(entry_count)
        .unwrap_or(0)
        .min(icur.remaining() / INDEX_ENTRY_LEN);
    let mut index = Vec::with_capacity(cap);
    for _ in 0..entry_count {
        let contig_idx = icur.read_u32()?;
        let mod_kind = MethV2ModKind::from_u8(icur.read_u8()?)?;
        let haplotype = MethV2Haplotype::from_u8(icur.read_u8()?)?;
        let _reserved = icur.read_u16()?;
        let window_idx = icur.read_u32()?;
        let site_count = icur.read_u32()?;
        let byte_offset = icur.read_u64()?;
        let byte_len = icur.read_u32()?;
        let block_crc32 = icur.read_u32()?;
        if byte_offset.saturating_add(u64::from(byte_len)) > index_offset {
            return Err(CoreError::Codec(
                "WMTHv2 block offset out of bounds".to_owned(),
            ));
        }
        index.push(MethV2BlockIndexEntry {
            contig_idx,
            mod_kind,
            haplotype,
            window_idx,
            site_count,
            byte_offset,
            byte_len,
            block_crc32,
        });
    }
    if icur.remaining() != 0 {
        return Err(CoreError::Codec(
            "trailing bytes in WMTHv2 index".to_owned(),
        ));
    }
    Ok(index)
}

pub(super) fn block_aad(
    subject_id: GlobalSubjectId,
    contig: &str,
    mod_kind: MethV2ModKind,
    haplotype: MethV2Haplotype,
    window_idx: u32,
) -> Vec<u8> {
    format!(
        "WMTH2:{}:{}:{}:{}:{}",
        subject_id.0, contig, mod_kind as u8, haplotype as u8, window_idx
    )
    .into_bytes()
}

pub(super) fn encode_soa_block(
    window_idx: u32,
    sites: &[MethV2Site],
) -> Result<Vec<u8>, CoreError> {
    let block_start = window_idx.saturating_mul(METH_BLOCK_SIZE_BP);
    let mut raw = WireWriter::with_capacity(sites.len().saturating_mul(4).saturating_add(16));
    raw.write_u32(len_u32(sites.len(), "WMTHv2 SoA site count")?);

    // Stream 1: pos deltas (first relative to block_start, subsequent strictly > 0).
    let mut prev = block_start;
    for (i, s) in sites.iter().enumerate() {
        let delta = if i == 0 {
            s.pos_0based.saturating_sub(block_start)
        } else {
            s.pos_0based.saturating_sub(prev)
        };
        raw.write_varint_u64(u64::from(delta));
        prev = s.pos_0based;
    }
    // Stream 2: valid coverage `n`.
    for s in sites {
        raw.write_varint_u64(u64::from(s.valid_cov));
    }
    // Stream 3: folded minor count `min(k, n - k)`.
    for s in sites {
        let k = s.mod_count.min(s.valid_cov);
        let unmod = s.valid_cov.saturating_sub(k);
        let minor = k.min(unmod);
        raw.write_varint_u64(u64::from(minor));
    }
    // Stream 4: packed 1-bit side flags (`1` if `k > n - k`, `0` otherwise).
    let side_bytes_len = sites.len().div_ceil(8);
    let mut side_bits = vec![0_u8; side_bytes_len];
    for (i, s) in sites.iter().enumerate() {
        let k = s.mod_count.min(s.valid_cov);
        let unmod = s.valid_cov.saturating_sub(k);
        if k > unmod
            && let Some(byte) = side_bits.get_mut(i / 8)
        {
            *byte |= 1_u8 << (i % 8);
        }
    }
    raw.write_raw(&side_bits);

    zstd::bulk::compress(raw.as_slice(), 3)
        .map_err(|e| CoreError::Codec(format!("compress WMTHv2 block: {e}")))
}

pub(super) fn decode_soa_block(
    window_idx: u32,
    expected_count: u32,
    compressed: &[u8],
) -> Result<Vec<MethV2Site>, CoreError> {
    let decoder = zstd::stream::read::Decoder::new(compressed)
        .map_err(|e| CoreError::Codec(format!("decompress WMTHv2 block: {e}")))?;
    let mut raw = Vec::new();
    decoder
        .take(MAX_BLOCK_RAW_BYTES.saturating_add(1))
        .read_to_end(&mut raw)
        .map_err(|e| CoreError::Codec(format!("decompress WMTHv2 block: {e}")))?;
    if u64::try_from(raw.len()).unwrap_or(u64::MAX) > MAX_BLOCK_RAW_BYTES {
        return Err(CoreError::Codec(
            "WMTHv2 decompressed block exceeds 16 MiB limit".to_owned(),
        ));
    }

    let mut cur = WireCursor::new(&raw);
    let count = cur.read_u32()?;
    if count != expected_count {
        return Err(CoreError::Codec(format!(
            "WMTHv2 block site count mismatch: index {expected_count}, block {count}"
        )));
    }
    let count_usize = usize::try_from(count).map_err(|_| CoreError::IntegerOverflow {
        context: "WMTHv2 block count",
    })?;
    let block_start = window_idx.saturating_mul(METH_BLOCK_SIZE_BP);
    let mut positions = Vec::with_capacity(count_usize.min(cur.remaining()));
    let mut pos = block_start;
    for i in 0..count_usize {
        let delta = u32::try_from(cur.read_varint_u64()?)
            .map_err(|_| CoreError::Codec("WMTHv2 pos delta overflow".to_owned()))?;
        if i > 0 && delta == 0 {
            return Err(CoreError::Codec(
                "duplicate coordinate in WMTHv2 block".to_owned(),
            ));
        }
        pos = pos
            .checked_add(delta)
            .ok_or_else(|| CoreError::Codec("WMTHv2 pos overflow".to_owned()))?;
        positions.push(pos);
    }
    let mut covs = Vec::with_capacity(count_usize);
    for _ in 0..count_usize {
        let n = u16::try_from(cur.read_varint_u64()?)
            .map_err(|_| CoreError::Codec("WMTHv2 valid_cov overflow".to_owned()))?;
        covs.push(n);
    }
    let mut minors = Vec::with_capacity(count_usize);
    for _ in 0..count_usize {
        let m = u16::try_from(cur.read_varint_u64()?)
            .map_err(|_| CoreError::Codec("WMTHv2 minor count overflow".to_owned()))?;
        minors.push(m);
    }
    let side_bytes = cur.read_slice(count_usize.div_ceil(8))?;
    if cur.remaining() != 0 {
        return Err(CoreError::Codec(
            "trailing bytes in WMTHv2 SoA block".to_owned(),
        ));
    }

    let mut sites = Vec::with_capacity(count_usize);
    for i in 0..count_usize {
        let pos_0based = positions.get(i).copied().unwrap_or(0);
        let valid_cov = covs.get(i).copied().unwrap_or(0);
        let minor = minors.get(i).copied().unwrap_or(0);
        if minor > valid_cov / 2 {
            return Err(CoreError::Codec("WMTHv2 minor count > n/2".to_owned()));
        }
        let side_high = side_bytes
            .get(i / 8)
            .is_some_and(|&b| (b & (1_u8 << (i % 8))) != 0);
        let mod_count = if side_high {
            valid_cov.saturating_sub(minor)
        } else {
            minor
        };
        sites.push(MethV2Site {
            pos_0based,
            valid_cov,
            mod_count,
        });
    }
    Ok(sites)
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]
mod tests {
    use super::super::*;
    use warptile_capsule::ChaCha20EnvelopeCryptor;

    #[test]
    fn soa_compression_under_1_5_bytes_per_site_and_o1_seek() {
        let mut data = MethV2SubjectData::new(
            GlobalSubjectId(7),
            MethV2Metadata {
                caller: "modkit".to_owned(),
                model: "dna_r10.4.1_e8.2_400bps_sup@v5.0.0".to_owned(),
                chemistry: "R10.4.1".to_owned(),
                strand_normalized: true,
            },
        );
        // Generate 20,000 realistic bimodal CpG sites across ~2 Mb (~30 64-kb blocks).
        let mut sites = Vec::with_capacity(20_000);
        let mut pos = 10_000_u32;
        for i in 0_u32..20_000 {
            let delta = 40 + (i.wrapping_mul(37) % 120);
            pos = pos.saturating_add(delta);
            let n = u16::try_from(18 + (i % 15)).unwrap();
            let k = if i % 5 == 0 {
                u16::try_from(i % 3).unwrap().min(n)
            } else {
                n.saturating_sub(u16::try_from(i % 3).unwrap())
            };
            sites.push(MethV2Site {
                pos_0based: pos,
                valid_cov: n,
                mod_count: k,
            });
        }
        data.tracks.insert(
            (
                "chr1".to_owned(),
                MethV2ModKind::M5mC,
                MethV2Haplotype::Combined,
            ),
            sites.clone(),
        );

        let plain_bytes = data.encode(None).unwrap();
        let bps = plain_bytes.len() as f64 / sites.len() as f64;
        assert!(
            bps <= 1.5,
            "WMTHv2 plaintext size {bps:.3} B/site exceeds 1.5 B/site"
        );

        let cryptor = ChaCha20EnvelopeCryptor::new();
        cryptor
            .provision_subjects_batch(&[GlobalSubjectId(7)])
            .unwrap();
        let enc_bytes = data.encode(Some(&cryptor)).unwrap();
        let enc_bps = enc_bytes.len() as f64 / sites.len() as f64;
        assert!(
            enc_bps <= 1.5,
            "WMTHv2 encrypted size {enc_bps:.3} B/site exceeds 1.5 B/site"
        );

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("s7.wmeth");
        std::fs::write(&path, &enc_bytes).unwrap();

        let mut reader = MethV2Reader::open(&path).unwrap();
        assert!(reader.is_encrypted());
        assert!(reader.block_count() >= 25);
        assert!(
            reader
                .read_region("chr1", 500_000, 510_000, None, None, None)
                .is_err()
        );

        let region = reader
            .read_region("chr1", 500_000, 510_000, None, None, Some(&cryptor))
            .unwrap();
        assert!(
            reader.blocks_decoded() <= 2,
            "expected <= 2 blocks decoded, got {}",
            reader.blocks_decoded()
        );
        let got = &region[&(MethV2ModKind::M5mC, MethV2Haplotype::Combined)];
        let expected: Vec<MethV2Site> = sites
            .iter()
            .copied()
            .filter(|s| s.pos_0based >= 500_000 && s.pos_0based < 510_000)
            .collect();
        assert_eq!(got, &expected);

        let full = reader.read_all(Some(&cryptor)).unwrap();
        assert_eq!(full, data);
    }
}
