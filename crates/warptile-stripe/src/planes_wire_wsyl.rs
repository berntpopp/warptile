//! `WSYL` 64-site biological haplotype syllable block encoder/decoder bridge for `planes_wire`.

use rayon::prelude::*;
use warptile_codec::{
    RoaringBitmap as Bitmap, SubjectSet, WSYL_MAX_SITES, WsylBlock, WsylSiteInput,
};
use warptile_core::CoreError;
use warptile_core::wire::WireWriter;

use crate::planes::{DecodedHaplotypes, Haplotypes, SitePlane};
use crate::planes_wire::slice_block;
use crate::planes_wire_dir::{BlockDirEntry, ParsedWstpDir};
use crate::wirefmt::len_u32;

fn fill_bitmap_words(set: &Bitmap, word_len: usize) -> Vec<u64> {
    let mut words = vec![0_u64; word_len];
    set.word_range_to_bitset(0, &mut words);
    words
}

fn encode_wsyl_chunk(
    chunk: &[&SitePlane],
    haplotypes: &Haplotypes<'_>,
    universe: u32,
) -> Result<Vec<(u32, u32, Vec<u8>)>, CoreError> {
    let word_len = usize::try_from(universe).unwrap_or(0).div_ceil(64);
    let mut hap0_bufs: Vec<Vec<u64>> = Vec::with_capacity(chunk.len());
    let mut hap1_bufs: Vec<Vec<u64>> = Vec::with_capacity(chunk.len());
    let mut unph_bufs: Vec<Vec<u16>> = Vec::with_capacity(chunk.len());
    let mut pf_bufs: Vec<Vec<u16>> = Vec::with_capacity(chunk.len());

    for &site in chunk {
        let carriers_w = fill_bitmap_words(site.carriers(), word_len);
        let hom_w = fill_bitmap_words(site.hom_alt(), word_len);
        let first_w = haplotypes
            .get(&site.allele_idx())
            .map_or_else(|| vec![0_u64; word_len], |f| fill_bitmap_words(f, word_len));
        let mut h0 = vec![0_u64; word_len];
        let mut h1 = vec![0_u64; word_len];
        for i in 0..word_len {
            let c = carriers_w.get(i).copied().unwrap_or(0);
            let h = hom_w.get(i).copied().unwrap_or(0);
            let f = first_w.get(i).copied().unwrap_or(0);
            if let Some(slot) = h0.get_mut(i) {
                *slot = h | f;
            }
            if let Some(slot) = h1.get_mut(i) {
                *slot = h | (c & !h & !f);
            }
        }
        let unph = if site.phased().cardinality() == site.k_stripe() {
            Vec::new()
        } else {
            site.carriers()
                .andnot(site.phased())
                .iter()
                .filter_map(|v| u16::try_from(v).ok())
                .collect()
        };
        let pf = if site.pass_if_partial().is_none() {
            Vec::new()
        } else {
            site.carriers()
                .andnot(site.pass())
                .iter()
                .filter_map(|v| u16::try_from(v).ok())
                .collect()
        };
        hap0_bufs.push(h0);
        hap1_bufs.push(h1);
        unph_bufs.push(unph);
        pf_bufs.push(pf);
    }

    let inputs: Vec<WsylSiteInput<'_>> = chunk
        .iter()
        .enumerate()
        .map(|(i, site)| WsylSiteInput {
            site_key: site.allele_idx(),
            hap0: hap0_bufs.get(i).map_or(&[], Vec::as_slice),
            hap1: hap1_bufs.get(i).map_or(&[], Vec::as_slice),
            unphased: unph_bufs.get(i).map_or(&[], Vec::as_slice),
        })
        .collect();
    let pf_slices: Vec<&[u16]> = pf_bufs.iter().map(Vec::as_slice).collect();
    let blocks = WsylBlock::encode_adaptive_with_pass_fail(universe, &inputs, &pf_slices)?;
    let mut encoded = Vec::with_capacity(blocks.len());
    for block in blocks {
        let first = block.site_keys().first().copied().unwrap_or(0);
        let last = block.site_keys().last().copied().unwrap_or(0);
        encoded.push((first, last, block.encode_wire()?));
    }
    Ok(encoded)
}

pub(crate) fn encode_wsyl_blocks(
    wsyl_refs: &[&SitePlane],
    haplotypes: &Haplotypes<'_>,
    universe: u32,
    run_parallel: bool,
) -> Result<(WireWriter, Vec<BlockDirEntry>), CoreError> {
    let mut wsyl_data = WireWriter::new();
    let mut wsyl_dir = Vec::new();
    if wsyl_refs.is_empty() {
        return Ok((wsyl_data, wsyl_dir));
    }
    let chunks_encoded: Vec<Vec<(u32, u32, Vec<u8>)>> = if run_parallel {
        wsyl_refs
            .par_chunks(WSYL_MAX_SITES)
            .map(|c| encode_wsyl_chunk(c, haplotypes, universe))
            .collect::<Result<_, CoreError>>()?
    } else {
        wsyl_refs
            .chunks(WSYL_MAX_SITES)
            .map(|c| encode_wsyl_chunk(c, haplotypes, universe))
            .collect::<Result<_, CoreError>>()?
    };
    for (first, last, bytes) in chunks_encoded.into_iter().flatten() {
        let off = len_u32(wsyl_data.len(), "wsyl block offset")?;
        let len = len_u32(bytes.len(), "wsyl block len")?;
        wsyl_data.write_raw(&bytes);
        wsyl_dir.push((first, last, off, len));
    }
    Ok((wsyl_data, wsyl_dir))
}

/// Decodes one `WSYL` block at `(off, len)` inside `wsyl_payload` and verifies its decoded
/// `[first_key..=last_key]` bounds match its directory entry `(first, last)`.
pub(crate) fn decode_checked_wsyl_block(
    wsyl_payload: &[u8],
    first: u32,
    last: u32,
    off: u32,
    len: u32,
) -> Result<WsylBlock, CoreError> {
    let block_slice = slice_block(wsyl_payload, off, len, "wsyl block")?;
    let block = WsylBlock::decode_wire(block_slice)?;
    if block.site_keys().first().copied() != Some(first)
        || block.site_keys().last().copied() != Some(last)
    {
        return Err(CoreError::Codec(
            "wsyl block key bounds mismatch".to_owned(),
        ));
    }
    Ok(block)
}

pub(crate) fn decode_wsyl_blocks(
    wstp_bytes: &[u8],
    parsed: &ParsedWstpDir,
    only: Option<&[u32]>,
    planes: &mut Vec<SitePlane>,
    haplotypes: &mut DecodedHaplotypes,
) -> Result<(), CoreError> {
    if parsed.wsyl_dir.is_empty() {
        return Ok(());
    }
    let wsyl_payload = wstp_bytes
        .get(parsed.wsyl_payload_off..parsed.wsyl_payload_off + parsed.wsyl_payload_len)
        .ok_or_else(|| CoreError::Codec("wsyl payload out of bounds".to_owned()))?;
    let mut prev_wsyl_last: Option<u32> = None;
    for &(first, last, off, len) in &parsed.wsyl_dir {
        if first > last || prev_wsyl_last.is_some_and(|p| first <= p) {
            return Err(CoreError::Codec(
                "wsyl block directory ranges out of order".to_owned(),
            ));
        }
        prev_wsyl_last = Some(last);
        let needed = only.is_none_or(|wanted| {
            let next = wanted.partition_point(|idx| *idx < first);
            wanted.get(next).is_some_and(|idx| *idx <= last)
        });
        if !needed {
            continue;
        }
        let block = decode_checked_wsyl_block(wsyl_payload, first, last, off, len)?;
        for mut decoded in block.decode_site_word_planes() {
            let first_words = std::mem::take(&mut decoded.first);
            haplotypes.insert(decoded.site_key, SubjectSet::from(first_words));
            planes.push(SitePlane::from_wsyl_site(decoded));
        }
    }
    Ok(())
}
