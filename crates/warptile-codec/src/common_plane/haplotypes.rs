//! Blocks of phased sites, which store the haplotypes that carry the allele instead of the carriers.
//!
//! The haplotypes are sorted by their alleles at the sites before, so that those next to each other
//! mostly share the next allele as well. Carriers, carriers of two copies and the order of the alleles
//! all follow from the runs, and the phase plane leaves these sites out.

use croaring::Bitmap;
use warptile_core::CoreError;
use warptile_core::wire::WireWriter;

use super::pbwt::{PbwtState, decode_pbwt_runs, pbwt_payload};
use super::subset::encode_subset_plane;
use super::{COMMON_BLOCK_TAG, CommonSiteRef, EncodedCommonBlock, PostingEncoding, Words};
use crate::bitmap_from_words;
use crate::wire_ext::{codec_err, write_len, write_tag};

/// Encodes `sites`, which all name the carriers with the allele on the first haplotype.
pub(super) fn encode(
    universe: u32,
    sites: &[CommonSiteRef<'_>],
) -> Result<EncodedCommonBlock, CoreError> {
    let mut w = WireWriter::new();
    write_tag(&mut w, COMMON_BLOCK_TAG);
    w.write_u32(universe);
    write_len(&mut w, sites.len(), "common-plane site count")?;
    let mut pbwt = PbwtState::identity(universe)?;
    let mut next = 0;
    for site in sites {
        let first = site
            .first
            .ok_or_else(|| codec_err("site without haplotypes"))?;
        if !crate::is_subset_plane(first, site.carriers) || first.intersect(site.hom_alt) {
            return Err(codec_err(format!(
                "first haplotypes of site {} are not those of carriers of one copy",
                site.site_key
            )));
        }
        let payload = pbwt_payload(
            &pbwt.haplotype_runs_and_advance(site.carriers, site.hom_alt, first),
            true,
        )?;
        w.write_varint_u64(u64::from(site.site_key - next));
        next = site.site_key;
        w.write_u8(PostingEncoding::Haplotypes.as_u8());
        write_len(&mut w, payload.len(), "posting payload length")?;
        w.write_raw(&payload);
        w.write_raw(&encode_subset_plane(site.carriers, site.phased)?);
        w.write_raw(&encode_subset_plane(site.carriers, site.pass)?);
    }
    Ok(EncodedCommonBlock {
        bytes: w.into_bytes(),
        encodings: vec![PostingEncoding::Haplotypes; sites.len()],
    })
}

/// Genotypes of one site of a block that stores haplotypes.
pub(super) struct HaplotypeSite {
    pub(super) carriers: Words,
    pub(super) hom_alt: Words,
    /// Carriers of one copy who have it on the first haplotype.
    first: Words,
}

impl HaplotypeSite {
    pub(super) fn first(&self) -> Bitmap {
        bitmap_from_words(&self.first)
    }
}

/// Decodes the site at `index` with the order after those before it.
pub(super) fn decode_site(
    payload: &[u8],
    universe: u32,
    index: usize,
    state: &mut Option<(PbwtState, usize)>,
) -> Result<HaplotypeSite, CoreError> {
    let (is_complete, runs) = decode_pbwt_runs(payload, universe)?;
    if !is_complete {
        return Err(codec_err("runs without second haplotypes"));
    }
    if state.is_none() {
        *state = Some((PbwtState::identity(universe)?, 0));
    }
    let known = state.as_mut().filter(|(_, applied)| *applied == index);
    let Some((order, applied)) = known else {
        return Err(codec_err("only some sites of a block store haplotypes"));
    };
    let (mut first, second) = order.decode_planes_and_advance(&runs)?;
    *applied += 1;
    let or = |(a, b): (&u64, &u64)| a | b;
    let and = |(a, b): (&u64, &u64)| a & b;
    let carriers = first.iter().zip(&second).map(or).collect();
    let hom_alt = first.iter().zip(&second).map(and).collect();
    for (first, second) in first.iter_mut().zip(&second) {
        *first &= !second;
    }
    Ok(HaplotypeSite {
        carriers,
        hom_alt,
        first,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::super::CommonPlaneBlock;
    use super::*;

    /// Sites as `[carriers, hom_alt, first, phased, pass]`.
    fn sites(universe: u32, count: usize, rng: &mut u64) -> Vec<[Bitmap; 5]> {
        let mut below = |n: u64| {
            *rng = rng
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (*rng >> 33) % n
        };
        let site = |_| {
            let share = 4 + below(6);
            let mut sets: [Bitmap; 5] = Default::default();
            for subject in 0..universe {
                let (a, b) = (below(10) < share, below(10) < share);
                let is_carrier = a || b;
                let unphased = below(50) == 0;
                let fails = below(70) == 0;
                let is_in = [
                    is_carrier,
                    a && b,
                    a && !b,
                    is_carrier && !unphased,
                    is_carrier && !fails,
                ];
                for (set, _) in sets.iter_mut().zip(is_in).filter(|(_, is_in)| *is_in) {
                    set.add(subject);
                }
            }
            sets
        };
        (0..count).map(site).collect()
    }

    fn refs(sites: &[[Bitmap; 5]]) -> Vec<CommonSiteRef<'_>> {
        let with_key = (4_u32..).step_by(3).zip(sites);
        with_key
            .map(|(site_key, sets)| CommonSiteRef {
                site_key,
                carriers: &sets[0],
                hom_alt: &sets[1],
                phased: &sets[3],
                pass: &sets[4],
                first: Some(&sets[2]),
            })
            .collect()
    }

    #[test]
    fn haplotypes_round_trip() {
        let mut rng = 1_u64;
        for universe in [900_u32, 1_024, 1_055, 3_001, 65_536] {
            let sites = sites(universe, if universe > 9_000 { 3 } else { 32 }, &mut rng);
            let block = CommonPlaneBlock::encode_refs(universe, &refs(&sites)).unwrap();
            assert!(
                block
                    .encodings
                    .iter()
                    .all(|e| *e == PostingEncoding::Haplotypes)
            );
            let (_, read, _) = CommonPlaneBlock::decode_sites(&block.bytes).unwrap();
            let whole = CommonPlaneBlock::decode_wire(&block.bytes).unwrap();
            let (_, records) = CommonPlaneBlock::decode_wire_records(&block.bytes).unwrap();
            assert_eq!(read.len(), sites.len());
            for (nth, (mut site, want)) in read.into_iter().zip(&sites).enumerate() {
                assert_eq!(site.take_first().unwrap(), want[2]);
                let posting = &whole.sites[nth];
                let got = [
                    &posting.carriers,
                    &posting.hom_alt,
                    &posting.phased,
                    &posting.pass,
                ];
                assert_eq!(got, [&want[0], &want[1], &want[3], &want[4]]);
                let carriers = super::super::CommonCarriersWire::Bitmap(want[0].clone());
                assert_eq!(records[nth].carriers, carriers);
            }
        }
    }

    #[test]
    fn a_block_has_haplotypes_for_all_sites_or_none() {
        let sites = sites(1_000, 3, &mut 2);
        let mut some = refs(&sites);
        some[1].first = None;
        let block = CommonPlaneBlock::encode_refs(1_000, &some).unwrap();
        assert!(!block.encodings.contains(&PostingEncoding::Haplotypes));
        let (_, mut read, _) = CommonPlaneBlock::decode_sites(&block.bytes).unwrap();
        assert!(read.iter_mut().all(|site| site.take_first().is_none()));

        let mut wrong = refs(&sites);
        wrong[1].first = Some(&sites[1][1]);
        CommonPlaneBlock::encode_refs(1_000, &wrong).unwrap_err();
        let bytes = CommonPlaneBlock::encode_refs(1_000, &refs(&sites))
            .unwrap()
            .bytes;
        for cut in 0..bytes.len() {
            CommonPlaneBlock::decode_sites(&bytes[..cut]).unwrap_err();
        }
    }
}
