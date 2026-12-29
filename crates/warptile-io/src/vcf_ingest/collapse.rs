//! Post-hoc conversion of plain hom-ref records into reference blocks.

use std::collections::BTreeMap;

use warptile_capsule::WarpCapsuleData;
use warptile_core::{
    CallabilityBand, ContigId, LocusAnchor, PartitionKind, RefBlockAttrs, ReferenceBlockInterval,
};

use super::record::is_witness_depth;

/// Collapses pure `0/0` (`ad_alt < min_witness_ad || (ad_alt < 2 && vaf_bps < 300)`, germline
/// diploid, no somatic VAF, heteroplasmy, or methylation) [`warptile_core::CapsuleVariantRecord`]s
/// in `data` into coalesced [`ReferenceBlockInterval`]s, returning the number of variant records
/// collapsed. A half-call stays where another record of the position calls more copies, because a
/// block belongs to no allele.
pub fn collapse_hom_ref_blocks(data: &mut WarpCapsuleData, min_dp: u32) -> usize {
    collapse_hom_ref_blocks_with_min_ad(data, min_dp, 1)
}

/// Same as [`collapse_hom_ref_blocks`] with an explicit minimum alternate-read witness threshold.
pub fn collapse_hom_ref_blocks_with_min_ad(
    data: &mut WarpCapsuleData,
    min_dp: u32,
    min_witness_ad: u16,
) -> usize {
    let mut kept = Vec::with_capacity(data.records.len());
    let mut collapsed = 0_usize;
    let mut new_blocks = Vec::new();
    let mut most_copies: BTreeMap<(ContigId, u32), u8> = BTreeMap::new();
    for rec in &data.records {
        if let LocusAnchor::Linear {
            contig, pos_0based, ..
        } = rec.anchor
        {
            let most = most_copies.entry((contig, pos_0based)).or_default();
            *most = rec.gt.called_ploidy().max(*most);
        }
    }
    for rec in data.records.drain(..) {
        let LocusAnchor::Linear {
            contig, pos_0based, ..
        } = rec.anchor
        else {
            kept.push(rec);
            continue;
        };
        let most = most_copies.get(&(contig, pos_0based)).copied();
        let eligible = rec.gt.is_called_ref_only()
            && most.is_none_or(|most| rec.gt.called_ploidy() >= most)
            && rec.partition == PartitionKind::GermlineDiploid
            && rec.somatic_vaf.is_none()
            && rec.heteroplasmy.is_none()
            && rec.m5mc.is_none()
            && rec.m5hmc.is_none()
            && !is_witness_depth(rec.alt_depth.unwrap_or(0), rec.dp_opt(), min_witness_ad);
        if eligible {
            collapsed = collapsed.saturating_add(1);
            push_or_coalesce(
                &mut new_blocks,
                ReferenceBlockInterval {
                    contig,
                    start_0based: pos_0based,
                    end_0based_excl: pos_0based.saturating_add(1),
                    band: CallabilityBand::from_call(rec.gq_opt(), rec.dp_opt(), min_dp),
                    min_dp: rec.dp,
                    min_gq: rec.gq,
                    attrs: RefBlockAttrs {
                        missing: rec.missing,
                        ploidy: rec.ploidy_override,
                        sites_only: false,
                        listed: false,
                        phased: rec.gt.phased,
                        called_first: rec.gt.is_written_first(0),
                        one_copy: rec.gt.one_copy(),
                    },
                },
            );
        } else {
            kept.push(rec);
        }
    }
    data.records = kept;
    if !new_blocks.is_empty() {
        let mut all_blocks = std::mem::take(&mut data.ref_blocks);
        all_blocks.extend(new_blocks);
        all_blocks.sort_by_key(|b| (b.contig, b.start_0based, b.end_0based_excl));
        let mut merged = Vec::with_capacity(all_blocks.len());
        for b in all_blocks {
            push_or_coalesce(&mut merged, b);
        }
        data.ref_blocks = merged;
    }
    collapsed
}

/// Appends `next`, merging it into the previous block when they touch and have equal quality.
fn push_or_coalesce(blocks: &mut Vec<ReferenceBlockInterval>, next: ReferenceBlockInterval) {
    if let Some(prev) = blocks.last_mut()
        && prev.contig == next.contig
        && prev.band == next.band
        && prev.attrs == next.attrs
        && prev.end_0based_excl >= next.start_0based
        && next.start_0based >= prev.start_0based
    {
        prev.end_0based_excl = prev.end_0based_excl.max(next.end_0based_excl);
        prev.min_dp = prev.min_dp.min(next.min_dp);
        prev.min_gq = prev.min_gq.min(next.min_gq);
        return;
    }
    blocks.push(next);
}
