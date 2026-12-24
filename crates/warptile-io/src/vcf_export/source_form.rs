//! Capsule content as the source file spelled it.

use std::borrow::Cow;

use warptile_capsule::WarpCapsuleData;
use warptile_core::{AllelePayload, LocusAnchor};

use crate::vcf_tags::source_allele;

/// Restores the source `POS`/`REF`/`ALT` of trimmed alleles, and reduces `sites_only` blocks to
/// their two ends.
///
/// Such a block bridges the calls of a sites file. Only its first and last positions are known to
/// be called from the capsule alone, so nothing is claimed about the positions between them.
pub(super) fn source_form(data: &WarpCapsuleData) -> Cow<'_, WarpCapsuleData> {
    let trimmed = data.records.iter().any(|r| source_allele(r).is_some());
    let bridged = data.ref_blocks.iter().any(|b| b.attrs.sites_only);
    if !trimmed && !bridged {
        return Cow::Borrowed(data);
    }
    let mut out = data.clone();
    for (rec, source) in out.records.iter_mut().zip(&data.records) {
        let (Some((pos, ref_text, alt_text)), AllelePayload::LinearAlt { .. }) =
            (source_allele(source), &source.payload)
        else {
            continue;
        };
        if let LocusAnchor::Linear {
            pos_0based,
            ref_len,
            ..
        } = &mut rec.anchor
        {
            *pos_0based = pos.saturating_sub(1);
            *ref_len = u32::try_from(ref_text.len()).unwrap_or(u32::MAX);
        }
        rec.payload = AllelePayload::LinearAlt {
            ref_bases: ref_text.into(),
            alt_bases: alt_text.into(),
        };
    }
    if bridged {
        out.ref_blocks.clear();
        for block in &data.ref_blocks {
            if !block.attrs.sites_only {
                out.ref_blocks.push(block.clone());
                continue;
            }
            for start in [block.start_0based, block.end_0based_excl.saturating_sub(1)] {
                let mut site = block.clone();
                site.start_0based = start;
                site.end_0based_excl = start.saturating_add(1);
                site.attrs.sites_only = false;
                out.ref_blocks.push(site);
            }
        }
    }
    Cow::Owned(out)
}
