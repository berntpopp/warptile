//! Distinct alleles listed by the lines of an input file.
//!
//! Alleles are taken from the `ALT` column rather than from the genotypes, so an allele nobody
//! carries is reported with `AC=0`, as in the source file.

use warptile_core::{AlleleFlags, AllelePayload, AlleleUidHashSet, LocusAnchor, VariantClass};

use super::bulk::ParsedLine;
use super::site::{PrecomputedAlt, SiteContext};
use crate::vcf_export::CohortVariantSite;

/// Collects each allele once.
#[derive(Debug, Default)]
pub(super) struct SiteIndex {
    seen: AlleleUidHashSet,
    sites: Vec<CohortVariantSite>,
}

impl SiteIndex {
    /// Adds the alleles of `lines` that were not listed before.
    pub(super) fn add_lines(&mut self, lines: &[ParsedLine<'_>]) {
        for site in lines.iter().map(|line| &line.site) {
            for alt in &site.precomputed_alts {
                if !self.seen.contains(&alt.allele_uid)
                    && let Some(listed) = cohort_site(site, alt)
                {
                    self.seen.insert(alt.allele_uid);
                    self.sites.push(listed);
                }
            }
        }
    }

    /// The collected alleles, in no particular order.
    pub(super) fn into_sites(self) -> Vec<CohortVariantSite> {
        self.sites
    }
}

/// Site entry of one `ALT`; `None` for the spanning-deletion allele `*` and graph alleles, which
/// have no `REF`/`ALT` row of their own.
fn cohort_site(site: &SiteContext, alt: &PrecomputedAlt) -> Option<CohortVariantSite> {
    if alt.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
        || matches!(alt.anchor, LocusAnchor::GraphSnarl { .. })
    {
        return None;
    }
    let symbolic = || (site.ref_bases.clone(), alt.alt_str.as_bytes().to_vec());
    let ((ref_bases, alt_bases), variant_class) = match &alt.payload {
        AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        } => {
            let class = if alt.flags.contains(AlleleFlags::IS_SV) {
                VariantClass::StructuralVariant
            } else if alt.flags.contains(AlleleFlags::IS_SNV) {
                VariantClass::Snv
            } else {
                VariantClass::SmallIndel
            };
            ((ref_bases.clone(), alt_bases.clone()), class)
        }
        AllelePayload::StructuralClaim { .. } | AllelePayload::NovelAssemblySeq { .. } => {
            (symbolic(), VariantClass::StructuralVariant)
        }
        AllelePayload::RepeatDiplotype { .. } => (symbolic(), VariantClass::TandemRepeatVntr),
        AllelePayload::GraphWalk { .. } => return None,
    };
    Some(CohortVariantSite {
        contig: site.contig,
        pos_0based: alt.pos_0based,
        ref_bases,
        alt_bases,
        allele_uid: alt.allele_uid,
        variant_class,
        record_id: site.record_id.clone(),
    })
}
