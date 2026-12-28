//! Distinct alleles listed by the lines of an input file.
//!
//! Alleles are taken from the `ALT` column rather than from the genotypes, so an allele nobody
//! carries is reported with `AC=0`, as in the source file.

use rayon::prelude::*;
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUidHashMap, ContigId, LocusAnchor, VariantClass,
};

use super::bulk::ParsedLine;
use super::site::{PrecomputedAlt, SiteContext};
use crate::vcf_export::CohortVariantSite;

/// Number of remembered alleles above which the ones left behind are forgotten.
const MIN_FORGET: usize = 1 << 16;

/// Collects each allele once.
#[derive(Debug, Default)]
pub(super) struct SiteIndex {
    /// Listed alleles that a later line may name again, with their contig and position.
    seen: AlleleUidHashMap<(ContigId, u32)>,
    forget_at: usize,
    sites: Vec<CohortVariantSite>,
}

impl SiteIndex {
    /// Adds the alleles of `lines` that were not listed before.
    pub(super) fn add_lines(&mut self, lines: &[ParsedLine<'_>]) {
        for site in lines.iter().map(|line| &line.site) {
            if self.seen.len() >= self.forget_at.max(MIN_FORGET) {
                // Positions only grow, and trimming an allele moves it to the right.
                let here = (site.contig, site.pos_0based);
                self.seen.retain(|_, at| at.0 == here.0 && at.1 >= here.1);
                self.forget_at = self.seen.len().saturating_mul(2);
            }
            for alt in &site.precomputed_alts {
                if !self.seen.contains_key(&alt.allele_uid)
                    && let Some(listed) = cohort_site(site, alt)
                {
                    let at = (listed.contig, listed.pos_0based);
                    self.seen.insert(alt.allele_uid, at);
                    self.sites.push(listed);
                }
            }
        }
    }

    /// The collected alleles by contig, position, and identity.
    pub(super) fn into_sites(self) -> Vec<CohortVariantSite> {
        let mut sites = self.sites;
        let cmp = |a: &CohortVariantSite, b: &CohortVariantSite| {
            a.contig
                .cmp(&b.contig)
                .then_with(|| a.pos_0based.cmp(&b.pos_0based))
                .then_with(|| a.allele_uid.cmp(&b.allele_uid))
        };
        if sites.len() >= 4096 && rayon::current_thread_index().is_none() {
            sites.par_sort_by(cmp);
        } else {
            sites.sort_by(cmp);
        }
        sites.dedup_by_key(|s| s.allele_uid);
        sites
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
