//! Position/batch grouping, genotype padding, and joint phase helpers for cohort VCF export.

use warptile_catalog::{GenotypeCell, allele_linear_locus};
use warptile_core::{
    ContigPloidyKind, CoreError, OneCopy, ParIntervals, SexKaryotype, expected_ploidy,
};

use super::ALLELE_END;
use crate::vcf_export::CohortVariantSite;

/// End of a symbolic allele that spans more than its `REF` base.
pub(super) fn symbolic_end(site: &CohortVariantSite) -> Option<u32> {
    (site.alt_bases.starts_with(b"<"))
        .then(|| allele_linear_locus(&site.allele_uid))
        .flatten()
        .filter(|&(_, _, ref_len)| ref_len > 1)
        .map(|(_, pos, ref_len)| pos.saturating_add(ref_len))
}

/// Position after the last one that a record of `site` spans.
pub(super) fn site_end(site: &CohortVariantSite) -> u32 {
    let ref_len = u32::try_from(site.ref_bases.len()).unwrap_or(u32::MAX);
    let end = site.pos_0based.saturating_add(ref_len);
    end.max(symbolic_end(site).unwrap_or(0))
}

/// Length of a symbolic allele as `VCFv4.4` and later write it, without the sign.
pub(in crate::vcf_export) fn symbolic_length(site: &CohortVariantSite) -> Option<u32> {
    let known = site.svlen.map(i32::unsigned_abs);
    let by_end = || symbolic_end(site)?.checked_sub(site.pos_0based.saturating_add(1));
    match site.alt_bases.as_slice() {
        [b'<', b'I', b'N', b'S', ..] => known,
        [b'<', ..] => known.or_else(by_end).filter(|length| *length > 0),
        _ => None,
    }
}

/// Fills the calls of `codes`, which stop at `ends`, up to `width`.
pub(super) fn pad_calls(codes: Vec<i16>, ends: &[usize], width: usize) -> Vec<i16> {
    if codes.len() == ends.len().saturating_mul(width) {
        return codes;
    }
    let mut out = Vec::with_capacity(ends.len().saturating_mul(width));
    let mut start = 0;
    for (row, &end) in (1_usize..).zip(ends) {
        out.extend_from_slice(codes.get(start..end).unwrap_or_default());
        out.resize(row.saturating_mul(width), ALLELE_END);
        start = end;
    }
    out
}

/// Separator of a sample's genotype and the allele code it starts with, if that is not the first one
/// in ascending order. `None` when the cells put two alleles on the same haplotype, or when only one
/// of two carried alleles is phased.
pub(super) fn joint_phase<'a>(
    cells: &(impl Iterator<Item = &'a GenotypeCell> + Clone),
    star_code: i16,
) -> Option<(bool, Option<i16>)> {
    let carried = (1_i16..).zip(cells.clone()).filter(|(_, c)| c.dosage > 0);
    let Some((_, one)) = carried.clone().next() else {
        let any = |f: fn(&GenotypeCell) -> bool| cells.clone().any(f);
        let first = if any(|c| c.phase.is_star_first()) {
            Some(star_code)
        } else {
            any(|c| c.phase.is_called_first()).then_some(0)
        };
        return Some((any(|c| c.phase.is_phased()), first));
    };
    let phased = one.phase.is_phased();
    if carried.clone().any(|(_, c)| c.phase.is_phased() != phased) {
        return None;
    }
    let mut firsts = carried.clone().filter(|(_, c)| c.phase.is_allele_first());
    let first = firsts.next().map(|(code, _)| code);
    let diploid_pair = one.ploidy == 2 && carried.count() == 2;
    if phased && (firsts.next().is_some() || (diploid_pair && first.is_none())) {
        return None;
    }
    let star = one.phase.is_star_first().then_some(star_code);
    Some((phased, first.or(star)))
}

pub(in crate::vcf_export) fn write_err(e: &std::io::Error) -> CoreError {
    CoreError::Storage(format!("write cohort export: {e}"))
}

/// Copies a genotype with `ploidy` called ones is written with. A store records whether a single
/// called copy was a haploid call or half of a diploid one. Only where it does not, as in older
/// stores, does the karyotype decide.
#[must_use]
pub fn call_width(
    (karyotype, kind): (SexKaryotype, ContigPloidyKind),
    pos_0based: u32,
    (ploidy, written): (u8, OneCopy),
    par: &ParIntervals,
) -> u8 {
    match (ploidy, written) {
        (1, OneCopy::Haploid) => return 1,
        (1, OneCopy::Half) => return 2,
        _ => {}
    }
    let expected = expected_ploidy(karyotype, kind, pos_0based, par);
    // Outside the PAR one called copy of a subject of unknown sex is a haploid call.
    let haploid = ploidy == 1
        && karyotype == SexKaryotype::Unknown
        && kind == ContigPloidyKind::ChrX
        && !par.is_x_par(pos_0based);
    let expected = if haploid { 1 } else { expected };
    expected.max(ploidy).max(1)
}

/// Splits `sites` into batches of about `size` that never divide a position.
pub fn site_batches(
    sites: &[CohortVariantSite],
    size: usize,
) -> impl Iterator<Item = &[CohortVariantSite]> {
    let size = size.max(1);
    let mut rest = sites;
    std::iter::from_fn(move || {
        let mut end = size.min(rest.len());
        while let (Some(last), Some(next)) = (rest.get(end.checked_sub(1)?), rest.get(end))
            && (last.contig, last.pos_0based) == (next.contig, next.pos_0based)
        {
            end += 1;
        }
        let (batch, tail) = rest.split_at(end);
        rest = tail;
        Some(batch)
    })
}

/// Groups indices of adjacent sites sharing `(contig, POS, REF)`; symbolic alleles stay alone.
pub(super) fn group_sites(sites: &[CohortVariantSite]) -> Vec<Vec<usize>> {
    let mut groups: Vec<Vec<usize>> = Vec::new();
    // First group of the current (contig, POS) run.
    let mut run_start = 0_usize;
    for (i, site) in sites.iter().enumerate() {
        let same_locus = i
            .checked_sub(1)
            .and_then(|p| sites.get(p))
            .is_some_and(|p| (p.contig, p.pos_0based) == (site.contig, site.pos_0based));
        if !same_locus {
            run_start = groups.len();
        }
        let plain = is_sequence(&site.alt_bases);
        let home = groups.iter_mut().skip(run_start).find(|group| {
            plain
                && group.iter().all(|&j| {
                    sites.get(j).is_some_and(|other| {
                        is_sequence(&other.alt_bases)
                            && other.ref_bases == site.ref_bases
                            && other.alt_bases != site.alt_bases
                    })
                })
        });
        match home {
            Some(group) => group.push(i),
            None => groups.push(vec![i]),
        }
    }
    groups
}

pub(super) fn is_sequence(alt: &[u8]) -> bool {
    !alt.is_empty() && alt.iter().all(u8::is_ascii_alphabetic)
}
