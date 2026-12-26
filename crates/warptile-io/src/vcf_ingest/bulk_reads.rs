//! Which genotypes of a line have reads, and which have reads of an allele that they lack.

use warptile_core::CoreError;

use super::bulk_parse::{FormatLayout, parse_u32_opt};
use super::bulk_sparse::SampleCells;
use super::coded_cells::Coded;
use super::record::is_witness_depth;
use super::site::SiteContext;
use crate::site_list::SiteReads;

/// Whether each of `alleles` alleles has a number.
fn is_complete(ad: &str, alleles: usize) -> bool {
    let (mut numbers, mut digits) = (0_usize, 0_usize);
    for byte in ad.bytes().chain(*b",") {
        match byte {
            b',' if digits > 0 => {
                numbers = numbers.saturating_add(1);
                digits = 0;
            }
            b'0'..=b'9' => digits = digits.saturating_add(1),
            _ => return false,
        }
    }
    numbers == alleles
}

/// The samples with a genotype that lack `AD` or `DP`. `None` if `AD` is missing for more than two
/// samples and one of sixteen, as in lines that were filled up from reference blocks.
pub(super) fn reads_of_line(
    site: &SiteContext,
    format: &FormatLayout,
    cells: &SampleCells<'_>,
) -> Option<SiteReads> {
    let ad = format
        .ad
        .filter(|_| format.gt == Some(0) && !format.has_local_alleles())?;
    if site.is_reference_only() {
        return None;
    }
    let alleles = site.alts.len().saturating_add(1);
    let (count, mut texts, mut codes) = match cells {
        SampleCells::Split(cells) => (cells.len(), Some(cells.iter()), None),
        SampleCells::Coded(cells) => (cells.len(), None, Some(cells.all())),
        _ => return None,
    };
    let limit = count / 16 + 2;
    let has_site_depth = site.info_dp.is_some_and(|dp| dp > 0);
    let mut without_depths = Vec::new();
    let mut without_total = Some(Vec::new());
    let read = |cell: &str| {
        let mut fields = cell.split(':');
        let gt = fields.next().unwrap_or_default();
        if !gt.bytes().any(|b| b.is_ascii_digit()) {
            return None;
        }
        let (mut is_known, mut has_depth) = (false, format.dp.is_none() && has_site_depth);
        for (idx, field) in (1_usize..).zip(fields) {
            if idx == ad {
                is_known = is_complete(field, alleles);
            } else if Some(idx) == format.dp {
                has_depth = field.bytes().any(|b| matches!(b, b'1'..=b'9'));
            }
        }
        Some((is_known, has_depth))
    };
    for (index, sample) in (0..count).zip(0_u32..) {
        let code = codes.as_mut().and_then(Iterator::next);
        let text = texts.as_mut().and_then(Iterator::next).copied();
        let found = match code.unwrap_or(Coded::Text) {
            Coded::Ref(call) => Some((call.has_ad, call.has_depth)),
            Coded::NoCall { .. } => None,
            Coded::Text => read(text.or_else(|| cells.get(index)).unwrap_or_default()),
        };
        let Some((is_known, has_depth)) = found else {
            continue;
        };
        if !is_known {
            without_depths.push(sample);
            if without_depths.len() > limit {
                return None;
            }
        } else if !has_depth && let Some(samples) = &mut without_total {
            samples.push(sample);
            if samples.len() > limit {
                without_total = None;
            }
        }
    }
    Some(SiteReads {
        without_depths,
        without_total,
    })
}

/// `true` when `AD` may support an alternate allele, so the full parser must decide.
pub(super) fn has_alt_witness(ad: &str, dp: Option<u32>) -> Result<bool, CoreError> {
    let mut alts = ad.split(',');
    if ad.is_empty() || ad == "." {
        return Ok(false);
    }
    parse_u32_opt("FORMAT/AD", alts.next().unwrap_or(""))?;
    for tok in alts {
        if parse_u32_opt("FORMAT/AD", tok)?.is_some_and(|d| is_witness_depth(d, dp)) {
            return Ok(true);
        }
    }
    Ok(false)
}
