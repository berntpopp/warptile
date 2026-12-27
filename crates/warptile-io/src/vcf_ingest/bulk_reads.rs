//! Which genotypes of a line have reads, and which have reads of an allele that they lack.

use super::bulk::ParsedLine;
use super::cells::Cells;
use crate::site_list::SiteReads;

/// The samples with a genotype that lack `AD` or `DP`. `None` if `AD` is missing for more than two
/// samples and one of sixteen, as in lines that were filled up from reference blocks.
pub(super) fn reads_of_line(line: &ParsedLine<'_>) -> Option<SiteReads> {
    let Cells::All(cells) = &line.samples.cells else {
        return None;
    };
    let format = &line.format;
    let has_reads = format.has_reads() && format.gt == Some(0) && !format.has_local_alleles();
    if !has_reads || line.site.is_reference_only() {
        return None;
    }
    let limit = cells.len() / 16 + 2;
    let mut without_depths = Vec::new();
    let mut without_total = Some(Vec::new());
    for ((index, cell), sample) in cells.iter().enumerate().zip(0_u32..) {
        if line.called_copies(index) == Some(0) {
            continue;
        }
        if !cell.has_all_reads() {
            without_depths.push(sample);
            if without_depths.len() > limit {
                return None;
            }
        } else if !cell.has_depth()
            && let Some(samples) = &mut without_total
        {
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
