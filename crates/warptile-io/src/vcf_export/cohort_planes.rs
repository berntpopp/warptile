//! Writes the `BCF` record of a site from genotype planes, without a cell per sample.

use std::io::Write;

use warptile_catalog::{GenotypePlanes, GenotypeScanner, LocusQuery};
use warptile_core::{ContigPloidyKind, CoreError};

use super::CohortVariantSite;
use super::cohort::{
    Calls, CohortVcfFormat, CohortVcfWriter, Counts, EncodedRecords, Layout, site_batches,
};

/// `BCF` codes of a genotype without phase: `(allele + 1) << 1`, `0` for a missing copy.
const REF: u8 = 2;
const ALT: u8 = 4;

/// Genotype cells held in memory at once.
const MAX_CELLS: usize = 1 << 24;

impl<W: Write> CohortVcfWriter<W> {
    /// Reads the genotypes at `loci`, those of consecutive `sites`, and writes them as
    /// [`Self::write_sites`] does. Simple sites never become cells, which is much faster.
    ///
    /// # Errors
    /// As [`Self::write_sites`] and [`GenotypeScanner::cells`].
    pub fn write_scanned(
        &mut self,
        sites: &[CohortVariantSite],
        loci: &[LocusQuery],
        scanner: &mut GenotypeScanner<'_>,
    ) -> Result<(), CoreError> {
        let layout = &self.layout;
        if !layout.may_use_planes(sites) {
            return self.write_sites(sites, &scanner.cells(loci)?);
        }
        let is_at = |i: Option<usize>, site: &CohortVariantSite| {
            let other = i.and_then(|i| sites.get(i));
            other.is_some_and(|o| (o.contig, o.pos_0based) == (site.contig, site.pos_0based))
        };
        let mut encoded: Vec<Option<EncodedRecords>> =
            scanner.planes(loci, |i, planes| match sites.get(i) {
                Some(site) if !is_at(i.checked_sub(1), site) && !is_at(i.checked_add(1), site) => {
                    let record = layout.encode_planes(site, planes)?;
                    Ok(record.map(|bytes| (bytes, 1)))
                }
                _ => Ok(None),
            })?;
        let open = encoded.iter().enumerate().filter(|(_, e)| e.is_none());
        let open: Vec<usize> = open.map(|(i, _)| i).collect();
        let size = MAX_CELLS / self.layout.samples.len().max(1);
        let (open_sites, open_loci): (Vec<_>, Vec<_>) = open
            .iter()
            .filter_map(|&i| Some((sites.get(i)?.clone(), loci.get(i)?.clone())))
            .unzip();
        let (mut open, mut open_loci) = (open.as_slice(), open_loci.as_slice());
        for part in site_batches(&open_sites, size) {
            let (Some((indices, rest)), Some((queries, rest_loci))) = (
                open.split_at_checked(part.len()),
                open_loci.split_at_checked(part.len()),
            ) else {
                break;
            };
            (open, open_loci) = (rest, rest_loci);
            for (first, record) in self.layout.encode_sites(part, &scanner.cells(queries)?)? {
                if let Some(slot) = indices.get(first).and_then(|&i| encoded.get_mut(i)) {
                    *slot = Some(record);
                }
            }
        }
        // The other sites of a joint record stay empty.
        for (site, records) in sites.iter().zip(encoded) {
            if let Some(records) = records {
                self.put(Some(site), &records)?;
            }
        }
        Ok(())
    }
}

impl Layout {
    /// Whether [`Self::encode_planes`] can write some of `sites`: diploid contigs, `BCF`, and
    /// genotypes without qualities.
    pub(super) fn may_use_planes(&self, sites: &[CohortVariantSite]) -> bool {
        let options = self.options;
        let is_autosomal = |s| self.kind_of(s) == ContigPloidyKind::Autosome;
        let format = options.format == CohortVcfFormat::Bcf;
        format && options.genotypes && !options.quality && sites.iter().all(is_autosomal)
    }

    /// The record of `site`, one of those that [`Self::may_use_planes`] allows and the only one at
    /// its position. `None` if a genotype has `*` or a single copy.
    pub(super) fn encode_planes(
        &self,
        site: &CohortVariantSite,
        planes: &GenotypePlanes,
    ) -> Result<Option<Vec<u8>>, CoreError> {
        if planes.has_star || !planes.one_copy.is_empty() {
            return Ok(None);
        }
        let count =
            |plane: &[u64]| -> u64 { plane.iter().map(|w| u64::from(w.count_ones())).sum() };
        let (het, hom_alt) = (count(&planes.het), count(&planes.hom_alt));
        let counts = Counts {
            an: 2 * (count(&planes.hom_ref) + het + hom_alt),
            star: 0,
            alts: vec![(het + 2 * hom_alt, hom_alt)],
            pass: (het + hom_alt > 0).then_some(planes.all_pass),
        };
        let calls = Calls {
            width: 2,
            packed: pairs(planes, self.samples.len()),
            ..Calls::default()
        };
        let record = self.record(&[site], counts, Some(calls), false)?;
        self.encode(&record).map(Some)
    }
}

/// Two genotype codes for each of `samples` samples.
fn pairs(planes: &GenotypePlanes, samples: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(samples.next_multiple_of(64).saturating_mul(2));
    let rows = planes.hom_ref.iter().zip(&planes.het).zip(&planes.hom_alt);
    let rows = rows.zip(planes.phased.iter().zip(&planes.allele_first));
    for (((&hom_ref, &het), &hom_alt), (&phased, &alt_first)) in rows {
        if hom_ref == u64::MAX && (phased == 0 || phased == u64::MAX) {
            out.extend([REF | u8::from(phased != 0); 128]);
            continue;
        }
        for bit in (0..64).map(|i| 1_u64 << i) {
            let phase = u8::from(phased & bit != 0);
            let pair = if hom_ref & bit != 0 {
                [REF, REF]
            } else if het & bit != 0 {
                if alt_first & bit != 0 {
                    [ALT, REF]
                } else {
                    [REF, ALT]
                }
            } else if hom_alt & bit != 0 {
                [ALT, ALT]
            } else {
                [0, 0]
            };
            out.extend(pair.map(|code| code | phase));
        }
    }
    out.truncate(samples.saturating_mul(2));
    out
}
