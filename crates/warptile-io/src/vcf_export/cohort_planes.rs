//! Writes the `BCF` record of a site from genotype planes, without a cell per sample.

use std::collections::HashMap;
use std::io::Write;
use std::sync::mpsc::{SyncSender, sync_channel};

use warptile_catalog::{
    GenotypeCell, GenotypePlanes, GenotypeScanner, LocusQuery, allele_linear_locus,
};
use warptile_core::{ContigId, ContigPloidyKind, CoreError};

use super::CohortVariantSite;
use super::cohort::{
    CohortVcfFormat, CohortVcfWriter, Counts, EncodedRecords, Layout, Record, site_batches,
    symbolic_length,
};
use super::cohort_encode::encode_bcf_planes;

/// `BCF` codes of a genotype without phase: `(allele + 1) << 1`, `0` for a missing copy.
const REF: u8 = 2;
const ALT: u8 = 4;

/// Genotype cells held in memory at once.
const MAX_CELLS: usize = 1 << 24;

/// Batch message sent from the scan/encode producer thread to the writer consumer thread.
enum BatchMsg<'a> {
    Cells(&'a [CohortVariantSite], Vec<Vec<GenotypeCell>>),
    Ready(&'a [CohortVariantSite], Vec<Option<EncodedRecords>>),
    PlanesStart(&'a [CohortVariantSite], Vec<Option<EncodedRecords>>),
    PlanesOpen(Vec<usize>, Vec<CohortVariantSite>, Vec<Vec<GenotypeCell>>),
    PlanesEnd,
}

/// Read-only `BCF` plane-encoding metadata owned independently of [`CohortVcfWriter`].
struct PlaneEncoder {
    enabled: bool,
    n_samples: usize,
    contigs: HashMap<ContigId, (usize, ContigPloidyKind)>,
}

impl PlaneEncoder {
    fn from_layout(layout: &Layout, batches: &[&[CohortVariantSite]]) -> Result<Self, CoreError> {
        let options = layout.options;
        let enabled =
            options.format == CohortVcfFormat::Bcf && options.genotypes && !options.quality;
        let mut contigs = HashMap::new();
        if enabled {
            let mut last = None;
            for &sites in batches {
                for site in sites {
                    if last == Some(site.contig) || contigs.contains_key(&site.contig) {
                        continue;
                    }
                    last = Some(site.contig);
                    let idx = layout
                        .record(&[site], Counts::default(), None, false)?
                        .contig_index;
                    contigs.insert(site.contig, (idx, layout.kind_of(site)));
                }
            }
        }
        Ok(Self {
            enabled,
            n_samples: layout.samples.len(),
            contigs,
        })
    }

    fn may_use_planes(&self, sites: &[CohortVariantSite]) -> bool {
        self.enabled
            && sites.iter().all(|s| {
                self.contigs
                    .get(&s.contig)
                    .is_some_and(|&(_, kind)| kind == ContigPloidyKind::Autosome)
            })
    }

    fn encode_planes(
        &self,
        site: &CohortVariantSite,
        planes: &GenotypePlanes,
    ) -> Result<Option<Vec<u8>>, CoreError> {
        if planes.has_star || !planes.one_copy.is_empty() {
            return Ok(None);
        }
        let &(contig_index, _) = self
            .contigs
            .get(&site.contig)
            .ok_or_else(|| CoreError::NotFound(format!("contig {} in header", site.contig.0)))?;
        encode_site_planes(contig_index, site, planes, self.n_samples)
    }
}

impl<W: Write> CohortVcfWriter<W> {
    /// Scans and encodes `batches` on a background thread while writing the previous batch on the
    /// current thread, overlapping Rayon genotype scanning/encoding with `BGZF` and disk I/O.
    ///
    /// # Errors
    /// As [`Self::write_sites`] and [`GenotypeScanner::cells`].
    pub fn write_scanned_batches<'a, F>(
        &mut self,
        batches: &[&'a [CohortVariantSite]],
        scanner: &mut GenotypeScanner<'_>,
        query_of: F,
    ) -> Result<(), CoreError>
    where
        F: Fn(&CohortVariantSite) -> LocusQuery + Sync,
    {
        let fmt = PlaneEncoder::from_layout(&self.layout, batches)?;
        let query_of = &query_of;
        std::thread::scope(|scope| {
            let (tx, rx) = sync_channel::<Result<BatchMsg<'a>, CoreError>>(0);
            scope.spawn(move || {
                produce_batches(batches, scanner, &fmt, query_of, &tx);
            });
            let mut pending: Option<(&'a [CohortVariantSite], Vec<Option<EncodedRecords>>)> = None;
            for msg in rx {
                match msg? {
                    BatchMsg::Cells(sites, cells) => self.write_sites(sites, &cells)?,
                    BatchMsg::Ready(sites, encoded) => self.put_encoded(sites, encoded)?,
                    BatchMsg::PlanesStart(sites, encoded) => pending = Some((sites, encoded)),
                    BatchMsg::PlanesOpen(indices, part, cells) => {
                        if let Some((_, encoded)) = &mut pending {
                            for (first, record) in self.layout.encode_sites(&part, &cells)? {
                                if let Some(slot) =
                                    indices.get(first).and_then(|&i| encoded.get_mut(i))
                                {
                                    *slot = Some(record);
                                }
                            }
                        }
                    }
                    BatchMsg::PlanesEnd => {
                        if let Some((sites, encoded)) = pending.take() {
                            self.put_encoded(sites, encoded)?;
                        }
                    }
                }
            }
            Ok(())
        })
    }

    fn put_encoded(
        &mut self,
        sites: &[CohortVariantSite],
        encoded: Vec<Option<EncodedRecords>>,
    ) -> Result<(), CoreError> {
        // The other sites of a joint record stay empty.
        for (site, records) in sites.iter().zip(encoded) {
            if let Some(records) = records {
                self.put(Some(site), &records)?;
            }
        }
        Ok(())
    }
}

fn produce_batches<'a, F>(
    batches: &[&'a [CohortVariantSite]],
    scanner: &mut GenotypeScanner<'_>,
    fmt: &PlaneEncoder,
    query_of: &F,
    tx: &SyncSender<Result<BatchMsg<'a>, CoreError>>,
) where
    F: Fn(&CohortVariantSite) -> LocusQuery + Sync,
{
    let send = |msg: Result<BatchMsg<'a>, CoreError>| -> bool {
        let failed = msg.is_err();
        tx.send(msg).is_ok() && !failed
    };
    for &sites in batches {
        let loci: Vec<LocusQuery> = sites.iter().map(query_of).collect();
        if !fmt.may_use_planes(sites) {
            if !send(scanner.cells(&loci).map(|c| BatchMsg::Cells(sites, c))) {
                break;
            }
            continue;
        }
        let is_at = |i: Option<usize>, site: &CohortVariantSite| {
            let other = i.and_then(|i| sites.get(i));
            other.is_some_and(|o| (o.contig, o.pos_0based) == (site.contig, site.pos_0based))
        };
        let encoded = match scanner.planes(&loci, |i, planes| match sites.get(i) {
            Some(site) if !is_at(i.checked_sub(1), site) && !is_at(i.checked_add(1), site) => {
                let record = fmt.encode_planes(site, planes)?;
                Ok(record.map(|bytes| (bytes, 1)))
            }
            _ => Ok(None),
        }) {
            Ok(encoded) => encoded,
            Err(err) => {
                let _ = send(Err(err));
                break;
            }
        };
        let open: Vec<usize> = encoded
            .iter()
            .enumerate()
            .filter(|(_, e)| e.is_none())
            .map(|(i, _)| i)
            .collect();
        if open.is_empty() {
            if !send(Ok(BatchMsg::Ready(sites, encoded))) {
                break;
            }
            continue;
        }
        if !send(Ok(BatchMsg::PlanesStart(sites, encoded))) {
            break;
        }
        if !produce_open_parts(sites, &loci, &open, fmt.n_samples, scanner, &send)
            || !send(Ok(BatchMsg::PlanesEnd))
        {
            break;
        }
    }
}

fn produce_open_parts<'a>(
    sites: &[CohortVariantSite],
    loci: &[LocusQuery],
    open: &[usize],
    n_samples: usize,
    scanner: &mut GenotypeScanner<'_>,
    send: &impl Fn(Result<BatchMsg<'a>, CoreError>) -> bool,
) -> bool {
    let size = MAX_CELLS / n_samples.max(1);
    let (open_sites, open_loci): (Vec<_>, Vec<_>) = open
        .iter()
        .filter_map(|&i| Some((sites.get(i)?.clone(), loci.get(i)?.clone())))
        .unzip();
    let (mut open_idx, mut open_loci) = (open, open_loci.as_slice());
    for part in site_batches(&open_sites, size) {
        let (Some((indices, rest)), Some((queries, rest_loci))) = (
            open_idx.split_at_checked(part.len()),
            open_loci.split_at_checked(part.len()),
        ) else {
            break;
        };
        (open_idx, open_loci) = (rest, rest_loci);
        let msg = scanner
            .cells(queries)
            .map(|c| BatchMsg::PlanesOpen(indices.to_vec(), part.to_vec(), c));
        if !send(msg) {
            return false;
        }
    }
    true
}

fn symbolic_end(site: &CohortVariantSite) -> Option<u32> {
    (site.alt_bases.starts_with(b"<"))
        .then(|| allele_linear_locus(&site.allele_uid))
        .flatten()
        .filter(|&(_, _, ref_len)| ref_len > 1)
        .map(|(_, pos, ref_len)| pos.saturating_add(ref_len))
}

fn encode_site_planes(
    contig_index: usize,
    site: &CohortVariantSite,
    planes: &GenotypePlanes,
    n_samples: usize,
) -> Result<Option<Vec<u8>>, CoreError> {
    let count = |plane: &[u64]| -> u64 { plane.iter().map(|w| u64::from(w.count_ones())).sum() };
    let (het, hom_alt) = (count(&planes.het), count(&planes.hom_alt));
    let counts = Counts {
        an: 2 * (count(&planes.hom_ref) + het + hom_alt),
        star: 0,
        alts: vec![(het + 2 * hom_alt, hom_alt)],
        pass: (het + hom_alt > 0).then_some(planes.all_pass),
    };
    let record = Record {
        contig_index,
        contig: "",
        pos_0based: site.pos_0based,
        id: site.record_id.as_deref().filter(|id| !id.is_empty()),
        ref_bases: &site.ref_bases,
        alts: vec![site.alt_bases.as_slice()],
        end: symbolic_end(site),
        svlen: symbolic_length(site),
        counts,
        calls: None,
    };
    let gt_reserve = n_samples.next_multiple_of(64).saturating_mul(2);
    encode_bcf_planes(&record, n_samples, 2, gt_reserve, |out| {
        write_pairs(planes, n_samples, out);
    })
    .map(Some)
}

/// Appends two genotype codes for each of `samples` samples directly into `out`.
fn write_pairs(planes: &GenotypePlanes, samples: usize, out: &mut Vec<u8>) {
    let start = out.len();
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
    out.truncate(start.saturating_add(samples.saturating_mul(2)));
}
