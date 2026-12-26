//! Sample, region and policy selection shared by every cohort export, and the batched genotype
//! scan that feeds them.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;

use warptile_catalog::{
    CallsetStatus, CohortColumns, GenotypeCell, GenotypePlanes, LocusQuery, QueryPolicy,
    WarptileEngine, allele_linear_locus,
};
use warptile_core::{
    CallabilityBand, ContigId, CoreError, GlobalSubjectId, PartitionKind, SexKaryotype,
};
use warptile_io::{CohortVariantSite, CohortVcfWriter, ContigRegistry, site_batches};

use crate::args_export::ExportArgs;
use crate::selection::SelectedAlleles;
use crate::store_meta::StoreMeta;

/// Genotype cells held in memory per batch (6 bytes each).
const BATCH_CELLS: usize = 1 << 24;
/// Genotypes per batch of which only the encoded form is held (at most 3 bits each).
const BATCH_GENOTYPES: usize = 1 << 28;
/// Several windows, even of cohorts with ten thousands of sites in each, so that threads can share
/// the work when the output has few people.
const MAX_BATCH_SITES: usize = 1 << 17;

/// One exported subject.
#[derive(Debug, Clone)]
pub struct ScopeSample {
    /// Subject identifier.
    pub subject: GlobalSubjectId,
    /// Unique output name.
    pub name: String,
    /// Registered karyotype.
    pub karyotype: SexKaryotype,
}

/// Samples and sites selected for a cohort export.
pub struct CohortScope<'a> {
    /// Output columns in order.
    pub samples: Vec<ScopeSample>,
    /// Sites in `(contig, position)` order.
    pub sites: Cow<'a, [CohortVariantSite]>,
}

/// Makes `engine` count every called genotype, whatever quality threshold the store was created
/// with. Exports state calls; they do not filter them.
pub fn count_every_call(engine: &mut WarptileEngine) {
    let policy = QueryPolicy {
        min_ref_band: CallabilityBand::Band1Low,
        ..engine.effective_query_policy()
    };
    engine.set_query_override(Some(policy));
}

/// Subjects with an active, unshredded callset in `partition`.
pub fn active_subjects(
    engine: &WarptileEngine,
    partition: Option<PartitionKind>,
) -> BTreeSet<GlobalSubjectId> {
    let shredded = &engine.staged_snapshot().shredded_subjects;
    engine
        .callsets()
        .filter(|(_, c)| {
            c.status == CallsetStatus::Active
                && partition.is_none_or(|p| c.partition == p)
                && !shredded.contains(&c.subject)
        })
        .map(|(_, c)| c.subject)
        .collect()
}

impl<'a> CohortScope<'a> {
    /// Resolves `--samples` and `--regions` against the store.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for an unknown sample or contig and [`CoreError::Codec`] for
    /// a malformed region or a store without active germline samples.
    pub fn resolve(
        engine: &WarptileEngine,
        meta: &'a StoreMeta,
        args: &ExportArgs,
        selected: Option<&SelectedAlleles>,
    ) -> Result<Self, CoreError> {
        let mut samples: Vec<ScopeSample> =
            active_subjects(engine, Some(PartitionKind::GermlineDiploid))
                .into_iter()
                .map(|subject| ScopeSample {
                    subject,
                    name: meta
                        .samples
                        .get(&subject.0)
                        .map_or_else(|| format!("S{}", subject.0), |s| s.sample_name.clone()),
                    karyotype: engine.subject_karyotype(subject),
                })
                .collect();
        make_names_unique(&mut samples);
        if !args.samples.is_empty() {
            samples = select_samples(&samples, &args.samples)?;
        }
        if samples.is_empty() {
            return Err(CoreError::NotFound(
                "the store has no active germline samples to export".to_owned(),
            ));
        }
        Ok(Self {
            samples,
            sites: select_sites(meta, &args.regions, selected)?,
        })
    }

    /// Scans the scope in batches; `visit` gets consecutive sites with one row of cells per site.
    /// Sites sharing a position always arrive in the same batch.
    ///
    /// # Errors
    /// Propagates scan errors and errors returned by `visit`.
    pub fn for_each_batch(
        &self,
        engine: &WarptileEngine,
        mut visit: impl FnMut(&[CohortVariantSite], &[Vec<GenotypeCell>]) -> Result<(), CoreError>,
    ) -> Result<(), CoreError> {
        let columns = self.columns()?;
        let mut scanner = engine.genotype_scanner(&columns);
        for sites in site_batches(&self.sites, batch_size(BATCH_CELLS, &columns)) {
            let loci: Vec<LocusQuery> = sites.iter().map(site_query).collect();
            visit(sites, &scanner.cells(&loci)?)?;
        }
        Ok(())
    }

    /// Writes the genotypes of the scope with `writer`.
    ///
    /// # Errors
    /// Propagates scan and write errors.
    pub fn write_to<W: Write>(
        &self,
        engine: &WarptileEngine,
        writer: &mut CohortVcfWriter<W>,
    ) -> Result<(), CoreError> {
        let columns = self.columns()?;
        let mut scanner = engine.genotype_scanner(&columns);
        for sites in site_batches(&self.sites, batch_size(BATCH_GENOTYPES / 8, &columns)) {
            let loci: Vec<LocusQuery> = sites.iter().map(site_query).collect();
            writer.write_scanned(sites, &loci, &mut scanner)?;
        }
        Ok(())
    }

    /// Scans the scope in batches. `make` turns the genotypes at a site into something small, on
    /// any thread, and `visit` gets consecutive sites with what was made of them.
    ///
    /// # Errors
    /// Propagates scan errors and errors returned by `make` or `visit`.
    pub fn for_each_made_batch<T: Send>(
        &self,
        engine: &WarptileEngine,
        make: impl Fn(&CohortVariantSite, &mut GenotypePlanes) -> Result<T, CoreError> + Sync,
        mut visit: impl FnMut(&[CohortVariantSite], Vec<T>) -> Result<(), CoreError>,
    ) -> Result<(), CoreError> {
        let columns = self.columns()?;
        let mut scanner = engine.genotype_scanner(&columns);
        for sites in site_batches(&self.sites, batch_size(BATCH_GENOTYPES, &columns)) {
            let loci: Vec<LocusQuery> = sites.iter().map(site_query).collect();
            let results = scanner.planes(&loci, |index, planes| {
                let site = sites.get(index).ok_or_else(|| {
                    CoreError::Codec("genotype scan returned an unknown site".to_owned())
                })?;
                make(site, planes)
            })?;
            visit(sites, results)?;
        }
        Ok(())
    }

    fn columns(&self) -> Result<CohortColumns, CoreError> {
        let subjects: Vec<GlobalSubjectId> = self.samples.iter().map(|s| s.subject).collect();
        CohortColumns::new(&subjects)
    }
}

fn batch_size(genotypes: usize, columns: &CohortColumns) -> usize {
    (genotypes / columns.len().max(1)).clamp(1, MAX_BATCH_SITES)
}

/// Query for one site at its allele's own anchor, which differs from the source `POS` when the
/// source spelling was padded.
pub fn site_query(site: &CohortVariantSite) -> LocusQuery {
    let (contig, pos) = allele_linear_locus(&site.allele_uid)
        .map_or((site.contig, site.pos_0based), |(c, p, _)| (c, p));
    LocusQuery::at(contig, pos, site.variant_class).with_allele(site.allele_uid)
}

/// `VCF` forbids repeated sample names; two subjects may share one, so all bearers get a suffix.
fn make_names_unique(samples: &mut [ScopeSample]) {
    let mut uses: BTreeMap<String, usize> = BTreeMap::new();
    for sample in samples.iter() {
        *uses.entry(sample.name.clone()).or_default() += 1;
    }
    for sample in samples {
        if uses.get(&sample.name).is_some_and(|&n| n > 1) {
            sample.name = format!("{}.S{}", sample.name, sample.subject.0);
        }
    }
}

fn select_samples(
    samples: &[ScopeSample],
    wanted: &[String],
) -> Result<Vec<ScopeSample>, CoreError> {
    let by_name: BTreeMap<&str, &ScopeSample> =
        samples.iter().map(|s| (s.name.as_str(), s)).collect();
    let mut seen = BTreeSet::new();
    let mut out = Vec::with_capacity(wanted.len());
    for raw in wanted {
        let name = raw.trim();
        let sample = by_name.get(name).ok_or_else(|| {
            CoreError::NotFound(format!("--samples: no active sample named {name:?}"))
        })?;
        if !seen.insert(name) {
            return Err(CoreError::Codec(format!(
                "--samples: {name:?} is listed twice"
            )));
        }
        out.push((*sample).clone());
    }
    Ok(out)
}

/// Selects the indexed sites overlapping `regions` (all sites when empty), and of those only the
/// `selected` ones if given.
///
/// # Errors
/// Returns [`CoreError::NotFound`] or [`CoreError::Codec`] for an unknown contig or bad syntax.
pub fn select_sites<'a>(
    meta: &'a StoreMeta,
    regions: &[String],
    selected: Option<&SelectedAlleles>,
) -> Result<Cow<'a, [CohortVariantSite]>, CoreError> {
    if regions.is_empty() && selected.is_none() {
        return Ok(Cow::Borrowed(meta.sorted_sites()));
    }
    let parsed: Vec<(ContigId, u32, u32)> = regions
        .iter()
        .map(|r| parse_region(r.trim(), &meta.contigs))
        .collect::<Result<_, _>>()?;
    Ok(meta
        .sorted_sites()
        .iter()
        .filter(|site| {
            let len = u32::try_from(site.ref_bases.len().max(1)).unwrap_or(u32::MAX);
            let end = site.pos_0based.saturating_add(len);
            let is_here = |&(c, lo, hi): &_| c == site.contig && site.pos_0based < hi && end > lo;
            (parsed.is_empty() || parsed.iter().any(is_here))
                && selected.is_none_or(|s| s.contains(&site.allele_uid))
        })
        .cloned()
        .collect())
}

/// Parses `chr`, `chr:pos` or `chr:start-end` (1-based inclusive) into a 0-based half-open range.
fn parse_region(text: &str, contigs: &ContigRegistry) -> Result<(ContigId, u32, u32), CoreError> {
    if let Some(contig) = contigs.id_of(text) {
        return Ok((contig, 0, u32::MAX));
    }
    let bad = || CoreError::Codec(format!("--regions: expected chr:start-end, got {text:?}"));
    let (name, span) = text
        .rsplit_once(':')
        .ok_or_else(|| CoreError::NotFound(format!("--regions: contig {text:?}")))?;
    let contig = contigs
        .id_of(name)
        .ok_or_else(|| CoreError::NotFound(format!("--regions: contig {name:?}")))?;
    let (start, end) = span.split_once('-').unwrap_or((span, span));
    let start: u32 = start.parse().map_err(|_| bad())?;
    let end: u32 = if end.is_empty() {
        u32::MAX
    } else {
        end.parse().map_err(|_| bad())?
    };
    if start == 0 || end < start {
        return Err(bad());
    }
    Ok((contig, start - 1, end))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn regions_are_one_based_and_inclusive() {
        let contigs = ContigRegistry::grch38_default();
        let chr1 = ContigId(1);
        assert_eq!(parse_region("chr1:5-9", &contigs).unwrap(), (chr1, 4, 9));
        assert_eq!(parse_region("1:5", &contigs).unwrap(), (chr1, 4, 5));
        assert_eq!(parse_region("chr1", &contigs).unwrap(), (chr1, 0, u32::MAX));
        for bad in ["chr1:0-4", "chr1:9-5", "chr1:x", "nope:1-2", "nope"] {
            assert!(parse_region(bad, &contigs).is_err(), "{bad}");
        }
    }
}
