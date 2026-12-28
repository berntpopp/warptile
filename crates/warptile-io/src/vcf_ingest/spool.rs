//! Memory-bounded callset ingest.
//!
//! Lines are converted batch by batch. Once enough records are buffered they are sealed into
//! compressed lossless capsule chunks, so memory follows the compressed size of the file. The
//! site-level `INFO` text is kept once per site instead of once per sample. Callsets are then
//! rebuilt one at a time in sample order.

use std::collections::{BTreeMap, VecDeque};
use std::path::Path;

use rayon::prelude::*;
use warptile_capsule::{
    CapsuleMode, HeaderTemplateStore, SealedContigChunk, WarpCapsuleData, WarpCapsuleReader,
    WarpCapsuleWriter,
};
use warptile_core::{
    CallsetId, CapsuleVariantRecord, ContigId, CoreError, EnvelopeCryptor, ExtTagValue,
    GlobalSubjectId,
};

use super::bulk::{LineContext, parse_batch, process_batch};
use super::bulk_parse::{HeaderInfo, info_tags};
use super::bulk_runs::CallabilityRun;
use super::io_helpers::init_sample_capsules;
use super::pipeline::for_each_batch;
use super::site::IngestStreamState;
use super::site_index::SiteIndex;
use super::source::VariantSource;
use super::{IngestedCallset, VcfIngestOptions};
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;

/// Buffered records and reference blocks, over all samples, that trigger sealing.
const SPOOL_ROWS: usize = 250_000;
/// Callsets rebuilt together, to use the available cores.
const REBUILD_BATCH: usize = 16;
/// Total `INFO` text up to which the parsed form is kept for all samples to copy. It takes several
/// times as much memory.
const MAX_PARSED_INFO: usize = 16 * 1024 * 1024;
/// `INFO` text after which the rows of a capsule are encoded as a chunk of their own.
const CHUNK_INFO: usize = 4 * 1024 * 1024;
/// Placeholder tag naming the site whose `INFO` text a spooled record refers to.
const TAG_SITE: &str = "WARP:SITE";

/// Parsed callsets of one variant file, held compressed until they are taken.
///
/// Iterate with [`SpooledCallsets::next_callset`].
pub struct SpooledCallsets {
    pending: VecDeque<SpooledSample>,
    ready: VecDeque<IngestedCallset>,
    /// `INFO` column per parsed site; empty when `INFO` is not kept.
    site_info: Vec<Box<str>>,
    /// Parsed form of `site_info`, unless that is too large.
    parsed_info: Vec<InfoTags>,
    header: HeaderInfo,
    sites: Vec<CohortVariantSite>,
    info_in_rows: bool,
    /// See [`CHUNK_INFO`].
    chunk_info: usize,
}

type InfoTags = Vec<(String, ExtTagValue)>;

struct SpooledSample {
    name: String,
    /// Metadata plus the rows not sealed yet.
    data: WarpCapsuleData,
    chunks: Vec<SealedContigChunk>,
    next_chunk_ord: BTreeMap<ContigId, u16>,
}

/// Parses a `VCF`, `VCF.gz` (`BGZF`), or `BCF` file into one callset per sample column with bounded
/// memory. With `collapse_hom_ref`, plain hom-ref calls become reference blocks.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and [`CoreError::Codec`], naming the line, for
/// input that is malformed or not supported.
pub fn spool_vcf_or_bcf_path(
    path: &Path,
    options: &VcfIngestOptions,
    collapse_hom_ref: bool,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
) -> Result<SpooledCallsets, CoreError> {
    let source = VariantSource::open(path)?;
    SpooledCallsets::parse(source, options, collapse_hom_ref, header_store, contigs)
}

impl SpooledCallsets {
    pub(super) fn parse(
        source: VariantSource<'_>,
        options: &VcfIngestOptions,
        collapse_hom_ref: bool,
        header_store: &mut HeaderTemplateStore,
        contigs: &mut ContigRegistry,
    ) -> Result<Self, CoreError> {
        Self::parse_with_limit(
            source,
            options,
            collapse_hom_ref,
            header_store,
            contigs,
            SPOOL_ROWS,
        )
    }

    fn parse_with_limit(
        source: VariantSource<'_>,
        options: &VcfIngestOptions,
        collapse_hom_ref: bool,
        header_store: &mut HeaderTemplateStore,
        contigs: &mut ContigRegistry,
        max_rows: usize,
    ) -> Result<Self, CoreError> {
        contigs.register_vcf_header(&source.header)?;
        let header = HeaderInfo::new(&source.header);
        let mut capsules =
            init_sample_capsules(&source.raw_header, &source.header, options, header_store)?;
        let keep_info = !options.strip_cohort_info;
        let mut site_info: Vec<Box<str>> = Vec::new();
        let mut spools: Vec<(Vec<SealedContigChunk>, BTreeMap<ContigId, u16>)> =
            capsules.iter().map(|_| Default::default()).collect();
        let mut runs = vec![CallabilityRun::default(); capsules.len()];
        let mut state = IngestStreamState::default();
        let mut sites = SiteIndex::default();
        let ctx = LineContext {
            options,
            header: &header,
            unit: source.unit(),
            list_cells: false,
            list_sites: false,
            list_reads: false,
        };
        for_each_batch(source, options, |lines| {
            let mut lines = parse_batch(lines, ctx, &mut state, contigs)?;
            if keep_info {
                for line in &mut lines {
                    let site = i64::try_from(site_info.len()).unwrap_or(i64::MAX);
                    line.site.info_ext_tags = vec![(TAG_SITE.to_owned(), ExtTagValue::Int(site))];
                    site_info.push(line.info.into());
                }
            }
            sites.add_lines(&lines);
            process_batch(&lines, ctx, collapse_hom_ref, &mut capsules, &mut runs)?;
            let rows: usize = capsules
                .iter()
                .map(|(_, d)| d.records.len().saturating_add(d.ref_blocks.len()))
                .sum();
            if rows >= max_rows {
                capsules.par_iter_mut().zip(&mut spools).try_for_each(
                    |((_, data), (chunks, ords))| {
                        // The last block may still grow with the next line.
                        let open_block = data.ref_blocks.pop();
                        seal(data, chunks, ords)?;
                        data.ref_blocks.extend(open_block);
                        Ok::<(), CoreError>(())
                    },
                )?;
            }
            Ok(())
        })?;
        let pending = capsules
            .into_iter()
            .zip(spools)
            .map(|((name, data), (chunks, next_chunk_ord))| SpooledSample {
                name,
                data,
                chunks,
                next_chunk_ord,
            })
            .collect();
        let info_len: usize = site_info.iter().map(|info| info.len()).sum();
        let parsed_info = if info_len <= MAX_PARSED_INFO {
            let info = site_info.par_iter();
            info.map(|info| info_tags(info, &header)).collect()
        } else {
            Vec::new()
        };
        Ok(Self {
            pending,
            ready: VecDeque::new(),
            site_info,
            parsed_info,
            header,
            sites: sites.into_sites(),
            info_in_rows: true,
            chunk_info: CHUNK_INFO,
        })
    }

    /// Leaves `INFO` out of [`IngestedCallset::data`], where it takes many times the memory of the
    /// genotypes. The capsules still have it.
    #[must_use]
    pub const fn without_info_in_rows(mut self) -> Self {
        self.info_in_rows = false;
        self
    }

    /// Takes every distinct allele the file lists, in no particular order.
    pub fn take_sites(&mut self) -> Vec<CohortVariantSite> {
        std::mem::take(&mut self.sites)
    }

    /// Number of callsets not taken yet.
    #[must_use]
    pub fn len(&self) -> usize {
        self.pending.len().saturating_add(self.ready.len())
    }

    /// Sample name, callset, and subject of every callset not taken yet, in order.
    pub fn planned(&self) -> impl Iterator<Item = (&str, CallsetId, GlobalSubjectId)> {
        let ready = self.ready.iter().map(|c| (c.sample_name.as_str(), &c.data));
        let pending = self.pending.iter().map(|s| (s.name.as_str(), &s.data));
        ready
            .chain(pending)
            .map(|(name, data)| (name, data.callset_id, data.subject))
    }

    /// Gives the callsets the subjects that `subject_of` returns for their sample names.
    pub fn assign_subjects(&mut self, subject_of: impl Fn(&str) -> Option<GlobalSubjectId>) {
        debug_assert!(self.ready.is_empty(), "capsules contain their subject");
        for sample in &mut self.pending {
            if let Some(subject) = subject_of(&sample.name) {
                sample.data.subject = subject;
            }
        }
    }

    /// `true` once every callset has been taken.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.pending.is_empty() && self.ready.is_empty()
    }

    /// Rebuilds the next callset in sample order and encodes its capsule.
    ///
    /// # Errors
    /// Returns [`CoreError`] from capsule encoding or `cryptor`.
    pub fn next_callset(
        &mut self,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Option<IngestedCallset>, CoreError> {
        if self.ready.is_empty() && !self.pending.is_empty() {
            let take = REBUILD_BATCH.min(self.pending.len());
            let batch: Vec<SpooledSample> = self.pending.drain(..take).collect();
            if let Some(cryptor) = cryptor {
                let subjects: Vec<GlobalSubjectId> = batch.iter().map(|s| s.data.subject).collect();
                cryptor.provision_subjects_batch(&subjects)?;
            }
            let built: Vec<IngestedCallset> = batch
                .into_par_iter()
                .map(|sample| self.rebuild(sample, cryptor))
                .collect::<Result<_, _>>()?;
            self.ready = built.into();
        }
        Ok(self.ready.pop_front())
    }

    pub(super) fn collect(
        mut self,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<IngestedCallset>, CoreError> {
        let mut out = Vec::with_capacity(self.len());
        while let Some(callset) = self.next_callset(cryptor)? {
            out.push(callset);
        }
        Ok(out)
    }

    fn info_of(&self, site: usize) -> Option<InfoTags> {
        let parse = || Some(info_tags(self.site_info.get(site)?, &self.header));
        self.parsed_info.get(site).cloned().or_else(parse)
    }

    fn rebuild(
        &self,
        sample: SpooledSample,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<IngestedCallset, CoreError> {
        let SpooledSample {
            name,
            mut data,
            mut chunks,
            mut next_chunk_ord,
        } = sample;
        if !chunks.is_empty() {
            let (mode, keeps_phase_sets) = (data.mode, data.keeps_phase_sets);
            seal(&mut data, &mut chunks, &mut next_chunk_ord)?;
            data.mode = CapsuleMode::LosslessClinical;
            let bytes = WarpCapsuleWriter::stitch_chunks(&data, chunks, None, false)?;
            data = WarpCapsuleReader::open(&bytes, None)?.read_all()?;
            data.mode = mode;
            data.keeps_phase_sets = keeps_phase_sets;
        }
        let capsule_bytes = self.write_capsule(&mut data, cryptor)?;
        for rec in &mut data.records {
            let info = self.take_site(rec);
            if self.info_in_rows {
                self.add_info(rec, info);
            }
        }
        Ok(IngestedCallset {
            sample_name: name,
            header_template_sha256: data.header_template_sha256,
            provenance: data.provenance.clone(),
            data,
            capsule_bytes,
        })
    }
}

impl SpooledCallsets {
    /// Encodes the capsule of `data` with the `INFO` its rows refer to, a chunk of rows at a time.
    fn write_capsule(
        &self,
        data: &mut WarpCapsuleData,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<u8>, CoreError> {
        if self.site_info.is_empty() {
            return WarpCapsuleWriter::write(data, cryptor);
        }
        let records = std::mem::take(&mut data.records);
        let mut part = data.clone();
        let mut ords = BTreeMap::new();
        let mut chunks = Vec::new();
        let mut buffered = 0_usize;
        for rec in &records {
            let mut rec = rec.clone();
            let info = self.take_site(&mut rec);
            let text = info.and_then(|(_, site)| self.site_info.get(site));
            buffered = buffered.saturating_add(text.map_or(0, |t| t.len()));
            self.add_info(&mut rec, info);
            part.records.push(rec);
            if buffered >= self.chunk_info {
                chunks.extend(WarpCapsuleWriter::seal_chunks_from_data(
                    &part, cryptor, false, &mut ords,
                )?);
                clear_rows(&mut part);
                buffered = 0;
            }
        }
        chunks.extend(WarpCapsuleWriter::seal_chunks_from_data(
            &part, cryptor, false, &mut ords,
        )?);
        data.records = records;
        WarpCapsuleWriter::stitch_chunks(data, chunks, cryptor, false)
    }

    /// Removes the placeholder of the `INFO` of `rec`. Returns its place and the site.
    fn take_site(&self, rec: &mut CapsuleVariantRecord) -> Option<(usize, usize)> {
        let at = rec.ext_tags.iter().position(|(k, _)| k == TAG_SITE)?;
        let (_, ExtTagValue::Int(site)) = rec.ext_tags.get(at)? else {
            return None;
        };
        let site = usize::try_from(*site).ok()?;
        self.site_info.get(site)?;
        rec.ext_tags.remove(at);
        Some((at, site))
    }

    /// Inserts the `INFO` of the site that [`Self::take_site`] returned.
    fn add_info(&self, rec: &mut CapsuleVariantRecord, place: Option<(usize, usize)>) {
        if let Some((at, site)) = place
            && let Some(info) = self.info_of(site)
        {
            rec.ext_tags.splice(at..at, info).for_each(drop);
        }
    }
}

fn clear_rows(data: &mut WarpCapsuleData) {
    data.records.clear();
    data.ref_blocks.clear();
    data.spanning_deletions.clear();
    data.witnesses.clear();
}

/// Moves the buffered rows of `data` into a compressed lossless chunk.
fn seal(
    data: &mut WarpCapsuleData,
    chunks: &mut Vec<SealedContigChunk>,
    next_chunk_ord: &mut BTreeMap<ContigId, u16>,
) -> Result<(), CoreError> {
    let mode = std::mem::replace(&mut data.mode, CapsuleMode::LosslessClinical);
    chunks.extend(WarpCapsuleWriter::seal_chunks_from_data(
        data,
        None,
        false,
        next_chunk_ord,
    )?);
    data.mode = mode;
    clear_rows(data);
    Ok(())
}

#[cfg(test)]
#[path = "spool_tests.rs"]
mod tests;
