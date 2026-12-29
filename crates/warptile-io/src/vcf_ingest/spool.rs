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
    CapsuleMode, HeaderTemplateStore, SealedContigChunk, SharedTags, WarpCapsuleData,
    WarpCapsuleReader, WarpCapsuleWriter,
};
use warptile_core::{
    CallsetId, CapsuleVariantRecord, ContigId, CoreError, EnvelopeCryptor, ExtTagValue,
    GlobalSubjectId,
};

use super::bulk::{LineContext, parse_batch, process_batch};
use super::bulk_parse::HeaderInfo;
use super::bulk_runs::CallabilityRun;
use super::io_helpers::init_sample_capsules;
use super::pipeline::for_each_batch;
use super::site::IngestStreamState;
use super::site_index::SiteIndex;
use super::site_info::SiteInfo;
use super::source::VariantSource;
use super::{IngestedCallset, VcfIngestOptions};
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;

/// Minimum buffered records and reference blocks, over all samples, that trigger sealing.
const SPOOL_ROWS: usize = 250_000;
/// Upper bound on buffered rows before sealing.
const MAX_SPOOL_ROWS: usize = 1_000_000;
/// Minimum callsets rebuilt together, to use the available cores.
const MIN_REBUILD_BATCH: usize = 16;

fn rebuild_batch() -> usize {
    rayon::current_num_threads().max(MIN_REBUILD_BATCH)
}
/// Records that get their `INFO` back together.
const INFO_ROWS: usize = 4_096;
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
    /// `INFO` per site; empty when `INFO` is not kept and once all callsets are rebuilt.
    site_info: SiteInfo,
    sites: Vec<CohortVariantSite>,
    info_in_rows: bool,
    /// Emit `MODE_FLAG_RAW_SECTIONS` when unencrypted so `.blob` v2 packs train shared
    /// cross-sample dictionaries over raw columnar `SoA` lanes (#50).
    raw_sections: bool,
    /// See [`CHUNK_INFO`].
    chunk_info: usize,
    /// Average spooled rows (records + reference blocks) per callset.
    avg_records_per_callset: usize,
}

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
    let source = VariantSource::open_in_regions(path, &options.regions)?;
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
        Self::parse_inner(
            source,
            options,
            collapse_hom_ref,
            header_store,
            contigs,
            None,
        )
    }

    #[cfg_attr(not(test), allow(dead_code))]
    fn parse_with_limit(
        source: VariantSource<'_>,
        options: &VcfIngestOptions,
        collapse_hom_ref: bool,
        header_store: &mut HeaderTemplateStore,
        contigs: &mut ContigRegistry,
        max_rows: usize,
    ) -> Result<Self, CoreError> {
        Self::parse_inner(
            source,
            options,
            collapse_hom_ref,
            header_store,
            contigs,
            Some(max_rows),
        )
    }

    fn parse_inner(
        source: VariantSource<'_>,
        options: &VcfIngestOptions,
        collapse_hom_ref: bool,
        header_store: &mut HeaderTemplateStore,
        contigs: &mut ContigRegistry,
        max_rows: Option<usize>,
    ) -> Result<Self, CoreError> {
        contigs.register_vcf_header(&source.header)?;
        let header = HeaderInfo::new(&source.header);
        let mut capsules =
            init_sample_capsules(&source.raw_header, &source.header, options, header_store)?;
        let max_rows = max_rows.unwrap_or_else(|| {
            capsules
                .len()
                .saturating_mul(1024)
                .clamp(SPOOL_ROWS, MAX_SPOOL_ROWS)
        });
        let keep_info = !options.strip_cohort_info && options.mode == CapsuleMode::LosslessClinical;
        let mut parse_options = options.clone();
        if options.mode == CapsuleMode::QuantizedBiobank {
            parse_options.strip_cohort_info = true;
        }
        let mut site_info = SiteInfo::default();
        let mut spools: Vec<(Vec<SealedContigChunk>, BTreeMap<ContigId, u16>)> =
            capsules.iter().map(|_| Default::default()).collect();
        let mut runs = vec![CallabilityRun::default(); capsules.len()];
        let mut state = IngestStreamState::default();
        let mut sites = SiteIndex::default();
        let mut sealed_rows = 0_usize;
        let ctx = LineContext {
            options: &parse_options,
            header: &header,
            unit: source.unit(),
            list_cells: false,
            list_sites: false,
            list_reads: false,
        };
        for_each_batch(source, options, |lines| {
            let mut lines = parse_batch(lines, ctx, &mut state, contigs)?;
            if keep_info {
                let tags: Vec<(usize, &[(String, ExtTagValue)])> = lines
                    .iter()
                    .map(|line| (line.info.len(), line.site.info_ext_tags.as_slice()))
                    .collect();
                let places = site_info.add_tags(&tags)?;
                for (line, site) in lines.iter_mut().zip(places) {
                    let site = site.and_then(|site| i64::try_from(site).ok());
                    let tag = site.map(|site| (TAG_SITE.to_owned(), ExtTagValue::Int(site)));
                    line.site.info_ext_tags = tag.into_iter().collect();
                }
            }
            sites.add_lines(&lines);
            process_batch(&lines, ctx, collapse_hom_ref, &mut capsules, &mut runs)?;
            let rows: usize = capsules
                .iter()
                .map(|(_, d)| d.records.len().saturating_add(d.ref_blocks.len()))
                .sum();
            if rows >= max_rows {
                let kept_open = capsules
                    .iter()
                    .filter(|(_, d)| !d.ref_blocks.is_empty())
                    .count();
                sealed_rows = sealed_rows.saturating_add(rows.saturating_sub(kept_open));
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
        let tail_rows: usize = capsules
            .iter()
            .map(|(_, d)| d.records.len().saturating_add(d.ref_blocks.len()))
            .sum();
        let avg_records_per_callset = sealed_rows.saturating_add(tail_rows) / capsules.len().max(1);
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
        site_info.finish()?;
        Ok(Self {
            pending,
            ready: VecDeque::new(),
            site_info,
            sites: sites.into_sites(),
            info_in_rows: true,
            raw_sections: false,
            chunk_info: CHUNK_INFO,
            avg_records_per_callset,
        })
    }

    /// Leaves `INFO` out of [`IngestedCallset::data`], where it takes many times the memory of the
    /// genotypes. The capsules still have it.
    #[must_use]
    pub const fn without_info_in_rows(mut self) -> Self {
        self.info_in_rows = false;
        self
    }

    /// Emits unencrypted capsules with `MODE_FLAG_RAW_SECTIONS` so outer `.blob` v2 packs train
    /// shared cross-sample dictionaries over raw columnar `SoA` lanes (#50).
    #[must_use]
    pub const fn with_raw_sections(mut self, raw_sections: bool) -> Self {
        self.raw_sections = raw_sections;
        self
    }

    /// Takes every distinct allele the file lists, in no particular order.
    pub fn take_sites(&mut self) -> Vec<CohortVariantSite> {
        std::mem::take(&mut self.sites)
    }

    /// Header template SHA-256 shared by the spooled callsets of this file, if non-empty.
    #[must_use]
    pub fn header_template_sha256(&self) -> Option<[u8; 32]> {
        self.pending
            .front()
            .map(|s| s.data.header_template_sha256)
            .or_else(|| self.ready.front().map(|c| c.header_template_sha256))
    }

    /// Contigs observed in records, reference blocks, spanning deletions, or sealed chunks of the
    /// first spooled sample (used for early overlap validation on ref-block-only chromosome files).
    #[must_use]
    pub fn first_sample_contigs(&self) -> std::collections::BTreeSet<ContigId> {
        let mut out = std::collections::BTreeSet::new();
        if let Some(s) = self.pending.front() {
            for &c in s.next_chunk_ord.keys() {
                out.insert(c);
            }
            for b in &s.data.ref_blocks {
                out.insert(b.contig);
            }
            for d in &s.data.spanning_deletions {
                out.insert(d.contig);
            }
            for w in &s.data.witnesses {
                out.insert(w.contig);
            }
            for r in &s.data.records {
                if let warptile_core::LocusAnchor::Linear { contig, .. }
                | warptile_core::LocusAnchor::RegionRepeat { contig, .. } = r.anchor
                {
                    out.insert(contig);
                }
            }
        }
        out
    }

    /// Number of callsets not taken yet.
    #[must_use]
    pub fn len(&self) -> usize {
        self.pending.len().saturating_add(self.ready.len())
    }

    /// Average spooled rows (records and reference blocks) per callset in this file.
    #[must_use]
    pub const fn avg_records_per_callset(&self) -> usize {
        self.avg_records_per_callset
    }

    /// Sample name, callset, and subject of every callset not taken yet, in order.
    pub fn planned(&self) -> impl Iterator<Item = (&str, CallsetId, GlobalSubjectId)> {
        let ready = self.ready.iter().map(|c| (c.sample_name.as_str(), &c.data));
        let pending = self.pending.iter().map(|s| (s.name.as_str(), &s.data));
        ready
            .chain(pending)
            .map(|(name, data)| (name, data.callset_id, data.subject))
    }

    /// Header template digest of every callset not taken yet, in sample order.
    pub fn planned_header_digests(&self) -> impl Iterator<Item = [u8; 32]> + '_ {
        let ready = self.ready.iter().map(|c| c.header_template_sha256);
        let pending = self.pending.iter().map(|s| s.data.header_template_sha256);
        ready.chain(pending)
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
            let take = rebuild_batch().min(self.pending.len());
            self.ready = self.rebuild_pending(take, cryptor)?.into();
        }
        Ok(self.ready.pop_front())
    }

    /// Rebuilds up to `max_count` callsets in parallel in sample order and encodes their capsules.
    ///
    /// # Errors
    /// Returns [`CoreError`] from capsule encoding or `cryptor`.
    pub fn next_callset_batch(
        &mut self,
        max_count: usize,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<IngestedCallset>, CoreError> {
        let mut out = Vec::with_capacity(max_count.min(self.len()));
        while out.len() < max_count
            && let Some(ready) = self.ready.pop_front()
        {
            out.push(ready);
        }
        let need = max_count.saturating_sub(out.len()).min(self.pending.len());
        if need > 0 {
            out.extend(self.rebuild_pending(need, cryptor)?);
        }
        Ok(out)
    }

    fn rebuild_pending(
        &mut self,
        take: usize,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<IngestedCallset>, CoreError> {
        let batch: Vec<SpooledSample> = self.pending.drain(..take).collect();
        if let Some(cryptor) = cryptor {
            let subjects: Vec<GlobalSubjectId> = batch.iter().map(|s| s.data.subject).collect();
            cryptor.provision_subjects_batch(&subjects)?;
        }
        let built: Vec<IngestedCallset> = batch
            .into_par_iter()
            .map(|sample| self.rebuild(sample, cryptor))
            .collect::<Result<_, _>>()?;
        if self.pending.is_empty() {
            self.site_info = SiteInfo::default();
        }
        Ok(built)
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
            data = {
                let bytes = WarpCapsuleWriter::stitch_chunks(&data, chunks, None, false)?;
                WarpCapsuleReader::open(&bytes, None)?.read_all()?
            };
            data.mode = mode;
            data.keeps_phase_sets = keeps_phase_sets;
        }
        let places: Vec<Option<TagPlace>> = data.records.iter_mut().map(take_site).collect();
        let capsule_bytes = self.write_capsule(&data, &places, cryptor)?;
        if self.info_in_rows {
            self.add_info(&mut data.records, &places)?;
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

/// Number of a record's tags before its `INFO`, and the site that has the `INFO`.
type TagPlace = (usize, usize);

/// Removes the placeholder of the `INFO` of `rec`.
fn take_site(rec: &mut CapsuleVariantRecord) -> Option<TagPlace> {
    let at = rec.ext_tags.iter().position(|(k, _)| k == TAG_SITE)?;
    let (_, ExtTagValue::Int(site)) = rec.ext_tags.get(at)? else {
        return None;
    };
    let site = usize::try_from(*site).ok()?;
    rec.ext_tags.remove(at);
    Some((at, site))
}

impl SpooledCallsets {
    /// Encodes the capsule of `data` with the `INFO` of the `places` of its rows, a chunk of rows at
    /// a time.
    fn write_capsule(
        &self,
        data: &WarpCapsuleData,
        places: &[Option<TagPlace>],
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<u8>, CoreError> {
        let use_raw = self.raw_sections && cryptor.is_none();
        if self.site_info.is_empty() || data.mode == CapsuleMode::QuantizedBiobank {
            return if use_raw {
                WarpCapsuleWriter::write_raw_sections(data)
            } else {
                WarpCapsuleWriter::write(data, cryptor)
            };
        }
        let mut ords = BTreeMap::new();
        let mut chunks = Vec::new();
        let mut start = 0_usize;
        while start < places.len() || start == 0 {
            let rest = places.get(start..).unwrap_or(&[]);
            let mut text = 0_usize;
            let full = rest.iter().position(|place| {
                let len = place.map_or(0, |(_, site)| self.site_info.text_len(site));
                text = text.saturating_add(len);
                text >= self.chunk_info
            });
            let part = full.map_or(rest, |last| rest.get(..=last).unwrap_or(rest));
            let end = start.saturating_add(part.len());
            let info = self.site_info.load(part.iter().flatten().map(|p| p.1))?;
            if use_raw {
                let mut slice_cap =
                    WarpCapsuleData::new(data.callset_id, data.subject, data.modality, data.mode);
                slice_cap.catalog_epoch = data.catalog_epoch;
                slice_cap.partition = data.partition;
                slice_cap.header_template_sha256 = data.header_template_sha256;
                slice_cap.provenance.clone_from(&data.provenance);
                if start == 0 {
                    slice_cap.ref_blocks.clone_from(&data.ref_blocks);
                    slice_cap
                        .spanning_deletions
                        .clone_from(&data.spanning_deletions);
                    slice_cap.witnesses.clone_from(&data.witnesses);
                }
                let rows = data.records.get(start..end).unwrap_or_default();
                slice_cap.records = Vec::with_capacity(rows.len());
                for (rec, place) in rows.iter().zip(part) {
                    let mut rec = rec.clone();
                    if let Some((at, site)) = *place {
                        let at = at.min(rec.ext_tags.len());
                        rec.ext_tags
                            .splice(at..at, info.decoded(site)?)
                            .for_each(drop);
                    }
                    slice_cap.records.push(rec);
                }
                chunks.extend(WarpCapsuleWriter::seal_chunks_from_data(
                    &slice_cap, None, true, &mut ords,
                )?);
            } else {
                let shared: Vec<Option<SharedTags<'_>>> = part
                    .iter()
                    .map(|p| p.map(|(at, site)| info.tags(site, at)).transpose())
                    .collect::<Result<_, _>>()?;
                chunks.extend(WarpCapsuleWriter::seal_chunks_with_tags(
                    data,
                    start..end,
                    &shared,
                    cryptor,
                    &mut ords,
                )?);
            }
            if part.is_empty() {
                break;
            }
            start = end;
        }
        WarpCapsuleWriter::stitch_chunks(data, chunks, cryptor, use_raw)
    }

    /// Inserts the `INFO` of the `places` of `records`.
    fn add_info(
        &self,
        records: &mut [CapsuleVariantRecord],
        places: &[Option<TagPlace>],
    ) -> Result<(), CoreError> {
        let parts = records.chunks_mut(INFO_ROWS).zip(places.chunks(INFO_ROWS));
        for (records, places) in parts {
            let info = self.site_info.load(places.iter().flatten().map(|p| p.1))?;
            for (rec, place) in records.iter_mut().zip(places) {
                if let Some((at, site)) = *place {
                    rec.ext_tags
                        .splice(at..at, info.decoded(site)?)
                        .for_each(drop);
                }
            }
        }
        Ok(())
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
    chunks.extend(WarpCapsuleWriter::seal_passing_chunks(
        data,
        next_chunk_ord,
    )?);
    data.mode = mode;
    clear_rows(data);
    Ok(())
}

#[cfg(test)]
#[path = "spool_tests.rs"]
mod tests;
