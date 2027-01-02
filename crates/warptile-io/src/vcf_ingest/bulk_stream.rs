//! Window-chunked streaming bulk `VCF`/`BCF` ingestion capping peak RAM at
//! `O(chunk_windows * samples)` instead of `O(whole_chromosome * samples)`.
//!
//! Each completed window batch seals per-contig chunks once via
//! [`WarpCapsuleWriter::seal_chunks_from_data`]. At the end of the file the chunks are
//! stitched together, small encrypted ones after they are joined
//! ([`WarpCapsuleWriter::join_chunks`]).

#[path = "bulk_stream_columns.rs"]
mod columns;

use std::collections::{BTreeMap, BTreeSet};
use std::io::BufRead;
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use warptile_capsule::{HeaderTemplateStore, SiteCalls, WarpCapsuleData};
use warptile_catalog::{Fact, settle_ploidy};
use warptile_core::{
    CoreError, EnvelopeCryptor, GlobalSubjectId, PartitionKind, StorageProfile, SubjectStripeId,
    WindowId,
};

use self::columns::ColumnQueue;
use super::VcfIngestOptions;
use super::bulk::{LineContext, ParsedLine, parse_batch};
use super::bulk_chunks::{SampleChunkBuffer, SampleChunkOut, drain_sample_chunk, pack_records};
use super::bulk_parse::HeaderInfo;
use super::bulk_runs::CallabilityRun;
pub use super::bulk_stream_types::{
    StreamedCallsetMeta, StreamedCapsule, StreamingBulkConfig, StreamingBulkOutput, WindowFactChunk,
};
use super::held_capsules::HeldCapsules;
use super::io_helpers::init_sample_capsules;
use super::locus_bcf::LocusDirectState;
use super::open_facts::{OpenFacts, ParsedChunk, finish_chunks};
use super::pipeline::{for_each_batch, produce_ahead};
use super::sample_slots::SampleSlots;
use super::site::IngestStreamState;
use super::site_index::SiteIndex;
use super::source::VariantSource;
use crate::contig::ContigRegistry;
use crate::site_list::SiteListBuilder;

/// Multiple of `max_open_records` up to which records of unfinished windows stay unpacked.
const PACK_FACTOR: usize = 4;

const fn resolve_storage_profile(
    options_profile: StorageProfile,
    config_profile: StorageProfile,
) -> StorageProfile {
    if matches!(config_profile, StorageProfile::ClinicalDual) {
        options_profile
    } else {
        config_profile
    }
}

fn provision_batch_keks_if_needed(
    cryptor: Option<&dyn EnvelopeCryptor>,
    storage_profile: StorageProfile,
    callsets_meta: &[StreamedCallsetMeta],
) -> Result<(), CoreError> {
    if let Some(cryptor) = cryptor
        && !storage_profile.is_locus_only()
    {
        let subjects: Vec<GlobalSubjectId> = callsets_meta.iter().map(|m| m.subject).collect();
        let _ = cryptor.provision_subjects_batch(&subjects)?;
    }
    Ok(())
}

/// Tracks whether the open chunk is buffered in the single-window columnar queue or on the
/// general per-sample path.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
enum ColumnarState {
    #[default]
    Fresh,
    Current,
    General,
}

struct StreamChunkState {
    capsules: Vec<(String, WarpCapsuleData)>,
    chunk_buffers: Vec<SampleChunkBuffer>,
    /// Zero-capsule direct-fact state used whenever `storage_profile.is_locus_only()` (#69).
    locus_direct: Option<LocusDirectState>,
    held: HeldCapsules,
    max_open_records: usize,
    run_states: Vec<CallabilityRun>,
    callsets_meta: Vec<StreamedCallsetMeta>,
    sites: SiteIndex,
    spillover: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>,
    active_windows: BTreeSet<WindowId>,
    current_window: Option<WindowId>,
    /// Ascending positions carrying a record, per window not emitted yet.
    coverage: BTreeMap<WindowId, BTreeSet<u32>>,
    chunk_windows: usize,
    raw_sections: bool,
    storage_profile: StorageProfile,
    min_dp: u32,
    min_witness_ad: u16,
    chunks_emitted: usize,
    total_records: usize,
    total_ref_blocks: usize,
    columns: ColumnQueue,
    columnar_state: ColumnarState,
    /// Lines of the file, or in stores without capsules what they say about reads.
    site_list: Option<SiteListBuilder>,
}

impl StreamChunkState {
    fn new(
        capsules: Vec<(String, WarpCapsuleData)>,
        cfg: StreamingBulkConfig,
        storage_profile: StorageProfile,
        (min_dp, min_witness_ad): (u32, u16),
        encrypted: bool,
        spool_dir: Option<PathBuf>,
    ) -> Result<Self, CoreError> {
        let n = capsules.len();
        let raw_sections = cfg.raw_sections_for_pack && !encrypted;
        let callsets_meta: Vec<StreamedCallsetMeta> = capsules
            .iter()
            .map(|(name, d)| StreamedCallsetMeta {
                sample_name: name.clone(),
                callset_id: d.callset_id,
                subject: d.subject,
                modality: d.modality,
                partition: d.partition,
                header_template_sha256: d.header_template_sha256,
            })
            .collect();
        let is_locus = storage_profile.is_locus_only();
        // On locus-only profiles (`locus-bcf`/`locus-gt`), never retain per-sample
        // `WarpCapsuleData` or `SampleChunkBuffer`s (#69).
        let (capsules, chunk_buffers, locus_direct, run_states) = if is_locus {
            (
                Vec::new(),
                Vec::new(),
                Some(LocusDirectState::new(&callsets_meta)?),
                Vec::new(),
            )
        } else {
            let chunk_buffers = (0..n).map(|_| SampleChunkBuffer::default()).collect();
            (
                capsules,
                chunk_buffers,
                None,
                vec![CallabilityRun::bridging(false); n],
            )
        };
        Ok(Self {
            capsules,
            chunk_buffers,
            locus_direct,
            max_open_records: cfg.max_open_records,
            held: HeldCapsules::new(
                if is_locus { 0 } else { n },
                spool_dir,
                cfg.max_held_bytes,
                raw_sections,
            ),
            run_states,
            callsets_meta,
            sites: SiteIndex::default(),
            spillover: BTreeMap::new(),
            active_windows: BTreeSet::new(),
            current_window: None,
            coverage: BTreeMap::new(),
            chunk_windows: cfg.chunk_windows.max(1),
            raw_sections,
            storage_profile,
            min_dp,
            min_witness_ad,
            chunks_emitted: 0,
            total_records: 0,
            total_ref_blocks: 0,
            columns: ColumnQueue::default(),
            columnar_state: ColumnarState::Fresh,
            site_list: None,
        })
    }

    /// Numbers the lines of the file, and lets the capsules refer to them.
    fn enable_site_list(&mut self, list_id: u64) {
        self.site_list = Some(SiteListBuilder::new(list_id));
        self.run_states.fill(CallabilityRun::bridging(true));
        for (_, capsule) in &mut self.capsules {
            capsule.site_calls = Some(SiteCalls::new(list_id));
        }
    }

    /// Allows windows of genotype-only lines to be stored as columns.
    fn enable_columns(&mut self) -> Result<(), CoreError> {
        if let Some(first) = self.callsets_meta.first() {
            let subjects = self.callsets_meta.iter().map(|m| m.subject);
            self.columns.slots = Some(SampleSlots::new(subjects, first.modality)?);
        }
        Ok(())
    }

    fn note_window_lines(&mut self, lines: &[ParsedLine<'_>]) {
        let columnar = self.columns.slots.is_some()
            && self.columnar_state != ColumnarState::General
            && !lines.is_empty()
            && lines.iter().all(|l| l.listed_cells().is_some());
        self.columnar_state = if columnar {
            ColumnarState::Current
        } else {
            ColumnarState::General
        };
    }

    fn open_rows(&self) -> usize {
        if let Some(direct) = &self.locus_direct {
            return direct.open_items();
        }
        self.capsules
            .iter()
            .map(|(_, c)| c.records.len().saturating_add(c.ref_blocks.len()))
            .sum()
    }

    fn needs_flush_before(&self, next: WindowId) -> Option<bool> {
        let prev = self.current_window?;
        if prev.contig != next.contig {
            return Some(true);
        }
        if prev == next {
            return None;
        }
        if self.columnar_state == ColumnarState::Current {
            return Some(false);
        }
        (!self.active_windows.contains(&next)
            && (self.active_windows.len() >= self.chunk_windows
                || (self.max_open_records > 0 && self.open_rows() >= self.max_open_records)))
            .then_some(false)
    }

    fn note_coverage(&mut self, lines: &[ParsedLine<'_>]) {
        for site in lines.iter().map(|l| &l.site) {
            // Reference blocks are stored exactly and need no coverage.
            if site.is_reference_only() {
                continue;
            }
            for &pos in &site.call_positions {
                let window = WindowId::from_linear_pos(site.contig, pos).0;
                self.coverage.entry(window).or_default().insert(pos);
            }
        }
    }

    fn flush_chunk<F: FnMut(ParsedChunk) -> Result<(), CoreError>>(
        &mut self,
        contig_end: bool,
        ctx: LineContext<'_>,
        cryptor: Option<&dyn EnvelopeCryptor>,
        on_chunk: &mut F,
    ) -> Result<(), CoreError> {
        self.columnar_state = ColumnarState::Fresh;
        if self.queue_window(contig_end, ctx)? {
            return self.emit_queued(false, ctx, on_chunk);
        }
        if self.active_windows.is_empty() && (!contig_end || self.spillover.is_empty()) {
            return Ok(());
        }
        let min_dp = self.min_dp;
        let min_witness_ad = self.min_witness_ad;
        let raw_sections = self.raw_sections;
        let skip_sealing = self.storage_profile.is_locus_only();
        let outs: Vec<SampleChunkOut> = if let Some(direct) = &mut self.locus_direct {
            direct.drain_chunk(min_dp, min_witness_ad)?
        } else {
            let outs = self
                .capsules
                .par_iter_mut()
                .zip(&mut self.chunk_buffers)
                .zip(self.held.parts_mut())
                .map(|(((_, c), b), held)| {
                    drain_sample_chunk(
                        c,
                        b,
                        held,
                        min_dp,
                        min_witness_ad,
                        cryptor,
                        raw_sections,
                        skip_sealing,
                    )
                })
                .collect::<Result<_, _>>()?;
            self.held.bound_memory()?;
            for run in &mut self.run_states {
                run.stop();
            }
            outs
        };
        let ctg = self.active_windows.iter().next().map(|w| w.contig);
        let max_idx = self.active_windows.iter().map(|w| w.window_idx).max();
        let spills = |win: WindowId| {
            !contig_end && ctg == Some(win.contig) && max_idx.is_some_and(|m| win.window_idx > m)
        };
        let (mut record_count, mut block_count) = (0_usize, 0_usize);
        let samples = outs.into_iter().map(|(stripe, records, blocks, facts)| {
            record_count = record_count.saturating_add(records);
            block_count = block_count.saturating_add(blocks);
            (stripe, facts)
        });
        let mut open = OpenFacts::new(samples.collect());
        // Facts of windows that are not complete yet.
        for (key, mut facts) in open.split_off(spills) {
            let earlier = self.spillover.entry(key).or_default();
            settle_ploidy(earlier, &mut facts);
            earlier.append(&mut facts);
        }
        let is_ready = |(_, w): &(SubjectStripeId, WindowId)| {
            if contig_end {
                ctg.is_none_or(|c| w.contig == c)
            } else {
                ctg == Some(w.contig) && max_idx.is_some_and(|m| w.window_idx <= m)
            }
        };
        let ready = self.spillover.extract_if(.., |key, _| is_ready(key));
        open.earlier = ready.collect();
        let mut wins = std::mem::take(&mut self.active_windows);
        wins.extend(open.keys().map(|&(_, w)| w));
        for window in &wins {
            if let Some(positions) = self.coverage.remove(window) {
                open.coverage.insert(*window, positions);
            }
        }
        let chunk = WindowFactChunk {
            chunk_index: 0,
            windows: wins.into_iter().collect(),
            facts_by_stripe_window: BTreeMap::new(),
            columns_by_stripe_window: BTreeMap::new(),
            record_count,
            ref_block_count: block_count,
            callsets_meta: None,
        };
        self.emit_chunk(ParsedChunk { chunk, open }, on_chunk)
    }

    /// Numbers `chunk`, adds it to the totals, and passes it on.
    fn emit_chunk<F: FnMut(ParsedChunk) -> Result<(), CoreError>>(
        &mut self,
        mut parsed: ParsedChunk,
        on_chunk: &mut F,
    ) -> Result<(), CoreError> {
        let chunk = &mut parsed.chunk;
        chunk.chunk_index = self.chunks_emitted;
        if chunk.chunk_index == 0 {
            chunk.callsets_meta = Some(self.callsets_meta.clone());
        }
        self.chunks_emitted = self.chunks_emitted.saturating_add(1);
        self.total_records = self.total_records.saturating_add(chunk.record_count);
        self.total_ref_blocks = self.total_ref_blocks.saturating_add(chunk.ref_block_count);
        on_chunk(parsed)
    }

    /// Packs open records of unfinished windows if they exceed `max_open_records` several times, or
    /// drains them if they exceed it once. Packing encodes and decodes every record once more.
    ///
    /// On locus-only profiles (`skip_sealing == true`), never packs discarded `CapsuleVariantRecord`s
    /// into Zstd buffers, and bounds rare exotic fallback records directly into facts (#69).
    fn bound_records(&mut self) -> Result<(), CoreError> {
        if let Some(direct) = &mut self.locus_direct {
            return direct.bound_fallback(self.max_open_records, self.min_dp, self.min_witness_ad);
        }
        let open: usize = self.capsules.iter().map(|(_, c)| c.records.len()).sum();
        if open <= self.max_open_records.saturating_mul(PACK_FACTOR) {
            return Ok(());
        }
        self.capsules
            .par_iter_mut()
            .zip(&mut self.chunk_buffers)
            .try_for_each(|((_, capsule), buffer)| pack_records(capsule, buffer))
    }

    fn finalize(mut self) -> Result<(StreamingBulkOutput, HeldCapsules), CoreError> {
        let unique_sites = self.sites.into_sites();
        let site_list = if let Some(list) = self.site_list {
            self.capsules.par_iter_mut().try_for_each(|(_, capsule)| {
                let calls = capsule.site_calls.as_mut();
                calls.map_or(Ok(()), |calls| calls.finish(list.lines()))
            })?;
            let callsets = self.callsets_meta.iter().map(|m| m.callset_id).collect();
            Some(list.finish(&callsets)?)
        } else {
            None
        };
        if !self.storage_profile.is_locus_only() {
            self.held.finish(self.capsules);
        }
        let output = StreamingBulkOutput {
            callsets_meta: self.callsets_meta,
            capsules: Vec::new(),
            unique_sites,
            site_list,
            chunks_emitted: self.chunks_emitted,
            total_records: self.total_records,
            total_ref_blocks: self.total_ref_blocks,
        };
        Ok((output, self.held))
    }
}

/// Completes all capsules in memory.
fn with_capsules(
    (mut output, mut held): (StreamingBulkOutput, HeldCapsules),
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<StreamingBulkOutput, CoreError> {
    loop {
        let next = held.next_capsules(cryptor)?;
        if next.is_empty() {
            return Ok(output);
        }
        output.capsules.extend(next);
    }
}

/// Streams a plain `VCF`, `BGZF` `VCF` (`.vcf.gz`), or `BCF` file in `64 kb` window chunks while
/// collapsing plain hom-ref calls, invokes `on_window_chunk` for each completed window batch, and
/// returns finalized `.warp` capsules plus deduplicated `unique_sites`.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors, [`CoreError::Codec`], naming the line, for
/// malformed or unsupported input, or any error returned by `on_window_chunk`.
pub fn stream_vcf_bulk_collapsing<F: FnMut(WindowFactChunk) -> Result<(), CoreError>>(
    path: &Path,
    options: &VcfIngestOptions,
    headers: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    config: StreamingBulkConfig,
    on_window_chunk: F,
) -> Result<StreamingBulkOutput, CoreError> {
    let source = VariantSource::open_in_regions(path, &options.regions)?;
    let streamed = stream_source(
        source,
        options,
        headers,
        contigs,
        cryptor,
        config,
        None,
        on_window_chunk,
    )?;
    with_capsules(streamed, cryptor)
}

/// [`stream_vcf_bulk_collapsing`] with bounded memory: [`StreamingBulkOutput::capsules`] is empty,
/// and the capsules are completed on demand. Meanwhile their parts can move to a temporary file in
/// `spool_dir`. They are encrypted if a `cryptor` is given.
///
/// # Errors
/// Same as [`stream_vcf_bulk_collapsing`], and [`CoreError::Storage`] if the temporary file cannot
/// be written.
#[allow(clippy::too_many_arguments)]
pub fn stream_vcf_bulk<F: FnMut(WindowFactChunk) -> Result<(), CoreError>>(
    path: &Path,
    options: &VcfIngestOptions,
    headers: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    config: StreamingBulkConfig,
    spool_dir: &Path,
    on_window_chunk: F,
) -> Result<(StreamingBulkOutput, HeldCapsules), CoreError> {
    stream_source(
        VariantSource::open_in_regions(path, &options.regions)?,
        options,
        headers,
        contigs,
        cryptor,
        config,
        Some(spool_dir.to_owned()),
        on_window_chunk,
    )
}

/// [`stream_vcf_bulk_collapsing`] over an uncompressed `VCF` reader.
///
/// # Errors
/// Same as [`stream_vcf_bulk_collapsing`].
pub fn stream_vcf_reader_bulk_collapsing<
    R: BufRead + Send,
    F: FnMut(WindowFactChunk) -> Result<(), CoreError>,
>(
    reader: R,
    options: &VcfIngestOptions,
    headers: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    config: StreamingBulkConfig,
    on_window_chunk: F,
) -> Result<StreamingBulkOutput, CoreError> {
    let source = VariantSource::from_vcf(reader)?;
    let streamed = stream_source(
        source,
        options,
        headers,
        contigs,
        cryptor,
        config,
        None,
        on_window_chunk,
    )?;
    with_capsules(streamed, cryptor)
}

#[allow(clippy::too_many_arguments)]
fn stream_source<F: FnMut(WindowFactChunk) -> Result<(), CoreError>>(
    mut source: VariantSource<'_>,
    options: &VcfIngestOptions,
    headers: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    config: StreamingBulkConfig,
    spool_dir: Option<PathBuf>,
    mut on_window_chunk: F,
) -> Result<(StreamingBulkOutput, HeldCapsules), CoreError> {
    let profile = resolve_storage_profile(options.storage_profile, config.storage_profile);
    let options = VcfIngestOptions {
        storage_profile: profile,
        ..options.clone()
    };
    if options.strip_cohort_info {
        source.drop_other_info();
    }
    contigs.register_vcf_header(&source.header)?;
    let header = HeaderInfo::new(&source.header);
    let capsules = init_sample_capsules(&source.raw_header, &source.header, &options, headers)?;
    let mut state = StreamChunkState::new(
        capsules,
        config,
        profile,
        (options.min_dp, options.effective_min_witness_ad()),
        cryptor.is_some(),
        spool_dir,
    )?;
    provision_batch_keks_if_needed(cryptor, profile, &state.callsets_meta)?;
    let list_cells = config.columnar
        && profile.is_locus_only()
        && options.partition == PartitionKind::GermlineDiploid
        && header.sample_count > 0;
    if list_cells {
        state.enable_columns()?;
    }
    let list_reads = !profile.is_gt_only() && header.has_allele_depths();
    let list_sites = config.site_list.filter(|_| !profile.is_locus_only());
    if let Some(list_id) = list_sites {
        state.enable_site_list(list_id);
    } else if list_reads && header.sample_count > 0 {
        state.site_list = config.site_list.map(SiteListBuilder::new);
    }
    let ctx = LineContext {
        options: &options,
        header: &header,
        unit: source.unit(),
        list_cells,
        list_sites: list_sites.is_some(),
        list_reads: list_reads && state.site_list.is_some(),
    };
    let run = |on_chunk: &mut dyn FnMut(ParsedChunk) -> Result<(), CoreError>| {
        run_stream(source, state, ctx, contigs, cryptor, on_chunk)
    };
    // Tiles of a finished chunk are written while the next one is parsed.
    produce_ahead(
        run,
        (config.max_waiting_bytes, ParsedChunk::bytes),
        |chunks| {
            finish_chunks(chunks)
                .into_iter()
                .try_for_each(&mut on_window_chunk)
        },
    )
}

fn run_stream(
    source: VariantSource<'_>,
    mut state: StreamChunkState,
    ctx: LineContext<'_>,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    mut on_chunk: &mut dyn FnMut(ParsedChunk) -> Result<(), CoreError>,
) -> Result<(StreamingBulkOutput, HeldCapsules), CoreError> {
    let mut stream_state = IngestStreamState::default();
    for_each_batch(source, ctx.options, |lines| {
        let mut rest = parse_batch(lines, ctx, &mut stream_state, contigs)?;
        if let Some(list) = &mut state.site_list {
            rest.iter_mut().try_for_each(|line| {
                if ctx.list_sites {
                    line.list_in(list)
                } else {
                    line.list_reads_in(list)
                }
            })?;
        }
        while let Some(first) = rest.first() {
            let window = line_window(first);
            if let Some(contig_end) = state.needs_flush_before(window) {
                state.flush_chunk(contig_end, ctx, cryptor, &mut on_chunk)?;
            }
            // All lines up to the next window go to the samples in one pass.
            let count = rest.iter().take_while(|l| line_window(l) == window).count();
            let later = rest.split_off(count);
            state.active_windows.insert(window);
            state.current_window = Some(window);
            state.sites.add_lines(&rest);
            state.note_window_lines(&rest);
            state.add_lines(rest, ctx)?;
            state.bound_records()?;
            rest = later;
        }
        Ok(())
    })?;
    state.flush_chunk(true, ctx, cryptor, &mut on_chunk)?;
    state.emit_queued(true, ctx, &mut on_chunk)?;
    state.finalize()
}

fn line_window(line: &ParsedLine<'_>) -> WindowId {
    WindowId::from_linear_pos(line.site.contig, line.site.pos_0based).0
}

#[cfg(test)]
#[path = "bulk_stream_tests.rs"]
mod tests;
