//! Window-chunked streaming bulk `VCF`/`BCF` ingestion capping peak RAM at
//! `O(chunk_windows * samples)` instead of `O(whole_chromosome * samples)`.
//!
//! Each completed window batch seals per-contig chunks once via
//! [`WarpCapsuleWriter::seal_chunks_from_data`] and stitches them verbatim at EOF via
//! [`WarpCapsuleWriter::stitch_chunks`] with zero decompression, zero re-compression, and zero
//! re-encryption.

#[path = "bulk_stream_columns.rs"]
mod columns;

use std::collections::{BTreeMap, BTreeSet};
use std::io::BufRead;
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use warptile_capsule::{HeaderTemplateStore, SiteCalls, WarpCapsuleData};
use warptile_catalog::{CoverFact, Fact, cut_stars_at_no_calls, settle_phase, settle_ploidy};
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
use super::held_capsules::{HeldCapsules, PartPacker};
use super::io_helpers::init_sample_capsules;
use super::pipeline::{for_each_batch, produce_ahead};
use super::sample_slots::SampleSlots;
use super::site::IngestStreamState;
use super::site_index::SiteIndex;
use super::source::VariantSource;
use crate::contig::ContigRegistry;
use crate::site_list::SiteListBuilder;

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

struct StreamChunkState {
    capsules: Vec<(String, WarpCapsuleData)>,
    chunk_buffers: Vec<SampleChunkBuffer>,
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
    chunks_emitted: usize,
    total_records: usize,
    total_ref_blocks: usize,
    columns: ColumnQueue,
    /// Lines of the file, or in stores without capsules what they say about reads.
    site_list: Option<SiteListBuilder>,
}

impl StreamChunkState {
    fn new(
        capsules: Vec<(String, WarpCapsuleData)>,
        cfg: StreamingBulkConfig,
        storage_profile: StorageProfile,
        min_dp: u32,
        encrypted: bool,
        spool_dir: Option<PathBuf>,
    ) -> Self {
        let n = capsules.len();
        let raw_sections = cfg.raw_sections_for_pack && !encrypted;
        let callsets_meta = capsules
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
        let chunk_buffers = (0..n).map(|_| SampleChunkBuffer::default()).collect();
        Self {
            capsules,
            chunk_buffers,
            max_open_records: cfg.max_open_records,
            held: HeldCapsules::new(n, spool_dir, cfg.max_held_bytes, raw_sections),
            run_states: vec![CallabilityRun::bridging(false); n],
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
            chunks_emitted: 0,
            total_records: 0,
            total_ref_blocks: 0,
            columns: ColumnQueue::default(),
            site_list: None,
        }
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
            // The columnar path handles one window at a time.
            self.chunk_windows = 1;
        }
        Ok(())
    }

    fn needs_flush_before(&self, next: WindowId) -> Option<bool> {
        let prev = self.current_window?;
        if prev.contig != next.contig {
            return Some(true);
        }
        (prev != next
            && !self.active_windows.contains(&next)
            && self.active_windows.len() >= self.chunk_windows)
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

    /// Adds the covered positions to every stripe window that holds bridged runs.
    fn attach_coverage(
        &mut self,
        by_key: &mut BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>,
        windows: &BTreeSet<WindowId>,
    ) {
        for (&(_, window), facts) in &mut *by_key {
            let mut runs = facts.iter().filter_map(|f| match f {
                Fact::Run(run) => Some((run.subject, run.modality)),
                _ => None,
            });
            // One bulk load has one modality.
            let Some((subject, modality)) = runs.next() else {
                continue;
            };
            let positions = self.coverage.get(&window).into_iter().flatten();
            for &start_0based in positions {
                let end_0based_excl = start_0based.saturating_add(1);
                facts.push(Fact::Cover(CoverFact {
                    subject,
                    modality,
                    start_0based,
                    end_0based_excl,
                }));
            }
        }
        for window in windows {
            self.coverage.remove(window);
        }
    }

    fn flush_chunk<F: FnMut(WindowFactChunk) -> Result<(), CoreError>>(
        &mut self,
        contig_end: bool,
        ctx: LineContext<'_>,
        cryptor: Option<&dyn EnvelopeCryptor>,
        on_chunk: &mut F,
    ) -> Result<(), CoreError> {
        if self.queue_window(contig_end, ctx)? {
            return self.emit_queued(false, ctx, on_chunk);
        }
        if self.active_windows.is_empty() && (!contig_end || self.spillover.is_empty()) {
            return Ok(());
        }
        let min_dp = self.min_dp;
        let raw_sections = self.raw_sections;
        let skip_sealing = self.storage_profile.is_locus_only();
        let outs: Vec<SampleChunkOut> = self
            .capsules
            .par_iter_mut()
            .zip(&mut self.chunk_buffers)
            .zip(self.held.parts_mut())
            .map_init(PartPacker::default, |packer, (((_, c), b), held)| {
                let held = (held, packer);
                drain_sample_chunk(c, b, held, min_dp, cryptor, raw_sections, skip_sealing)
            })
            .collect::<Result<_, _>>()?;
        self.held.bound_memory()?;
        for run in &mut self.run_states {
            run.stop();
        }
        let ctg = self.active_windows.iter().next().map(|w| w.contig);
        let max_idx = self.active_windows.iter().map(|w| w.window_idx).max();
        let spills = |win: WindowId| {
            !contig_end && ctg == Some(win.contig) && max_idx.is_some_and(|m| win.window_idx > m)
        };
        // Facts take much memory, so the lists get their final size at once.
        let mut sizes: BTreeMap<(SubjectStripeId, WindowId), usize> = BTreeMap::new();
        for (stripe, _, _, facts) in &outs {
            for same in facts.chunk_by(|(a, _), (b, _)| a == b) {
                if let Some((win, _)) = same.first() {
                    *sizes.entry((*stripe, *win)).or_default() += same.len();
                }
            }
        }
        let lists = |spilled: bool| -> BTreeMap<_, Vec<Fact>> {
            let own = sizes.iter().filter(|((_, win), _)| spills(*win) == spilled);
            own.map(|(key, n)| (*key, Vec::with_capacity(*n))).collect()
        };
        // Facts of windows that are not complete yet are `spilled`.
        let (mut by_key, mut spilled) = (lists(false), lists(true));
        let (mut record_count, mut block_count) = (0_usize, 0_usize);
        for (stripe, rec_n, blk_n, facts) in outs {
            record_count = record_count.saturating_add(rec_n);
            block_count = block_count.saturating_add(blk_n);
            for (win, fact) in facts {
                let dst = if spills(win) {
                    &mut spilled
                } else {
                    &mut by_key
                };
                dst.entry((stripe, win)).or_default().push(fact);
            }
        }
        for (key, mut facts) in spilled {
            let earlier = self.spillover.entry(key).or_default();
            settle_ploidy(earlier, &mut facts);
            earlier.append(&mut facts);
        }
        let ready: Vec<_> = self
            .spillover
            .keys()
            .copied()
            .filter(|(_, w)| {
                if contig_end {
                    ctg.is_none_or(|c| w.contig == c)
                } else {
                    ctg == Some(w.contig) && max_idx.is_some_and(|m| w.window_idx <= m)
                }
            })
            .collect();
        for key in ready {
            if let Some(mut facts) = self.spillover.remove(&key) {
                let entry = by_key.entry(key).or_default();
                settle_ploidy(&mut facts, entry);
                if entry.len() < facts.len() {
                    std::mem::swap(entry, &mut facts);
                }
                entry.extend(facts);
                cut_stars_at_no_calls(entry);
            }
        }
        by_key
            .par_iter_mut()
            .for_each(|((_, window), facts)| settle_phase(*window, facts));
        let mut wins = std::mem::take(&mut self.active_windows);
        wins.extend(by_key.keys().map(|&(_, w)| w));
        self.attach_coverage(&mut by_key, &wins);
        self.emit_chunk(
            WindowFactChunk {
                chunk_index: 0,
                windows: wins.into_iter().collect(),
                facts_by_stripe_window: by_key,
                columns_by_stripe_window: BTreeMap::new(),
                record_count,
                ref_block_count: block_count,
                callsets_meta: None,
            },
            on_chunk,
        )
    }

    /// Numbers `chunk`, adds it to the totals, and passes it on.
    fn emit_chunk<F: FnMut(WindowFactChunk) -> Result<(), CoreError>>(
        &mut self,
        mut chunk: WindowFactChunk,
        on_chunk: &mut F,
    ) -> Result<(), CoreError> {
        chunk.chunk_index = self.chunks_emitted;
        if chunk.chunk_index == 0 {
            chunk.callsets_meta = Some(self.callsets_meta.clone());
        }
        self.chunks_emitted = self.chunks_emitted.saturating_add(1);
        self.total_records = self.total_records.saturating_add(chunk.record_count);
        self.total_ref_blocks = self.total_ref_blocks.saturating_add(chunk.ref_block_count);
        on_chunk(chunk)
    }

    /// Packs the records of unfinished windows if they take too much memory.
    fn bound_records(&mut self) -> Result<(), CoreError> {
        let open: usize = self.capsules.iter().map(|(_, c)| c.records.len()).sum();
        if open <= self.max_open_records {
            return Ok(());
        }
        self.capsules
            .par_iter_mut()
            .zip(&mut self.chunk_buffers)
            .try_for_each_init(PartPacker::default, |packer, ((_, capsule), buffer)| {
                pack_records(capsule, buffer, packer)
            })
    }

    fn finalize(mut self) -> Result<(StreamingBulkOutput, HeldCapsules), CoreError> {
        let unique_sites = self.sites.into_sites();
        let site_list = if let Some(list) = self.site_list {
            for (_, capsule) in &mut self.capsules {
                if let Some(calls) = &mut capsule.site_calls {
                    calls.finish(list.lines())?;
                }
            }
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
    let source = VariantSource::open(path)?;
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
        VariantSource::open(path)?,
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
    on_window_chunk: F,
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
        options.min_dp,
        cryptor.is_some(),
        spool_dir,
    );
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
    let run = |on_chunk: &mut dyn FnMut(WindowFactChunk) -> Result<(), CoreError>| {
        run_stream(source, state, ctx, contigs, cryptor, on_chunk)
    };
    // Tiles of a finished chunk are written while the next one is parsed.
    produce_ahead(run, on_window_chunk)
}

fn run_stream(
    source: VariantSource<'_>,
    mut state: StreamChunkState,
    ctx: LineContext<'_>,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    mut on_chunk: &mut dyn FnMut(WindowFactChunk) -> Result<(), CoreError>,
) -> Result<(StreamingBulkOutput, HeldCapsules), CoreError> {
    let mut stream_state = IngestStreamState::default();
    for_each_batch(source, |batch| {
        let mut rest = parse_batch(batch.lines(), ctx, &mut stream_state, contigs)?;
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
