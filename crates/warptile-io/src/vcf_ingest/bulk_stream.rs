//! Window-chunked streaming bulk `VCF`/`BCF` ingestion capping peak RAM at
//! `O(chunk_windows * samples)` instead of `O(whole_chromosome * samples)`.
//!
//! Each completed window batch seals per-contig chunks once via
//! [`WarpCapsuleWriter::seal_chunks_from_data`] and stitches them verbatim at EOF via
//! [`WarpCapsuleWriter::stitch_chunks`] with zero decompression, zero re-compression, and zero
//! re-encryption.

use std::collections::{BTreeMap, BTreeSet};
use std::io::BufRead;
use std::path::Path;

use rayon::prelude::*;
use warptile_capsule::{HeaderTemplateStore, WarpCapsuleData, WarpCapsuleWriter};
use warptile_catalog::{CoverFact, Fact, cut_stars_at_no_calls};
use warptile_core::{
    AlleleUidHashSet, CoreError, EnvelopeCryptor, GlobalSubjectId, StorageProfile, SubjectStripeId,
    WindowId,
};

use super::VcfIngestOptions;
use super::bulk::{LineContext, ParsedLine, parse_batch, process_batch};
use super::bulk_chunks::{
    SampleChunkBuffer, SampleChunkOut, drain_sample_chunk, extract_cohort_site,
};
use super::bulk_parse::HeaderInfo;
use super::bulk_runs::CallabilityRun;
pub use super::bulk_stream_types::{
    StreamedCallsetMeta, StreamedCapsule, StreamingBulkConfig, StreamingBulkOutput, WindowFactChunk,
};
use super::io_helpers::init_sample_capsules;
use super::site::IngestStreamState;
use super::source::{LineBatch, VariantSource};
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;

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
    run_states: Vec<CallabilityRun>,
    callsets_meta: Vec<StreamedCallsetMeta>,
    seen_alleles: AlleleUidHashSet,
    unique_sites: Vec<CohortVariantSite>,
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
}

impl StreamChunkState {
    fn new(
        capsules: Vec<(String, WarpCapsuleData)>,
        cfg: StreamingBulkConfig,
        storage_profile: StorageProfile,
        min_dp: u32,
        encrypted: bool,
    ) -> Self {
        let n = capsules.len();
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
            run_states: vec![CallabilityRun::bridging(); n],
            callsets_meta,
            seen_alleles: AlleleUidHashSet::default(),
            unique_sites: Vec::new(),
            spillover: BTreeMap::new(),
            active_windows: BTreeSet::new(),
            current_window: None,
            coverage: BTreeMap::new(),
            chunk_windows: cfg.chunk_windows.max(1),
            raw_sections: cfg.raw_sections_for_pack && !encrypted,
            storage_profile,
            min_dp,
            chunks_emitted: 0,
            total_records: 0,
            total_ref_blocks: 0,
        }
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
        cryptor: Option<&dyn EnvelopeCryptor>,
        on_chunk: &mut F,
    ) -> Result<(), CoreError> {
        if self.active_windows.is_empty() && (!contig_end || self.spillover.is_empty()) {
            return Ok(());
        }
        for (_, cap) in &self.capsules {
            for rec in &cap.records {
                if self.seen_alleles.contains(&rec.allele_uid) {
                    continue;
                }
                if let Some(site) = extract_cohort_site(rec) {
                    self.seen_alleles.insert(rec.allele_uid);
                    self.unique_sites.push(site);
                }
            }
        }
        let min_dp = self.min_dp;
        let raw_sections = self.raw_sections;
        let skip_sealing = self.storage_profile.is_locus_only();
        let outs: Vec<SampleChunkOut> = if self.capsules.len() <= 1 {
            self.capsules
                .iter_mut()
                .zip(&mut self.chunk_buffers)
                .map(|((_, c), b)| {
                    drain_sample_chunk(c, b, min_dp, cryptor, raw_sections, skip_sealing)
                })
                .collect::<Result<_, _>>()?
        } else {
            self.capsules
                .par_iter_mut()
                .zip(&mut self.chunk_buffers)
                .map(|((_, c), b)| {
                    drain_sample_chunk(c, b, min_dp, cryptor, raw_sections, skip_sealing)
                })
                .collect::<Result<_, _>>()?
        };
        for run in &mut self.run_states {
            run.stop();
        }
        let ctg = self.active_windows.iter().next().map(|w| w.contig);
        let max_idx = self.active_windows.iter().map(|w| w.window_idx).max();
        let mut by_key: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>> = BTreeMap::new();
        let (mut record_count, mut block_count) = (0_usize, 0_usize);
        for (stripe, rec_n, blk_n, facts) in outs {
            record_count = record_count.saturating_add(rec_n);
            block_count = block_count.saturating_add(blk_n);
            for (win, fact) in facts {
                let spill = !contig_end
                    && ctg == Some(win.contig)
                    && max_idx.is_some_and(|m| win.window_idx > m);
                let dst = if spill {
                    &mut self.spillover
                } else {
                    &mut by_key
                };
                dst.entry((stripe, win)).or_default().push(fact);
            }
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
                if entry.len() < facts.len() {
                    std::mem::swap(entry, &mut facts);
                }
                entry.extend(facts);
                cut_stars_at_no_calls(entry);
            }
        }
        let mut wins = std::mem::take(&mut self.active_windows);
        wins.extend(by_key.keys().map(|&(_, w)| w));
        self.attach_coverage(&mut by_key, &wins);
        let chunk_index = self.chunks_emitted;
        self.chunks_emitted = self.chunks_emitted.saturating_add(1);
        self.total_records = self.total_records.saturating_add(record_count);
        self.total_ref_blocks = self.total_ref_blocks.saturating_add(block_count);
        on_chunk(WindowFactChunk {
            chunk_index,
            windows: wins.into_iter().collect(),
            facts_by_stripe_window: by_key,
            record_count,
            ref_block_count: block_count,
            callsets_meta: (chunk_index == 0).then(|| self.callsets_meta.clone()),
        })
    }

    fn finalize(
        mut self,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<StreamingBulkOutput, CoreError> {
        self.unique_sites
            .sort_by_key(|s| (s.contig, s.pos_0based, s.allele_uid));
        self.unique_sites.dedup_by_key(|s| s.allele_uid);
        let capsules: Vec<StreamedCapsule> = if self.storage_profile.is_locus_only() {
            Vec::new()
        } else {
            let raw_sections = self.raw_sections;
            let pairs: Vec<_> = self.capsules.into_iter().zip(self.chunk_buffers).collect();
            if pairs.len() <= 1 {
                pairs
                    .into_iter()
                    .map(|((n, t), b)| assemble_capsule(n, &t, b, cryptor, raw_sections))
                    .collect::<Result<_, _>>()?
            } else {
                pairs
                    .into_par_iter()
                    .map(|((n, t), b)| assemble_capsule(n, &t, b, cryptor, raw_sections))
                    .collect::<Result<_, _>>()?
            }
        };
        Ok(StreamingBulkOutput {
            callsets_meta: self.callsets_meta,
            capsules,
            unique_sites: self.unique_sites,
            chunks_emitted: self.chunks_emitted,
            total_records: self.total_records,
            total_ref_blocks: self.total_ref_blocks,
        })
    }
}

fn assemble_capsule(
    sample_name: String,
    tpl: &WarpCapsuleData,
    buf: SampleChunkBuffer,
    cryptor: Option<&dyn EnvelopeCryptor>,
    raw_sections: bool,
) -> Result<StreamedCapsule, CoreError> {
    let capsule_bytes = WarpCapsuleWriter::stitch_chunks(tpl, buf.chunks, cryptor, raw_sections)?;
    Ok(StreamedCapsule {
        sample_name,
        callset_id: tpl.callset_id,
        subject: tpl.subject,
        capsule_bytes,
        header_template_sha256: tpl.header_template_sha256,
        provenance: tpl.provenance.clone(),
    })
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
    stream_source(
        source,
        options,
        headers,
        contigs,
        cryptor,
        config,
        on_window_chunk,
    )
}

/// [`stream_vcf_bulk_collapsing`] over an uncompressed `VCF` reader.
///
/// # Errors
/// Same as [`stream_vcf_bulk_collapsing`].
pub fn stream_vcf_reader_bulk_collapsing<
    R: BufRead,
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
    stream_source(
        source,
        options,
        headers,
        contigs,
        cryptor,
        config,
        on_window_chunk,
    )
}

fn stream_source<F: FnMut(WindowFactChunk) -> Result<(), CoreError>>(
    mut source: VariantSource<'_>,
    options: &VcfIngestOptions,
    headers: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    config: StreamingBulkConfig,
    mut on_window_chunk: F,
) -> Result<StreamingBulkOutput, CoreError> {
    let profile = resolve_storage_profile(options.storage_profile, config.storage_profile);
    let options = VcfIngestOptions {
        storage_profile: profile,
        ..options.clone()
    };
    contigs.register_vcf_header(&source.header)?;
    let header = HeaderInfo::new(&source.header);
    let capsules = init_sample_capsules(&source.raw_header, &source.header, &options, headers)?;
    let mut state =
        StreamChunkState::new(capsules, config, profile, options.min_dp, cryptor.is_some());
    provision_batch_keks_if_needed(cryptor, profile, &state.callsets_meta)?;
    let ctx = LineContext {
        options: &options,
        header: &header,
        unit: source.unit(),
    };
    let mut stream_state = IngestStreamState::default();
    let mut batch = LineBatch::new();
    while source.next_batch(&mut batch)? {
        let parsed = parse_batch(batch.lines(), ctx, &mut stream_state, contigs)?;
        let mut rest = parsed.as_slice();
        while let Some(first) = rest.first() {
            let window = line_window(first);
            if let Some(contig_end) = state.needs_flush_before(window) {
                state.flush_chunk(contig_end, cryptor, &mut on_window_chunk)?;
            }
            // All lines up to the next window go to the samples in one pass.
            let count = rest.iter().take_while(|l| line_window(l) == window).count();
            let (now, later) = rest.split_at(count);
            state.active_windows.insert(window);
            state.current_window = Some(window);
            state.note_coverage(now);
            process_batch(now, ctx, true, &mut state.capsules, &mut state.run_states)?;
            rest = later;
        }
    }
    state.flush_chunk(true, cryptor, &mut on_window_chunk)?;
    state.finalize(cryptor)
}

fn line_window(line: &ParsedLine<'_>) -> WindowId {
    WindowId::from_linear_pos(line.site.contig, line.site.pos_0based).0
}

#[cfg(test)]
#[path = "bulk_stream_tests.rs"]
mod tests;
