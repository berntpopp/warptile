//! K-way min-window sweep engine and per-file cursor for multi-file `VCF`/`GVCF`/`BCF` waves.

use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};
use std::path::PathBuf;
use std::sync::Arc;

use rayon::prelude::*;
use warptile_capsule::WarpCapsuleData;
use warptile_catalog::{Fact, settle_ploidy};
use warptile_core::{
    ContigId, CoreError, EnvelopeCryptor, StorageProfile, SubjectStripeId, WindowId,
};

use super::VcfIngestOptions;
use super::align::Aligner;
use super::bulk::{LineContext, parse_batch, process_batch};
use super::bulk_chunks::{SampleChunkBuffer, SampleChunkOut, drain_sample_chunk};
use super::bulk_parse::HeaderInfo;
use super::bulk_runs::CallabilityRun;
use super::bulk_stream_types::{StreamedCallsetMeta, WindowFactChunk};
use super::held_capsules::{HeldCapsules, HeldParts};
use super::multi_bulk::{PlannedFile, with_ctx};
use super::notes::IngestNotes;
use super::open_facts::{OpenFacts, ParsedChunk, finish_chunks};
use super::own_calls::collect_own_facts;
use super::reference::ReferenceGenome;
use super::region::RegionClipper;
use super::site::IngestStreamState;
use super::site_index::{SiteIndex, dedup_sites, merge_site_indices_parallel};
use super::source::{LineBatch, NumberedLine, VariantSource};
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;

pub(super) const MIN_MULTI_CHUNK_WINDOWS: u32 = 1;
pub(super) const MAX_MULTI_CHUNK_WINDOWS: u32 = 256;
pub(super) const MIN_MULTI_OPEN_RECORDS: usize = 64_000;
/// Records that a genome has in a window, about.
const RECORDS_PER_WINDOW: usize = 128;
/// Cap on total un-deduplicated sites retained across wave cursors before an incremental parallel
/// merge flushes & deduplicates them (#65.2 / B-H4).
const MAX_RETAINED_SITES: usize = 2_000_000;

/// Per-wave execution parameters shared across every sweep step.
#[derive(Clone, Copy)]
pub(super) struct SweepConfig<'a> {
    pub(super) collapse_hom_ref: bool,
    pub(super) cryptor: Option<&'a dyn EnvelopeCryptor>,
    pub(super) raw_sections: bool,
    pub(super) skip_sealing: bool,
    pub(super) initial_chunk_windows: u32,
    pub(super) max_open_records: usize,
}

/// Totals and deduplicated variant sites accumulated across one wave sweep.
pub(super) struct SweepTotals {
    pub(super) chunks_emitted: usize,
    pub(super) total_records: usize,
    pub(super) total_ref_blocks: usize,
    pub(super) unique_sites: Vec<CohortVariantSite>,
}

/// Open variant file cursor advancing in lockstep with sibling cursors in a wave.
pub(super) struct FileCursor<'g> {
    path: PathBuf,
    source: VariantSource<'static>,
    aligner: Option<Aligner<'g>>,
    batch_buf: LineBatch,
    clipper: RegionClipper,
    lookahead: VecDeque<NumberedLine<'static>>,
    eof: bool,
    header: HeaderInfo,
    options: VcfIngestOptions,
    callsets_meta: Vec<StreamedCallsetMeta>,
    local_contigs: ContigRegistry,
    state: IngestStreamState,
    sites: SiteIndex,
    pub(super) capsules: Vec<(String, WarpCapsuleData)>,
    buffers: Vec<SampleChunkBuffer>,
    runs: Vec<CallabilityRun>,
}

impl<'g> FileCursor<'g> {
    pub(super) fn open(
        pf: &PlannedFile,
        options: &VcfIngestOptions,
        profile: StorageProfile,
        notes: &'g Arc<IngestNotes>,
        genome: Option<&'g ReferenceGenome>,
        contigs: &ContigRegistry,
    ) -> Result<Self, CoreError> {
        let mut source = VariantSource::open_in_regions(&pf.path, &options.regions)?;
        if options.strip_cohort_info {
            source.drop_other_info();
        }
        if !source.header.sample_names().iter().eq(&pf.sample_names) {
            return Err(with_ctx(
                &pf.path,
                CoreError::Codec(
                    "sample names changed between header inspection and wave ingest".to_owned(),
                ),
            ));
        }
        let header = HeaderInfo::new(&source.header);
        let n = pf.sample_names.len();
        let opts = VcfIngestOptions {
            storage_profile: profile,
            notes: Arc::clone(notes),
            ..options.clone()
        };
        let aligner = genome
            .map(|g| Aligner::new(g, notes))
            .transpose()
            .map_err(|e| with_ctx(&pf.path, e))?;
        let capsules = pf
            .callsets_meta
            .iter()
            .map(|m| {
                let mut prov = pf.base_provenance.clone();
                prov.sample_name.clone_from(&m.sample_name);
                let mut d = WarpCapsuleData::new(m.callset_id, m.subject, m.modality, opts.mode);
                (d.catalog_epoch, d.partition, d.header_template_sha256) =
                    (opts.catalog_epoch, m.partition, m.header_template_sha256);
                (d.provenance, d.keeps_phase_sets) = (prov, pf.keeps_phase_sets);
                (m.sample_name.clone(), d)
            })
            .collect();
        Ok(Self {
            path: pf.path.clone(),
            source,
            aligner,
            batch_buf: LineBatch::default(),
            clipper: RegionClipper::default(),
            lookahead: VecDeque::new(),
            eof: false,
            header,
            options: opts,
            callsets_meta: pf.callsets_meta.clone(),
            local_contigs: contigs.clone(),
            state: IngestStreamState::default(),
            sites: SiteIndex::default(),
            capsules,
            buffers: (0..n).map(|_| SampleChunkBuffer::default()).collect(),
            runs: vec![CallabilityRun::default(); n], // bridge = false
        })
    }

    fn refill_if_empty(&mut self) -> Result<bool, CoreError> {
        while self.lookahead.is_empty() && !self.eof {
            let got = if let Some(a) = &mut self.aligner {
                a.next_batch(&mut self.source, &mut self.batch_buf)
            } else {
                self.source.next_batch(&mut self.batch_buf)
            }
            .map_err(|e| with_ctx(&self.path, e))?;
            if !got {
                self.eof = true;
                if !self.options.regions.is_empty() {
                    let mut tail = Vec::new();
                    self.clipper.finish(&mut tail);
                    self.lookahead.extend(tail);
                }
                return Ok(!self.lookahead.is_empty());
            }
            let lines = self
                .batch_buf
                .take_lines()
                .map_err(|e| with_ctx(&self.path, e))?;
            if self.options.regions.is_empty() {
                self.lookahead.extend(lines);
            } else {
                let mut emitted = Vec::new();
                for line in lines {
                    self.clipper.push_line(
                        line.number,
                        &line.text,
                        line.columns,
                        &self.options.regions,
                        &mut emitted,
                    );
                }
                self.lookahead.extend(emitted);
            }
        }
        Ok(!self.lookahead.is_empty())
    }

    pub(super) fn finish_sha256(&mut self) -> Result<Option<String>, CoreError> {
        if !self.options.regions.is_empty() {
            return Ok(None);
        }
        self.source
            .finish_sha256()
            .map_err(|e| with_ctx(&self.path, e))
    }

    fn peek_front(
        &self,
        contigs: &mut ContigRegistry,
    ) -> Result<Option<(ContigId, u32)>, CoreError> {
        let Some(front) = self.lookahead.front() else {
            return Ok(None);
        };
        peek_line_window(&front.text, contigs)
            .map(Some)
            .map_err(|e| with_ctx(&self.path, e))
    }

    fn drain_and_process(
        &mut self,
        (target, cutoff): (ContigId, u32),
        cfg: SweepConfig<'_>,
        held_parts: &mut [HeldParts],
    ) -> Result<(Vec<SampleChunkOut>, usize), CoreError> {
        let (mut drained, mut max_reach) = (Vec::new(), 0_u64);
        while self.refill_if_empty()? {
            let Some(front) = self.lookahead.front() else {
                break;
            };
            let Some((contig, win_idx)) = peek_line_window_ro(&front.text, &self.local_contigs)
            else {
                break;
            };
            let reach = line_reach(&front.text);
            let within = !drained.is_empty() && reach.is_some_and(|(p, _)| p <= max_reach);
            if contig != target || (win_idx >= cutoff && !within) {
                break;
            }
            if let Some(line) = self.lookahead.pop_front() {
                max_reach = reach.map_or(max_reach, |(_, r)| max_reach.max(r));
                drained.push(line);
            }
        }
        if drained.is_empty() {
            return Ok((Vec::new(), 0));
        }
        let line_count = drained.len();
        let ctx = LineContext {
            options: &self.options,
            header: &self.header,
            unit: self.source.unit(),
            list_cells: false,
            list_sites: false,
            list_reads: false,
        };
        let mut parsed = parse_batch(&drained, ctx, &mut self.state, &mut self.local_contigs)
            .map_err(|e| with_ctx(&self.path, e))?;
        let own_facts = collect_own_facts(
            &mut parsed,
            &self.callsets_meta,
            self.options.storage_profile.is_locus_only(),
        );
        self.sites.add_lines(&parsed);
        process_batch(
            &parsed,
            ctx,
            cfg.collapse_hom_ref,
            &mut self.capsules,
            &mut self.runs,
        )
        .map_err(|e| with_ctx(&self.path, e))?;
        let min_dp = self.options.min_dp;
        let min_witness_ad = self.options.effective_min_witness_ad();
        let mut outs = Vec::with_capacity(self.capsules.len());
        for (((_, cap), buf), part) in self
            .capsules
            .iter_mut()
            .zip(&mut self.buffers)
            .zip(held_parts)
        {
            outs.push(
                drain_sample_chunk(
                    cap,
                    buf,
                    part,
                    min_dp,
                    min_witness_ad,
                    cfg.cryptor,
                    cfg.raw_sections,
                    cfg.skip_sealing,
                )
                .map_err(|e| with_ctx(&self.path, e))?,
            );
        }
        for (sample_idx, window, fact) in own_facts {
            if let Some((_, _, _, facts)) = outs.get_mut(sample_idx) {
                facts.push((window, fact));
            }
        }
        self.runs.iter_mut().for_each(CallabilityRun::stop);
        Ok((outs, line_count))
    }
}

/// Builds a header-appearance contig rank map across `wave`, keeping first-seen order.
pub(super) fn build_contig_rank(wave: &[PlannedFile]) -> HashMap<ContigId, usize> {
    let mut rank = HashMap::new();
    for pf in wave {
        for &cid in &pf.contig_order {
            let next = rank.len();
            rank.entry(cid).or_insert(next);
        }
    }
    rank
}

fn sweep_key(
    (contig, win_idx): (ContigId, u32),
    contig_rank: &HashMap<ContigId, usize>,
) -> (usize, u16, u32) {
    let rank = contig_rank.get(&contig).copied().unwrap_or(usize::MAX);
    (rank, contig.0, win_idx)
}

type WindowKey = (ContigId, u32);
type Fronts = Vec<Option<WindowKey>>;

fn pick_next_step(
    cursors: &mut [FileCursor<'_>],
    contigs: &mut ContigRegistry,
    contig_rank: &HashMap<ContigId, usize>,
) -> Result<Option<(WindowKey, Fronts)>, CoreError> {
    cursors
        .par_iter_mut()
        .try_for_each(|c| c.refill_if_empty().map(|_| ()))?;
    let mut fronts = Vec::with_capacity(cursors.len());
    let mut min_choice = None;
    for c in &*cursors {
        let front = c.peek_front(contigs)?;
        if let Some(k) = front {
            let rk = sweep_key(k, contig_rank);
            if min_choice.is_none_or(|(best, _)| rk < best) {
                min_choice = Some((rk, k));
            }
        }
        fronts.push(front);
    }
    Ok(min_choice.map(|(_, min_key)| (min_key, fronts)))
}

/// Windows of the first step, as if the input were genomes. [`adjust_chunk_windows`] then follows the
/// records, but it does not enlarge the steps of genomes.
pub(super) fn first_chunk_windows(samples: usize) -> u32 {
    let records = samples.max(1).saturating_mul(RECORDS_PER_WINDOW);
    u32::try_from(MIN_MULTI_OPEN_RECORDS / records)
        .unwrap_or(MAX_MULTI_CHUNK_WINDOWS)
        .clamp(MIN_MULTI_CHUNK_WINDOWS, MAX_MULTI_CHUNK_WINDOWS)
}

fn adjust_chunk_windows(
    chunk_windows: u32,
    open_records: usize,
    step_lines: usize,
    active: usize,
    cfg: SweepConfig<'_>,
) -> u32 {
    let denom = active
        .saturating_mul(usize::try_from(chunk_windows).unwrap_or(1))
        .max(1);
    let avg_per_win = step_lines / denom;
    let load = open_records.max(step_lines);
    if load > cfg.max_open_records || avg_per_win > 512 {
        (chunk_windows / 2).max(MIN_MULTI_CHUNK_WINDOWS)
    } else if avg_per_win < 32 && load.saturating_mul(2) <= cfg.max_open_records {
        chunk_windows.saturating_mul(2).min(MAX_MULTI_CHUNK_WINDOWS)
    } else {
        chunk_windows
    }
}

pub(super) fn sweep_wave<F: FnMut(WindowFactChunk) -> Result<(), CoreError>>(
    cursors: &mut [FileCursor<'_>],
    held: &mut HeldCapsules,
    contigs: &mut ContigRegistry,
    contig_rank: &HashMap<ContigId, usize>,
    cfg: SweepConfig<'_>,
    on_chunk: &mut F,
) -> Result<SweepTotals, CoreError> {
    let mut spill: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>> = BTreeMap::new();
    let mut wave_sites: Vec<CohortVariantSite> = Vec::new();
    let mut prev_ctg: Option<ContigId> = None;
    let mut chunk_windows = cfg.initial_chunk_windows;
    let (mut chunks, mut records, mut blocks) = (0_usize, 0_usize, 0_usize);
    while let Some(((min_ctg, min_win), fronts)) = pick_next_step(cursors, contigs, contig_rank)? {
        if let Some(prev) = prev_ctg
            && prev != min_ctg
            && !fronts.iter().any(|f| f.is_some_and(|(c, _)| c == prev))
        {
            let earlier = spill
                .extract_if(.., |&(_, w), _| w.contig == prev)
                .collect();
            let open = OpenFacts {
                earlier,
                ..OpenFacts::default()
            };
            emit_open(open, (0, 0), &mut chunks, on_chunk)?;
            // #65.2: Flush & parallel-merge per-cursor SiteIndex once per finished contig.
            flush_cursor_sites(cursors, &mut wave_sites);
        }
        prev_ctg = Some(min_ctg);
        let cutoff = min_win.saturating_add(chunk_windows);
        let shared_len = contigs.len();
        for c in &mut *cursors {
            if c.local_contigs.len() != shared_len {
                c.local_contigs = contigs.clone();
            }
        }
        let (mut rest, mut slices) = (held.parts_mut(), Vec::with_capacity(cursors.len()));
        for c in &*cursors {
            let (h, t) = rest
                .split_at_mut_checked(c.capsules.len())
                .ok_or_else(|| CoreError::Storage("held capsule partition mismatch".to_owned()))?;
            slices.push(h);
            rest = t;
        }
        let outs: Vec<(Vec<SampleChunkOut>, usize)> = cursors
            .par_iter_mut()
            .zip(slices)
            .map(|(c, p)| c.drain_and_process((min_ctg, cutoff), cfg, p))
            .collect::<Result<_, _>>()?;
        held.bound_memory()?;
        let (mut r_ct, mut b_ct, mut step_lines, mut active, mut samples) =
            (0_usize, 0_usize, 0_usize, 0_usize, Vec::new());
        for (file_outs, n_lines) in outs {
            step_lines = step_lines.saturating_add(n_lines);
            if n_lines > 0 {
                active = active.saturating_add(1);
            }
            for (stripe, r, b, facts) in file_outs {
                (r_ct, b_ct) = (r_ct.saturating_add(r), b_ct.saturating_add(b));
                if !facts.is_empty() {
                    samples.push((stripe, facts));
                }
            }
        }
        let open_records = r_ct.saturating_add(b_ct);
        chunk_windows = adjust_chunk_windows(chunk_windows, open_records, step_lines, active, cfg);
        (records, blocks) = (records.saturating_add(r_ct), blocks.saturating_add(b_ct));
        let mut open = OpenFacts::new(samples);
        for (key, mut facts) in open.split_off(|w| w.contig == min_ctg && w.window_idx >= cutoff) {
            let earlier = spill.entry(key).or_default();
            settle_ploidy(earlier, &mut facts);
            earlier.append(&mut facts);
        }
        open.earlier = spill
            .extract_if(.., |&(_, w), _| {
                w.contig == min_ctg && w.window_idx < cutoff
            })
            .collect();
        emit_open(open, (r_ct, b_ct), &mut chunks, on_chunk)?;
        let retained: usize = cursors.iter().map(|c| c.sites.len()).sum();
        if retained >= MAX_RETAINED_SITES {
            flush_cursor_sites(cursors, &mut wave_sites);
            wave_sites = dedup_sites(wave_sites);
        }
    }
    let open = OpenFacts {
        earlier: spill,
        ..OpenFacts::default()
    };
    emit_open(open, (0, 0), &mut chunks, on_chunk)?;
    flush_cursor_sites(cursors, &mut wave_sites);
    wave_sites = dedup_sites(wave_sites);
    Ok(SweepTotals {
        chunks_emitted: chunks,
        total_records: records,
        total_ref_blocks: blocks,
        unique_sites: wave_sites,
    })
}

fn flush_cursor_sites(cursors: &mut [FileCursor<'_>], wave_sites: &mut Vec<CohortVariantSite>) {
    let indices: Vec<SiteIndex> = cursors
        .iter_mut()
        .map(|c| std::mem::take(&mut c.sites))
        .collect();
    wave_sites.extend(merge_site_indices_parallel(indices));
}

fn emit_open<F: FnMut(WindowFactChunk) -> Result<(), CoreError>>(
    open: OpenFacts,
    (record_count, ref_block_count): (usize, usize),
    chunks: &mut usize,
    on_chunk: &mut F,
) -> Result<(), CoreError> {
    let windows: BTreeSet<WindowId> = open.keys().map(|&(_, w)| w).collect();
    if windows.is_empty() && record_count == 0 && ref_block_count == 0 {
        return Ok(());
    }
    let chunk = WindowFactChunk {
        chunk_index: *chunks,
        windows: windows.into_iter().collect(),
        facts_by_stripe_window: BTreeMap::new(),
        columns_by_stripe_window: BTreeMap::new(),
        record_count,
        ref_block_count,
        callsets_meta: None,
    };
    for finished in finish_chunks(vec![ParsedChunk { chunk, open }]) {
        *chunks = chunks.saturating_add(1);
        on_chunk(finished)?;
    }
    Ok(())
}

fn parse_chrom_pos(line: &str) -> Option<(&str, u32)> {
    let mut cols = line.splitn(3, '\t');
    let chrom = cols.next().filter(|c| !c.is_empty() && !c.contains(' '))?;
    let pos = cols.next()?.parse::<u32>().ok()?.checked_sub(1)?;
    Some((chrom, pos))
}

fn peek_line_window(
    line: &str,
    contigs: &mut ContigRegistry,
) -> Result<(ContigId, u32), CoreError> {
    let Some((chrom, pos)) = parse_chrom_pos(line) else {
        return Ok((ContigId(0), 0));
    };
    let win = WindowId::from_linear_pos(contigs.register(chrom)?, pos).0;
    Ok((win.contig, win.window_idx))
}

fn peek_line_window_ro(line: &str, contigs: &ContigRegistry) -> Option<(ContigId, u32)> {
    let Some((chrom, pos)) = parse_chrom_pos(line) else {
        return Some((ContigId(0), 0));
    };
    let win = WindowId::from_linear_pos(contigs.id_of(chrom)?, pos).0;
    Some((win.contig, win.window_idx))
}

fn line_reach(line: &str) -> Option<(u64, u64)> {
    let mut cols = line.split('\t');
    let _chrom = cols.next()?;
    let pos: u64 = cols.next()?.parse().ok()?;
    let reference = cols.nth(1)?.len();
    let longest = cols.next()?.split(',').map(str::len).max()?;
    let shared = u64::try_from(reference.min(longest)).ok()?;
    Some((pos, pos.saturating_add(shared.saturating_sub(1))))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sweep_key_orders_by_header_rank_then_fallback_contig_id() {
        let mut rank = HashMap::new();
        rank.insert(ContigId(25), 0); // chrM first
        rank.insert(ContigId(19), 1); // lexicographic chr19 before chr2
        rank.insert(ContigId(2), 2);
        assert!(sweep_key((ContigId(25), 5), &rank) < sweep_key((ContigId(19), 0), &rank));
        assert!(sweep_key((ContigId(19), 9), &rank) < sweep_key((ContigId(2), 0), &rank));
        // Undeclared contigs fall after ranked contigs, ordered by ContigId.
        assert!(sweep_key((ContigId(2), 99), &rank) < sweep_key((ContigId(1), 0), &rank));
        assert!(sweep_key((ContigId(1), 5), &rank) < sweep_key((ContigId(3), 0), &rank));
    }

    #[test]
    fn the_first_step_of_genomes_holds_few_records_but_many_windows_of_few_files() {
        // One window per record and sample would be 250 windows of 256 files: 8 million records.
        assert_eq!(first_chunk_windows(256), 1);
        assert_eq!(first_chunk_windows(3), 166);
        assert_eq!(first_chunk_windows(1), MAX_MULTI_CHUNK_WINDOWS);
        assert_eq!(first_chunk_windows(0), MAX_MULTI_CHUNK_WINDOWS);
        assert_eq!(first_chunk_windows(usize::MAX), MIN_MULTI_CHUNK_WINDOWS);
    }

    #[test]
    fn adjust_chunk_windows_uses_actual_sample_records_and_batches_sparse_waves() {
        let cfg = SweepConfig {
            collapse_hom_ref: true,
            cryptor: None,
            raw_sections: false,
            skip_sealing: false,
            initial_chunk_windows: 64,
            max_open_records: 600_000,
        };
        // 256 single-sample exome files draining 20 lines each = 5,120 total lines/records.
        // Previously `5_120 * 256 = 1_310_720 > 600_000` halved chunk_windows down to 1.
        let mut cw = cfg.initial_chunk_windows;
        for _ in 0..8 {
            cw = adjust_chunk_windows(cw, 5_120, 5_120, 256, cfg);
        }
        assert!(
            cw >= 128,
            "sparse 256-file wave should batch >= 128 windows, got {cw}"
        );
        // Dense step exceeding `max_open_records` still shrinks promptly.
        assert_eq!(adjust_chunk_windows(64, 700_000, 700_000, 256, cfg), 32);
    }
}
