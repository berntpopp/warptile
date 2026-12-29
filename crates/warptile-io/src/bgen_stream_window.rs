//! Shared streaming columnar 64-kb window builder for `BGEN v1.2` and `PLINK 2` `PGEN`
//! ingestion (`< 1 GiB` RAM, no `64M` call cap, 64x64 SWAR missingness transpose).

use std::collections::BTreeMap;
use std::path::PathBuf;

use rayon::prelude::*;
use warptile_capsule::{HeaderTemplateStore, WarpCapsuleData, WarpCapsuleWriter};
use warptile_catalog::{
    BandFact, CallColumn, Carrier, Carriers, ColumnarWindow, Fact, PloidyFact, SharedFact,
};
use warptile_codec::bitmap_from_u16s;
use warptile_core::bits::set_bit;
use warptile_core::{
    AlleleUidHashSet, CallabilityBand, CallsetId, CoreError, EnvelopeCryptor, GlobalSubjectId,
    LocalSubjectId, PartitionKind, PloidyException, SexKaryotype, SubjectStripeId, WindowId,
};

use crate::bgen_ingest::{ImputedAllele, bgen_genotype_call, init_capsules};
use crate::bgen_stream::{
    add_deletion_stars, build_coverage_positions, coverage_facts, coverage_runs, run_over_slice,
    synthetic_imputed_header, update_ploidy_run,
};
use crate::bgen_write::push_imputed_call;
use crate::vcf_export::CohortVariantSite;
use crate::vcf_ingest::held_capsules::HeldCapsules;
use crate::vcf_ingest::sample_slots::SampleSlots;
use crate::vcf_ingest::swar_transpose::transpose_rows_to_cols;
use crate::vcf_ingest::{AlleleDosages, StreamedCallsetMeta, VcfIngestOptions};

/// Maximum held capsule chunk bytes in RAM before spilling to disk (`128 MiB`).
const MAX_HELD_CAPSULE_BYTES: usize = 128 * 1024 * 1024;
/// Maximum open ALT carrier records before sealing open capsules to disk.
const MAX_OPEN_CARRIERS: usize = 2_000_000;

/// One flushed 64-kb window chunk from streaming BGEN or PGEN ingestion.
pub struct StreamedImputedChunk {
    /// Monotonic 0-based chunk ordinal.
    pub chunk_index: usize,
    /// Genomic window(s) finalized in this chunk.
    pub windows: Vec<WindowId>,
    /// Per-stripe columnar genotype windows ready for `BulkWindowIngestSession`.
    pub columns_by_stripe_window: BTreeMap<(SubjectStripeId, WindowId), ColumnarWindow>,
    /// Any cross-window spillover facts (e.g., spanning deletions crossing into completed windows).
    pub facts_by_stripe_window: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>,
    /// Variant sites discovered in this chunk.
    pub sites: Vec<CohortVariantSite>,
    /// Sparse-residual allele dosages sorted by `(window, pos, allele)` ready for `WDOS`.
    pub allele_dosages: Vec<AlleleDosages>,
    /// Number of ALT genotype records emitted in this chunk.
    pub record_count: usize,
    /// Number of callability runs emitted in this chunk.
    pub ref_block_count: usize,
    /// Callset metadata emitted once on chunk 0.
    pub callsets_meta: Option<Vec<StreamedCallsetMeta>>,
}

/// Running imputation quality and throughput summary accumulated in `O(1)` memory.
#[derive(Debug, Clone, Copy, Default)]
pub struct ImputedStreamStats {
    /// Total variants ingested.
    pub variant_count: u64,
    /// Total uncertain calls with `|ds - hardcall| >= 0.01`.
    pub residual_count: u64,
    /// Mean `MaCH` `INFO` (`R^2`) across polymorphic diploid sites.
    pub mean_mach_r2: Option<f64>,
    /// Minimum `MaCH` `INFO` (`R^2`) across polymorphic diploid sites.
    pub min_mach_r2: Option<f64>,
    /// Number of chunks emitted to the caller callback.
    pub chunks_emitted: usize,
    /// Total ALT records emitted.
    pub total_records: usize,
    /// Total callability runs emitted.
    pub total_ref_blocks: usize,
}

/// Final summary returned after streaming a BGEN or PGEN dataset completes.
pub struct StreamedImputedOutput {
    /// Callset descriptors for all samples in column order.
    pub callsets_meta: Vec<StreamedCallsetMeta>,
    /// Per-sample sex karyotypes inferred from `.sample` / `.psam` / `.fam`.
    pub sample_karyotypes: Vec<SexKaryotype>,
    /// Running `MaCH` `R^2` and throughput stats.
    pub stats: ImputedStreamStats,
}

/// One resolved per-sample call fed into [`ImputedWindowStream::push_variant`].
#[derive(Debug, Clone, Copy)]
pub(crate) struct ResolvedSampleCall {
    pub(crate) called: bool,
    pub(crate) ploidy: u8,
    pub(crate) hard_dosage: u8,
    pub(crate) ploidy_override: Option<PloidyException>,
}

struct OpenImputedWindow {
    positions: Vec<u32>,
    seen_alleles: AlleleUidHashSet,
    columns: Vec<Vec<CallColumn>>,
    facts: Vec<Vec<Fact>>,
    /// Per-stripe open run-encoded ploidy exceptions (`local -> (copies, start, end_excl)`)
    /// bounding chrX/chrY memory to O(1) fact per subject per 64-kb window (H5).
    ploidy_runs: Vec<BTreeMap<LocalSubjectId, (u8, u32, u32)>>,
    shared: Vec<Vec<SharedFact>>,
    missing_rows: Vec<(u32, Vec<u64>)>,
    sites: Vec<CohortVariantSite>,
    allele_dosages: Vec<AlleleDosages>,
    record_count: usize,
}

impl OpenImputedWindow {
    fn new(stripe_count: usize) -> Self {
        Self {
            positions: Vec::new(),
            seen_alleles: AlleleUidHashSet::default(),
            columns: (0..stripe_count).map(|_| Vec::new()).collect(),
            facts: (0..stripe_count).map(|_| Vec::new()).collect(),
            ploidy_runs: (0..stripe_count).map(|_| BTreeMap::new()).collect(),
            shared: (0..stripe_count).map(|_| Vec::new()).collect(),
            missing_rows: Vec::new(),
            sites: Vec::new(),
            allele_dosages: Vec::new(),
            record_count: 0,
        }
    }
}

/// Streaming columnar window accumulator shared by `stream_bgen_file` and `stream_pgen_fileset`.
pub(crate) struct ImputedWindowStream {
    slots: SampleSlots,
    callsets_meta: Vec<StreamedCallsetMeta>,
    sample_karyotypes: Vec<SexKaryotype>,
    partition: warptile_core::PartitionKind,
    skip_caps: bool,
    raw_sections: bool,
    capsules: Vec<(String, WarpCapsuleData)>,
    chunk_ords: Vec<BTreeMap<warptile_core::ContigId, u16>>,
    held: HeldCapsules,
    open_windows: BTreeMap<WindowId, OpenImputedWindow>,
    spillover: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>,
    sum_r2: f64,
    count_r2: u64,
    min_r2: Option<f64>,
    stats: ImputedStreamStats,
    open_carriers: usize,
}

impl ImputedWindowStream {
    /// Initializes a streaming columnar window builder for `sample_names`.
    pub(crate) fn new(
        sample_names: &[String],
        sample_karyotypes: Vec<SexKaryotype>,
        options: &VcfIngestOptions,
        header_store: &mut HeaderTemplateStore,
        spool_dir: Option<PathBuf>,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Self, CoreError> {
        if options.partition != PartitionKind::GermlineDiploid {
            return Err(CoreError::Codec(
                "--partition somatic is not supported with --format bgen or --format pgen"
                    .to_owned(),
            ));
        }
        let header_text = synthetic_imputed_header();
        let (header_sha, _) = header_store.ingest_vcf_header(&header_text)?;

        let mut callsets_meta = Vec::with_capacity(sample_names.len());
        let mut next_sub = options.base_subject_id.0;
        for (idx, name) in sample_names.iter().enumerate() {
            let delta = u64::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
                context: "imputed sample index",
            })?;
            let callset_id = CallsetId(options.base_callset_id.0.saturating_add(delta));
            let subject = if let Some(&ov) = options.subject_overrides.get(name) {
                ov
            } else {
                let s = GlobalSubjectId(next_sub);
                next_sub = next_sub.saturating_add(1);
                s
            };
            callsets_meta.push(StreamedCallsetMeta {
                sample_name: name.clone(),
                callset_id,
                subject,
                modality: options.modality,
                partition: options.partition,
                header_template_sha256: header_sha,
            });
        }
        let subjects = callsets_meta.iter().map(|m| m.subject);
        let slots = SampleSlots::new(subjects, options.modality)?;
        let skip_caps = options.storage_profile.is_locus_only();
        if let Some(c) = cryptor
            && !skip_caps
        {
            let subs: Vec<GlobalSubjectId> = callsets_meta.iter().map(|m| m.subject).collect();
            let _ = c.provision_subjects_batch(&subs)?;
        }
        let raw_sections = cryptor.is_none() && sample_names.len() > 16;
        let (capsules, chunk_ords, held_n) = if skip_caps {
            (Vec::new(), Vec::new(), 0)
        } else {
            let caps = init_capsules(sample_names, header_sha, options)?;
            let ords = vec![BTreeMap::new(); sample_names.len()];
            (caps, ords, sample_names.len())
        };
        let held = HeldCapsules::new(held_n, spool_dir, MAX_HELD_CAPSULE_BYTES, raw_sections);
        Ok(Self {
            slots,
            callsets_meta,
            sample_karyotypes,
            partition: options.partition,
            skip_caps,
            raw_sections,
            capsules,
            chunk_ords,
            held,
            open_windows: BTreeMap::new(),
            spillover: BTreeMap::new(),
            sum_r2: 0.0,
            count_r2: 0,
            min_r2: None,
            stats: ImputedStreamStats::default(),
            open_carriers: 0,
        })
    }

    /// Pushes one biallelic variant's resolved per-sample calls into the columnar window builder,
    /// flushing completed earlier windows through `on_chunk` to keep RAM strictly bounded.
    #[allow(clippy::too_many_arguments, clippy::too_many_lines)]
    pub(crate) fn push_variant<F: FnMut(StreamedImputedChunk) -> Result<(), CoreError>>(
        &mut self,
        (site, coalesce_ploidy_gaps): (CohortVariantSite, bool),
        allele: &ImputedAllele,
        calls: &[ResolvedSampleCall],
        diffs: Vec<(u32, i32)>,
        variant_residuals: u64,
        mach_r2: Option<f64>,
        cryptor: Option<&dyn EnvelopeCryptor>,
        on_chunk: &mut F,
    ) -> Result<(), CoreError> {
        let contig = site.contig;
        let norm_pos = site.pos_0based;
        let uid = site.allele_uid;
        let (window, _) = WindowId::from_linear_pos(contig, norm_pos);

        let to_flush: Vec<WindowId> = self
            .open_windows
            .keys()
            .copied()
            .filter(|w| {
                w.contig != window.contig || w.window_idx.saturating_add(1) < window.window_idx
            })
            .collect();
        for win in to_flush {
            self.flush_window(win, cryptor, on_chunk)?;
        }

        let stripe_count = self.slots.stripes.len();
        let n_words = self.slots.count().div_ceil(64);
        let mut stripe_carriers: Vec<Vec<Carrier>> =
            (0..stripe_count).map(|_| Vec::new()).collect();
        let mut missing_row: Vec<u64> = Vec::new();
        let mut variant_records = 0_usize;
        let mut capsule_items_added = 0_usize;

        let open = self
            .open_windows
            .entry(window)
            .or_insert_with(|| OpenImputedWindow::new(stripe_count));

        for (s_idx, call) in calls.iter().enumerate() {
            let sample_u32 = u32::try_from(s_idx).unwrap_or(u32::MAX);
            if !call.called || call.ploidy == 0 {
                if missing_row.is_empty() {
                    missing_row.resize(n_words, 0);
                }
                set_bit(&mut missing_row, sample_u32);
            } else if let Some((stripe_idx, local)) = self.slots.get(sample_u32) {
                if call.hard_dosage > 0 {
                    let two_copies = call.ploidy >= 2 && call.hard_dosage >= 2;
                    let is_hom = call.ploidy == 1 || call.hard_dosage >= 2;
                    if let Some(list) = stripe_carriers.get_mut(stripe_idx) {
                        list.push(Carrier::new(local, two_copies, is_hom, false));
                    }
                    variant_records = variant_records.saturating_add(1);
                }
                let end_pos = norm_pos.saturating_add(1);
                if let (Some(runs), Some(fvec), Some(subject)) = (
                    open.ploidy_runs.get_mut(stripe_idx),
                    open.facts.get_mut(stripe_idx),
                    self.slots.subject(sample_u32),
                ) {
                    update_ploidy_run(
                        runs,
                        fvec,
                        (subject, local, self.slots.modality),
                        (norm_pos, end_pos, call.ploidy_override),
                        coalesce_ploidy_gaps,
                    );
                }
            }

            if !self.skip_caps
                && (call.called || call.ploidy > 0)
                && let Some((_, cap)) = self.capsules.get_mut(s_idx)
            {
                let before = cap.records.len().saturating_add(cap.ref_blocks.len());
                let gt = bgen_genotype_call(call.called, call.ploidy, call.hard_dosage);
                push_imputed_call(
                    cap,
                    allele,
                    contig,
                    norm_pos,
                    self.partition,
                    gt,
                    call.ploidy_override,
                );
                let after = cap.records.len().saturating_add(cap.ref_blocks.len());
                capsule_items_added =
                    capsule_items_added.saturating_add(after.saturating_sub(before));
            }
        }

        let del_span = if site.ref_bases.len() > 1 && site.alt_bases.len() < site.ref_bases.len() {
            let start = norm_pos.saturating_add(1);
            let ref_len = u32::try_from(site.ref_bases.len()).unwrap_or(u32::MAX);
            let end = norm_pos.saturating_add(ref_len);
            (start < end).then_some((start, end))
        } else {
            None
        };

        let is_new_allele = open.seen_alleles.insert(uid);
        open.positions.push(norm_pos);
        open.missing_rows.push((norm_pos, missing_row));
        open.record_count = open.record_count.saturating_add(variant_records);
        self.open_carriers = self
            .open_carriers
            .saturating_add(capsule_items_added.max(variant_records));

        for (stripe_idx, mut list) in stripe_carriers.into_iter().enumerate() {
            if list.is_empty() {
                continue;
            }
            if !self.slots.ascending {
                list.sort_unstable_by_key(|c| c.local().0);
            }
            if let Some((del_start, del_end)) = del_span {
                let stripe = self
                    .slots
                    .stripes
                    .get(stripe_idx)
                    .copied()
                    .unwrap_or(SubjectStripeId(0));
                add_deletion_stars(
                    (contig, window, uid),
                    (del_start, del_end),
                    (stripe, self.slots.modality),
                    &list,
                    open.shared.get_mut(stripe_idx),
                    &mut self.spillover,
                )?;
            }
            if is_new_allele && let Some(cols) = open.columns.get_mut(stripe_idx) {
                cols.push(CallColumn {
                    allele_uid: uid,
                    pass: true,
                    carriers: Carriers::List(list),
                });
            }
        }

        open.sites.push(site);
        open.allele_dosages.push(AlleleDosages {
            window,
            pos: norm_pos,
            allele: uid,
            is_thousandths: false,
            differences: diffs,
        });

        self.stats.variant_count = self.stats.variant_count.saturating_add(1);
        self.stats.residual_count = self.stats.residual_count.saturating_add(variant_residuals);
        if let Some(r2) = mach_r2 {
            self.sum_r2 += r2;
            self.count_r2 = self.count_r2.saturating_add(1);
            self.min_r2 = Some(self.min_r2.map_or(r2, |m| m.min(r2)));
        }

        if self.open_carriers >= MAX_OPEN_CARRIERS && !self.skip_caps {
            self.seal_open_capsules(cryptor)?;
            self.open_carriers = 0;
        }
        Ok(())
    }

    fn seal_open_capsules(
        &mut self,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<(), CoreError> {
        if self.skip_caps {
            return Ok(());
        }
        let raw_sections = self.raw_sections;
        self.capsules
            .par_iter_mut()
            .zip(self.chunk_ords.par_iter_mut())
            .zip(self.held.parts_mut().par_iter_mut())
            .try_for_each(|(((_, cap), ords), held)| {
                if cap.records.is_empty() && cap.ref_blocks.is_empty() {
                    return Ok(());
                }
                let chunks = WarpCapsuleWriter::seal_chunks_from_data(
                    cap,
                    None,
                    cryptor.is_some() || raw_sections,
                    ords,
                )?;
                for chunk in &chunks {
                    if cryptor.is_some() {
                        held.add_raw_for_encrypted(chunk)?;
                    } else {
                        held.add(chunk)?;
                    }
                }
                cap.records.clear();
                cap.ref_blocks.clear();
                cap.spanning_deletions.clear();
                cap.witnesses.clear();
                Ok(())
            })?;
        self.held.bound_memory()
    }

    #[allow(clippy::too_many_lines)]
    fn flush_window<F: FnMut(StreamedImputedChunk) -> Result<(), CoreError>>(
        &mut self,
        window: WindowId,
        cryptor: Option<&dyn EnvelopeCryptor>,
        on_chunk: &mut F,
    ) -> Result<(), CoreError> {
        let Some(open) = self.open_windows.remove(&window) else {
            return Ok(());
        };
        if !self.skip_caps {
            self.seal_open_capsules(cryptor)?;
            self.open_carriers = 0;
        }

        let (unique_positions, line_counts) = build_coverage_positions(&open.positions);
        let everywhere = run_over_slice(&unique_positions);

        let sample_count = self.slots.count();
        let mut missing_by_sample: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for slab in open.missing_rows.chunks(64) {
            if slab.iter().all(|(_, r)| r.is_empty()) {
                continue;
            }
            let row_slices: Vec<&[u64]> = slab.iter().map(|(_, r)| r.as_slice()).collect();
            transpose_rows_to_cols(&row_slices, sample_count, |sample, mut mask| {
                let entry = missing_by_sample.entry(sample).or_default();
                while mask != 0 {
                    let bit = usize::try_from(mask.trailing_zeros()).unwrap_or(0);
                    if let Some(&(pos, _)) = slab.get(bit) {
                        entry.push(pos);
                    }
                    mask &= mask.wrapping_sub(1);
                }
            });
        }

        let stripe_count = self.slots.stripes.len();
        let mut whole_by_stripe: Vec<Vec<u16>> = (0..stripe_count).map(|_| Vec::new()).collect();
        let mut stripe_facts = open.facts;
        for ((stripe, runs), fvec) in self
            .slots
            .stripes
            .iter()
            .zip(open.ploidy_runs)
            .zip(stripe_facts.iter_mut())
        {
            for (local, (copies, start_0based, end_0based_excl)) in runs {
                fvec.push(Fact::Ploidy(PloidyFact {
                    subject: GlobalSubjectId::from_stripe_and_local(*stripe, local),
                    modality: self.slots.modality,
                    start_0based,
                    end_0based_excl,
                    copies,
                }));
            }
        }
        let stripe_shared = open.shared;
        let mut ref_block_count = 0_usize;

        for sample_u32 in (0_u32..).take(sample_count) {
            let Some((stripe_idx, local)) = self.slots.get(sample_u32) else {
                continue;
            };
            if let Some(mut missing_pos) = missing_by_sample.remove(&sample_u32) {
                missing_pos.sort_unstable();
                let runs = coverage_runs(&unique_positions, &line_counts, &missing_pos);
                ref_block_count = ref_block_count.saturating_add(runs.len());
                if let (Some(subject), Some(fvec)) = (
                    self.slots.subject(sample_u32),
                    stripe_facts.get_mut(stripe_idx),
                ) {
                    for (start, end) in runs {
                        fvec.push(Fact::Run(BandFact {
                            subject,
                            modality: self.slots.modality,
                            start_0based: start,
                            end_0based_excl: end,
                            band: CallabilityBand::Band3HighPass,
                        }));
                    }
                }
            } else if let Some(ids) = whole_by_stripe.get_mut(stripe_idx) {
                ids.push(local.0);
                ref_block_count = ref_block_count.saturating_add(usize::from(everywhere.is_some()));
            }
        }

        let mut columns_by_stripe_window = BTreeMap::new();
        for (((stripe, cols), (mut facts, mut shared)), whole_ids) in self
            .slots
            .stripes
            .iter()
            .zip(open.columns)
            .zip(stripe_facts.into_iter().zip(stripe_shared))
            .zip(whole_by_stripe)
        {
            if let Some(spilled) = self.spillover.remove(&(*stripe, window)) {
                facts.extend(spilled);
            }
            if let Some((start, end)) = everywhere
                && !whole_ids.is_empty()
            {
                let any = GlobalSubjectId::from_stripe_and_local(*stripe, LocalSubjectId(0));
                shared.push(SharedFact {
                    fact: Fact::Run(BandFact {
                        subject: any,
                        modality: self.slots.modality,
                        start_0based: start,
                        end_0based_excl: end,
                        band: CallabilityBand::Band3HighPass,
                    }),
                    subjects: bitmap_from_u16s(&whole_ids),
                });
            }
            let has_runs = facts.iter().any(|f| matches!(f, Fact::Run(_)))
                || shared.iter().any(|s| matches!(s.fact, Fact::Run(_)));
            if has_runs {
                facts.extend(coverage_facts(
                    &unique_positions,
                    *stripe,
                    self.slots.modality,
                ));
            }
            if !cols.is_empty() || !facts.is_empty() || !shared.is_empty() {
                columns_by_stripe_window.insert(
                    (*stripe, window),
                    ColumnarWindow {
                        modality: self.slots.modality,
                        columns: cols,
                        shared,
                        facts,
                    },
                );
            }
        }

        let mut allele_dosages = open.allele_dosages;
        allele_dosages.sort_by_key(|a| (a.window, a.pos, a.allele));
        let chunk_index = self.stats.chunks_emitted;
        self.stats.chunks_emitted = self.stats.chunks_emitted.saturating_add(1);
        self.stats.total_records = self.stats.total_records.saturating_add(open.record_count);
        self.stats.total_ref_blocks = self.stats.total_ref_blocks.saturating_add(ref_block_count);

        on_chunk(StreamedImputedChunk {
            chunk_index,
            windows: vec![window],
            columns_by_stripe_window,
            facts_by_stripe_window: BTreeMap::new(),
            sites: open.sites,
            allele_dosages,
            record_count: open.record_count,
            ref_block_count,
            callsets_meta: (chunk_index == 0).then(|| self.callsets_meta.clone()),
        })
    }

    /// Flushes all remaining open windows and spillover facts and finalizes [`HeldCapsules`].
    pub(crate) fn finish<F: FnMut(StreamedImputedChunk) -> Result<(), CoreError>>(
        mut self,
        cryptor: Option<&dyn EnvelopeCryptor>,
        on_chunk: &mut F,
    ) -> Result<(StreamedImputedOutput, HeldCapsules), CoreError> {
        let remaining: Vec<WindowId> = self.open_windows.keys().copied().collect();
        for win in remaining {
            self.flush_window(win, cryptor, on_chunk)?;
        }
        if !self.spillover.is_empty() {
            let spillover = std::mem::take(&mut self.spillover);
            let mut wins: Vec<WindowId> = spillover.keys().map(|&(_, w)| w).collect();
            wins.sort_unstable();
            wins.dedup();
            let chunk_index = self.stats.chunks_emitted;
            self.stats.chunks_emitted = self.stats.chunks_emitted.saturating_add(1);
            on_chunk(StreamedImputedChunk {
                chunk_index,
                windows: wins,
                columns_by_stripe_window: BTreeMap::new(),
                facts_by_stripe_window: spillover,
                sites: Vec::new(),
                allele_dosages: Vec::new(),
                record_count: 0,
                ref_block_count: 0,
                callsets_meta: (chunk_index == 0).then(|| self.callsets_meta.clone()),
            })?;
        }
        if !self.skip_caps {
            self.held.finish(self.capsules);
        }
        #[allow(clippy::cast_precision_loss)]
        let mean_mach_r2 = (self.count_r2 > 0).then(|| self.sum_r2 / (self.count_r2 as f64));
        self.stats.mean_mach_r2 = mean_mach_r2;
        self.stats.min_mach_r2 = self.min_r2;
        Ok((
            StreamedImputedOutput {
                callsets_meta: self.callsets_meta,
                sample_karyotypes: self.sample_karyotypes,
                stats: self.stats,
            },
            self.held,
        ))
    }
}
