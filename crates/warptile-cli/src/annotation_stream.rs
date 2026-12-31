//! Bounded-RAM streaming window join and `.wann` layer writer for `warptile annotate`.
//!
//! For sorted streams (`--vep`), flushes completed windows to compressed Zstd blocks on disk as
//! the stream advances so peak RSS stays bounded to a small sliding window rather than holding all
//! windows and uncompressed `RawBlock`s for the entire genome in RAM simultaneously.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use rayon::prelude::*;
use warptile_core::wire::WireWriter;
use warptile_core::{CoreError, WindowId};

use crate::annotation_input::{AnnotatedAllele, AnnotationInput, Interner};
use crate::annotation_layer::{
    AnnotationLayer, Effect, GeneEffect, LayerHeader, LayerWindow, find_site_with_svlen,
    magic_for_version,
};
use crate::annotation_merge::write::{
    SharedDictTracker, make_text_field, promote_shared_dicts, push_dir_entry, remap_window_text,
    rewrite_with_shared_dicts, write_streamed_layer,
};
use crate::annotation_numbers::NumberDraft;
use crate::annotation_rules::NumberRule;
use crate::annotation_text::{TextDraft, TextField, WindowText};
use crate::gene_priors::spool_tempfile_in;
use crate::store_meta_bin::ALLELES_WMETA_ZSTD_LEVEL;
use crate::store_meta_v2::find_pending_sites;
use crate::store_sites::{RegionSites, SiteBatch, SiteBlock};

/// Windows whose sites are read and compressed together.
const WINDOWS_PER_BATCH: usize = 64;
/// Number of windows kept behind the streaming watermark before flushing to disk.
const FLUSH_WINDOW_LAG: u32 = 64;
/// Active window count threshold that triggers a streaming flush.
const FLUSH_TRIGGER_WINDOWS: usize = 128;
/// Maximum uncompressed window block size (matches `store_sites::MAX_BLOCK_BYTES`).
const MAX_BLOCK_BYTES: usize = 1 << 30;

pub(crate) struct JoinTotals {
    pub sites: usize,
    pub annotated: usize,
}

pub(crate) struct StreamFinish {
    pub bytes: usize,
    pub totals: JoinTotals,
    pub retained: usize,
    pub written_windows: BTreeSet<WindowId>,
}

/// Fields of a window, which are separate until all genes of its sites are known.
struct Drafts {
    numbers: Vec<NumberDraft>,
    texts: Vec<TextDraft>,
}

/// Matches input alleles with store sites and streams compressed window blocks to disk.
pub(crate) struct StreamJoin<'a> {
    sites: RegionSites<'a>,
    known: Vec<WindowId>,
    total_sites: usize,
    rules: Vec<NumberRule>,
    n_texts: usize,
    dir: PathBuf,
    header_stub: LayerHeader,
    existing: Option<AnnotationLayer>,
    existing_windows: Vec<WindowId>,
    existing_cursor: usize,
    stream_flush: bool,
    last_flushed: Option<WindowId>,
    windows: BTreeMap<WindowId, (LayerWindow, Drafts)>,
    blocks_file: File,
    directory: WireWriter,
    trackers: Vec<SharedDictTracker>,
    written_windows: BTreeSet<WindowId>,
    annotated_count: usize,
    retained_count: usize,
}

impl<'a> StreamJoin<'a> {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        sites: RegionSites<'a>,
        dir: PathBuf,
        fields: Vec<String>,
        rules: Vec<NumberRule>,
        text_names: &[String],
        existing: Option<AnnotationLayer>,
        stream_flush: bool,
    ) -> Result<Self, CoreError> {
        let per_window_texts: Vec<TextField> = text_names
            .iter()
            .map(|n| make_text_field(n, None))
            .collect::<Result<_, _>>()?;
        let header_stub = LayerHeader {
            fields,
            rules: rules.clone(),
            text_fields: per_window_texts,
            has_united_numbers: false,
            ignores_rules: false,
            ..LayerHeader::default()
        };
        let existing_windows: Vec<WindowId> = existing
            .as_ref()
            .map_or_else(Vec::new, |l| l.windows().map(|(w, _)| w).collect());
        std::fs::create_dir_all(&dir).map_err(|e| {
            CoreError::Storage(format!("create annotations dir {}: {e}", dir.display()))
        })?;
        let blocks_file = spool_tempfile_in(&dir, "create annotation blocks file")?;
        let trackers = (0..text_names.len())
            .map(|_| SharedDictTracker::new())
            .collect();
        Ok(Self {
            known: sites.all_windows(),
            total_sites: sites.count(),
            sites,
            rules,
            n_texts: text_names.len(),
            dir,
            header_stub,
            existing,
            existing_windows,
            existing_cursor: 0,
            stream_flush,
            last_flushed: None,
            windows: BTreeMap::new(),
            blocks_file,
            directory: WireWriter::new(),
            trackers,
            written_windows: BTreeSet::new(),
            annotated_count: 0,
            retained_count: 0,
        })
    }

    pub(crate) const fn total_sites(&self) -> usize {
        self.total_sites
    }

    /// Takes alleles out of `input`, matches them to store sites, and flushes completed windows
    /// to disk when streaming in ascending window order.
    pub(crate) fn add(&mut self, input: &mut AnnotationInput) -> Result<(), CoreError> {
        let taken = std::mem::take(&mut input.windows).into_par_iter();
        let taken = taken.filter(|(id, _)| self.known.binary_search(id).is_ok());
        let work: Vec<(WindowId, Vec<AnnotatedAllele>)> = taken.collect();
        let min_incoming = work.iter().map(|(id, _)| *id).min();
        for chunk in work.chunks(WINDOWS_PER_BATCH) {
            let ids = || chunk.iter().map(|(id, _)| *id);
            let (Some(first), Some(last)) = (ids().next(), ids().next_back()) else {
                continue;
            };
            if let Some(flushed) = self.last_flushed
                && first <= flushed
            {
                return Err(CoreError::Codec(
                    "VEP output arrived out of genomic window order after streaming flush"
                        .to_owned(),
                ));
            }
            let batch = self.sites.read(first, last)?;
            let matched: Vec<(SiteBlock, Vec<(usize, &AnnotatedAllele)>)> = chunk
                .par_iter()
                .map(|(id, alleles)| {
                    let mut block = batch.window(*id)?;
                    if matches!(batch, SiteBatch::Loaded(_)) {
                        block = SiteBlock::for_storage(&block.sites()?)?;
                    }
                    let labels = block.labels()?;
                    let found = alleles
                        .iter()
                        .flat_map(|a| {
                            let (reference, alt) = (&a.ref_bases, &a.alt_bases);
                            let key = (a.pos_0based, &reference[..], &alt[..], a.span);
                            find_pending_sites(&labels, key, a.svlen).map(move |site| (site, a))
                        })
                        .collect();
                    drop(labels);
                    Ok((block, found))
                })
                .collect::<Result<_, CoreError>>()?;
            for (id, (sites, found)) in ids().zip(matched) {
                if found.is_empty() {
                    continue;
                }
                let count = sites.count();
                let (window, drafts) = self.windows.entry(id).or_insert_with(|| {
                    let window = LayerWindow {
                        sites,
                        rows: vec![None; count],
                        numbers: Vec::new(),
                        text: WindowText::default(),
                    };
                    let texts = std::iter::repeat_with(TextDraft::default);
                    let drafts = Drafts {
                        numbers: self.rules.iter().map(|r| NumberDraft::new(*r)).collect(),
                        texts: texts.take(self.n_texts).collect(),
                    };
                    (window, drafts)
                });
                for (site, allele) in found {
                    add_numbers(&mut drafts.numbers, window, site, allele);
                    set_effects(window, site, allele, &mut input.effects)?;
                    for text in &allele.texts {
                        if let Some(draft) = drafts.texts.get_mut(text.field) {
                            draft.add(site, text.gene, Arc::clone(&text.value))?;
                        }
                    }
                }
            }
        }
        work.into_par_iter().for_each(drop);
        if self.stream_flush
            && self.windows.len() >= FLUSH_TRIGGER_WINDOWS
            && let Some(min_w) = min_incoming
        {
            let cutoff = WindowId {
                contig: min_w.contig,
                window_idx: min_w.window_idx.saturating_sub(FLUSH_WINDOW_LAG),
            };
            self.flush_up_to(Some(cutoff), &mut input.effects)?;
        }
        Ok(())
    }

    /// Flushes all remaining windows and atomically writes the final `.wann` layer to `target_path`.
    pub(crate) fn finish_and_write(
        mut self,
        target_path: &Path,
        header: &mut LayerHeader,
        effects: &mut Interner<Effect>,
    ) -> Result<StreamFinish, CoreError> {
        self.flush_up_to(None, effects)?;
        header.effects.clone_from(&effects.values);
        let totals = JoinTotals {
            sites: self.total_sites,
            annotated: self.annotated_count,
        };
        if totals.annotated == 0 {
            return Ok(StreamFinish {
                bytes: 0,
                totals,
                retained: self.retained_count,
                written_windows: self.written_windows,
            });
        }
        let per_window_texts = self.header_stub.text_fields.clone();
        let gf = header.detach_gene_fields();
        header.text_fields.clone_from(&per_window_texts);
        header.set_gene_fields(gf)?;
        let magic = magic_for_version(header.version());
        let bytes = if !per_window_texts.is_empty()
            && promote_shared_dicts(header, self.trackers, &per_window_texts)?
        {
            let stage_dir = tempfile::tempdir_in(&self.dir)
                .map_err(|e| CoreError::Storage(format!("create annotation stage dir: {e}")))?;
            let stage_path = stage_dir.path().join("stage.wann");
            let prev_header_bytes = {
                let mut h = header.clone();
                let gf = h.detach_gene_fields();
                h.text_fields.clone_from(&per_window_texts);
                h.set_gene_fields(gf)?;
                h.encode()?
            };
            let _ = write_streamed_layer(
                &stage_path,
                magic,
                &prev_header_bytes,
                self.directory.as_slice(),
                &mut self.blocks_file,
            )?;
            rewrite_with_shared_dicts(stage_dir.path(), target_path, header, magic)?
        } else {
            let header_bytes = header.encode()?;
            write_streamed_layer(
                target_path,
                magic,
                &header_bytes,
                self.directory.as_slice(),
                &mut self.blocks_file,
            )?
        };
        Ok(StreamFinish {
            bytes,
            totals,
            retained: self.retained_count,
            written_windows: self.written_windows,
        })
    }

    #[allow(clippy::too_many_lines)]
    fn flush_up_to(
        &mut self,
        cutoff: Option<WindowId>,
        effects: &mut Interner<Effect>,
    ) -> Result<(), CoreError> {
        let ready_new: Vec<WindowId> = self
            .windows
            .keys()
            .copied()
            .take_while(|w| cutoff.is_none_or(|c| *w < c))
            .collect();
        let mut ready_old = Vec::new();
        while let Some(&w) = self.existing_windows.get(self.existing_cursor) {
            if cutoff.is_some_and(|c| w >= c) {
                break;
            }
            ready_old.push(w);
            self.existing_cursor = self.existing_cursor.saturating_add(1);
        }
        if ready_new.is_empty() && ready_old.is_empty() {
            return Ok(());
        }
        let mut all_ids = ready_new;
        all_ids.extend(ready_old);
        all_ids.sort_unstable();
        all_ids.dedup();

        let stub_var_texts = self.header_stub.variant_text_fields().to_vec();
        let stub_var_num_count = self.header_stub.variant_field_count();
        let old_var_texts: Vec<TextField> = self
            .existing
            .as_ref()
            .map_or_else(Vec::new, |e| e.header.variant_text_fields().to_vec());

        for chunk in all_ids.chunks(WINDOWS_PER_BATCH) {
            let mut loaded_old: BTreeMap<WindowId, LayerWindow> = BTreeMap::new();
            if let Some(existing) = &mut self.existing {
                let want: BTreeSet<WindowId> = chunk.iter().copied().collect();
                for (w, lw) in existing.load_where(|w| want.contains(&w))? {
                    loaded_old.insert(w, lw);
                }
            }
            let mut to_encode: Vec<(WindowId, LayerWindow)> = Vec::with_capacity(chunk.len());
            for &win_id in chunk {
                let new_entry = self.windows.remove(&win_id);
                let old_entry = loaded_old.remove(&win_id);
                match (old_entry, new_entry) {
                    (Some(mut old_lw), None) => {
                        let n_ann = old_lw.rows.iter().flatten().count();
                        self.retained_count = self.retained_count.saturating_add(n_ann);
                        self.annotated_count = self.annotated_count.saturating_add(n_ann);
                        old_lw.numbers.truncate(stub_var_num_count);
                        if stub_var_texts.is_empty() {
                            old_lw.text = WindowText::default();
                        } else {
                            old_lw.text = remap_window_text(
                                &old_lw.text,
                                &old_lw.rows,
                                &old_var_texts,
                                &stub_var_texts,
                            )?;
                        }
                        to_encode.push((win_id, old_lw));
                    }
                    (None, Some((mut lw, drafts))) => {
                        let n_ann = lw.rows.iter().flatten().count();
                        self.annotated_count = self.annotated_count.saturating_add(n_ann);
                        lw.numbers = drafts
                            .numbers
                            .into_iter()
                            .map(|n| n.build(&lw.rows))
                            .collect();
                        lw.text = WindowText::build(&lw.rows, drafts.texts)?;
                        to_encode.push((win_id, lw));
                    }
                    (Some(old_lw), Some((mut lw, mut drafts))) => {
                        let n_ret = merge_old_window_into_new(
                            &old_lw,
                            &old_var_texts,
                            stub_var_num_count,
                            &mut lw,
                            &mut drafts,
                            effects,
                        )?;
                        self.retained_count = self.retained_count.saturating_add(n_ret);
                        let n_ann = lw.rows.iter().flatten().count();
                        self.annotated_count = self.annotated_count.saturating_add(n_ann);
                        lw.numbers = drafts
                            .numbers
                            .into_iter()
                            .map(|n| n.build(&lw.rows))
                            .collect();
                        lw.text = WindowText::build(&lw.rows, drafts.texts)?;
                        to_encode.push((win_id, lw));
                    }
                    (None, None) => {}
                }
            }
            for (_, lw) in &to_encode {
                for (c, tracker) in self.trackers.iter_mut().enumerate() {
                    tracker.observe(lw.text.dictionary(&stub_var_texts, c));
                }
            }
            let header_stub = &self.header_stub;
            let packed: Vec<(WindowId, usize, usize, Vec<u8>)> = to_encode
                .into_par_iter()
                .map(|(win_id, lw)| {
                    let raw_block = lw.encode(win_id, header_stub)?;
                    if raw_block.raw.len() > MAX_BLOCK_BYTES {
                        return Err(CoreError::IntegerOverflow {
                            context: "annotation window size",
                        });
                    }
                    let compressed = zstd::bulk::compress(&raw_block.raw, ALLELES_WMETA_ZSTD_LEVEL)
                        .map_err(|e| CoreError::Codec(format!("compress annotation: {e}")))?;
                    Ok((win_id, raw_block.count, raw_block.raw.len(), compressed))
                })
                .collect::<Result<_, CoreError>>()?;
            for (win_id, count, raw_len, compressed) in packed {
                push_dir_entry(&mut self.directory, win_id, count, raw_len, &compressed)?;
                self.blocks_file
                    .write_all(&compressed)
                    .map_err(|e| CoreError::Storage(format!("write annotation block: {e}")))?;
                self.written_windows.insert(win_id);
                self.last_flushed = Some(win_id);
            }
        }
        Ok(())
    }
}

/// Replays annotated rows from `old_lw` (including any preserved merged columns) into `lw` +
/// `drafts` for a window that also received newly annotated alleles from VEP.
fn merge_old_window_into_new(
    old_lw: &LayerWindow,
    old_var_texts: &[TextField],
    n_var_nums: usize,
    lw: &mut LayerWindow,
    drafts: &mut Drafts,
    effects: &mut Interner<Effect>,
) -> Result<usize, CoreError> {
    let old_labels = old_lw.sites.labels()?;
    let new_labels = lw.sites.labels()?;
    let var_nums = old_lw.numbers.get(..n_var_nums).unwrap_or(&old_lw.numbers);
    let mut retained = 0_usize;
    for (old_idx, (old_site, row_opt)) in old_labels.iter().zip(&old_lw.rows).enumerate() {
        let Some(row) = row_opt else { continue };
        retained = retained.saturating_add(1);
        let key = (
            old_site.pos_0based,
            old_site.ref_bases,
            old_site.alt_bases,
            old_site.symbolic_span(),
        );
        let Some(new_idx) = find_site_with_svlen(&new_labels, key, old_site.svlen) else {
            continue;
        };
        let known = lw.rows.get(new_idx).and_then(Option::as_deref);
        let sites_pair = [new_idx, lw.rows.len()];
        for (field_idx, draft) in drafts.numbers.iter_mut().enumerate() {
            let Some(col) = var_nums.get(field_idx) else {
                continue;
            };
            if row.is_empty() {
                draft.add(
                    sites_pair,
                    col.get(old_idx, None),
                    &[],
                    known.unwrap_or_default(),
                );
            } else {
                let of_genes: Vec<(u32, f32)> = row
                    .iter()
                    .enumerate()
                    .map(|(gpos, ge)| (ge.gene, col.get(old_idx, Some(gpos))))
                    .collect();
                draft.add(sites_pair, f32::NAN, &of_genes, known.unwrap_or_default());
            }
        }
        if let Some(slot) = lw.rows.get_mut(new_idx) {
            *slot = Some(match slot.take() {
                None => row.clone(),
                Some(existing_row) => unite(&existing_row, row, effects)?,
            });
        }
        for (field_idx, draft) in drafts.texts.iter_mut().enumerate() {
            let dict = old_lw.text.dictionary(old_var_texts, field_idx);
            for idx in old_lw.text.indices(field_idx, old_idx, None) {
                if let Some(val) = usize::try_from(idx).ok().and_then(|i| dict.get(i)) {
                    draft.add(new_idx, None, Arc::clone(val))?;
                }
            }
            for (gpos, ge) in row.iter().enumerate() {
                for idx in old_lw.text.indices(field_idx, old_idx, Some(gpos)) {
                    if let Some(val) = usize::try_from(idx).ok().and_then(|i| dict.get(i)) {
                        draft.add(new_idx, Some(ge.gene), Arc::clone(val))?;
                    }
                }
            }
        }
    }
    Ok(retained)
}

/// Adds the numbers of `allele` to `site` of `window`. Handles `allele.numbers` having fewer
/// fields than `drafts` (when preserved merged columns trail the VEP columns).
fn add_numbers(
    drafts: &mut [NumberDraft],
    window: &LayerWindow,
    site: usize,
    allele: &AnnotatedAllele,
) {
    if allele.numbers.is_empty() || drafts.is_empty() {
        return;
    }
    let groups = allele.effects.len().saturating_add(1);
    let stride = allele.numbers.len() / groups;
    if stride == 0 {
        return;
    }
    let known = window.rows.get(site).and_then(Option::as_deref);
    for (field, draft) in drafts.iter_mut().enumerate().take(stride) {
        let mut numbers = allele.numbers.iter().skip(field).step_by(stride).copied();
        let of_allele = numbers.next().unwrap_or(f32::NAN);
        let genes = allele.effects.iter().map(|e| e.gene);
        let of_genes: Vec<(u32, f32)> = genes.zip(numbers).collect();
        let sites = [site, window.rows.len()];
        draft.add(sites, of_allele, &of_genes, known.unwrap_or_default());
    }
}

/// Adds the effects of `allele` to `site` of `window`.
fn set_effects(
    window: &mut LayerWindow,
    site: usize,
    allele: &AnnotatedAllele,
    effects: &mut Interner<Effect>,
) -> Result<(), CoreError> {
    let Some(row) = window.rows.get_mut(site) else {
        return Ok(());
    };
    *row = Some(match row.take() {
        None => allele.effects.clone(),
        Some(known) => unite(&known, &allele.effects, effects)?,
    });
    Ok(())
}

/// Unites the effects per gene.
fn unite(
    known: &[GeneEffect],
    new: &[GeneEffect],
    effects: &mut Interner<Effect>,
) -> Result<Vec<GeneEffect>, CoreError> {
    let mut genes: BTreeMap<u32, Effect> = BTreeMap::new();
    for entry in known.iter().chain(new) {
        if let Some(effect) = effects.get(entry.effect) {
            genes.entry(entry.gene).or_default().unite(effect);
        }
    }
    genes
        .into_iter()
        .map(|(gene, effect)| {
            let effect = effects.index_of(effect)?;
            Ok(GeneEffect { gene, effect })
        })
        .collect()
}
