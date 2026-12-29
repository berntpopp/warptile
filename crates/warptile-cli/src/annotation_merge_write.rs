//! Streaming layer writer, `WindowText` rebuilding, and shared-dictionary promotion helpers for
//! `warptile annotate --merge`.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::{self, File};
use std::io::{self, Seek as _, SeekFrom, Write as _};
use std::path::Path;
use std::sync::Arc;

use rayon::prelude::*;
use tempfile::NamedTempFile;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, WindowId};

use crate::annotation_gene_table::strip_ensembl_version;
use crate::annotation_layer::{AnnotationLayer, Gene, GeneEffect, LayerHeader};
use crate::annotation_numbers::{NumberColumn, NumberDraft};
use crate::annotation_rules::NumberRule;
use crate::annotation_text::{TextDraft, TextField, WindowText, find_text};
use crate::layer_file::Magic;
use crate::store_lock::sync_dir;
use crate::store_meta_bin::ALLELES_WMETA_ZSTD_LEVEL;

/// Shared dictionary limits matching `annotation_text.rs` (`docs/spec/wann-layer-v1.md`).
const MAX_SHARED_VALUES: usize = 4096;
const MAX_SHARED_BYTES: usize = 1 << 18;
const REWRITE_BATCH: usize = 64;

/// Incoming numeric updates per site for one merged field: allele-level and/or per-gene finite values.
pub(super) type NumUpdates = BTreeMap<usize, (f32, Vec<(u32, f32)>)>;
/// Incoming text updates for one merged text column in one window: `(site, Option<gene_id>) -> values`.
pub(super) type TextUpdates = BTreeMap<(usize, Option<u32>), Vec<Arc<str>>>;

/// Bounded tracker for shared text dictionary eligibility (`<= 4096` values, `<= 256 KiB`).
pub(super) struct SharedDictTracker {
    values: Option<BTreeSet<Arc<str>>>,
    bytes: usize,
}

impl SharedDictTracker {
    pub(super) fn new() -> Self {
        Self {
            values: Some(BTreeSet::new()),
            bytes: 0,
        }
    }

    pub(super) fn observe(&mut self, dict: &[Arc<str>]) {
        let Some(set) = &mut self.values else {
            return;
        };
        for val in dict {
            if set.insert(Arc::clone(val)) {
                self.bytes = self.bytes.saturating_add(val.len());
                if set.len() > MAX_SHARED_VALUES || self.bytes > MAX_SHARED_BYTES {
                    self.values = None;
                    return;
                }
            }
        }
    }

    pub(super) fn into_shared(self) -> Option<Vec<Arc<str>>> {
        self.values.map(|set| set.into_iter().collect())
    }
}

/// Constructs a [`TextField`] descriptor with either a shared dictionary (`Some`) or per-window (`None`).
pub(super) fn make_text_field(
    name: &str,
    shared: Option<&[Arc<str>]>,
) -> Result<TextField, CoreError> {
    let mut w = WireWriter::new();
    w.write_varint_u64(1);
    w.write_str_u32(name)?;
    if let Some(dict) = shared {
        w.write_u8(1);
        w.write_varint_u64(u64::try_from(dict.len()).unwrap_or(u64::MAX));
        for entry in dict {
            w.write_varint_u64(u64::try_from(entry.len()).unwrap_or(u64::MAX));
            w.write_raw(entry.as_bytes());
        }
    } else {
        w.write_u8(0);
    }
    let mut cur = WireCursor::new(w.as_slice());
    let mut decoded = TextField::decode_all(&mut cur)?;
    decoded
        .pop()
        .ok_or_else(|| CoreError::Codec("construct TextField".to_owned()))
}

/// Rebuilds `WindowText` preserving existing values on untouched `(site, gene)` slots (B1) and
/// preserving/remapping shared dictionaries on untouched columns (M4).
#[allow(clippy::too_many_arguments)]
pub(super) fn rebuild_merged_window_text(
    old_text: &WindowText,
    old_rows: &[Option<Vec<GeneEffect>>],
    new_rows: &[Option<Vec<GeneEffect>>],
    old_var_texts: &[TextField],
    target_var_texts: &[TextField],
    incoming: &[TextUpdates],
    txt_targets: &[usize],
) -> Result<WindowText, CoreError> {
    let mut drafts: Vec<TextDraft> = (0..target_var_texts.len())
        .map(|_| TextDraft::default())
        .collect();
    let mut incoming_by_target: BTreeMap<usize, usize> = BTreeMap::new();
    for (inc_idx, &target_idx) in txt_targets.iter().enumerate() {
        incoming_by_target.insert(target_idx, inc_idx);
    }
    for (col_idx, draft) in drafts.iter_mut().enumerate() {
        let inc = incoming_by_target
            .get(&col_idx)
            .and_then(|&i| incoming.get(i));
        if col_idx < old_var_texts.len() {
            let dict = old_text.dictionary(old_var_texts, col_idx);
            for (site, row) in old_rows.iter().enumerate() {
                let Some(row) = row else { continue };
                let allele_overwritten = inc.is_some_and(|m| m.contains_key(&(site, None)));
                if !allele_overwritten {
                    for idx in old_text.indices(col_idx, site, None) {
                        if let Some(val) = usize::try_from(idx).ok().and_then(|u| dict.get(u)) {
                            draft.add(site, None, Arc::clone(val))?;
                        }
                    }
                }
                for (pos, ge) in row.iter().enumerate() {
                    let gene_overwritten = allele_overwritten
                        || inc.is_some_and(|m| m.contains_key(&(site, Some(ge.gene))));
                    if gene_overwritten {
                        continue;
                    }
                    let allele_set: BTreeSet<u32> = old_text.indices(col_idx, site, None).collect();
                    for idx in old_text.indices(col_idx, site, Some(pos)) {
                        if !allele_set.contains(&idx)
                            && let Some(val) = usize::try_from(idx).ok().and_then(|u| dict.get(u))
                        {
                            draft.add(site, Some(ge.gene), Arc::clone(val))?;
                        }
                    }
                }
            }
        }
        if let Some(updates) = inc {
            for (&(site, gene_opt), vals) in updates {
                for val in vals {
                    draft.add(site, gene_opt, Arc::clone(val))?;
                }
            }
        }
    }
    let built = WindowText::build(new_rows, drafts)?;
    remap_window_text(&built, new_rows, &[], target_var_texts)
}

/// Remaps a `WindowText` decoded against `source_var_texts` (or `&[]` when built with per-window
/// dicts) onto `target_var_texts`.
pub(super) fn remap_window_text(
    built: &WindowText,
    rows: &[Option<Vec<GeneEffect>>],
    source_var_texts: &[TextField],
    target_var_texts: &[TextField],
) -> Result<WindowText, CoreError> {
    let mut w = WireWriter::new();
    for (col_idx, field) in target_var_texts.iter().enumerate() {
        let own_dict = built.dictionary(source_var_texts, col_idx);
        if let Some(shared) = field.known_values() {
            encode_remapped_column(built, col_idx, own_dict, shared, rows, &mut w)?;
        } else {
            encode_per_window_column(built, col_idx, own_dict, rows, &mut w);
        }
    }
    let mut cur = WireCursor::new(w.as_slice());
    WindowText::decode(&mut cur, rows, target_var_texts)
}

fn encode_remapped_column(
    built: &WindowText,
    col_idx: usize,
    own_dict: &[Arc<str>],
    shared_dict: &[Arc<str>],
    rows: &[Option<Vec<GeneEffect>>],
    w: &mut WireWriter,
) -> Result<(), CoreError> {
    let mut remap = Vec::with_capacity(own_dict.len());
    for entry in own_dict {
        let idx = find_text(shared_dict, entry).ok_or_else(|| {
            CoreError::Codec(format!(
                "merge text remap: value {:?} missing from shared dictionary",
                &**entry
            ))
        })?;
        remap.push(idx);
    }
    let mut slot_values: Vec<Vec<u32>> = Vec::new();
    for (site, row) in rows.iter().enumerate() {
        let Some(row) = row else { continue };
        let mut allele_sorted: Vec<u32> = built
            .indices(col_idx, site, None)
            .filter_map(|i| usize::try_from(i).ok().and_then(|u| remap.get(u).copied()))
            .collect();
        allele_sorted.sort_unstable();
        allele_sorted.dedup();
        slot_values.push(allele_sorted.clone());
        for g_pos in 0..row.len() {
            let mut gene_vals: Vec<u32> = built
                .indices(col_idx, site, Some(g_pos))
                .filter_map(|i| usize::try_from(i).ok().and_then(|u| remap.get(u).copied()))
                .filter(|v| allele_sorted.binary_search(v).is_err())
                .collect();
            gene_vals.sort_unstable();
            gene_vals.dedup();
            slot_values.push(gene_vals);
        }
    }
    write_slots(&slot_values, w);
    Ok(())
}

fn encode_per_window_column(
    built: &WindowText,
    col_idx: usize,
    own_dict: &[Arc<str>],
    rows: &[Option<Vec<GeneEffect>>],
    w: &mut WireWriter,
) {
    w.write_varint_u64(u64::try_from(own_dict.len()).unwrap_or(u64::MAX));
    for entry in own_dict {
        w.write_varint_u64(u64::try_from(entry.len()).unwrap_or(u64::MAX));
        w.write_raw(entry.as_bytes());
    }
    let mut slot_values: Vec<Vec<u32>> = Vec::new();
    for (site, row) in rows.iter().enumerate() {
        let Some(row) = row else { continue };
        let mut allele_vals: Vec<u32> = built.indices(col_idx, site, None).collect();
        allele_vals.sort_unstable();
        allele_vals.dedup();
        slot_values.push(allele_vals.clone());
        for g_pos in 0..row.len() {
            let mut gene_vals: Vec<u32> = built
                .indices(col_idx, site, Some(g_pos))
                .filter(|v| allele_vals.binary_search(v).is_err())
                .collect();
            gene_vals.sort_unstable();
            gene_vals.dedup();
            slot_values.push(gene_vals);
        }
    }
    write_slots(&slot_values, w);
}

fn write_slots(slot_values: &[Vec<u32>], w: &mut WireWriter) {
    for vals in slot_values {
        w.write_varint_u64(u64::try_from(vals.len()).unwrap_or(u64::MAX));
    }
    for vals in slot_values {
        for &idx in vals {
            w.write_varint_u64(u64::from(idx));
        }
    }
}

/// Promotes eligible per-window variant text columns (`<= 4096` distinct values, `<= 256 KiB`)
/// onto shared dictionaries on `header`. Returns `true` if any column was promoted.
pub(super) fn promote_shared_dicts(
    header: &mut LayerHeader,
    trackers: Vec<SharedDictTracker>,
    old_merged_var_texts: &[TextField],
) -> Result<bool, CoreError> {
    let mut upgraded = Vec::with_capacity(old_merged_var_texts.len());
    let mut any_upgraded = false;
    for (field, tracker) in old_merged_var_texts.iter().zip(trackers) {
        if field.known_values().is_some() {
            upgraded.push(field.clone());
        } else if let Some(dict) = tracker.into_shared() {
            upgraded.push(make_text_field(&field.name, Some(&dict))?);
            any_upgraded = true;
        } else {
            upgraded.push(field.clone());
        }
    }
    if any_upgraded {
        let gf = header.detach_gene_fields();
        header.text_fields = upgraded;
        header.set_gene_fields(gf)?;
    }
    Ok(any_upgraded)
}

/// Streams windows from a staged `.wann` inside `stage_dir` (`stage.wann`), remaps text columns
/// to `final_header`'s shared dictionaries, and atomically writes `target_path`.
pub(super) fn rewrite_with_shared_dicts(
    stage_dir: &Path,
    target_path: &Path,
    final_header: &LayerHeader,
    magic: Magic,
) -> Result<usize, CoreError> {
    let mut stage = AnnotationLayer::require_any(stage_dir, "stage")?;
    let windows: Vec<WindowId> = stage.windows().map(|(w, _)| w).collect();
    let var_num_count = final_header.variant_field_count();
    let source_var_texts = stage.header.variant_text_fields().to_vec();
    let target_var_texts = final_header.variant_text_fields();

    let mut blocks_file = tempfile::tempfile()
        .map_err(|e| CoreError::Storage(format!("create shared-dict blocks file: {e}")))?;
    let mut directory = WireWriter::new();
    for batch in windows.chunks(REWRITE_BATCH) {
        let (Some(&first), Some(&last)) = (batch.first(), batch.last()) else {
            continue;
        };
        let loaded = stage.load(first, last)?;
        let packed: Vec<(WindowId, usize, usize, Vec<u8>)> = loaded
            .into_par_iter()
            .map(|(win_id, mut lw)| {
                lw.numbers.truncate(var_num_count);
                lw.text =
                    remap_window_text(&lw.text, &lw.rows, &source_var_texts, target_var_texts)?;
                let raw_block = lw.encode(win_id, final_header)?;
                let compressed = zstd::bulk::compress(&raw_block.raw, ALLELES_WMETA_ZSTD_LEVEL)
                    .map_err(|e| CoreError::Codec(format!("compress merged annotation: {e}")))?;
                Ok((win_id, raw_block.count, raw_block.raw.len(), compressed))
            })
            .collect::<Result<_, CoreError>>()?;
        for (win_id, count, raw_len, compressed) in packed {
            push_dir_entry(&mut directory, win_id, count, raw_len, &compressed)?;
            blocks_file
                .write_all(&compressed)
                .map_err(|e| CoreError::Storage(format!("write merged block: {e}")))?;
        }
    }
    let header_bytes = final_header.encode()?;
    write_streamed_layer(
        target_path,
        magic,
        &header_bytes,
        directory.as_slice(),
        &mut blocks_file,
    )
}

pub(super) fn push_dir_entry(
    directory: &mut WireWriter,
    win_id: WindowId,
    count: usize,
    raw_len: usize,
    compressed: &[u8],
) -> Result<(), CoreError> {
    let mut crc_w = WireWriter::with_capacity(compressed.len());
    crc_w.write_raw(compressed);
    directory.write_u16(win_id.contig.0);
    directory.write_u32(win_id.window_idx);
    directory.write_u32(to_u32(count)?);
    directory.write_u32(to_u32(raw_len)?);
    directory.write_u32(to_u32(compressed.len())?);
    directory.write_u32(crc_w.crc32());
    Ok(())
}

/// Atomically writes a `.wann` layer by streaming compressed blocks from `blocks_file`, preserving
/// existing target file permissions (or `0o644` on Unix when creating).
pub(super) fn write_streamed_layer(
    target_path: &Path,
    magic: Magic,
    header: &[u8],
    directory: &[u8],
    blocks_file: &mut File,
) -> Result<usize, CoreError> {
    let parent = target_path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let existing_perms = fs::metadata(target_path).ok().map(|m| m.permissions());

    let mut header_crc = WireWriter::with_capacity(header.len());
    header_crc.write_raw(header);
    let mut dir_crc = WireWriter::with_capacity(directory.len());
    dir_crc.write_raw(directory);

    let mut prefix = WireWriter::with_capacity(32 + header.len() + directory.len());
    prefix.write_raw(&magic.file);
    prefix.write_u32(to_u32(header.len())?);
    prefix.write_u32(header_crc.crc32());
    prefix.write_raw(header);
    prefix.write_raw(&magic.blocks);
    prefix.write_u32(to_u32(directory.len())?);
    prefix.write_u32(dir_crc.crc32());
    prefix.write_raw(directory);

    blocks_file
        .seek(SeekFrom::Start(0))
        .map_err(|e| CoreError::Storage(format!("rewind temp blocks: {e}")))?;

    let mut tmp = NamedTempFile::new_in(parent).map_err(|e| {
        CoreError::Storage(format!("create temp layer in {}: {e}", parent.display()))
    })?;
    if let Some(perms) = existing_perms {
        let _ = tmp.as_file().set_permissions(perms);
    } else {
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;
            let _ = tmp
                .as_file()
                .set_permissions(fs::Permissions::from_mode(0o644));
        }
    }
    tmp.write_all(prefix.as_slice())
        .map_err(|e| CoreError::Storage(format!("write {}: {e}", target_path.display())))?;
    let copied = io::copy(blocks_file, &mut tmp)
        .map_err(|e| CoreError::Storage(format!("copy merged blocks: {e}")))?;
    tmp.as_file()
        .sync_all()
        .map_err(|e| CoreError::Storage(format!("sync {}: {e}", target_path.display())))?;
    tmp.persist(target_path).map_err(|e| {
        CoreError::Storage(format!("persist {}: {}", target_path.display(), e.error))
    })?;
    sync_dir(parent)?;
    Ok(prefix
        .len()
        .saturating_add(usize::try_from(copied).unwrap_or(usize::MAX)))
}

fn to_u32(value: usize) -> Result<u32, CoreError> {
    u32::try_from(value).map_err(|_| CoreError::IntegerOverflow {
        context: "annotation layer length",
    })
}

pub(super) fn build_merged_number_column(
    existing: Option<&NumberColumn>,
    updates: &NumUpdates,
    rule: NumberRule,
    rows: &[Option<Vec<GeneEffect>>],
    n_sites: usize,
) -> NumberColumn {
    let mut draft = NumberDraft::new(rule);
    for (site, row_opt) in rows.iter().enumerate() {
        let Some(row) = row_opt else { continue };
        let inc = updates.get(&site);
        match (inc, existing) {
            (Some((of_allele, of_genes)), Some(old_col)) if of_allele.is_nan() => {
                // Partial per-gene update: keep old values for untouched genes on this site.
                let updated_genes: BTreeSet<u32> = of_genes.iter().map(|(g, _)| *g).collect();
                let mut combined = of_genes.clone();
                for (pos, ge) in row.iter().enumerate() {
                    if !updated_genes.contains(&ge.gene) {
                        let old_v = old_col.get(site, Some(pos));
                        if !old_v.is_nan() {
                            combined.push((ge.gene, old_v));
                        }
                    }
                }
                draft.add([site, n_sites], f32::NAN, &combined, row);
            }
            (Some((of_allele, of_genes)), _) => {
                draft.add([site, n_sites], *of_allele, of_genes, row);
            }
            (None, Some(old_col)) => {
                if row.is_empty() {
                    let old_v = old_col.get(site, None);
                    if !old_v.is_nan() {
                        draft.add([site, n_sites], old_v, &[], &[]);
                    }
                } else {
                    let prev: Vec<(u32, f32)> = row
                        .iter()
                        .enumerate()
                        .map(|(pos, ge)| (ge.gene, old_col.get(site, Some(pos))))
                        .collect();
                    draft.add([site, n_sites], f32::NAN, &prev, row);
                }
            }
            (None, None) => {}
        }
    }
    draft.build(rows)
}

pub(super) struct ExistingGeneIndex<'a> {
    exact: HashMap<(&'a str, &'a str), u32>,
    by_id: HashMap<&'a str, Vec<u32>>,
    by_base_id: HashMap<&'a str, Vec<u32>>,
    by_symbol: HashMap<&'a str, Vec<u32>>,
}

pub(super) fn build_existing_gene_index(genes: &[Gene]) -> ExistingGeneIndex<'_> {
    let mut exact = HashMap::with_capacity(genes.len());
    let mut by_id: HashMap<&str, Vec<u32>> = HashMap::new();
    let mut by_base_id: HashMap<&str, Vec<u32>> = HashMap::new();
    let mut by_symbol: HashMap<&str, Vec<u32>> = HashMap::new();
    for (idx, g) in genes.iter().enumerate() {
        let Ok(gid) = u32::try_from(idx) else {
            break;
        };
        exact.insert((g.symbol.as_str(), g.id.as_str()), gid);
        if !g.id.is_empty() {
            by_id.entry(g.id.as_str()).or_default().push(gid);
            if let Some(base) = strip_ensembl_version(&g.id) {
                by_base_id.entry(base).or_default().push(gid);
            }
        }
        if !g.symbol.is_empty() {
            by_symbol.entry(g.symbol.as_str()).or_default().push(gid);
        }
    }
    ExistingGeneIndex {
        exact,
        by_id,
        by_base_id,
        by_symbol,
    }
}

pub(super) fn resolve_existing_genes(
    sym: &str,
    id: &str,
    known_row: &[GeneEffect],
    index: &ExistingGeneIndex<'_>,
) -> Vec<u32> {
    let in_row = |gid: u32| known_row.iter().any(|e| e.gene == gid);
    if let Some(&gid) = index.exact.get(&(sym, id))
        && in_row(gid)
    {
        return vec![gid];
    }
    let mut out = Vec::new();
    if !id.is_empty() {
        if let Some(ids) = index.by_id.get(id) {
            out.extend(ids.iter().copied().filter(|&gid| in_row(gid)));
        }
        if out.is_empty()
            && let Some(base) = strip_ensembl_version(id)
        {
            if let Some(ids) = index.by_id.get(base) {
                out.extend(ids.iter().copied().filter(|&gid| in_row(gid)));
            }
            if let Some(ids) = index.by_base_id.get(base) {
                out.extend(ids.iter().copied().filter(|&gid| in_row(gid)));
            }
        }
        if out.is_empty()
            && let Some(ids) = index.by_base_id.get(id)
        {
            out.extend(ids.iter().copied().filter(|&gid| in_row(gid)));
        }
    }
    if out.is_empty()
        && !sym.is_empty()
        && let Some(ids) = index.by_symbol.get(sym)
    {
        out.extend(ids.iter().copied().filter(|&gid| in_row(gid)));
    }
    out.sort_unstable();
    out.dedup();
    out
}
