//! Additive variant-level score merge (`warptile annotate --merge`).
//!
//! Merges new or updated variant-level numeric/text fields from TSV/VCF inputs onto an existing
//! `.wann` annotation layer window-by-window in bounded streaming RAM, preserving all existing
//! transcripts, consequences, genes, existing variant fields, gene-level fields, and VEP provenance.

#[path = "annotation_merge_spool.rs"]
mod spool;

use std::collections::{BTreeSet, HashMap};
use std::fs::File;
use std::io::{self, Seek as _, SeekFrom, Write as _};
use std::path::Path;
use std::sync::Arc;

use rayon::prelude::*;
use serde_json::{Value, json};
use tempfile::NamedTempFile;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, WindowId};

use self::spool::{MergeRecord, MergeSpool, rebuild_merged_window_text};
use crate::annotation_input::{AnnotationInput, InputOptions};
use crate::annotation_layer::{
    AnnotationLayer, Gene, GeneEffect, LayerHeader, LayerWindow, find_site, layer_path,
    magic_for_version,
};
use crate::annotation_numbers::{NumberColumn, NumberDraft};
use crate::annotation_parquet::open_annotations;
use crate::annotation_read::{NamedText, read_annotations};
use crate::annotation_rules::NumberRule;
use crate::annotation_source::file_entry;
use crate::annotation_text::{TextDraft, TextField};
use crate::args_annotate::AnnotateArgs;
use crate::cmd_annotate::sha256_of;
use crate::store_lock::sync_dir;
use crate::store_meta_bin::ALLELES_WMETA_ZSTD_LEVEL;
use crate::store_open::open_store_for_read;

/// Number of windows decoded, merged, and compressed per streaming batch.
const MERGE_WINDOW_BATCH: usize = 64;
/// Maximum uncompressed window block size (matches `store_sites::MAX_BLOCK_BYTES`).
const MAX_BLOCK_BYTES: usize = 1 << 30;

/// Plan describing how incoming fields map onto existing or newly-appended columns.
struct MergePlan {
    new_num_names: Vec<String>,
    new_num_rules: Vec<NumberRule>,
    new_txt_names: Vec<String>,
    num_targets: Vec<usize>,
    txt_targets: Vec<usize>,
    replaces_existing_text: bool,
}

/// Executes `warptile annotate --merge --input <FILE...> --fields <COLS> [--text-fields <COLS>]`.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if the target layer does not exist or 0 alleles match,
/// [`CoreError::Codec`] on field collisions or malformed input, and [`CoreError::Storage`] on I/O errors.
#[allow(clippy::too_many_lines)]
pub async fn run_merge(args: &AnnotateArgs) -> Result<Value, CoreError> {
    if args.input.is_empty() {
        return Err(CoreError::Codec(
            "--merge requires at least one --input file".to_owned(),
        ));
    }
    if args.fields.is_empty() && args.text_fields.is_empty() {
        return Err(CoreError::Codec(
            "--merge requires at least one column via --fields or --text-fields".to_owned(),
        ));
    }
    let (_engine, meta, _keyring) = open_store_for_read(&args.access).await?;
    let dir = meta.annotations_dir();
    let mut existing = AnnotationLayer::require_any(&dir, &args.name)?;

    let (merge_plan, mut merged_header) = build_merge_plan(&existing.header, args)?;
    let options = InputOptions {
        fields: &merge_plan.new_num_names,
        rules: &merge_plan.new_num_rules,
        text_fields: &merge_plan.new_txt_names,
        transcript_flag: args.transcripts_with.as_deref(),
    };
    let contigs = meta.contigs.clone();
    let existing_windows: Vec<WindowId> = existing.windows().map(|(w, _)| w).collect();
    let valid_windows: BTreeSet<WindowId> = existing_windows.iter().copied().collect();

    let mut spool = MergeSpool::new(valid_windows, merge_plan.new_num_names.len());
    let mut input = AnnotationInput::default();
    let mut merged_files = Vec::new();
    for path in &args.input {
        let mut read = |file: NamedText<'_>| {
            let take = |inp: &mut AnnotationInput| spool.ingest(inp);
            read_annotations(file, &contigs, options, &mut input, take)
        };
        let (format, digest) = rayon::join(
            || read((path, open_annotations(path, options)?)),
            || sha256_of(path),
        );
        let (format, digest) = (format?, digest?);
        merged_files.push(file_entry(path, &digest, format));
    }
    let mut spool_reader = spool.finish()?;

    let old_var_num_count = existing.header.variant_field_count();
    let old_var_texts: Vec<TextField> = existing.header.variant_text_fields().to_vec();
    let merged_var_texts: Vec<TextField> = merged_header.variant_text_fields().to_vec();
    let existing_genes = existing.header.genes.clone();
    let magic = magic_for_version(merged_header.version());

    let mut blocks_file = tempfile::tempfile()
        .map_err(|e| CoreError::Storage(format!("create temp blocks file: {e}")))?;
    let mut directory = WireWriter::new();
    let mut matched_alleles = 0_u64;
    let mut total_windows_written = 0_usize;

    for batch_ids in existing_windows.chunks(MERGE_WINDOW_BATCH) {
        let (Some(&first), Some(&last)) = (batch_ids.first(), batch_ids.last()) else {
            continue;
        };
        let loaded = existing.load(first, last)?;
        let mut work: Vec<(WindowId, LayerWindow, Vec<MergeRecord>)> =
            Vec::with_capacity(loaded.len());
        for (win_id, lw) in loaded {
            let recs = spool_reader.take_window(win_id)?;
            work.push((win_id, lw, recs));
        }
        let packed_batch: Vec<(WindowId, usize, usize, Vec<u8>, u64)> = work
            .into_par_iter()
            .map(|(win_id, lw, recs)| {
                let (merged_win, matched) = merge_window(
                    lw,
                    old_var_num_count,
                    &recs,
                    &existing_genes,
                    &old_var_texts,
                    &merged_var_texts,
                    &merge_plan,
                    &merged_header,
                )?;
                let raw_block = merged_win.encode(win_id, &merged_header)?;
                if raw_block.raw.len() > MAX_BLOCK_BYTES {
                    return Err(CoreError::IntegerOverflow {
                        context: "merged annotation window size",
                    });
                }
                let compressed = zstd::bulk::compress(&raw_block.raw, ALLELES_WMETA_ZSTD_LEVEL)
                    .map_err(|e| CoreError::Codec(format!("compress merged annotation: {e}")))?;
                Ok((
                    win_id,
                    raw_block.count,
                    raw_block.raw.len(),
                    compressed,
                    matched,
                ))
            })
            .collect::<Result<_, CoreError>>()?;

        for (win_id, count, raw_len, compressed, matched) in packed_batch {
            matched_alleles = matched_alleles.saturating_add(matched);
            total_windows_written = total_windows_written.saturating_add(1);
            let mut crc_w = WireWriter::with_capacity(compressed.len());
            crc_w.write_raw(&compressed);
            directory.write_u16(win_id.contig.0);
            directory.write_u32(win_id.window_idx);
            directory.write_u32(to_u32(count)?);
            directory.write_u32(to_u32(raw_len)?);
            directory.write_u32(to_u32(compressed.len())?);
            directory.write_u32(crc_w.crc32());
            blocks_file
                .write_all(&compressed)
                .map_err(|e| CoreError::Storage(format!("write merged block: {e}")))?;
        }
    }

    if matched_alleles == 0 {
        return Err(CoreError::NotFound(format!(
            "none of the {} input alleles matched any site in annotation {:?}; \
             check genome build and contig naming",
            input.alleles, args.name
        )));
    }

    record_merge_origin(
        &mut merged_header.origin,
        json!({
            "files": merged_files,
            "fields": merge_plan.new_num_names,
            "text_fields": merge_plan.new_txt_names,
            "alleles_matched": matched_alleles,
        }),
    );
    let header_bytes = merged_header.encode()?;
    let target_path = layer_path(&dir, &args.name)?;
    let bytes = write_streamed_layer(
        &target_path,
        magic,
        &header_bytes,
        directory.as_slice(),
        &mut blocks_file,
    )?;

    Ok(json!({
        "status": "annotated",
        "mode": "merge",
        "name": args.name,
        "alleles_in_input": input.alleles,
        "alleles_matched": matched_alleles,
        "windows": total_windows_written,
        "fields": merged_header.fields,
        "text_fields": merged_header.text_fields.iter().map(|f| &f.name).collect::<Vec<_>>(),
        "bytes": bytes,
        "origin": merged_header.origin,
    }))
}

#[allow(clippy::too_many_lines)]
fn build_merge_plan(
    existing: &LayerHeader,
    args: &AnnotateArgs,
) -> Result<(MergePlan, LayerHeader), CoreError> {
    let mut new_num_names = Vec::with_capacity(args.fields.len());
    let mut new_num_rules = Vec::with_capacity(args.fields.len());
    for raw in &args.fields {
        let (name, rule) = NumberRule::split(raw);
        if name.trim().is_empty() {
            return Err(CoreError::Codec("empty field name in --fields".to_owned()));
        }
        new_num_names.push(name.to_owned());
        new_num_rules.push(rule);
    }
    let new_txt_names = args.text_fields.clone();

    let mut seen: BTreeSet<&str> = BTreeSet::new();
    for name in new_num_names.iter().chain(&new_txt_names) {
        if !seen.insert(name.as_str()) {
            return Err(CoreError::Codec(format!(
                "{name:?} is named more than once in --fields and --text-fields"
            )));
        }
        if existing.gene_fields.contains(name) {
            return Err(CoreError::Codec(format!(
                "variant-level field {name:?} collides with an existing gene-level field"
            )));
        }
    }

    let mut var_fields: Vec<String> = existing.variant_fields().to_vec();
    let mut var_rules: Vec<NumberRule> = (0..var_fields.len())
        .map(|i| {
            if existing.ignores_rules {
                var_fields
                    .get(i)
                    .map_or(NumberRule::Largest, |n| NumberRule::of_name(n))
            } else {
                existing.rule(i)
            }
        })
        .collect();
    let existing_var_texts: Vec<TextField> = existing.variant_text_fields().to_vec();

    let mut num_targets = Vec::with_capacity(new_num_names.len());
    for (name, &rule) in new_num_names.iter().zip(&new_num_rules) {
        if existing_var_texts.iter().any(|t| t.name == *name) {
            return Err(CoreError::Codec(format!(
                "numeric field {name:?} collides with an existing text field"
            )));
        }
        if let Some(pos) = var_fields.iter().position(|f| f == name) {
            if let Some(r) = var_rules.get_mut(pos) {
                *r = rule;
            }
            num_targets.push(pos);
        } else {
            num_targets.push(var_fields.len());
            var_fields.push(name.clone());
            var_rules.push(rule);
        }
    }

    let mut replaces_existing_text = false;
    let mut merged_var_texts = existing_var_texts.clone();
    let mut txt_targets = Vec::with_capacity(new_txt_names.len());
    for name in &new_txt_names {
        if var_fields.iter().any(|f| f == name) {
            return Err(CoreError::Codec(format!(
                "text field {name:?} collides with an existing numeric field"
            )));
        }
        if let Some(pos) = merged_var_texts.iter().position(|t| t.name == *name) {
            replaces_existing_text = true;
            txt_targets.push(pos);
        } else {
            txt_targets.push(merged_var_texts.len());
            merged_var_texts.push(per_window_text_field(name)?);
        }
    }
    if replaces_existing_text {
        merged_var_texts = merged_var_texts
            .iter()
            .map(|t| per_window_text_field(&t.name))
            .collect::<Result<_, _>>()?;
    }

    let mut merged_header = LayerHeader {
        origin: existing.origin.clone(),
        genes: existing.genes.clone(),
        effects: existing.effects.clone(),
        fields: var_fields,
        rules: var_rules,
        text_fields: merged_var_texts,
        has_united_numbers: false,
        ignores_rules: false,
        ..LayerHeader::default()
    };
    merged_header.set_gene_fields((*existing.gene_fields).clone())?;

    Ok((
        MergePlan {
            new_num_names,
            new_num_rules,
            new_txt_names,
            num_targets,
            txt_targets,
            replaces_existing_text,
        },
        merged_header,
    ))
}

fn per_window_text_field(name: &str) -> Result<TextField, CoreError> {
    let mut w = WireWriter::new();
    w.write_varint_u64(1);
    w.write_str_u32(name)?;
    w.write_u8(0);
    let mut cur = WireCursor::new(w.as_slice());
    let mut decoded = TextField::decode_all(&mut cur)?;
    decoded
        .pop()
        .ok_or_else(|| CoreError::Codec("construct per-window TextField".to_owned()))
}

#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn merge_window(
    mut window: LayerWindow,
    old_var_num_count: usize,
    records: &[MergeRecord],
    existing_genes: &[Gene],
    old_var_texts: &[TextField],
    merged_var_texts: &[TextField],
    plan: &MergePlan,
    merged_header: &LayerHeader,
) -> Result<(LayerWindow, u64), CoreError> {
    window.numbers.truncate(old_var_num_count);
    let n_sites = window.rows.len();
    let total_var_nums = merged_header.variant_field_count();
    let mut num_drafts: Vec<NumberDraft> = plan
        .new_num_rules
        .iter()
        .map(|&rule| NumberDraft::new(rule))
        .collect();
    let mut txt_drafts: Vec<TextDraft> = (0..plan.new_txt_names.len())
        .map(|_| TextDraft::default())
        .collect();

    let mut matched = 0_u64;
    let mut promoted_any = false;
    let old_rows = (!records.is_empty()).then(|| window.rows.clone());

    if !records.is_empty() {
        let labels = window.sites.labels()?;
        let gene_lookup = build_existing_gene_index(existing_genes);
        for rec in records {
            let key = (
                rec.pos_0based,
                rec.ref_bases.as_slice(),
                rec.alt_bases.as_slice(),
                rec.span,
            );
            let Some(site_idx) = find_site(&labels, key) else {
                continue;
            };
            let has_data = rec.of_allele.iter().any(|v| !v.is_nan())
                || !rec.of_genes.is_empty()
                || !rec.texts.is_empty();
            if !has_data {
                continue;
            }
            matched = matched.saturating_add(1);
            if window.rows.get(site_idx).is_some_and(Option::is_none)
                && let Some(slot) = window.rows.get_mut(site_idx)
            {
                *slot = Some(Vec::new());
                promoted_any = true;
            }
            let known_row = window
                .rows
                .get(site_idx)
                .and_then(Option::as_deref)
                .unwrap_or_default();

            for (f_idx, draft) in num_drafts.iter_mut().enumerate() {
                let of_allele = rec.of_allele.get(f_idx).copied().unwrap_or(f32::NAN);
                let mut of_genes: Vec<(u32, f32)> = Vec::new();
                for (sym, id, vals) in &rec.of_genes {
                    let val = vals.get(f_idx).copied().unwrap_or(f32::NAN);
                    if val.is_nan() {
                        continue;
                    }
                    for gid in resolve_existing_genes(sym, id, known_row, &gene_lookup) {
                        of_genes.push((gid, val));
                    }
                }
                draft.add([site_idx, n_sites], of_allele, &of_genes, known_row);
            }
            for (t_idx, g_key, val) in &rec.texts {
                let Some(draft) = txt_drafts.get_mut(*t_idx) else {
                    continue;
                };
                match g_key {
                    None => draft.add(site_idx, None, Arc::from(val.as_str()))?,
                    Some((sym, id)) => {
                        for gid in resolve_existing_genes(sym, id, known_row, &gene_lookup) {
                            draft.add(site_idx, Some(gid), Arc::from(val.as_str()))?;
                        }
                    }
                }
            }
        }
    }

    let mut new_columns: Vec<Option<NumberColumn>> = (0..total_var_nums)
        .map(|i| window.numbers.get(i).cloned())
        .collect();
    for (draft, &target_idx) in num_drafts.into_iter().zip(&plan.num_targets) {
        if let Some(slot) = new_columns.get_mut(target_idx) {
            *slot = Some(draft.build(&window.rows));
        }
    }
    window.numbers = new_columns
        .into_iter()
        .map(|c| c.unwrap_or_else(|| NumberDraft::default().build(&window.rows)))
        .collect();

    let needs_text_rebuild =
        !plan.new_txt_names.is_empty() || (promoted_any && !old_var_texts.is_empty());
    if needs_text_rebuild {
        let old_rows_ref = old_rows.as_deref().unwrap_or(&window.rows);
        window.text = rebuild_merged_window_text(
            &window.text,
            old_rows_ref,
            &window.rows,
            old_var_texts,
            merged_var_texts,
            txt_drafts,
            &plan.txt_targets,
            plan.replaces_existing_text,
        )?;
    }
    Ok((window, matched))
}

struct ExistingGeneIndex<'a> {
    exact: HashMap<(&'a str, &'a str), u32>,
    by_symbol: HashMap<&'a str, Vec<u32>>,
    by_id: HashMap<&'a str, Vec<u32>>,
}

fn build_existing_gene_index(genes: &[Gene]) -> ExistingGeneIndex<'_> {
    let mut exact = HashMap::with_capacity(genes.len());
    let mut by_symbol: HashMap<&str, Vec<u32>> = HashMap::new();
    let mut by_id: HashMap<&str, Vec<u32>> = HashMap::new();
    for (idx, g) in genes.iter().enumerate() {
        let Ok(gid) = u32::try_from(idx) else {
            break;
        };
        exact.insert((g.symbol.as_str(), g.id.as_str()), gid);
        if !g.symbol.is_empty() {
            by_symbol.entry(g.symbol.as_str()).or_default().push(gid);
        }
        if !g.id.is_empty() {
            by_id.entry(g.id.as_str()).or_default().push(gid);
        }
    }
    ExistingGeneIndex {
        exact,
        by_symbol,
        by_id,
    }
}

fn resolve_existing_genes(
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
    if !sym.is_empty()
        && let Some(ids) = index.by_symbol.get(sym)
    {
        out.extend(ids.iter().copied().filter(|&gid| in_row(gid)));
    }
    if out.is_empty()
        && !id.is_empty()
        && let Some(ids) = index.by_id.get(id)
    {
        out.extend(ids.iter().copied().filter(|&gid| in_row(gid)));
    }
    out.sort_unstable();
    out.dedup();
    out
}

fn record_merge_origin(origin: &mut Value, entry: Value) {
    let Some(map) = origin.as_object_mut() else {
        return;
    };
    let list = map
        .entry("merged".to_owned())
        .or_insert_with(|| Value::Array(Vec::new()));
    if let Some(arr) = list.as_array_mut() {
        arr.push(entry);
    }
}

fn write_streamed_layer(
    target_path: &Path,
    magic: crate::layer_file::Magic,
    header: &[u8],
    directory: &[u8],
    blocks_file: &mut File,
) -> Result<usize, CoreError> {
    let parent = target_path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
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
