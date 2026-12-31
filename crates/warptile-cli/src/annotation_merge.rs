//! Additive variant-level score merge (`warptile annotate --merge`).
//!
//! Merges new or updated variant-level numeric/text fields from TSV/VCF inputs onto an existing
//! `.wann` annotation layer window-by-window in bounded streaming RAM, preserving all existing
//! transcripts, consequences, genes, existing variant fields, gene-level fields, and VEP provenance.

#[path = "annotation_merge_spool.rs"]
mod spool;
#[path = "annotation_merge_write.rs"]
pub(crate) mod write;

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write as _;
use std::sync::Arc;

use rayon::prelude::*;
use serde_json::{Value, json};
use tracing::warn;
use warptile_core::wire::WireWriter;
use warptile_core::{CoreError, WindowId};

use self::spool::{MergeRecord, MergeSpool, SiteBloom};
use self::write::{
    ExistingGeneIndex, NumUpdates, SharedDictTracker, TextUpdates, build_existing_gene_index,
    build_merged_number_column, make_text_field, promote_shared_dicts, push_dir_entry,
    rebuild_merged_window_text, resolve_existing_genes, rewrite_with_shared_dicts,
    write_streamed_layer,
};
use crate::annotation_input::{AnnotationInput, InputOptions};
use crate::annotation_layer::{
    AnnotationLayer, GeneEffect, LayerHeader, LayerWindow, layer_path, magic_for_version,
};
use crate::annotation_numbers::{NumberColumn, NumberDraft};
use crate::annotation_parquet::open_annotations;
use crate::annotation_read::{NamedText, read_annotations};
use crate::annotation_rules::NumberRule;
use crate::annotation_source::file_entry;
use crate::annotation_text::TextField;
use crate::args_annotate::AnnotateArgs;
use crate::cmd_annotate::sha256_of;
use crate::gene_priors::spool_tempfile_in;
use crate::store_meta_bin::ALLELES_WMETA_ZSTD_LEVEL;
use crate::store_meta_v2::find_pending_sites;
use crate::store_open::open_store_for_read;

/// Number of windows decoded, merged, and compressed per streaming batch.
const MERGE_WINDOW_BATCH: usize = 64;
/// Maximum uncompressed window block size (matches `store_sites::MAX_BLOCK_BYTES`).
const MAX_BLOCK_BYTES: usize = 1 << 30;

struct MergePlan {
    new_num_names: Vec<String>,
    new_num_rules: Vec<NumberRule>,
    new_txt_names: Vec<String>,
    added_num_names: Vec<String>,
    added_txt_names: Vec<String>,
    num_targets: Vec<usize>,
    txt_targets: Vec<usize>,
}

/// Executes `warptile annotate --merge --input <FILE...> --fields <COLS> [--text-fields <COLS>]`.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if the target layer does not exist or 0 alleles match,
/// [`CoreError::Codec`] on legacy/incompatible layers, field collisions, or malformed input, and
/// [`CoreError::Storage`] on I/O errors.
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
    let (_engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    let dir = meta.annotations_dir();
    let mut existing = AnnotationLayer::require_any(&dir, &args.name)?;

    let (merge_plan, mut merged_header) = build_merge_plan(&existing.header, args)?;
    let existing_windows: Vec<WindowId> = existing.windows().map(|(w, _)| w).collect();
    let layer_sites: usize = existing.windows().map(|(_, n)| n).sum();
    let store_sites = meta.region_sites()?.count();
    let skipped_unindexed = store_sites.saturating_sub(layer_sites);
    if skipped_unindexed > 0 {
        let renew = crate::annotation_source::refresh_command(&dir, &args.name, &existing.header);
        warn!(
            "{skipped_unindexed} alleles in the store are absent from annotation {:?} and cannot \
             receive merged scores until it is refreshed (`{renew}`)",
            args.name
        );
    }

    // Size Bloom filter dynamically from `layer_sites` (~10 bits/site, 64 KiB..64 MiB) so
    // non-layer alleles are dropped before spooling even at tens of millions of sites.
    let bloom = build_layer_site_bloom(&mut existing, &existing_windows, layer_sites)?;
    let valid_windows: BTreeSet<WindowId> = existing_windows.iter().copied().collect();
    let options = InputOptions {
        fields: &merge_plan.new_num_names,
        rules: &merge_plan.new_num_rules,
        text_fields: &merge_plan.new_txt_names,
        transcript_flag: args.transcripts_with.as_deref(),
    };
    let contigs = meta.contigs.clone();

    let mut spool = MergeSpool::new(
        valid_windows,
        bloom,
        merge_plan.new_num_names.len(),
        dir.clone(),
    );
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
    let gene_lookup = build_existing_gene_index(&existing_genes);
    let magic = magic_for_version(merged_header.version());

    let mut blocks_file = spool_tempfile_in(&dir, "create temp blocks file")?;
    let mut directory = WireWriter::new();
    let mut matched_alleles = 0_u64;
    let mut unresolved_genes = 0_u64;
    let mut total_windows_written = 0_usize;
    let mut trackers: Vec<SharedDictTracker> = (0..merged_var_texts.len())
        .map(|_| SharedDictTracker::new())
        .collect();
    let track_dicts = !merge_plan.new_txt_names.is_empty();

    for batch_ids in existing_windows.chunks(MERGE_WINDOW_BATCH) {
        let (Some(&first), Some(&last)) = (batch_ids.first(), batch_ids.last()) else {
            continue;
        };
        let loaded = existing.load(first, last)?;
        let mut work = Vec::with_capacity(loaded.len());
        for (win_id, lw) in loaded {
            let recs = spool_reader.take_window(win_id)?;
            work.push((win_id, lw, recs));
        }
        let merged_batch: Vec<(WindowId, LayerWindow, u64, u64)> = work
            .into_par_iter()
            .map(|(win_id, lw, recs)| {
                merge_window(
                    win_id,
                    lw,
                    old_var_num_count,
                    &recs,
                    &gene_lookup,
                    &old_var_texts,
                    &merged_var_texts,
                    &merge_plan,
                    &merged_header,
                )
            })
            .collect::<Result<_, CoreError>>()?;

        if track_dicts {
            for (_, lw, _, _) in &merged_batch {
                for (c, tracker) in trackers.iter_mut().enumerate() {
                    if merged_var_texts
                        .get(c)
                        .is_some_and(|f| f.known_values().is_none())
                    {
                        tracker.observe(lw.text.dictionary(&merged_var_texts, c));
                    }
                }
            }
        }

        let packed_batch: Vec<(WindowId, usize, usize, Vec<u8>, u64, u64)> = merged_batch
            .into_par_iter()
            .map(|(win_id, lw, matched, unres)| {
                let raw_block = lw.encode(win_id, &merged_header)?;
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
                    unres,
                ))
            })
            .collect::<Result<_, CoreError>>()?;

        for (win_id, count, raw_len, compressed, matched, unres) in packed_batch {
            matched_alleles = matched_alleles.saturating_add(matched);
            unresolved_genes = unresolved_genes.saturating_add(unres);
            total_windows_written = total_windows_written.saturating_add(1);
            push_dir_entry(&mut directory, win_id, count, raw_len, &compressed)?;
            blocks_file
                .write_all(&compressed)
                .map_err(|e| CoreError::Storage(format!("write merged block: {e}")))?;
        }
    }

    if unresolved_genes > 0 {
        warn!(
            "merge into {:?}: {unresolved_genes} gene-scoped incoming entries did not match any \
             gene annotated on that allele",
            args.name
        );
    }
    if matched_alleles == 0 {
        return Err(CoreError::NotFound(format!(
            "none of the {} input alleles stored a value on any site in annotation {:?}; \
             check genome build, contig naming, and gene identifiers",
            input.alleles, args.name
        )));
    }

    record_merge_origin(
        &mut merged_header.origin,
        json!({
            "files": merged_files,
            "fields": merge_plan.new_num_names,
            "text_fields": merge_plan.new_txt_names,
            "added_fields": merge_plan.added_num_names,
            "added_text_fields": merge_plan.added_txt_names,
            "alleles_matched": matched_alleles,
            "unresolved_gene_entries": unresolved_genes,
        }),
    );

    // M4: Promote eligible merged text columns (<= 4096 values, <= 256 KiB) to shared dicts.
    let target_path = layer_path(&dir, &args.name)?;
    let bytes =
        if track_dicts && promote_shared_dicts(&mut merged_header, trackers, &merged_var_texts)? {
            let stage_dir = tempfile::tempdir_in(&dir)
                .map_err(|e| CoreError::Storage(format!("create merge stage dir: {e}")))?;
            let stage_path = stage_dir.path().join("stage.wann");
            let prev_header_bytes = {
                let mut h = merged_header.clone();
                let gf = h.detach_gene_fields();
                h.text_fields.clone_from(&merged_var_texts);
                h.set_gene_fields(gf)?;
                h.encode()?
            };
            let _ = write_streamed_layer(
                &stage_path,
                magic,
                &prev_header_bytes,
                directory.as_slice(),
                &mut blocks_file,
            )?;
            rewrite_with_shared_dicts(stage_dir.path(), &target_path, &merged_header, magic)?
        } else {
            let header_bytes = merged_header.encode()?;
            write_streamed_layer(
                &target_path,
                magic,
                &header_bytes,
                directory.as_slice(),
                &mut blocks_file,
            )?
        };

    Ok(json!({
        "status": "annotated",
        "mode": "merge",
        "name": args.name,
        "alleles_in_input": input.alleles,
        "alleles_matched": matched_alleles,
        "unresolved_gene_entries": unresolved_genes,
        "skipped_unindexed_alleles": skipped_unindexed,
        "windows": total_windows_written,
        "fields": merged_header.fields,
        "text_fields": merged_header.text_fields.iter().map(|f| &f.name).collect::<Vec<_>>(),
        "bytes": bytes,
        "origin": merged_header.origin,
    }))
}

fn build_layer_site_bloom(
    existing: &mut AnnotationLayer,
    windows: &[WindowId],
    layer_sites: usize,
) -> Result<SiteBloom, CoreError> {
    let mut bloom = SiteBloom::for_sites(layer_sites);
    for batch in windows.chunks(MERGE_WINDOW_BATCH) {
        let (Some(&first), Some(&last)) = (batch.first(), batch.last()) else {
            continue;
        };
        for (win_id, lw) in existing.load(first, last)? {
            for label in lw.sites.labels()? {
                bloom.insert(win_id, label.pos_0based, label.ref_bases, label.alt_bases);
            }
        }
    }
    Ok(bloom)
}

#[allow(clippy::too_many_lines)]
fn build_merge_plan(
    existing: &LayerHeader,
    args: &AnnotateArgs,
) -> Result<(MergePlan, LayerHeader), CoreError> {
    if existing.has_united_numbers {
        return Err(CoreError::Codec(format!(
            "annotation {:?} uses legacy v1 united numbers; run `warptile annotate --refresh --name {}` \
             before merging",
            args.name, args.name
        )));
    }
    if existing.ignores_rules {
        return Err(CoreError::Codec(format!(
            "annotation {:?} was written by an older version without numeric field rules; run \
             `warptile annotate --refresh --name {}` before merging",
            args.name, args.name
        )));
    }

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
    let mut var_rules: Vec<NumberRule> = (0..var_fields.len()).map(|i| existing.rule(i)).collect();
    let mut merged_var_texts: Vec<TextField> = existing.variant_text_fields().to_vec();

    let mut num_targets = Vec::with_capacity(new_num_names.len());
    let mut added_num_names = Vec::new();
    for (name, &rule) in new_num_names.iter().zip(&new_num_rules) {
        if merged_var_texts.iter().any(|t| t.name == *name) {
            return Err(CoreError::Codec(format!(
                "numeric field {name:?} collides with an existing text field"
            )));
        }
        if let Some(pos) = var_fields.iter().position(|f| f == name) {
            let existing_rule = existing.rule(pos);
            if existing_rule != rule {
                return Err(CoreError::Codec(format!(
                    "cannot change aggregation rule for existing field {name:?} during --merge \
                     (layer uses `{}`, requested `{}`); pass `{name}:{}` or re-import the base \
                     annotation",
                    existing_rule.name(),
                    rule.name(),
                    existing_rule.name()
                )));
            }
            num_targets.push(pos);
        } else {
            num_targets.push(var_fields.len());
            var_fields.push(name.clone());
            var_rules.push(rule);
            added_num_names.push(name.clone());
        }
    }

    let mut txt_targets = Vec::with_capacity(new_txt_names.len());
    let mut added_txt_names = Vec::new();
    for name in &new_txt_names {
        if var_fields.iter().any(|f| f == name) {
            return Err(CoreError::Codec(format!(
                "text field {name:?} collides with an existing numeric field"
            )));
        }
        if let Some(pos) = merged_var_texts.iter().position(|t| t.name == *name) {
            if let Some(slot) = merged_var_texts.get_mut(pos) {
                *slot = make_text_field(name, None)?;
            }
            txt_targets.push(pos);
        } else {
            txt_targets.push(merged_var_texts.len());
            merged_var_texts.push(make_text_field(name, None)?);
            added_txt_names.push(name.clone());
        }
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
            added_num_names,
            added_txt_names,
            num_targets,
            txt_targets,
        },
        merged_header,
    ))
}

#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn merge_window(
    win_id: WindowId,
    mut window: LayerWindow,
    old_var_num_count: usize,
    records: &[MergeRecord],
    gene_lookup: &ExistingGeneIndex<'_>,
    old_var_texts: &[TextField],
    merged_var_texts: &[TextField],
    plan: &MergePlan,
    merged_header: &LayerHeader,
) -> Result<(WindowId, LayerWindow, u64, u64), CoreError> {
    window.numbers.truncate(old_var_num_count);
    let n_sites = window.rows.len();
    let total_var_nums = merged_header.variant_field_count();
    let mut num_updates: Vec<NumUpdates> = vec![BTreeMap::new(); plan.new_num_names.len()];
    let mut txt_updates: Vec<TextUpdates> = vec![BTreeMap::new(); plan.new_txt_names.len()];

    let mut matched_sites: BTreeSet<usize> = BTreeSet::new();
    let mut unresolved = 0_u64;
    let mut promoted_any = false;
    let old_rows = (!records.is_empty()).then(|| window.rows.clone());

    if !records.is_empty() {
        let labels = window.sites.labels()?;
        for rec in records {
            let key = (
                rec.pos_0based,
                rec.ref_bases.as_slice(),
                rec.alt_bases.as_slice(),
                rec.span,
            );
            for site_idx in find_pending_sites(&labels, key, rec.svlen) {
                let known_row: Vec<GeneEffect> = window
                    .rows
                    .get(site_idx)
                    .and_then(Option::as_deref)
                    .map(<[GeneEffect]>::to_vec)
                    .unwrap_or_default();

                let mut stored_any = false;
                for (f_idx, (&rule, updates)) in plan
                    .new_num_rules
                    .iter()
                    .zip(num_updates.iter_mut())
                    .enumerate()
                {
                    let of_allele = rec.of_allele.get(f_idx).copied().unwrap_or(f32::NAN);
                    let mut of_genes = Vec::new();
                    for (sym, id, vals) in &rec.of_genes {
                        let val = vals.get(f_idx).copied().unwrap_or(f32::NAN);
                        if val.is_nan() {
                            continue;
                        }
                        let resolved = resolve_existing_genes(sym, id, &known_row, gene_lookup);
                        if resolved.is_empty() {
                            unresolved = unresolved.saturating_add(1);
                        } else {
                            for gid in resolved {
                                of_genes.push((gid, val));
                            }
                        }
                    }
                    if !of_allele.is_nan() || !of_genes.is_empty() {
                        stored_any = true;
                        let entry = updates.entry(site_idx).or_insert((f32::NAN, Vec::new()));
                        entry.0 = rule.pick(entry.0, of_allele);
                        entry.1.extend(of_genes);
                    }
                }
                for (t_idx, g_key, val) in &rec.texts {
                    let Some(updates) = txt_updates.get_mut(*t_idx) else {
                        continue;
                    };
                    match g_key {
                        None => {
                            stored_any = true;
                            updates
                                .entry((site_idx, None))
                                .or_default()
                                .push(Arc::from(val.as_str()));
                        }
                        Some((sym, id)) => {
                            let resolved = resolve_existing_genes(sym, id, &known_row, gene_lookup);
                            if resolved.is_empty() {
                                unresolved = unresolved.saturating_add(1);
                            } else {
                                stored_any = true;
                                for gid in resolved {
                                    updates
                                        .entry((site_idx, Some(gid)))
                                        .or_default()
                                        .push(Arc::from(val.as_str()));
                                }
                            }
                        }
                    }
                }
                if stored_any {
                    matched_sites.insert(site_idx);
                    if window.rows.get(site_idx).is_some_and(Option::is_none)
                        && let Some(slot) = window.rows.get_mut(site_idx)
                    {
                        *slot = Some(Vec::new());
                        promoted_any = true;
                    }
                }
            }
        }
    }

    // B1: Preserve existing numeric values at untouched sites/genes when overwriting a column.
    let mut new_columns: Vec<Option<NumberColumn>> = (0..total_var_nums)
        .map(|i| window.numbers.get(i).cloned())
        .collect();
    for ((updates, &rule), &target_idx) in num_updates
        .into_iter()
        .zip(&plan.new_num_rules)
        .zip(&plan.num_targets)
    {
        let existing_col = (target_idx < old_var_num_count)
            .then(|| window.numbers.get(target_idx))
            .flatten();
        if updates.is_empty() && existing_col.is_some() {
            continue;
        }
        let col = build_merged_number_column(existing_col, &updates, rule, &window.rows, n_sites);
        if let Some(slot) = new_columns.get_mut(target_idx) {
            *slot = Some(col);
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
            &txt_updates,
            &plan.txt_targets,
        )?;
    }
    let matched = u64::try_from(matched_sites.len()).unwrap_or(u64::MAX);
    Ok((win_id, window, matched, unresolved))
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

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser as _;

    #[derive(clap::Parser)]
    struct Wrap {
        #[command(flatten)]
        args: AnnotateArgs,
    }

    #[test]
    fn build_merge_plan_refuses_legacy_v1_and_v2_layers() {
        let wrap = Wrap::parse_from([
            "annotate", "--store", "s", "--merge", "--input", "x.tsv", "--fields", "SCORE",
        ]);
        let v1 = LayerHeader {
            has_united_numbers: true,
            ..LayerHeader::default()
        };
        assert!(build_merge_plan(&v1, &wrap.args).is_err());

        let v2 = LayerHeader {
            ignores_rules: true,
            ..LayerHeader::default()
        };
        assert!(build_merge_plan(&v2, &wrap.args).is_err());
    }
}
