//! `warptile annotate`: annotation of all alleles from files, or of single alleles by hand.

#[path = "annotation_stream.rs"]
mod annotation_stream;

use std::collections::BTreeSet;
use std::fs::File;
use std::io::Read as _;
use std::path::Path;

use aws_lc_rs::digest::{Context, SHA256};
use serde_json::{Value, json};
use tracing::{info, warn};
use warptile_catalog::{allele_graph_snarl_node, allele_linear_locus, graph_snarl_window_pos};
use warptile_core::{AlleleUid, ConsequenceClass, ConsequenceSet, CoreError, WindowId};
use warptile_io::{decode_uid_hex, encode_uid_hex};

use self::annotation_stream::{JoinTotals, StreamJoin};
use crate::annotation_input::{AnnotationInput, InputOptions};
use crate::annotation_layer::{AnnotationLayer, LayerHeader, layer_path};
use crate::annotation_parquet::{open_annotations, parts_of};
use crate::annotation_read::{NamedText, read_annotations};
use crate::annotation_rules::NumberRule;
use crate::annotation_run::{VepCommand, start_incremental_vep};
use crate::annotation_source::{ImportPlan, file_entry, plan_refresh};
use crate::args_annotate::AnnotateArgs;
use crate::cleanup::after_change;
use crate::cmd_analytics::set as set_value;
use crate::shared_state::changing;
use crate::store_meta::StoreMeta;
use crate::store_open::{open_store_for_read, open_store_for_write, require_store};

/// Executes `warptile annotate`: imports files as an annotation layer, or attaches
/// [`ConsequenceClass`] values to single alleles in both the catalog manifest `.wtl.ann` partition and sidecar [`warptile_stripe::AlleleAnnotationTable`]s.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::NotFound`] if target alleles cannot be resolved.
pub async fn run_annotate(args: &AnnotateArgs) -> Result<serde_json::Value, CoreError> {
    require_store(&args.access).await?;
    changing(&args.access, Box::pin(annotate(args))).await
}

async fn annotate(args: &AnnotateArgs) -> Result<serde_json::Value, CoreError> {
    if args.gene_table.is_some() {
        return crate::annotation_gene_table::run_gene_table(args).await;
    }
    if args.merge {
        return crate::annotation_merge::run_merge(args).await;
    }
    if args.refresh || args.vep.is_some() || !args.input.is_empty() {
        return import(args).await;
    }
    let (mut engine, mut meta, _keyring) = open_store_for_write(&args.access).await?;
    let targets = resolve_annotation_targets(args, &mut meta)?;
    let classes: Vec<ConsequenceClass> = args
        .consequence
        .iter()
        .copied()
        .map(ConsequenceClass::from)
        .collect();
    let consequence_set = ConsequenceSet::of(&classes);

    let mut annotated_uids = Vec::with_capacity(targets.len());
    for (uid, window) in targets {
        engine.set_allele_consequence_in_window(window, uid, consequence_set)?;
        let _row = meta.annotate_allele_in_window(window, uid, &classes)?;
        annotated_uids.push(encode_uid_hex(&uid));
    }
    let snapshot = engine.flush().await?;
    after_change(&mut engine, &args.access).await;
    Ok(json!({
        "status": "annotated",
        "annotated_count": annotated_uids.len(),
        "alleles": annotated_uids,
        "committed_seq": snapshot.seq.0,
    }))
}

/// Joins the alleles of files with those of the store and writes a layer.
#[allow(clippy::too_many_lines)]
async fn import(args: &AnnotateArgs) -> Result<Value, CoreError> {
    let (_engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    let dir = meta.annotations_dir();
    let existing_layer = match AnnotationLayer::open(&dir, &args.name) {
        Ok(layer) => layer,
        Err(err) if !args.refresh && args.vep.is_none() => {
            warn!(
                "existing annotation {:?} is unreadable ({err}); overwriting it without \
                 preserving prior gene-level fields",
                args.name
            );
            None
        }
        Err(err) => return Err(err),
    };
    let had_merged_columns = existing_layer
        .as_ref()
        .is_some_and(|l| l.header.origin.get("merged").is_some());
    let preserved_gene_fields = existing_layer
        .filter(|l| !l.header.gene_fields.is_empty())
        .map(|l| {
            (
                l.header.genes,
                (*l.header.gene_fields).clone(),
                l.header.origin.get("gene_tables").cloned(),
            )
        });
    let plan = plan(args, &dir)?;
    check_text_fields(&plan)?;
    let options = InputOptions {
        fields: &plan.fields,
        rules: &plan.rules,
        text_fields: &plan.text_fields,
        transcript_flag: plan.transcripts_with.as_deref(),
    };
    let contigs = meta.contigs.clone();
    let vep = args.vep.as_ref().map(|program| VepCommand {
        program: program.clone(),
        arguments: args.vep_arguments.clone(),
    });
    let mut input = AnnotationInput::default();
    let mut vep_start = start_incremental_vep(
        vep.as_ref(),
        &dir,
        &args.name,
        &plan,
        &mut meta,
        &contigs,
        &mut input,
        args.full_refresh,
        args.skip_preflight,
    )?;
    if !vep_start.preserved_merged.is_empty() {
        let mut cols: Vec<&str> = vep_start
            .preserved_merged
            .fields
            .iter()
            .map(String::as_str)
            .collect();
        cols.extend(
            vep_start
                .preserved_merged
                .text_fields
                .iter()
                .map(String::as_str),
        );
        info!(
            "annotation {:?}: preserving merged variant column(s) [{}] for previously annotated \
             alleles; newly annotated alleles stay missing in those columns until `warptile \
             annotate --name {} --merge ...` is re-run",
            args.name,
            cols.join(", "),
            args.name
        );
    } else if had_merged_columns && !args.refresh {
        warn!(
            "annotation {:?} previously had variant columns attached via `annotate --merge`; \
             re-apply `warptile annotate --name {} --merge ...` after this import to restore them",
            args.name, args.name
        );
    }

    let mut effective_fields = plan.fields.clone();
    effective_fields.extend(vep_start.preserved_merged.fields.iter().cloned());
    let mut effective_rules = plan.rules.clone();
    effective_rules.extend(vep_start.preserved_merged.rules.iter().copied());
    let mut effective_text_fields = plan.text_fields.clone();
    effective_text_fields.extend(vep_start.preserved_merged.text_fields.iter().cloned());

    let mut join = StreamJoin::new(
        meta.region_sites()?,
        dir.clone(),
        effective_fields.clone(),
        effective_rules.clone(),
        &effective_text_fields,
        vep_start.existing.take(),
        vep.is_some(),
    )?;
    let mut read = |file: NamedText<'_>| {
        let take = |input: &mut AnnotationInput| join.add(input);
        read_annotations(file, &contigs, options, &mut input, take)
    };
    if let Some(mut running) = vep_start.running.take() {
        let output = running.output();
        match read((running.name(), output)) {
            Ok(_) => running.finish()?,
            Err(error) => return Err(running.explain(error)),
        }
    }
    let files = read_files(&plan, options, read)?;
    input.versions.dedup();

    let mut origin = json!({
        "warptile": env!("CARGO_PKG_VERSION"),
        "files": files,
        "annotator": input.versions,
        "transcripts_with": plan.transcripts_with,
        "alleles_in_store": join.total_sites(),
    });
    if let Some(vep) = &vep {
        set_value(&mut origin, "vep", vep.describe());
    }
    if let Some(merged_origin) = vep_start.preserved_merged.origin.take() {
        set_value(&mut origin, "merged", merged_origin);
    }
    let mut header = LayerHeader {
        origin: origin.clone(),
        genes: input.genes.values,
        effects: input.effects.values.clone(),
        fields: effective_fields,
        text_fields: Vec::new(),
        rules: effective_rules,
        has_united_numbers: false,
        ignores_rules: false,
        ..LayerHeader::default()
    };
    if let Some((old_genes, old_gf, old_gt_origin)) = preserved_gene_fields {
        let reserved: BTreeSet<&str> = header
            .fields
            .iter()
            .map(String::as_str)
            .chain(effective_text_fields.iter().map(String::as_str))
            .collect();
        let (remapped, unmapped_new_genes) =
            old_gf.remap_genes(&old_genes, &header.genes, &reserved);
        if !remapped.is_empty() {
            if unmapped_new_genes > 0 {
                warn!(
                    "annotation {:?}: {unmapped_new_genes} new gene(s) introduced during refresh \
                     have missing (NA) values for preserved gene-level fields; re-run `warptile \
                     annotate --name {} --gene-table ...` to populate them",
                    args.name, args.name
                );
            }
            header.set_gene_fields(remapped)?;
            if let Some(gt) = old_gt_origin {
                set_value(&mut origin, "gene_tables", gt);
                header.origin = origin.clone();
            }
        }
    }

    let target_path = layer_path(&dir, &args.name)?;
    let finished = join.finish_and_write(&target_path, &mut header, &mut input.effects)?;
    if finished.totals.annotated == 0 {
        return Err(CoreError::NotFound(format!(
            "none of the {} annotated alleles is in the store; does the file use another genome \
             build?",
            input.alleles
        )));
    }
    if finished.totals.annotated < finished.totals.sites {
        let hint = match vep {
            Some(_) => {
                "; later runs do not send them to VEP again, unless with --force-full-refresh"
            }
            None => "",
        };
        warn!(
            "{} of {} alleles of the store are not in the input and stay without annotation{hint}",
            finished
                .totals
                .sites
                .saturating_sub(finished.totals.annotated),
            finished.totals.sites
        );
    }
    if let Some(vep_cmd) = &vep {
        let mut empty_seen = vep_start.prev_empty_seen;
        let unannotated_sent: Vec<WindowId> = vep_start
            .sent_windows
            .difference(&finished.written_windows)
            .copied()
            .collect();
        if !unannotated_sent.is_empty() {
            let mut sites = meta.region_sites()?;
            for win_id in unannotated_sent {
                let block = sites.read(win_id, win_id)?.window(win_id)?;
                let alleles = block.alleles()?;
                for (idx, site) in block.labels()?.into_iter().enumerate() {
                    if site.alt_bases != b"*"
                        && let Some(&uid) = alleles.get(idx)
                    {
                        empty_seen.insert(uid);
                    }
                }
            }
        }
        crate::annotation_run::cache::commit_vep_seen_uids(&dir, &args.name, vep_cmd, empty_seen);
    } else {
        crate::annotation_run::cache::remove_vep_seen(&dir, &args.name);
    }

    Ok(build_import_report(
        &args.name,
        &origin,
        (input.alleles, input.unknown_contig, input.symbolic),
        &finished.totals,
        &header,
        &effective_text_fields,
        finished.bytes,
        vep_start.alleles_sent,
        finished.retained,
    ))
}

#[allow(clippy::too_many_arguments)]
fn build_import_report(
    name: &str,
    origin: &Value,
    input_counts: (u64, u64, u64),
    totals: &JoinTotals,
    header: &LayerHeader,
    text_fields: &[String],
    bytes: usize,
    vep_alleles_sent: Option<usize>,
    vep_retained: usize,
) -> Value {
    let mut report = json!({
        "status": "annotated",
        "name": name,
        "origin": origin,
        "alleles_in_input": input_counts.0,
        "alleles_in_store": totals.sites,
        "alleles_annotated": totals.annotated,
        "input_on_unknown_contigs": input_counts.1,
        "input_symbolic": input_counts.2,
        "genes": header.genes.iter().filter(|g| !g.symbol.is_empty()).count(),
        "fields": header.fields,
        "text_fields": text_fields,
        "bytes": bytes,
    });
    if let Some(sent) = vep_alleles_sent {
        set_value(&mut report, "vep_alleles_sent", json!(sent));
        set_value(&mut report, "vep_retained_alleles", json!(vep_retained));
    }
    report
}

/// What to import according to the arguments, or according to the layer to refresh.
fn plan(args: &AnnotateArgs, dir: &Path) -> Result<ImportPlan, CoreError> {
    if args.refresh {
        let layer = AnnotationLayer::require_any(dir, &args.name)?;
        return plan_refresh(dir, &args.name, &layer.header, &args.input, sha256_of);
    }
    let names = args.fields.iter().map(|f| NumberRule::split(f));
    let rules = names.clone().map(|(_, rule)| rule);
    Ok(ImportPlan {
        inputs: args.input.clone(),
        fields: names.map(|(name, _)| name.to_owned()).collect(),
        rules: rules.collect(),
        text_fields: args.text_fields.clone(),
        transcripts_with: args.transcripts_with.clone(),
        digests: Vec::new(),
    })
}

/// Reads the files of `plan` and returns their entries for the origin of the layer.
fn read_files(
    plan: &ImportPlan,
    options: InputOptions,
    mut read: impl FnMut(NamedText<'_>) -> Result<&'static str, CoreError> + Send,
) -> Result<Vec<Value>, CoreError> {
    let mut files = Vec::new();
    for (nth, path) in plan.inputs.iter().enumerate() {
        let (format, digest) = rayon::join(
            || read((path, open_annotations(path, options)?)),
            || sha256_of(path),
        );
        let (format, digest) = (format?, digest?);
        if plan.digests.get(nth).is_some_and(|known| *known != digest) {
            return Err(CoreError::Storage(format!(
                "{} changed while it was read",
                path.display()
            )));
        }
        files.push(file_entry(path, &digest, format));
    }
    Ok(files)
}

/// Refuses names that would stand for two columns.
fn check_text_fields(plan: &ImportPlan) -> Result<(), CoreError> {
    let mut seen: BTreeSet<&String> = plan.fields.iter().collect();
    let twice = plan.text_fields.iter().find(|name| !seen.insert(name));
    twice.map_or(Ok(()), |name| {
        Err(CoreError::Codec(format!(
            "{name:?} is named more than once in --fields and --text-fields"
        )))
    })
}

/// SHA-256 of a file, or of all in the directory of vep-rs one after another, in hexadecimal form. Large imports wait for it, and without instructions of the
/// processor for SHA `aws-lc` takes half the time of `sha2`.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors.
pub fn sha256_of(path: &Path) -> Result<String, CoreError> {
    use std::fmt::Write as _;
    let mut hash = Context::new(&SHA256);
    let mut buffer = vec![0_u8; 1 << 20];
    for path in parts_of(path)? {
        let io_err = |e| CoreError::Storage(format!("read {}: {e}", path.display()));
        let mut file = File::open(&path).map_err(io_err)?;
        loop {
            let len = file.read(&mut buffer).map_err(io_err)?;
            if len == 0 {
                break;
            }
            hash.update(buffer.get(..len).unwrap_or_default());
        }
    }
    Ok(hash
        .finish()
        .as_ref()
        .iter()
        .fold(String::new(), |mut text, b| {
            let _ = write!(text, "{b:02x}");
            text
        }))
}

fn resolve_annotation_targets(
    args: &AnnotateArgs,
    meta: &mut StoreMeta,
) -> Result<Vec<(AlleleUid, WindowId)>, CoreError> {
    if let Some(hex) = &args.allele {
        let uid = decode_uid_hex(hex)?;
        let window = if let Some((contig, pos, _)) = allele_linear_locus(&uid) {
            WindowId::from_linear_pos(contig, pos).0
        } else if let Some(start_node) = allele_graph_snarl_node(&uid) {
            graph_snarl_window_pos(start_node).0
        } else {
            return Err(CoreError::InvalidAllele(
                "allele does not carry a linear, repeat, or graph-snarl anchor".to_owned(),
            ));
        };
        return Ok(vec![(uid, window)]);
    }
    let contig_name = args.contig.as_deref().ok_or_else(|| {
        CoreError::Codec("annotate requires --allele or (--contig and --pos)".to_owned())
    })?;
    let pos = args
        .pos
        .ok_or_else(|| CoreError::Codec("annotate requires --pos with --contig".to_owned()))?;
    let contig = meta
        .contigs
        .id_of(contig_name)
        .ok_or_else(|| CoreError::NotFound(format!("contig {contig_name}")))?;
    let mut sites = meta.region_sites()?.at(contig, pos)?;
    if let Some(alt_filter) = &args.alt {
        let want = alt_filter.as_bytes().to_ascii_uppercase();
        sites.retain(|s| s.alt_bases.eq_ignore_ascii_case(&want));
    }
    if sites.is_empty() {
        return Err(CoreError::NotFound(format!(
            "no alleles indexed at {contig_name}:{pos}"
        )));
    }
    let (window, _) = WindowId::from_linear_pos(contig, pos);
    Ok(sites.into_iter().map(|s| (s.allele_uid, window)).collect())
}
