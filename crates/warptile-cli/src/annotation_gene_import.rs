//! TSV/gzip parsing and in-place `.wann` header attachment for `warptile annotate --gene-table`.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::{BufRead, Read};
use std::path::Path;
use std::sync::Arc;

use serde_json::{Value, json};
use warptile_core::CoreError;
use warptile_io::open_text;

use super::{GeneNumberField, GeneTextField, MAX_GENE_DICT, MAX_GENE_FIELDS};
use crate::annotation_layer::{AnnotationLayer, Gene, LayerHeader, layer_path};
use crate::annotation_source::file_entry;
use crate::args_annotate::AnnotateArgs;
use crate::cmd_annotate::sha256_of;
use crate::layer_file;
use crate::store_open::open_store_for_read;

/// Priority order for auto-detecting `--gene-key` when omitted.
const AUTO_GENE_KEYS: [&str; 5] = [
    "SYMBOL",
    "GENE",
    "HGNC_SYMBOL",
    "GENE_ID",
    "ENSEMBL_GENE_ID",
];
/// Hard cap on one line of a gene table (16 MiB) to guard against newline-less gzip bombs.
const MAX_LINE_BYTES: u64 = 16 << 20;
/// Maximum encoded `.wann` header length accepted by `layer_file::open_any` (1 GiB).
const MAX_HEADER_BYTES: usize = 1 << 30;

/// Joins a gene-level annotation table onto an existing `.wann` layer in place without rewriting
/// per-window allele payloads.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if the target layer does not exist or 0 genes match,
/// [`CoreError::Codec`] on malformed TSV/columns or variant field collisions, and
/// [`CoreError::Storage`] on I/O errors.
pub async fn run_gene_table(args: &AnnotateArgs) -> Result<Value, CoreError> {
    let Some(table_path) = args.gene_table.as_deref() else {
        return Err(CoreError::Codec("--gene-table path is required".to_owned()));
    };
    if args.fields.is_empty() && args.text_fields.is_empty() {
        return Err(CoreError::Codec(
            "--gene-table requires at least one column via --fields or --text-fields".to_owned(),
        ));
    }
    let (_engine, meta, _keyring) = open_store_for_read(&args.access).await?;
    let dir = meta.annotations_dir();
    let layer = AnnotationLayer::require_any(&dir, &args.name)?;
    let mut header = layer.header;

    validate_requested_gene_fields(&header, &args.fields, &args.text_fields)?;
    let parsed = parse_gene_table(
        table_path,
        args.gene_key.as_deref(),
        &args.fields,
        &args.text_fields,
        &header.genes,
    )?;
    let named_genes = header
        .genes
        .iter()
        .filter(|g| !g.symbol.is_empty() || !g.id.is_empty())
        .count();
    if parsed.matched_genes == 0 {
        return Err(CoreError::NotFound(format!(
            "none of the {} rows in {} matched any of the {named_genes} genes in annotation {:?} \
             (using key column {:?})",
            parsed.table_rows,
            table_path.display(),
            args.name,
            parsed.key_column
        )));
    }

    let mut updated = (*header.gene_fields).clone();
    for num_col in parsed.numbers {
        updated.numbers.retain(|c| c.name != num_col.name);
        updated.texts.retain(|c| c.name != num_col.name);
        updated.numbers.push(num_col);
    }
    for txt_col in parsed.texts {
        updated.numbers.retain(|c| c.name != txt_col.name);
        updated.texts.retain(|c| c.name != txt_col.name);
        updated.texts.push(txt_col);
    }
    if updated.numbers.len() > MAX_GENE_FIELDS || updated.texts.len() > MAX_GENE_FIELDS {
        return Err(CoreError::Codec(format!(
            "gene-table exceeds limit of {MAX_GENE_FIELDS} numeric or text gene columns"
        )));
    }
    header.set_gene_fields(updated)?;

    let digest = sha256_of(table_path)?;
    let mut entry = file_entry(table_path, &digest, "gene_table");
    if let Some(obj) = entry.as_object_mut() {
        obj.insert("gene_key".to_owned(), json!(parsed.key_column));
        obj.insert("fields".to_owned(), json!(args.fields));
        obj.insert("text_fields".to_owned(), json!(args.text_fields));
        obj.insert("matched_genes".to_owned(), json!(parsed.matched_genes));
    }
    record_gene_table_origin(&mut header.origin, entry);

    let encoded_header = header.encode()?;
    if encoded_header.len() > MAX_HEADER_BYTES {
        return Err(CoreError::Codec(format!(
            "encoded annotation header ({} bytes) exceeds maximum limit ({MAX_HEADER_BYTES} bytes)",
            encoded_header.len()
        )));
    }
    let path = layer_path(&dir, &args.name)?;
    layer_file::change_header(&path, |_| Ok(Some(encoded_header)))?;

    let gene_num_names: Vec<&str> = header
        .gene_fields
        .numbers
        .iter()
        .map(|c| c.name.as_str())
        .collect();
    let gene_txt_names: Vec<&str> = header
        .gene_fields
        .texts
        .iter()
        .map(|c| c.name.as_str())
        .collect();
    Ok(json!({
        "status": "annotated",
        "mode": "gene_table",
        "name": args.name,
        "gene_key": parsed.key_column,
        "genes_in_layer": named_genes,
        "genes_in_table": parsed.table_rows,
        "genes_matched": parsed.matched_genes,
        "gene_fields": gene_num_names,
        "gene_text_fields": gene_txt_names,
        "origin": header.origin,
    }))
}

fn record_gene_table_origin(origin: &mut Value, entry: Value) {
    let Some(map) = origin.as_object_mut() else {
        return;
    };
    let list = map
        .entry("gene_tables".to_owned())
        .or_insert_with(|| Value::Array(Vec::new()));
    if let Some(arr) = list.as_array_mut() {
        arr.push(entry);
    }
}

fn validate_requested_gene_fields(
    header: &LayerHeader,
    num_fields: &[String],
    text_fields: &[String],
) -> Result<(), CoreError> {
    let mut seen: BTreeSet<&str> = BTreeSet::new();
    for name in num_fields.iter().chain(text_fields) {
        if name.trim().is_empty() {
            return Err(CoreError::Codec(
                "gene-table field name cannot be empty".to_owned(),
            ));
        }
        if !seen.insert(name.as_str()) {
            return Err(CoreError::Codec(format!(
                "{name:?} is named more than once in --fields and --text-fields"
            )));
        }
        if header.variant_fields().iter().any(|f| f == name) {
            return Err(CoreError::Codec(format!(
                "gene-level field {name:?} collides with an existing variant-level numeric field"
            )));
        }
        if header.variant_text_fields().iter().any(|f| f.name == *name) {
            return Err(CoreError::Codec(format!(
                "gene-level field {name:?} collides with an existing variant-level text field"
            )));
        }
    }
    Ok(())
}

struct ParsedGeneTable {
    key_column: String,
    table_rows: u64,
    matched_genes: usize,
    numbers: Vec<GeneNumberField>,
    texts: Vec<GeneTextField>,
}

/// Strips an Ensembl version suffix (e.g. `ENSG00000123456.12` -> `ENSG00000123456`).
#[must_use]
pub fn strip_ensembl_version(id: &str) -> Option<&str> {
    if !id.starts_with("ENSG") {
        return None;
    }
    let (base, ver) = id.rsplit_once('.')?;
    (!ver.is_empty() && ver.bytes().all(|b| b.is_ascii_digit())).then_some(base)
}

type GeneLookup<'a> = (HashMap<&'a str, Vec<usize>>, HashMap<&'a str, Vec<usize>>);

fn build_gene_lookup(genes: &[Gene]) -> GeneLookup<'_> {
    let mut by_exact: HashMap<&str, Vec<usize>> = HashMap::with_capacity(genes.len() * 2);
    let mut by_base_id: HashMap<&str, Vec<usize>> = HashMap::new();
    for (idx, gene) in genes.iter().enumerate() {
        if !gene.symbol.is_empty() {
            by_exact.entry(gene.symbol.as_str()).or_default().push(idx);
        }
        if !gene.id.is_empty() {
            let entry = by_exact.entry(gene.id.as_str()).or_default();
            if !entry.contains(&idx) {
                entry.push(idx);
            }
            if let Some(base) = strip_ensembl_version(&gene.id) {
                let b_entry = by_base_id.entry(base).or_default();
                if !b_entry.contains(&idx) {
                    b_entry.push(idx);
                }
            }
        }
    }
    (by_exact, by_base_id)
}

fn split_row(line: &str, tab_delimited: bool) -> Vec<&str> {
    if tab_delimited {
        line.split('\t').map(str::trim).collect()
    } else {
        line.split_whitespace().collect()
    }
}

fn is_missing_cell(raw: &str) -> bool {
    raw.is_empty() || raw == "." || raw == "-" || raw.eq_ignore_ascii_case("NA")
}

fn read_line_bounded(
    reader: &mut dyn BufRead,
    buf: &mut String,
    path: &Path,
    line_no: u64,
) -> Result<usize, CoreError> {
    buf.clear();
    let mut raw = Vec::new();
    let n = Read::take(reader, MAX_LINE_BYTES.saturating_add(1))
        .read_until(b'\n', &mut raw)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    if u64::try_from(n).unwrap_or(u64::MAX) > MAX_LINE_BYTES {
        return Err(CoreError::Codec(format!(
            "{} line {}: line exceeds maximum length ({MAX_LINE_BYTES} bytes)",
            path.display(),
            line_no.saturating_add(1)
        )));
    }
    let text = String::from_utf8(raw).map_err(|e| {
        CoreError::Codec(format!(
            "{} line {}: invalid UTF-8 ({e})",
            path.display(),
            line_no.saturating_add(1)
        ))
    })?;
    *buf = text;
    Ok(n)
}

#[allow(clippy::too_many_lines)]
fn parse_gene_table(
    path: &Path,
    gene_key: Option<&str>,
    num_fields: &[String],
    text_fields: &[String],
    genes: &[Gene],
) -> Result<ParsedGeneTable, CoreError> {
    let mut reader = open_text(path)?;
    let mut line = String::new();
    let mut line_no = 0_u64;
    let header_line = loop {
        let n = read_line_bounded(&mut *reader, &mut line, path, line_no)?;
        if n == 0 {
            return Err(CoreError::Codec(format!("{} is empty", path.display())));
        }
        line_no = line_no.saturating_add(1);
        let trimmed = line
            .trim_start_matches('\u{feff}')
            .trim_end_matches(['\n', '\r']);
        if trimmed.trim().is_empty() || trimmed.starts_with("##") {
            continue;
        }
        break trimmed.trim_start_matches('#').to_owned();
    };

    let tab_delimited = header_line.contains('\t');
    let cols = split_row(&header_line, tab_delimited);
    let find_col = |wanted: &str| cols.iter().position(|c| c.eq_ignore_ascii_case(wanted));
    let (key_idx, key_column) = resolve_key_column(path, gene_key, &cols)?;
    let num_indices = resolve_columns(path, "numeric", num_fields, &cols, find_col)?;
    let txt_indices = resolve_columns(path, "text", text_fields, &cols, find_col)?;

    let (by_exact, by_base_id) = build_gene_lookup(genes);
    let n_genes = genes.len();
    let mut num_cols: Vec<Vec<f32>> = vec![vec![f32::NAN; n_genes]; num_fields.len()];
    let mut txt_raw: Vec<Vec<Option<String>>> = vec![vec![None; n_genes]; text_fields.len()];
    let mut matched_mask = vec![false; n_genes];
    let mut table_rows = 0_u64;

    loop {
        let n = read_line_bounded(&mut *reader, &mut line, path, line_no)?;
        if n == 0 {
            break;
        }
        line_no = line_no.saturating_add(1);
        let trimmed = line.trim_end_matches(['\n', '\r']);
        if trimmed.trim().is_empty() || trimmed.trim_start().starts_with('#') {
            continue;
        }
        table_rows = table_rows.saturating_add(1);
        let cells = split_row(trimmed, tab_delimited);
        let key = cells.get(key_idx).copied().unwrap_or("");
        if key.is_empty() {
            continue;
        }
        let targets = by_exact.get(key).or_else(|| {
            strip_ensembl_version(key)
                .and_then(|base| by_exact.get(base).or_else(|| by_base_id.get(base)))
                .or_else(|| by_base_id.get(key))
        });
        let Some(targets) = targets else {
            continue;
        };
        for &gene_idx in targets {
            if let Some(seen_flag) = matched_mask.get_mut(gene_idx) {
                *seen_flag = true;
            }
            for (slot, (&col_idx, name)) in num_indices.iter().zip(num_fields).enumerate() {
                let raw = cells.get(col_idx).copied().unwrap_or("");
                let value = parse_gene_number(path, line_no, name, raw)?;
                if value.is_nan() {
                    continue;
                }
                if let Some(dst) = num_cols.get_mut(slot).and_then(|v| v.get_mut(gene_idx)) {
                    if !dst.is_nan() && dst.to_bits() != value.to_bits() {
                        return Err(CoreError::Codec(format!(
                            "{} line {line_no}: conflicting duplicate value for gene {key:?} in \
                             column {name:?} ({dst} vs {value})",
                            path.display()
                        )));
                    }
                    *dst = value;
                }
            }
            for (slot, (&col_idx, name)) in txt_indices.iter().zip(text_fields).enumerate() {
                let raw = cells.get(col_idx).copied().unwrap_or("");
                if is_missing_cell(raw) {
                    continue;
                }
                if let Some(dst) = txt_raw.get_mut(slot).and_then(|v| v.get_mut(gene_idx)) {
                    if let Some(prev) = dst.as_deref()
                        && prev != raw
                    {
                        return Err(CoreError::Codec(format!(
                            "{} line {line_no}: conflicting duplicate value for gene {key:?} in \
                             column {name:?} ({prev:?} vs {raw:?})",
                            path.display()
                        )));
                    }
                    *dst = Some(raw.to_owned());
                }
            }
        }
    }

    let numbers: Vec<GeneNumberField> = num_fields
        .iter()
        .zip(num_cols)
        .map(|(name, values)| GeneNumberField {
            name: name.clone(),
            values,
        })
        .collect();
    let texts: Vec<GeneTextField> = text_fields
        .iter()
        .zip(txt_raw)
        .map(|(name, raw_col)| intern_gene_text(name.clone(), &raw_col))
        .collect::<Result<_, _>>()?;
    let matched_genes = matched_mask.into_iter().filter(|m| *m).count();
    Ok(ParsedGeneTable {
        key_column,
        table_rows,
        matched_genes,
        numbers,
        texts,
    })
}

fn resolve_key_column(
    path: &Path,
    gene_key: Option<&str>,
    cols: &[&str],
) -> Result<(usize, String), CoreError> {
    let find_col = |wanted: &str| cols.iter().position(|c| c.eq_ignore_ascii_case(wanted));
    if let Some(wanted) = gene_key {
        let Some(idx) = find_col(wanted) else {
            return Err(CoreError::Codec(format!(
                "{}: --gene-key {wanted:?} not found in header (columns: {})",
                path.display(),
                cols.join(", ")
            )));
        };
        Ok((idx, cols.get(idx).copied().unwrap_or(wanted).to_owned()))
    } else {
        let found = AUTO_GENE_KEYS
            .iter()
            .find_map(|candidate| find_col(candidate).map(|i| (i, *candidate)));
        let Some((idx, _)) = found else {
            return Err(CoreError::Codec(format!(
                "{}: could not auto-detect gene key column (expected one of {} or pass \
                 --gene-key; found: {})",
                path.display(),
                AUTO_GENE_KEYS.join(", "),
                cols.join(", ")
            )));
        };
        Ok((idx, cols.get(idx).copied().unwrap_or_default().to_owned()))
    }
}

fn resolve_columns(
    path: &Path,
    kind: &str,
    requested: &[String],
    cols: &[&str],
    find_col: impl Fn(&str) -> Option<usize>,
) -> Result<Vec<usize>, CoreError> {
    requested
        .iter()
        .map(|name| {
            find_col(name).ok_or_else(|| {
                CoreError::Codec(format!(
                    "{}: {kind} field {name:?} not found in header (columns: {})",
                    path.display(),
                    cols.join(", ")
                ))
            })
        })
        .collect()
}

fn parse_gene_number(path: &Path, line_no: u64, name: &str, raw: &str) -> Result<f32, CoreError> {
    if is_missing_cell(raw) || raw.eq_ignore_ascii_case("NaN") {
        return Ok(f32::NAN);
    }
    raw.parse::<f32>()
        .ok()
        .filter(|v| v.is_finite())
        .ok_or_else(|| {
            CoreError::Codec(format!(
                "{} line {line_no}: invalid numeric value {raw:?} in column {name:?}",
                path.display()
            ))
        })
}

fn intern_gene_text(name: String, raw: &[Option<String>]) -> Result<GeneTextField, CoreError> {
    let mut unique: BTreeMap<&str, u32> = BTreeMap::new();
    for cell in raw.iter().flatten() {
        unique.insert(cell.as_str(), 0);
    }
    if unique.len() > MAX_GENE_DICT {
        return Err(CoreError::Codec(format!(
            "gene text field {name:?} has {} distinct values (limit {MAX_GENE_DICT})",
            unique.len()
        )));
    }
    let mut dictionary: Vec<Arc<str>> = Vec::with_capacity(unique.len());
    for (idx, (val, id_slot)) in unique.iter_mut().enumerate() {
        let id = u32::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
            context: "gene text dictionary index",
        })?;
        *id_slot = id;
        dictionary.push(Arc::from(*val));
    }
    let ids: Vec<u32> = raw
        .iter()
        .map(|cell| {
            cell.as_deref()
                .and_then(|s| unique.get(s).copied())
                .unwrap_or(u32::MAX)
        })
        .collect();
    Ok(GeneTextField {
        name,
        dictionary,
        ids,
    })
}
