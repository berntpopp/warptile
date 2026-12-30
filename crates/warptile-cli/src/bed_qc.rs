//! 0-based `BED` interval streaming and locus/range QC registration (`--assay-scope`,
//! `--site-qc-fail`, and `--resolution-pass`) for `warptile ingest` and `warptile an`.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use warptile_catalog::{CallsetStatus, ModalityQcState, WarptileEngine};
use warptile_core::{AssayScope, ContigId, CoreError, ModalitySlot, WINDOW_SIZE_BP, WindowId};
use warptile_io::ContigRegistry;

/// Maximum single line length (`1 MiB`) permitted while streaming a `BED` file.
const MAX_BED_LINE_BYTES: usize = 1024 * 1024;
/// Maximum number of base positions expanded into a `resolution_pass` position set per interval.
const MAX_RESOLUTION_PASS_SPAN_BP: u32 = 1_000_000;

/// Streams a 0-based half-open `BED` file (`chrom\tstart\tend`) into `(ContigId, start, end)`
/// tuples, ignoring blank lines, `#` comments, and UCSC `track`/`browser` headers.
///
/// # Errors
/// Returns [`CoreError::Storage`] on open/read failure, [`CoreError::Codec`] on malformed lines,
/// or [`CoreError::InvalidInterval`] if `start > end`.
pub fn load_bed_intervals(
    path: &Path,
    contigs: &mut ContigRegistry,
) -> Result<Vec<(ContigId, u32, u32)>, CoreError> {
    let file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("open BED {}: {e}", path.display())))?;
    let mut reader = BufReader::new(file);
    let mut line_buf = Vec::new();
    let mut intervals = Vec::new();
    let mut line_no: u64 = 0;

    loop {
        line_buf.clear();
        let bytes_read = read_bounded_line(&mut reader, &mut line_buf, path)?;
        if bytes_read == 0 {
            break;
        }
        line_no = line_no.saturating_add(1);
        let text = std::str::from_utf8(&line_buf).map_err(|e| {
            CoreError::Codec(format!(
                "non-UTF8 BED line {line_no} in {}: {e}",
                path.display()
            ))
        })?;
        let trimmed = text.trim();
        if trimmed.is_empty()
            || trimmed.starts_with('#')
            || trimmed.starts_with("track ")
            || trimmed == "track"
            || trimmed.starts_with("browser ")
            || trimmed == "browser"
        {
            continue;
        }
        let mut fields = trimmed.split_ascii_whitespace();
        let chrom = fields.next().ok_or_else(|| {
            CoreError::Codec(format!(
                "missing chrom on BED line {line_no} in {}",
                path.display()
            ))
        })?;
        let start_str = fields.next().ok_or_else(|| {
            CoreError::Codec(format!(
                "missing start on BED line {line_no} in {}",
                path.display()
            ))
        })?;
        let end_str = fields.next().ok_or_else(|| {
            CoreError::Codec(format!(
                "missing end on BED line {line_no} in {}",
                path.display()
            ))
        })?;
        let start: u32 = start_str.parse().map_err(|e| {
            CoreError::Codec(format!(
                "invalid BED start {start_str:?} on line {line_no}: {e}"
            ))
        })?;
        let end: u32 = end_str.parse().map_err(|e| {
            CoreError::Codec(format!(
                "invalid BED end {end_str:?} on line {line_no}: {e}"
            ))
        })?;
        if start > end {
            return Err(CoreError::InvalidInterval { start, end });
        }
        if start == end {
            continue;
        }
        let contig = contigs.register(chrom)?;
        intervals.push((contig, start, end));
    }
    Ok(intervals)
}

/// Applies `--assay-scope`, `--site-qc-fail`, and `--resolution-pass` onto `engine` for `modality`.
///
/// # Errors
/// Propagates `BED` file or coordinate-spec parsing errors.
pub fn apply_modality_scope_and_qc(
    engine: &mut WarptileEngine,
    contigs: &mut ContigRegistry,
    modality: ModalitySlot,
    assay_scope_bed: Option<&Path>,
    site_qc_fail: &[String],
    resolution_pass: &[String],
) -> Result<(), CoreError> {
    if let Some(bed_path) = assay_scope_bed {
        let intervals = load_bed_intervals(bed_path, contigs)?;
        let scope = if intervals.is_empty() {
            AssayScope::Empty
        } else {
            AssayScope::Intervals(intervals)
        };
        set_assay_scope_once(engine, modality, scope)?;
    }
    apply_qc_overrides(engine, contigs, modality, site_qc_fail, resolution_pass)
}

/// Sets the assay scope of `modality`, or widens it to the union of capture kits for `SrsWes`
/// (`#83.5`).
///
/// For `ModalitySlot::SrsWes`, cohorts sequenced on distinct capture kits (e.g. IDT `xGen` +
/// Agilent `SureSelect`) share the `srs-wes` modality; their target BEDs are unioned into the
/// modality's `AssayScope` so variants from every kit stay visible, while per-sample `.wcov`
/// tracks + `--assume-hom-ref-coverage` enforce kit-specific hom-ref promotion. Other modalities
/// keep a single immutable scope while active callsets rely on it.
fn set_assay_scope_once(
    engine: &mut WarptileEngine,
    modality: ModalitySlot,
    scope: AssayScope,
) -> Result<(), CoreError> {
    let in_use = engine
        .callsets()
        .filter(|(_, c)| c.status == CallsetStatus::Active && c.modality == modality)
        .count();
    let current = engine.staged_snapshot().assay_scope(modality).clone();
    if in_use > 0 && normalized(&current) != normalized(&scope) {
        if modality == ModalitySlot::SrsWes
            && !matches!(current, AssayScope::FullGenome)
            && !matches!(scope, AssayScope::FullGenome)
        {
            let merged = union_scopes(&current, &scope);
            tracing::info!(
                modality = ?modality,
                active_callsets = in_use,
                "widening srs-wes AssayScope to the union of capture kits; register per-sample \
                 .wcov target tracks (`warptile coverage --targets`) and use \
                 `--assume-hom-ref-coverage` for kit-specific hom-ref promotion"
            );
            engine.set_assay_scope(modality, merged);
            return Ok(());
        }
        let has = match current {
            AssayScope::FullGenome => "were ingested without --assay-scope",
            AssayScope::Intervals(_) | AssayScope::Empty => "use a different assay scope",
        };
        return Err(CoreError::Codec(format!(
            "--assay-scope: {in_use} active callsets of modality {modality:?} {has}, and a modality has one scope for all callsets; ingest this capture design under another --modality or into another store"
        )));
    }
    engine.set_assay_scope(modality, scope);
    Ok(())
}

/// Union of two [`AssayScope`] values (sorted, merged intervals; `FullGenome` absorbs anything).
fn union_scopes(a: &AssayScope, b: &AssayScope) -> AssayScope {
    let (Some(mut left), Some(right)) = (normalized(a), normalized(b)) else {
        return AssayScope::FullGenome;
    };
    left.extend(right);
    match normalized(&AssayScope::Intervals(left)) {
        Some(merged) if merged.is_empty() => AssayScope::Empty,
        Some(merged) => AssayScope::Intervals(merged),
        None => AssayScope::FullGenome,
    }
}

/// Sorted, merged intervals (`None` for the whole genome).
fn normalized(scope: &AssayScope) -> Option<Vec<(ContigId, u32, u32)>> {
    let mut intervals = match scope {
        AssayScope::FullGenome => return None,
        AssayScope::Empty => Vec::new(),
        AssayScope::Intervals(list) => list.clone(),
    };
    intervals.sort_unstable();
    let mut merged: Vec<(ContigId, u32, u32)> = Vec::with_capacity(intervals.len());
    for (contig, start, end) in intervals {
        match merged.last_mut() {
            Some(last) if last.0 == contig && start <= last.2 => last.2 = last.2.max(end),
            _ => merged.push((contig, start, end)),
        }
    }
    Some(merged)
}

/// Parses and merges `--site-qc-fail` and `--resolution-pass` entries (accepting `chrom:pos`,
/// `chrom:start-end` 0-based half-open intervals, or `BED` file paths) into `engine`'s per-window
/// [`ModalityQcState`] map for `modality`.
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::Storage`], or [`CoreError::InvalidInterval`] on
/// malformed specs or unreadable `BED` files.
pub fn apply_qc_overrides(
    engine: &mut WarptileEngine,
    contigs: &mut ContigRegistry,
    modality: ModalitySlot,
    site_qc_fail: &[String],
    resolution_pass: &[String],
) -> Result<(), CoreError> {
    if site_qc_fail.is_empty() && resolution_pass.is_empty() {
        return Ok(());
    }
    let mut updates: BTreeMap<WindowId, ModalityQcState> = BTreeMap::new();
    let get_state = |updates: &mut BTreeMap<WindowId, ModalityQcState>,
                     engine: &WarptileEngine,
                     win: WindowId| {
        updates.entry(win).or_insert_with(|| {
            engine
                .staged_snapshot()
                .qc_states
                .get(&(win, modality))
                .cloned()
                .unwrap_or_default()
        });
    };

    for spec in site_qc_fail {
        for (contig, start, end) in resolve_spec_intervals(spec, contigs)? {
            for (win, w_start, w_end) in split_interval_by_window(contig, start, end) {
                get_state(&mut updates, engine, win);
                if let Some(state) = updates.get_mut(&win) {
                    if w_end.saturating_sub(w_start) == 1 {
                        state.site_fail.insert(w_start);
                    } else {
                        state.mappability_fail.push((w_start, w_end));
                    }
                }
            }
        }
    }

    for spec in resolution_pass {
        for (contig, start, end) in resolve_spec_intervals(spec, contigs)? {
            let span = end.saturating_sub(start);
            if span > MAX_RESOLUTION_PASS_SPAN_BP {
                return Err(CoreError::Codec(format!(
                    "resolution-pass interval span ({span} bp) exceeds {MAX_RESOLUTION_PASS_SPAN_BP} bp limit"
                )));
            }
            for (win, w_start, w_end) in split_interval_by_window(contig, start, end) {
                get_state(&mut updates, engine, win);
                if let Some(state) = updates.get_mut(&win) {
                    for pos in w_start..w_end {
                        state.resolution_pass.insert(pos);
                    }
                }
            }
        }
    }

    for (window, qc) in updates {
        engine.set_modality_site_qc(window, modality, qc);
    }
    Ok(())
}

fn resolve_spec_intervals(
    raw_spec: &str,
    contigs: &mut ContigRegistry,
) -> Result<Vec<(ContigId, u32, u32)>, CoreError> {
    let trimmed = raw_spec.trim();
    if trimmed.is_empty() {
        return Ok(Vec::new());
    }
    let path_str = trimmed.strip_prefix('@').unwrap_or(trimmed);
    let candidate_path = Path::new(path_str);
    if trimmed.starts_with('@') || candidate_path.is_file() {
        return load_bed_intervals(candidate_path, contigs);
    }
    let (chrom, coord_part) = trimmed.rsplit_once(':').ok_or_else(|| {
        CoreError::Codec(format!(
            "expected 'chrom:pos', 'chrom:start-end', or BED file path, got {trimmed:?}"
        ))
    })?;
    let contig = contigs.register(chrom)?;
    if let Some((s_str, e_str)) = coord_part.split_once('-') {
        let start: u32 = s_str
            .parse()
            .map_err(|e| CoreError::Codec(format!("invalid start in {trimmed:?}: {e}")))?;
        let end: u32 = e_str
            .parse()
            .map_err(|e| CoreError::Codec(format!("invalid end in {trimmed:?}: {e}")))?;
        if start > end {
            return Err(CoreError::InvalidInterval { start, end });
        }
        if start == end {
            return Ok(Vec::new());
        }
        Ok(vec![(contig, start, end)])
    } else {
        let pos: u32 = coord_part
            .parse()
            .map_err(|e| CoreError::Codec(format!("invalid 0-based pos in {trimmed:?}: {e}")))?;
        let end = pos.checked_add(1).ok_or(CoreError::IntegerOverflow {
            context: "locus end coordinate (u32)",
        })?;
        Ok(vec![(contig, pos, end)])
    }
}

fn split_interval_by_window(contig: ContigId, start: u32, end: u32) -> Vec<(WindowId, u32, u32)> {
    let mut chunks = Vec::new();
    let mut cur = start;
    while cur < end {
        let (window, offset) = WindowId::from_linear_pos(contig, cur);
        let remaining_in_win = WINDOW_SIZE_BP.saturating_sub(u32::from(offset.0)).max(1);
        let chunk_end = cur.saturating_add(remaining_in_win).min(end);
        chunks.push((window, cur, chunk_end));
        if chunk_end <= cur {
            break;
        }
        cur = chunk_end;
    }
    chunks
}

fn read_bounded_line<R: BufRead>(
    reader: &mut R,
    buf: &mut Vec<u8>,
    path: &Path,
) -> Result<usize, CoreError> {
    let mut total = 0_usize;
    loop {
        let available = reader
            .fill_buf()
            .map_err(|e| CoreError::Storage(format!("read BED {}: {e}", path.display())))?;
        if available.is_empty() {
            return Ok(total);
        }
        if let Some(nl_pos) = available.iter().position(|&b| b == b'\n') {
            let take = nl_pos.saturating_add(1);
            if total.saturating_add(take) > MAX_BED_LINE_BYTES {
                return Err(CoreError::Codec(format!(
                    "BED line in {} exceeds {MAX_BED_LINE_BYTES} bytes",
                    path.display()
                )));
            }
            if let Some(slice) = available.get(..take) {
                buf.extend_from_slice(slice);
            }
            reader.consume(take);
            return Ok(total.saturating_add(take));
        }
        let chunk_len = available.len();
        if total.saturating_add(chunk_len) > MAX_BED_LINE_BYTES {
            return Err(CoreError::Codec(format!(
                "BED line in {} exceeds {MAX_BED_LINE_BYTES} bytes",
                path.display()
            )));
        }
        buf.extend_from_slice(available);
        reader.consume(chunk_len);
        total = total.saturating_add(chunk_len);
    }
}
