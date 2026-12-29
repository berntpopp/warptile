//! Bounded-RAM disk spool and `WindowText` rebuilding helpers for `warptile annotate --merge`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read as _, Seek as _, SeekFrom, Write as _};
use std::sync::Arc;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{ContigId, CoreError, WindowId};

use crate::annotation_input::{AnnotatedAllele, AnnotationInput};
use crate::annotation_layer::{Gene, GeneEffect};
use crate::annotation_text::{TextDraft, TextField, WindowText, find_text};

/// Maximum buffered incoming alleles held in memory before spilling a sorted chunk to disk.
const SPOOL_ALLELE_LIMIT: usize = 250_000;

/// Text entry for one incoming record: `(new_text_idx, optional (symbol, gene_id), value)`.
pub(super) type MergeTextEntry = (usize, Option<(String, String)>, String);

/// A single incoming record normalized for merging against an existing `.wann` window.
pub(super) struct MergeRecord {
    pub(super) pos_0based: u32,
    pub(super) ref_bases: Vec<u8>,
    pub(super) alt_bases: Vec<u8>,
    pub(super) span: Option<u32>,
    /// Allele-level numeric values (`len == n_new_num`).
    pub(super) of_allele: Vec<f32>,
    /// Gene-level numeric entries: `(symbol, gene_id, values[n_new_num])`.
    pub(super) of_genes: Vec<(String, String, Vec<f32>)>,
    /// Text entries for this allele or its genes.
    pub(super) texts: Vec<MergeTextEntry>,
}

impl MergeRecord {
    fn from_allele(allele: &AnnotatedAllele, genes: &[Gene], n_fields: usize) -> Self {
        let mut of_allele = vec![f32::NAN; n_fields];
        for (f, slot) in of_allele.iter_mut().enumerate() {
            if let Some(&v) = allele.numbers.get(f) {
                *slot = v;
            }
        }
        let mut of_genes = Vec::new();
        for (g_pos, ge) in allele.effects.iter().enumerate() {
            let Some(gene) = usize::try_from(ge.gene).ok().and_then(|i| genes.get(i)) else {
                continue;
            };
            let base = g_pos.saturating_add(1).saturating_mul(n_fields);
            let mut vals = vec![f32::NAN; n_fields];
            for (f, slot) in vals.iter_mut().enumerate() {
                if let Some(&v) = allele.numbers.get(base.saturating_add(f)) {
                    *slot = v;
                }
            }
            if vals.iter().any(|v| !v.is_nan()) {
                of_genes.push((gene.symbol.clone(), gene.id.clone(), vals));
            }
        }
        let texts = allele
            .texts
            .iter()
            .map(|t| {
                let g_key = t.gene.and_then(|gid| {
                    let g = usize::try_from(gid).ok().and_then(|i| genes.get(i))?;
                    Some((g.symbol.clone(), g.id.clone()))
                });
                (t.field, g_key, (*t.value).to_owned())
            })
            .collect();
        Self {
            pos_0based: allele.pos_0based,
            ref_bases: allele.ref_bases.clone(),
            alt_bases: allele.alt_bases.clone(),
            span: allele.span,
            of_allele,
            of_genes,
            texts,
        }
    }

    fn encode(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        w.write_u32(self.pos_0based);
        w.write_bytes_u32(&self.ref_bases)?;
        w.write_bytes_u32(&self.alt_bases)?;
        w.write_u8(u8::from(self.span.is_some()));
        if let Some(span) = self.span {
            w.write_u32(span);
        }
        w.write_varint_u64(u64::try_from(self.of_allele.len()).unwrap_or(u64::MAX));
        for &v in &self.of_allele {
            w.write_f32(v);
        }
        w.write_varint_u64(u64::try_from(self.of_genes.len()).unwrap_or(u64::MAX));
        for (sym, id, vals) in &self.of_genes {
            w.write_str_u32(sym)?;
            w.write_str_u32(id)?;
            for &v in vals {
                w.write_f32(v);
            }
        }
        w.write_varint_u64(u64::try_from(self.texts.len()).unwrap_or(u64::MAX));
        for (field, gene, value) in &self.texts {
            w.write_varint_u64(u64::try_from(*field).unwrap_or(u64::MAX));
            w.write_u8(u8::from(gene.is_some()));
            if let Some((sym, id)) = gene {
                w.write_str_u32(sym)?;
                w.write_str_u32(id)?;
            }
            w.write_str_u32(value)?;
        }
        Ok(())
    }

    fn decode(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        let pos_0based = cur.read_u32()?;
        let ref_bases = cur.read_bytes_u32()?.to_vec();
        let alt_bases = cur.read_bytes_u32()?.to_vec();
        let span = if cur.read_u8()? != 0 {
            Some(cur.read_u32()?)
        } else {
            None
        };
        let n_fields = usize::try_from(cur.read_varint_u64()?)
            .map_err(|_| CoreError::Codec("merge spool: field count".to_owned()))?;
        let mut of_allele = Vec::with_capacity(n_fields);
        for _ in 0..n_fields {
            of_allele.push(cur.read_f32()?);
        }
        let n_genes = usize::try_from(cur.read_varint_u64()?)
            .map_err(|_| CoreError::Codec("merge spool: gene count".to_owned()))?;
        let mut of_genes = Vec::with_capacity(n_genes);
        for _ in 0..n_genes {
            let sym = cur.read_str_u32()?;
            let id = cur.read_str_u32()?;
            let mut vals = Vec::with_capacity(n_fields);
            for _ in 0..n_fields {
                vals.push(cur.read_f32()?);
            }
            of_genes.push((sym, id, vals));
        }
        let n_texts = usize::try_from(cur.read_varint_u64()?)
            .map_err(|_| CoreError::Codec("merge spool: text count".to_owned()))?;
        let mut texts = Vec::with_capacity(n_texts);
        for _ in 0..n_texts {
            let field = usize::try_from(cur.read_varint_u64()?)
                .map_err(|_| CoreError::Codec("merge spool: text index".to_owned()))?;
            let gene = if cur.read_u8()? != 0 {
                Some((cur.read_str_u32()?, cur.read_str_u32()?))
            } else {
                None
            };
            let value = cur.read_str_u32()?;
            texts.push((field, gene, value));
        }
        Ok(Self {
            pos_0based,
            ref_bases,
            alt_bases,
            span,
            of_allele,
            of_genes,
            texts,
        })
    }
}

/// Bounded-memory collector for incoming merge records, spilling sorted chunks when large.
pub(super) struct MergeSpool {
    valid_windows: BTreeSet<WindowId>,
    n_fields: usize,
    pending: BTreeMap<WindowId, Vec<MergeRecord>>,
    pending_count: usize,
    spills: Vec<File>,
}

impl MergeSpool {
    pub(super) fn new(valid_windows: BTreeSet<WindowId>, n_fields: usize) -> Self {
        Self {
            valid_windows,
            n_fields,
            pending: BTreeMap::new(),
            pending_count: 0,
            spills: Vec::new(),
        }
    }

    pub(super) fn ingest(&mut self, input: &mut AnnotationInput) -> Result<(), CoreError> {
        let windows = std::mem::take(&mut input.windows);
        let genes = &input.genes.values;
        for (win_id, alleles) in windows {
            if !self.valid_windows.contains(&win_id) {
                continue;
            }
            let entry = self.pending.entry(win_id).or_default();
            for allele in &alleles {
                entry.push(MergeRecord::from_allele(allele, genes, self.n_fields));
                self.pending_count = self.pending_count.saturating_add(1);
            }
        }
        if self.pending_count >= SPOOL_ALLELE_LIMIT {
            self.flush_spill()?;
        }
        Ok(())
    }

    fn flush_spill(&mut self) -> Result<(), CoreError> {
        if self.pending.is_empty() {
            return Ok(());
        }
        let file = tempfile::tempfile()
            .map_err(|e| CoreError::Storage(format!("create merge spill file: {e}")))?;
        let mut writer = BufWriter::new(file);
        for (win_id, recs) in std::mem::take(&mut self.pending) {
            let mut w = WireWriter::new();
            w.write_u16(win_id.contig.0);
            w.write_u32(win_id.window_idx);
            w.write_varint_u64(u64::try_from(recs.len()).unwrap_or(u64::MAX));
            for rec in &recs {
                rec.encode(&mut w)?;
            }
            let len = u32::try_from(w.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "merge spill window bytes",
            })?;
            writer
                .write_all(&len.to_le_bytes())
                .and_then(|()| writer.write_all(w.as_slice()))
                .map_err(|e| CoreError::Storage(format!("write merge spill: {e}")))?;
        }
        let mut file = writer
            .into_inner()
            .map_err(|e| CoreError::Storage(format!("flush merge spill: {e}")))?;
        file.seek(SeekFrom::Start(0))
            .map_err(|e| CoreError::Storage(format!("rewind merge spill: {e}")))?;
        self.spills.push(file);
        self.pending_count = 0;
        Ok(())
    }

    pub(super) fn finish(mut self) -> Result<SpoolReader, CoreError> {
        if !self.spills.is_empty() && !self.pending.is_empty() {
            self.flush_spill()?;
        }
        let mut readers = Vec::with_capacity(self.spills.len());
        for file in self.spills {
            readers.push(ChunkCursor::new(file)?);
        }
        Ok(SpoolReader {
            in_memory: self.pending,
            spills: readers,
        })
    }
}

struct ChunkCursor {
    reader: BufReader<File>,
    next: Option<(WindowId, Vec<MergeRecord>)>,
}

impl ChunkCursor {
    fn new(file: File) -> Result<Self, CoreError> {
        let mut cursor = Self {
            reader: BufReader::new(file),
            next: None,
        };
        cursor.advance()?;
        Ok(cursor)
    }

    fn advance(&mut self) -> Result<(), CoreError> {
        let mut len_buf = [0_u8; 4];
        match self.reader.read_exact(&mut len_buf) {
            Ok(()) => {}
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => {
                self.next = None;
                return Ok(());
            }
            Err(e) => return Err(CoreError::Storage(format!("read merge spill: {e}"))),
        }
        let len = usize::try_from(u32::from_le_bytes(len_buf)).unwrap_or(0);
        let mut buf = vec![0_u8; len];
        self.reader
            .read_exact(&mut buf)
            .map_err(|e| CoreError::Storage(format!("read merge spill chunk: {e}")))?;
        let mut cur = WireCursor::new(&buf);
        let win_id = WindowId {
            contig: ContigId(cur.read_u16()?),
            window_idx: cur.read_u32()?,
        };
        let count = usize::try_from(cur.read_varint_u64()?)
            .map_err(|_| CoreError::Codec("merge spill record count".to_owned()))?;
        let mut recs = Vec::with_capacity(count);
        for _ in 0..count {
            recs.push(MergeRecord::decode(&mut cur)?);
        }
        self.next = Some((win_id, recs));
        Ok(())
    }
}

pub(super) struct SpoolReader {
    in_memory: BTreeMap<WindowId, Vec<MergeRecord>>,
    spills: Vec<ChunkCursor>,
}

impl SpoolReader {
    /// Returns all incoming merge records for `window` (must be called in ascending `WindowId` order).
    pub(super) fn take_window(&mut self, window: WindowId) -> Result<Vec<MergeRecord>, CoreError> {
        let mut out = self.in_memory.remove(&window).unwrap_or_default();
        for spill in &mut self.spills {
            while let Some((head, _)) = &spill.next {
                match (*head).cmp(&window) {
                    std::cmp::Ordering::Less => spill.advance()?,
                    std::cmp::Ordering::Equal => {
                        if let Some((_, mut recs)) = spill.next.take() {
                            out.append(&mut recs);
                        }
                        spill.advance()?;
                    }
                    std::cmp::Ordering::Greater => break,
                }
            }
        }
        Ok(out)
    }
}

#[allow(clippy::too_many_arguments)]
pub(super) fn rebuild_merged_window_text(
    old_text: &WindowText,
    old_rows: &[Option<Vec<GeneEffect>>],
    new_rows: &[Option<Vec<GeneEffect>>],
    old_var_texts: &[TextField],
    merged_var_texts: &[TextField],
    new_drafts: Vec<TextDraft>,
    txt_targets: &[usize],
    replaces_existing: bool,
) -> Result<WindowText, CoreError> {
    let keep = vec![true; old_rows.len()];
    let mut drafts = old_text.draft(old_rows, old_var_texts, &keep)?;
    drafts.resize_with(merged_var_texts.len(), TextDraft::default);
    for (draft, &target_idx) in new_drafts.into_iter().zip(txt_targets) {
        if let Some(slot) = drafts.get_mut(target_idx) {
            *slot = draft;
        }
    }
    let built = WindowText::build(new_rows, drafts)?;
    if replaces_existing || merged_var_texts.iter().all(|f| f.known_values().is_none()) {
        return Ok(built);
    }
    let mut w = WireWriter::new();
    for (col_idx, field) in merged_var_texts.iter().enumerate() {
        let own_dict = built.dictionary(&[], col_idx);
        if let Some(shared) = field.known_values() {
            encode_remapped_column(&built, col_idx, own_dict, shared, new_rows, &mut w)?;
        } else {
            encode_per_window_column(&built, col_idx, own_dict, new_rows, &mut w);
        }
    }
    let mut cur = WireCursor::new(w.as_slice());
    WindowText::decode(&mut cur, new_rows, merged_var_texts)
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
