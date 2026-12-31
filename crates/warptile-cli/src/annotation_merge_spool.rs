//! Bounded-RAM site Bloom filter and compacted disk spool for `warptile annotate --merge`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read as _, Seek as _, SeekFrom, Write as _};
use std::path::PathBuf;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{ContigId, CoreError, WindowId};

use crate::annotation_input::{AnnotatedAllele, AnnotationInput};
use crate::annotation_layer::Gene;
use crate::gene_priors::spool_tempfile_in;

/// Maximum buffered incoming alleles held in memory before spilling a sorted chunk to disk.
const SPOOL_ALLELE_LIMIT: usize = 100_000;
/// Maximum open spill files before compacting into one sorted spill file (bounds FDs).
const MAX_OPEN_SPILLS: usize = 16;
/// Minimum Bloom filter size in bits (`64 KiB`).
const MIN_BLOOM_BITS: usize = 64 * 1024 * 8;
/// Maximum Bloom filter size in bits (`64 MiB`).
const MAX_BLOOM_BITS: usize = 64 * 1024 * 1024 * 8;
/// Number of Kirsch-Mitzenmacher probes (~1% FPR at ~10 bits/site).
const BLOOM_PROBES: u64 = 5;

/// Text entry for one incoming record: `(new_text_idx, optional (symbol, gene_id), value)`.
pub(super) type MergeTextEntry = (usize, Option<(String, String)>, String);

/// Dynamically sized Bloom filter (`~10 bits/site`, clamped to `64 KiB..64 MiB`) over
/// `(WindowId, pos_0based, ref, alt)` with zero false negatives.
pub(super) struct SiteBloom {
    words: Vec<u64>,
    mask: u64,
}

impl SiteBloom {
    pub(super) fn for_sites(n_sites: usize) -> Self {
        let target = n_sites
            .saturating_mul(10)
            .clamp(MIN_BLOOM_BITS, MAX_BLOOM_BITS);
        let bits = target.next_power_of_two().min(MAX_BLOOM_BITS);
        let mask = u64::try_from(bits.saturating_sub(1)).unwrap_or(0);
        Self {
            words: vec![0_u64; bits >> 6],
            mask,
        }
    }

    pub(super) fn insert(&mut self, win: WindowId, pos: u32, r: &[u8], a: &[u8]) {
        let (h1, h2) = site_hashes(win, pos, r, a);
        let stride = h2 | 1;
        for i in 0..BLOOM_PROBES {
            let b = h1.wrapping_add(i.wrapping_mul(stride)) & self.mask;
            let word = usize::try_from(b >> 6).unwrap_or(0);
            if let Some(slot) = self.words.get_mut(word) {
                *slot |= 1_u64 << (b & 63);
            }
        }
    }

    pub(super) fn may_contain(&self, win: WindowId, pos: u32, r: &[u8], a: &[u8]) -> bool {
        let (h1, h2) = site_hashes(win, pos, r, a);
        let stride = h2 | 1;
        (0..BLOOM_PROBES).all(|i| {
            let b = h1.wrapping_add(i.wrapping_mul(stride)) & self.mask;
            let word = usize::try_from(b >> 6).unwrap_or(0);
            self.words
                .get(word)
                .is_some_and(|slot| (slot >> (b & 63)) & 1 == 1)
        })
    }
}

fn site_hashes(win: WindowId, pos: u32, r: &[u8], a: &[u8]) -> (u64, u64) {
    let mut h1 = 0xcbf2_9ce4_8422_2325_u64;
    let mut h2 = 0x1000_0000_01b3_u64;
    let mut mix = |bytes: &[u8]| {
        for &b in bytes {
            h1 ^= u64::from(b);
            h1 = h1.wrapping_mul(0x0100_0000_01b3);
            h2 = h2.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ u64::from(b).wrapping_add(0x517c_c1b7);
        }
    };
    mix(&win.contig.0.to_le_bytes());
    mix(&win.window_idx.to_le_bytes());
    mix(&pos.to_le_bytes());
    mix(r);
    mix(&[0xff]);
    mix(a);
    (h1, h2 ^ (h2 >> 33))
}

/// A single incoming record normalized for merging against an existing `.wann` window.
pub(super) struct MergeRecord {
    pub(super) pos_0based: u32,
    pub(super) ref_bases: Vec<u8>,
    pub(super) alt_bases: Vec<u8>,
    pub(super) span: Option<u32>,
    pub(super) svlen: Option<i32>,
    pub(super) of_allele: Vec<f32>,
    pub(super) of_genes: Vec<(String, String, Vec<f32>)>,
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
                if gene.symbol.is_empty() && gene.id.is_empty() {
                    for (slot, &v) in of_allele.iter_mut().zip(&vals) {
                        if !v.is_nan() {
                            *slot = v;
                        }
                    }
                } else {
                    of_genes.push((gene.symbol.clone(), gene.id.clone(), vals));
                }
            }
        }
        let texts = allele
            .texts
            .iter()
            .map(|t| {
                let g_key = t.gene.and_then(|gid| {
                    let g = usize::try_from(gid).ok().and_then(|i| genes.get(i))?;
                    if g.symbol.is_empty() && g.id.is_empty() {
                        None
                    } else {
                        Some((g.symbol.clone(), g.id.clone()))
                    }
                });
                (t.field, g_key, (*t.value).to_owned())
            })
            .collect();
        Self {
            pos_0based: allele.pos_0based,
            ref_bases: allele.ref_bases.clone(),
            alt_bases: allele.alt_bases.clone(),
            span: allele.span,
            svlen: allele.svlen,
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
        w.write_u8(u8::from(self.svlen.is_some()));
        if let Some(svlen) = self.svlen {
            w.write_raw(&svlen.to_le_bytes());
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
        let svlen = if cur.read_u8()? != 0 {
            Some(i32::from_le_bytes(cur.read_array()?))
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
            svlen,
            of_allele,
            of_genes,
            texts,
        })
    }
}

/// Bounded-memory, bounded-FD collector for incoming merge records pre-filtered by [`SiteBloom`].
pub(super) struct MergeSpool {
    valid_windows: BTreeSet<WindowId>,
    bloom: SiteBloom,
    n_fields: usize,
    spool_dir: PathBuf,
    pending: BTreeMap<WindowId, Vec<MergeRecord>>,
    pending_count: usize,
    spills: Vec<File>,
}

impl MergeSpool {
    pub(super) fn new(
        valid_windows: BTreeSet<WindowId>,
        bloom: SiteBloom,
        n_fields: usize,
        spool_dir: PathBuf,
    ) -> Self {
        Self {
            valid_windows,
            bloom,
            n_fields,
            spool_dir,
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
            for allele in &alleles {
                if !self.bloom.may_contain(
                    win_id,
                    allele.pos_0based,
                    &allele.ref_bases,
                    &allele.alt_bases,
                ) {
                    continue;
                }
                self.pending
                    .entry(win_id)
                    .or_default()
                    .push(MergeRecord::from_allele(allele, genes, self.n_fields));
                self.pending_count = self.pending_count.saturating_add(1);
            }
        }
        if self.pending_count >= SPOOL_ALLELE_LIMIT {
            self.flush_spill()?;
            if self.spills.len() >= MAX_OPEN_SPILLS {
                self.compact_spills()?;
            }
        }
        Ok(())
    }

    fn flush_spill(&mut self) -> Result<(), CoreError> {
        if self.pending.is_empty() {
            return Ok(());
        }
        let file = spool_tempfile_in(&self.spool_dir, "create merge spill file")?;
        let mut writer = BufWriter::new(file);
        for (win_id, recs) in std::mem::take(&mut self.pending) {
            write_spill_window(&mut writer, win_id, &recs)?;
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

    fn compact_spills(&mut self) -> Result<(), CoreError> {
        let old = std::mem::take(&mut self.spills);
        let mut cursors = Vec::with_capacity(old.len());
        for f in old {
            cursors.push(ChunkCursor::new(f)?);
        }
        let out = spool_tempfile_in(&self.spool_dir, "create compacted spill")?;
        let mut writer = BufWriter::new(out);
        while let Some(min_win) = cursors
            .iter()
            .filter_map(|c| c.next.as_ref().map(|(w, _)| *w))
            .min()
        {
            let mut merged = Vec::new();
            for c in &mut cursors {
                if c.next.as_ref().is_some_and(|(w, _)| *w == min_win) {
                    if let Some((_, mut recs)) = c.next.take() {
                        merged.append(&mut recs);
                    }
                    c.advance()?;
                }
            }
            if !merged.is_empty() {
                write_spill_window(&mut writer, min_win, &merged)?;
            }
        }
        let mut file = writer
            .into_inner()
            .map_err(|e| CoreError::Storage(format!("flush compacted spill: {e}")))?;
        file.seek(SeekFrom::Start(0))
            .map_err(|e| CoreError::Storage(format!("rewind compacted spill: {e}")))?;
        self.spills.push(file);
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

fn write_spill_window(
    writer: &mut BufWriter<File>,
    win_id: WindowId,
    recs: &[MergeRecord],
) -> Result<(), CoreError> {
    let mut w = WireWriter::new();
    w.write_u16(win_id.contig.0);
    w.write_u32(win_id.window_idx);
    w.write_varint_u64(u64::try_from(recs.len()).unwrap_or(u64::MAX));
    for rec in recs {
        rec.encode(&mut w)?;
    }
    let len = u32::try_from(w.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "merge spill window bytes",
    })?;
    writer
        .write_all(&len.to_le_bytes())
        .and_then(|()| writer.write_all(w.as_slice()))
        .map_err(|e| CoreError::Storage(format!("write merge spill: {e}")))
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
