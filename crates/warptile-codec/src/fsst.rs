//! Pure-Rust, deterministic, `#![forbid(unsafe_code)]` FSST (Fast Static Symbol Table).
//!
//! A table holds up to [`FSST_MAX_SYMBOLS`] symbols of `1..=8` bytes; each compressed code
//! byte `0..=254` expands to one symbol, while [`FSST_ESCAPE`] (`0xFF`) is followed by one
//! literal byte. Training is bottom-up: every pass greedily tokenizes the sample with the
//! current table, counts single tokens and adjacent token pairs, scores each candidate
//! (singletons and 2-token concatenations up to 8 bytes) by `frequency × length`, and keeps
//! the best 255. Ties break on byte order, so training is fully deterministic.
//!
//! Hot compression and decompression operate exclusively on a contiguous `< 16 KiB`
//! L1d-resident `FsstIndex` using 8-byte little-endian word loads and 4-wide unrolled stores.

pub mod indel;
mod index;

use std::collections::{HashMap, HashSet};

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use crate::wire_ext::codec_err;
use index::{FsstIndex, load_tail_u64, pack_symbol_u64};

/// Escape byte introducing one literal byte in the compressed stream.
pub const FSST_ESCAPE: u8 = 0xFF;
/// Maximum number of symbols (codes `0..=254`).
pub const FSST_MAX_SYMBOLS: usize = 255;
/// Maximum symbol length in bytes.
pub const FSST_MAX_SYMBOL_LEN: usize = 8;
/// Number of bottom-up training passes.
pub const FSST_TRAIN_PASSES: usize = 5;
/// Maximum number of sample bytes consumed by training.
pub const FSST_SAMPLE_BUDGET: usize = 32_768;

const TOKEN_SPACE: usize = 512;

#[cold]
#[inline(never)]
fn err_dangling_escape() -> CoreError {
    codec_err("dangling FSST escape byte")
}

#[cold]
#[inline(never)]
fn err_missing_symbol(code: u8) -> CoreError {
    codec_err(format!("FSST code {code} has no symbol"))
}

/// Immutable FSST symbol table backed by a compact L1d-resident longest-match index.
#[derive(Debug, Clone)]
pub struct FsstSymbolTable {
    symbols: Vec<Vec<u8>>,
    index: Box<FsstIndex>,
}

impl PartialEq for FsstSymbolTable {
    fn eq(&self, other: &Self) -> bool {
        self.symbols == other.symbols
    }
}

impl Eq for FsstSymbolTable {}

impl Default for FsstSymbolTable {
    fn default() -> Self {
        Self::empty()
    }
}

impl FsstSymbolTable {
    /// Creates a table without symbols (every byte is escaped).
    #[must_use]
    pub fn empty() -> Self {
        Self {
            symbols: Vec::new(),
            index: Box::new(FsstIndex::empty()),
        }
    }

    /// Builds a table from explicit symbols (code = position).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for more than 255 symbols, symbols outside `1..=8` bytes,
    /// or duplicate symbols.
    pub fn from_symbols(symbols: Vec<Vec<u8>>) -> Result<Self, CoreError> {
        if symbols.len() > FSST_MAX_SYMBOLS {
            return Err(codec_err(format!(
                "FSST table holds at most {FSST_MAX_SYMBOLS} symbols, got {}",
                symbols.len()
            )));
        }
        let mut seen: HashSet<&[u8]> = HashSet::with_capacity(symbols.len());
        for sym in &symbols {
            if sym.is_empty() || sym.len() > FSST_MAX_SYMBOL_LEN {
                return Err(codec_err(format!(
                    "FSST symbol length {} outside 1..={FSST_MAX_SYMBOL_LEN}",
                    sym.len()
                )));
            }
            if !seen.insert(sym.as_slice()) {
                return Err(codec_err("duplicate FSST symbol"));
            }
        }
        drop(seen);
        let mut table = Self {
            symbols,
            index: Box::new(FsstIndex::empty()),
        };
        table.rebuild_index()?;
        Ok(table)
    }

    fn rebuild_index(&mut self) -> Result<(), CoreError> {
        let mut idx = Box::new(FsstIndex::empty());
        let mut ge4: Vec<(usize, u8)> = Vec::new();
        for (pos, sym) in self.symbols.iter().enumerate() {
            let code = u8::try_from(pos).map_err(|_| CoreError::IntegerOverflow {
                context: "FSST symbol code",
            })?;
            let len_u8 = u8::try_from(sym.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "FSST symbol length",
            })?;
            let (word, mask) = pack_symbol_u64(sym);
            let slot = usize::from(code);
            if let Some(w) = idx.sym_u64.get_mut(slot) {
                *w = word;
            }
            if let Some(m) = idx.sym_mask.get_mut(slot) {
                *m = mask;
            }
            if let Some(l) = idx.sym_len.get_mut(slot) {
                *l = len_u8;
            }
            idx.max_sym_len = idx.max_sym_len.max(len_u8);

            match sym.len() {
                0 => return Err(codec_err("empty FSST symbol")),
                1 => {
                    if let Some(&b0) = sym.first()
                        && let Some(s) = idx.single.get_mut(usize::from(b0))
                    {
                        *s = code;
                    }
                }
                2 => {
                    idx.has_len_ge2 = true;
                    idx.insert_slot2(FsstIndex::hash2(word), code);
                }
                3 => {
                    idx.has_len_ge2 = true;
                    idx.insert_slot3(FsstIndex::hash3(word), code);
                }
                len => {
                    idx.has_len_ge2 = true;
                    ge4.push((len, code));
                }
            }
        }
        // Insert in descending length order (8..=4) so slots4[h] stores longest matches first.
        ge4.sort_unstable_by_key(|&(len, code)| (std::cmp::Reverse(len), code));
        for (_, code) in ge4 {
            let word = idx.sym_u64.get(usize::from(code)).copied().unwrap_or(0);
            idx.push_slot4_ordered(FsstIndex::hash4(word), code);
        }
        self.index = idx;
        Ok(())
    }

    /// Returns the symbols in code order.
    #[must_use]
    pub fn symbols(&self) -> &[Vec<u8>] {
        &self.symbols
    }

    /// Returns the number of symbols.
    #[must_use]
    pub fn len(&self) -> usize {
        self.symbols.len()
    }

    /// Returns `true` if the table has no symbols.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.symbols.is_empty()
    }

    #[inline]
    fn scan_input(&self, data: &[u8], mut step: impl FnMut(Option<(u8, usize)>, u8)) {
        let idx = &*self.index;
        let mut pos = 0_usize;
        while pos + 8 <= data.len() {
            let Some(slice) = data.get(pos..pos + 8) else {
                break;
            };
            let Ok(arr) = <[u8; 8]>::try_from(slice) else {
                break;
            };
            let [first, ..] = arr;
            let matched = idx.longest_match_word(u64::from_le_bytes(arr));
            let advance = matched.map_or(1, |(_, len)| len);
            step(matched, first);
            pos += advance;
        }
        while pos < data.len() {
            let Some(tail) = data.get(pos..) else { break };
            let Some(&first) = tail.first() else { break };
            let matched = idx.longest_match_tail(load_tail_u64(tail), tail.len());
            let advance = matched.map_or(1, |(_, len)| len);
            step(matched, first);
            pos += advance;
        }
    }

    /// Greedily tokenizes `data` into token ids (`code` or `256 + literal byte`).
    fn tokenize(&self, data: &[u8], mut emit: impl FnMut(usize, usize)) {
        self.scan_input(data, |matched, first| match matched {
            Some((code, len)) => emit(usize::from(code), len),
            None => emit(256 + usize::from(first), 1),
        });
    }

    /// Returns the byte expansion of token id `token`.
    fn token_bytes(&self, token: usize) -> Option<Vec<u8>> {
        if token < 256 {
            self.symbols.get(token).cloned()
        } else {
            u8::try_from(token - 256).ok().map(|b| vec![b])
        }
    }

    /// Trains a deterministic table from `samples` (truncated to [`FSST_SAMPLE_BUDGET`] bytes).
    #[must_use]
    pub fn train(samples: &[&[u8]]) -> Self {
        let mut budget = FSST_SAMPLE_BUDGET;
        let mut sample: Vec<&[u8]> = Vec::new();
        for s in samples {
            if budget == 0 {
                break;
            }
            let take = s.len().min(budget);
            if let Some(prefix) = s.get(..take) {
                sample.push(prefix);
            }
            budget -= take;
        }
        let mut table = Self::empty();
        for _ in 0..FSST_TRAIN_PASSES {
            let next = table.train_pass(&sample);
            if next == table {
                break;
            }
            table = next;
        }
        table
    }

    fn train_pass(&self, sample: &[&[u8]]) -> Self {
        let mut count1 = vec![0_u64; TOKEN_SPACE];
        let mut count2: HashMap<(usize, usize), u64> = HashMap::new();
        for s in sample {
            let mut prev: Option<usize> = None;
            self.tokenize(s, |token, _| {
                if let Some(c) = count1.get_mut(token) {
                    *c += 1;
                }
                if let Some(p) = prev {
                    *count2.entry((p, token)).or_insert(0) += 1;
                }
                prev = Some(token);
            });
        }
        let mut gains: HashMap<Vec<u8>, u64> = HashMap::new();
        for (token, &count) in count1.iter().enumerate() {
            if count > 0
                && let Some(bytes) = self.token_bytes(token)
            {
                let gain = count.saturating_mul(u64::try_from(bytes.len()).unwrap_or(0));
                *gains.entry(bytes).or_insert(0) += gain;
            }
        }
        for (&(a, b), &count) in &count2 {
            if let (Some(mut left), Some(right)) = (self.token_bytes(a), self.token_bytes(b))
                && left.len() + right.len() <= FSST_MAX_SYMBOL_LEN
            {
                left.extend_from_slice(&right);
                let gain = count.saturating_mul(u64::try_from(left.len()).unwrap_or(0));
                *gains.entry(left).or_insert(0) += gain;
            }
        }
        let mut ranked: Vec<(Vec<u8>, u64)> = gains.into_iter().collect();
        ranked.sort_by(|(ba, ga), (bb, gb)| gb.cmp(ga).then_with(|| ba.cmp(bb)));
        ranked.truncate(FSST_MAX_SYMBOLS);
        let mut symbols: Vec<Vec<u8>> = ranked.into_iter().map(|(bytes, _)| bytes).collect();
        symbols.sort();
        Self::from_symbols(symbols).unwrap_or_default()
    }

    /// Appends compressed code bytes for `input` onto `out`, reusing `out`'s allocation.
    #[inline]
    pub fn compress_into(&self, input: &[u8], out: &mut Vec<u8>) {
        if input.is_empty() {
            return;
        }
        out.reserve(input.len().saturating_mul(2));
        self.scan_input(input, |matched, first| {
            if let Some((code, _)) = matched {
                out.push(code);
            } else {
                out.extend_from_slice(&[FSST_ESCAPE, first]);
            }
        });
    }

    /// Compresses `data` into code bytes.
    #[must_use]
    pub fn compress(&self, data: &[u8]) -> Vec<u8> {
        let mut out = Vec::with_capacity(data.len());
        self.compress_into(data, &mut out);
        out
    }

    /// Expands compressed code bytes `input` onto `out`, reusing `out`'s allocation and
    /// performing 4-wide unrolled 8-byte little-endian symbol stores.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on a dangling escape or a code without a symbol (leaving
    /// `out` truncated back to its prior length).
    #[inline]
    pub fn decompress_into(&self, input: &[u8], out: &mut Vec<u8>) -> Result<(), CoreError> {
        if input.is_empty() {
            return Ok(());
        }
        let start_len = out.len();
        let stride = usize::from(self.index.max_sym_len).max(1);
        let target_len = input
            .len()
            .checked_mul(stride)
            .and_then(|n| n.checked_add(8))
            .and_then(|n| start_len.checked_add(n))
            .ok_or(CoreError::IntegerOverflow {
                context: "FSST decompress buffer",
            })?;
        out.resize(target_len, 0);

        let idx = &*self.index;
        let mut in_pos = 0_usize;
        let mut out_pos = 0_usize;
        if let Some(work) = out.get_mut(start_len..) {
            // 4-wide fast loop: sym_len[0xFF] == 0, so non-zero lengths imply non-escape valid codes!
            while let Some(&[c0, c1, c2, c3]) = input
                .get(in_pos..in_pos + 4)
                .and_then(|s| <&[u8; 4]>::try_from(s).ok())
            {
                let (s0, s1, s2, s3) = (
                    usize::from(c0),
                    usize::from(c1),
                    usize::from(c2),
                    usize::from(c3),
                );
                let l0 = idx.sym_len.get(s0).copied().unwrap_or(0);
                let l1 = idx.sym_len.get(s1).copied().unwrap_or(0);
                let l2 = idx.sym_len.get(s2).copied().unwrap_or(0);
                let l3 = idx.sym_len.get(s3).copied().unwrap_or(0);
                if l0 == 0 || l1 == 0 || l2 == 0 || l3 == 0 {
                    break;
                }
                for (slot, len) in [(s0, l0), (s1, l1), (s2, l2), (s3, l3)] {
                    let word = idx.sym_u64.get(slot).copied().unwrap_or(0);
                    if let Some(dst) = work.get_mut(out_pos..out_pos + 8) {
                        dst.copy_from_slice(&word.to_le_bytes());
                    }
                    out_pos += usize::from(len);
                }
                in_pos += 4;
            }

            while let Some(&code) = input.get(in_pos) {
                if code == FSST_ESCAPE {
                    let Some(&literal) = input.get(in_pos + 1) else {
                        out.truncate(start_len);
                        return Err(err_dangling_escape());
                    };
                    if let Some(dst) = work.get_mut(out_pos) {
                        *dst = literal;
                    }
                    out_pos += 1;
                    in_pos += 2;
                } else {
                    let slot = usize::from(code);
                    let len = idx.sym_len.get(slot).copied().unwrap_or(0);
                    if len == 0 {
                        out.truncate(start_len);
                        return Err(err_missing_symbol(code));
                    }
                    let word = idx.sym_u64.get(slot).copied().unwrap_or(0);
                    if let Some(dst) = work.get_mut(out_pos..out_pos + 8) {
                        dst.copy_from_slice(&word.to_le_bytes());
                    }
                    out_pos += usize::from(len);
                    in_pos += 1;
                }
            }
        }
        out.truncate(start_len + out_pos);
        Ok(())
    }

    /// Expands compressed code bytes back into the original data.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on a dangling escape or a code without a symbol.
    pub fn decompress(&self, codes: &[u8]) -> Result<Vec<u8>, CoreError> {
        let mut out = Vec::new();
        self.decompress_into(codes, &mut out)?;
        Ok(out)
    }

    /// Appends the table: `count: u8 | count × (len: u8 | bytes)`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if the table invariants were violated.
    pub fn encode_into(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        let count = u8::try_from(self.symbols.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "FSST symbol count",
        })?;
        w.write_u8(count);
        for sym in &self.symbols {
            let len = u8::try_from(sym.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "FSST symbol length",
            })?;
            w.write_u8(len);
            w.write_raw(sym);
        }
        Ok(())
    }

    /// Reads a table written by [`Self::encode_into`].
    ///
    /// # Errors
    /// Returns a wire or validation error for malformed input.
    pub fn decode_from(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        let count = cur.read_u8()?;
        let mut symbols = Vec::with_capacity(usize::from(count));
        for _ in 0..count {
            let len = cur.read_u8()?;
            symbols.push(cur.read_slice(usize::from(len))?.to_vec());
        }
        Self::from_symbols(symbols)
    }

    /// Serializes the table into a standalone buffer.
    ///
    /// # Errors
    /// See [`Self::encode_into`].
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        self.encode_into(&mut w)?;
        Ok(w.into_bytes())
    }

    /// Parses a standalone table buffer, rejecting trailing bytes.
    ///
    /// # Errors
    /// See [`Self::decode_from`]; also fails on trailing data.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(bytes);
        let table = Self::decode_from(&mut cur)?;
        if !cur.is_eof() {
            return Err(codec_err("trailing bytes after FSST symbol table"));
        }
        Ok(table)
    }
}
