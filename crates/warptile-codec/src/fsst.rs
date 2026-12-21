//! Pure-Rust, deterministic, `#![forbid(unsafe_code)]` FSST (Fast Static Symbol Table).
//!
//! A table holds up to [`FSST_MAX_SYMBOLS`] symbols of `1..=8` bytes; each compressed code
//! byte `0..=254` expands to one symbol, while [`FSST_ESCAPE`] (`0xFF`) is followed by one
//! literal byte. Training is bottom-up: every pass greedily tokenizes the sample with the
//! current table, counts single tokens and adjacent token pairs, scores each candidate
//! (singletons and 2-token concatenations up to 8 bytes) by `frequency × length`, and keeps
//! the best 255. Ties break on byte order, so training is fully deterministic.

pub mod indel;

use std::collections::{HashMap, HashSet};

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use crate::wire_ext::codec_err;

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
const PREFIX_BUCKETS: usize = 65_536;

/// Immutable FSST symbol table with a two-byte-prefix longest-match index.
#[derive(Debug, Clone)]
pub struct FsstSymbolTable {
    symbols: Vec<Vec<u8>>,
    single: Vec<Option<u8>>,
    by_prefix: Vec<Vec<u8>>,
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
            single: vec![None; 256],
            by_prefix: Vec::new(),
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
            single: vec![None; 256],
            by_prefix: Vec::new(),
        };
        table.rebuild_index()?;
        Ok(table)
    }

    fn rebuild_index(&mut self) -> Result<(), CoreError> {
        let mut by_prefix: Vec<Vec<u8>> = Vec::new();
        for (idx, sym) in self.symbols.iter().enumerate() {
            let code = u8::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
                context: "FSST symbol code",
            })?;
            match sym.as_slice() {
                [b0] => {
                    if let Some(slot) = self.single.get_mut(usize::from(*b0)) {
                        *slot = Some(code);
                    }
                }
                [b0, b1, ..] => {
                    if by_prefix.is_empty() {
                        by_prefix = vec![Vec::new(); PREFIX_BUCKETS];
                    }
                    let key = (usize::from(*b0) << 8) | usize::from(*b1);
                    if let Some(bucket) = by_prefix.get_mut(key) {
                        bucket.push(code);
                    }
                }
                [] => return Err(codec_err("empty FSST symbol")),
            }
        }
        let symbols = &self.symbols;
        for bucket in &mut by_prefix {
            bucket.sort_by_key(|&code| {
                let len = symbols.get(usize::from(code)).map_or(0, Vec::len);
                (std::cmp::Reverse(len), code)
            });
        }
        self.by_prefix = by_prefix;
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

    /// Finds the longest symbol prefixing `rest`, returning `(code, length)`.
    fn longest_match(&self, rest: &[u8]) -> Option<(u8, usize)> {
        if let [b0, b1, ..] = rest {
            let key = (usize::from(*b0) << 8) | usize::from(*b1);
            if let Some(bucket) = self.by_prefix.get(key) {
                for &code in bucket {
                    if let Some(sym) = self.symbols.get(usize::from(code))
                        && rest.starts_with(sym)
                    {
                        return Some((code, sym.len()));
                    }
                }
            }
        }
        let first = rest.first()?;
        self.single
            .get(usize::from(*first))
            .copied()
            .flatten()
            .map(|code| (code, 1))
    }

    /// Greedily tokenizes `data` into token ids (`code` or `256 + literal byte`).
    fn tokenize(&self, data: &[u8], mut emit: impl FnMut(usize, usize)) {
        let mut rest = data;
        while let Some(&first) = rest.first() {
            let (token, len) = match self.longest_match(rest) {
                Some((code, len)) => (usize::from(code), len),
                None => (256 + usize::from(first), 1),
            };
            emit(token, len);
            rest = rest.get(len..).unwrap_or_default();
        }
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

    /// Compresses `data` into code bytes.
    #[must_use]
    pub fn compress(&self, data: &[u8]) -> Vec<u8> {
        let mut out = Vec::with_capacity(data.len());
        let mut rest = data;
        while let Some(&first) = rest.first() {
            let len = if let Some((code, len)) = self.longest_match(rest) {
                out.push(code);
                len
            } else {
                out.push(FSST_ESCAPE);
                out.push(first);
                1
            };
            rest = rest.get(len..).unwrap_or_default();
        }
        out
    }

    /// Expands compressed code bytes back into the original data.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on a dangling escape or a code without a symbol.
    pub fn decompress(&self, codes: &[u8]) -> Result<Vec<u8>, CoreError> {
        let mut out = Vec::with_capacity(codes.len().saturating_mul(2));
        let mut iter = codes.iter();
        while let Some(&code) = iter.next() {
            if code == FSST_ESCAPE {
                let literal = iter
                    .next()
                    .ok_or_else(|| codec_err("dangling FSST escape byte"))?;
                out.push(*literal);
            } else {
                let sym = self
                    .symbols
                    .get(usize::from(code))
                    .ok_or_else(|| codec_err(format!("FSST code {code} has no symbol")))?;
                out.extend_from_slice(sym);
            }
        }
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
