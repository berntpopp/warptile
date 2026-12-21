//! Dictionary + FSST table for multi-base indel alleles referenced by escape site keys.
//!
//! Unique `(REF, ALT)` pairs are interned in first-seen order; each dictionary index is the
//! `escape_payload_index` carried by an [`crate::snv::EncodedSiteRecord`] whose key uses
//! [`crate::snv::EscapeTag::MultiBaseIndel`]. On the wire every entry is stored as the FSST
//! compression of `REF || ALT` with an explicit `REF` length.

use std::collections::HashMap;

use serde::{Deserialize, Serialize};
use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use super::FsstSymbolTable;
use crate::wire_ext::{codec_err, expect_tag, read_count, read_varint_usize, write_len, write_tag};

const INDEL_DICT_TAG: [u8; 4] = *b"WIDX";

/// One multi-base indel (or MNV) allele.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct IndelAllele {
    /// Reference bases.
    pub ref_bases: Vec<u8>,
    /// Alternate bases.
    pub alt_bases: Vec<u8>,
}

impl IndelAllele {
    /// Creates an allele from byte slices.
    #[must_use]
    pub fn new(ref_bases: &[u8], alt_bases: &[u8]) -> Self {
        Self {
            ref_bases: ref_bases.to_vec(),
            alt_bases: alt_bases.to_vec(),
        }
    }

    fn joined(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(self.ref_bases.len() + self.alt_bases.len());
        out.extend_from_slice(&self.ref_bases);
        out.extend_from_slice(&self.alt_bases);
        out
    }
}

/// Interning dictionary of indel alleles with an FSST-compressed wire form.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct IndelDictionaryCodec {
    table: FsstSymbolTable,
    entries: Vec<IndelAllele>,
    lookup: HashMap<IndelAllele, u32>,
}

impl IndelDictionaryCodec {
    /// Builds a dictionary from `alleles` (deduplicated in first-seen order) and trains the
    /// FSST table on the unique `REF || ALT` strings.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if more than `u32::MAX` unique alleles are given.
    pub fn build(alleles: &[IndelAllele]) -> Result<Self, CoreError> {
        let mut dict = Self::default();
        for allele in alleles {
            dict.intern(allele)?;
        }
        let joined: Vec<Vec<u8>> = dict.entries.iter().map(IndelAllele::joined).collect();
        let samples: Vec<&[u8]> = joined.iter().map(Vec::as_slice).collect();
        dict.table = FsstSymbolTable::train(&samples);
        Ok(dict)
    }

    /// Returns the index of `allele`, appending it if absent (the trained table is kept).
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] when the dictionary exceeds `u32::MAX` entries.
    pub fn intern(&mut self, allele: &IndelAllele) -> Result<u32, CoreError> {
        if let Some(&idx) = self.lookup.get(allele) {
            return Ok(idx);
        }
        let idx = u32::try_from(self.entries.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "indel dictionary size",
        })?;
        self.entries.push(allele.clone());
        self.lookup.insert(allele.clone(), idx);
        Ok(idx)
    }

    /// Returns the dictionary index of `allele`.
    #[must_use]
    pub fn index_of(&self, allele: &IndelAllele) -> Option<u32> {
        self.lookup.get(allele).copied()
    }

    /// Returns the allele stored at `index`.
    #[must_use]
    pub fn get(&self, index: u32) -> Option<&IndelAllele> {
        usize::try_from(index)
            .ok()
            .and_then(|i| self.entries.get(i))
    }

    /// Returns all entries in index order.
    #[must_use]
    pub fn entries(&self) -> &[IndelAllele] {
        &self.entries
    }

    /// Returns the trained FSST table.
    #[must_use]
    pub fn table(&self) -> &FsstSymbolTable {
        &self.table
    }

    /// Returns the number of unique alleles.
    #[must_use]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Returns `true` if the dictionary is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Serializes `tag | fsst table | count | count × (ref_len | codes_len | codes)`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if lengths cannot be framed.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        write_tag(&mut w, INDEL_DICT_TAG);
        self.table.encode_into(&mut w)?;
        write_len(&mut w, self.entries.len(), "indel dictionary count")?;
        let mut joined = Vec::new();
        let mut codes = Vec::new();
        for allele in &self.entries {
            joined.clear();
            joined.extend_from_slice(&allele.ref_bases);
            joined.extend_from_slice(&allele.alt_bases);
            codes.clear();
            self.table.compress_into(&joined, &mut codes);
            write_len(&mut w, allele.ref_bases.len(), "indel REF length")?;
            write_len(&mut w, codes.len(), "indel FSST code length")?;
            w.write_raw(&codes);
        }
        Ok(w.into_bytes())
    }

    /// Parses a dictionary written by [`Self::encode_wire`].
    ///
    /// # Errors
    /// Returns a wire or codec error on truncation, invalid FSST data, inconsistent lengths,
    /// duplicate entries, or trailing bytes.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(bytes);
        expect_tag(&mut cur, INDEL_DICT_TAG)?;
        let table = FsstSymbolTable::decode_from(&mut cur)?;
        let count = read_count(&mut cur, 2, "indel dictionary count")?;
        let mut dict = Self {
            table,
            entries: Vec::with_capacity(count),
            lookup: HashMap::with_capacity(count),
        };
        let mut joined = Vec::new();
        for _ in 0..count {
            let ref_len = read_varint_usize(&mut cur, "indel REF length")?;
            let codes_len = read_varint_usize(&mut cur, "indel FSST code length")?;
            let codes = cur.read_slice(codes_len)?;
            joined.clear();
            dict.table.decompress_into(codes, &mut joined)?;
            let (ref_bases, alt_bases) = joined
                .split_at_checked(ref_len)
                .ok_or_else(|| codec_err("indel REF length exceeds decoded allele"))?;
            let allele = IndelAllele::new(ref_bases, alt_bases);
            let before = dict.entries.len();
            let idx = dict.intern(&allele)?;
            if usize::try_from(idx).ok() != Some(before) {
                return Err(codec_err("duplicate allele in indel dictionary"));
            }
        }
        if !cur.is_eof() {
            return Err(codec_err("trailing bytes after indel dictionary"));
        }
        Ok(dict)
    }
}
