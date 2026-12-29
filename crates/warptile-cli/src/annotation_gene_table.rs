//! Gene-level custom annotation tables stored directly on [`LayerHeader`].
//!
//! Numeric (`Vec<f32>`, `f32::NAN` = missing) and text (sorted interned dictionary + `Vec<u32>`
//! IDs, `u32::MAX` = missing) columns are indexed by `GeneId` (position in [`LayerHeader::genes`]).
//! Joining a gene table updates only the `.wann` header atomically via [`crate::layer_file::change_header`]
//! without decompressing or rewriting per-window allele payloads.

#[path = "annotation_gene_import.rs"]
mod import;

use std::collections::BTreeSet;
use std::sync::Arc;

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use crate::annotation_layer::{GeneEffect, LayerHeader};
use crate::annotation_numbers::{NumberColumn, NumberDraft};
use crate::annotation_rules::NumberRule;
use crate::annotation_text::{TextField, WindowText};

pub use self::import::{run_gene_table, strip_ensembl_version};

/// Magic tag marking the optional trailing gene-field block in a `.wann` header.
const GENE_FIELDS_MAGIC: [u8; 4] = *b"GFLD";
/// Current wire format version of the gene-field header block.
const GENE_FIELDS_VERSION: u8 = 1;
/// Hard cap on gene-level columns per layer to bound decode allocations.
const MAX_GENE_FIELDS: usize = 1024;
/// Hard cap on distinct dictionary values per gene-level text column.
pub(super) const MAX_GENE_DICT: usize = 1 << 20;

/// A per-gene numeric column aligned with [`crate::annotation_layer::LayerHeader::genes`].
#[derive(Debug, Clone, PartialEq)]
pub struct GeneNumberField {
    pub name: String,
    /// One `f32` per gene in `LayerHeader::genes`; `f32::NAN` marks missing values.
    pub values: Vec<f32>,
}

impl GeneNumberField {
    /// Value for `gene_id`, or `f32::NAN` if missing or out of range.
    #[must_use]
    pub fn get(&self, gene_id: u32) -> f32 {
        usize::try_from(gene_id)
            .ok()
            .and_then(|i| self.values.get(i).copied())
            .unwrap_or(f32::NAN)
    }
}

/// A per-gene text column aligned with [`crate::annotation_layer::LayerHeader::genes`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GeneTextField {
    pub name: String,
    /// Sorted, non-empty, unique UTF-8 dictionary values.
    pub dictionary: Vec<Arc<str>>,
    /// Dictionary index per gene in `LayerHeader::genes`; `u32::MAX` marks missing values.
    pub ids: Vec<u32>,
}

impl GeneTextField {
    /// Dictionary index for `gene_id`, or `None` if missing or out of range.
    #[must_use]
    pub fn get_id(&self, gene_id: u32) -> Option<u32> {
        let id = usize::try_from(gene_id)
            .ok()
            .and_then(|i| self.ids.get(i).copied())?;
        (id != u32::MAX).then_some(id)
    }
}

/// Optional gene-level numeric and text columns stored on [`crate::annotation_layer::LayerHeader`].
#[derive(Debug, Clone, Default, PartialEq)]
pub struct GeneFields {
    pub numbers: Vec<GeneNumberField>,
    pub texts: Vec<GeneTextField>,
}

impl GeneFields {
    /// Returns `true` if no gene-level numeric or text columns are attached.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.numbers.is_empty() && self.texts.is_empty()
    }

    /// Finds a gene-level numeric column by exact name.
    #[must_use]
    pub fn find_number(&self, name: &str) -> Option<&GeneNumberField> {
        self.numbers.iter().find(|c| c.name == name)
    }

    /// Checks whether `name` is already used by any gene-level numeric or text column.
    #[must_use]
    pub fn contains(&self, name: &str) -> bool {
        self.numbers.iter().any(|c| c.name == name) || self.texts.iter().any(|c| c.name == name)
    }

    /// Encodes the trailing `GFLD` block if non-empty.
    ///
    /// # Errors
    /// Returns encoding errors if strings exceed `u32::MAX` bytes or lengths disagree with `n_genes`.
    pub fn encode(&self, n_genes: usize, w: &mut WireWriter) -> Result<(), CoreError> {
        if self.is_empty() {
            return Ok(());
        }
        w.write_raw(&GENE_FIELDS_MAGIC);
        w.write_u8(GENE_FIELDS_VERSION);
        w.write_varint_u64(u64::try_from(self.numbers.len()).unwrap_or(u64::MAX));
        for col in &self.numbers {
            if col.values.len() != n_genes {
                return Err(CoreError::Codec(format!(
                    "gene numeric column {:?}: length {} != gene count {n_genes}",
                    col.name,
                    col.values.len()
                )));
            }
            w.write_str_u32(&col.name)?;
            for &val in &col.values {
                w.write_f32(val);
            }
        }
        w.write_varint_u64(u64::try_from(self.texts.len()).unwrap_or(u64::MAX));
        for col in &self.texts {
            if col.ids.len() != n_genes {
                return Err(CoreError::Codec(format!(
                    "gene text column {:?}: length {} != gene count {n_genes}",
                    col.name,
                    col.ids.len()
                )));
            }
            w.write_str_u32(&col.name)?;
            w.write_varint_u64(u64::try_from(col.dictionary.len()).unwrap_or(u64::MAX));
            for entry in &col.dictionary {
                w.write_str_u32(entry)?;
            }
            for &id in &col.ids {
                w.write_u32(id);
            }
        }
        Ok(())
    }

    /// Decodes a trailing `GFLD` block, validating bounds and rejecting collisions with variant fields.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on bad magic, unsupported version, truncated payloads, invalid
    /// dictionary indices, or field-name collisions.
    pub fn decode(
        cur: &mut WireCursor<'_>,
        n_genes: usize,
        variant_numbers: &[String],
        variant_texts: &[TextField],
    ) -> Result<Self, CoreError> {
        let magic = cur.read_array::<4>()?;
        if magic != GENE_FIELDS_MAGIC {
            return Err(CoreError::Codec(
                "annotation layer: unexpected trailing header data".to_owned(),
            ));
        }
        let version = cur.read_u8()?;
        if version != GENE_FIELDS_VERSION {
            return Err(CoreError::Codec(format!(
                "annotation layer: unsupported gene-field block version {version}"
            )));
        }
        let mut seen: BTreeSet<String> = variant_numbers.iter().cloned().collect();
        seen.extend(variant_texts.iter().map(|t| t.name.clone()));

        let n_num = usize::try_from(cur.read_varint_u64()?)
            .map_err(|_| CoreError::Codec("gene-field numeric count overflow".to_owned()))?;
        if n_num > MAX_GENE_FIELDS {
            return Err(CoreError::Codec(format!(
                "annotation layer: too many gene numeric columns ({n_num})"
            )));
        }
        let array_bytes = n_genes
            .checked_mul(4)
            .ok_or_else(|| CoreError::Codec("gene-field array byte size overflow".to_owned()))?;
        let mut numbers = Vec::with_capacity(n_num);
        for _ in 0..n_num {
            let name = cur.read_str_u32()?;
            if name.is_empty() || !seen.insert(name.clone()) {
                return Err(CoreError::Codec(format!(
                    "annotation layer: duplicate or empty gene numeric field {name:?}"
                )));
            }
            if cur.remaining() < array_bytes {
                return Err(CoreError::Codec(
                    "annotation layer: truncated gene numeric column".to_owned(),
                ));
            }
            let mut values = Vec::with_capacity(n_genes);
            for _ in 0..n_genes {
                values.push(cur.read_f32()?);
            }
            numbers.push(GeneNumberField { name, values });
        }

        let n_txt = usize::try_from(cur.read_varint_u64()?)
            .map_err(|_| CoreError::Codec("gene-field text count overflow".to_owned()))?;
        if n_txt > MAX_GENE_FIELDS {
            return Err(CoreError::Codec(format!(
                "annotation layer: too many gene text columns ({n_txt})"
            )));
        }
        let mut texts = Vec::with_capacity(n_txt);
        for _ in 0..n_txt {
            let name = cur.read_str_u32()?;
            if name.is_empty() || !seen.insert(name.clone()) {
                return Err(CoreError::Codec(format!(
                    "annotation layer: duplicate or empty gene text field {name:?}"
                )));
            }
            let dict_len = usize::try_from(cur.read_varint_u64()?).map_err(|_| {
                CoreError::Codec("gene-field dictionary length overflow".to_owned())
            })?;
            if dict_len > MAX_GENE_DICT {
                return Err(CoreError::Codec(format!(
                    "annotation layer: gene text dictionary too large ({dict_len})"
                )));
            }
            let mut dictionary: Vec<Arc<str>> = Vec::with_capacity(dict_len.min(cur.remaining()));
            for _ in 0..dict_len {
                let entry = cur.read_str_u32()?;
                if entry.is_empty() || dictionary.last().is_some_and(|last| **last >= *entry) {
                    return Err(CoreError::Codec(
                        "annotation layer: unsorted or empty gene text dictionary".to_owned(),
                    ));
                }
                dictionary.push(Arc::from(entry));
            }
            if cur.remaining() < array_bytes {
                return Err(CoreError::Codec(
                    "annotation layer: truncated gene text column".to_owned(),
                ));
            }
            let dict_limit = u32::try_from(dictionary.len()).unwrap_or(u32::MAX);
            let mut ids = Vec::with_capacity(n_genes);
            for _ in 0..n_genes {
                let id = cur.read_u32()?;
                if id != u32::MAX && id >= dict_limit {
                    return Err(CoreError::Codec(
                        "annotation layer: gene text index out of range".to_owned(),
                    ));
                }
                ids.push(id);
            }
            texts.push(GeneTextField {
                name,
                dictionary,
                ids,
            });
        }
        Ok(Self { numbers, texts })
    }

    /// Converts gene-level text columns into [`TextField`] descriptors with shared header
    /// dictionaries so `filter/`, `selection/`, `fields`, and `inspect` consume them seamlessly.
    ///
    /// # Errors
    /// Returns encoding/decoding errors if a dictionary is malformed.
    pub fn as_text_fields(&self) -> Result<Vec<TextField>, CoreError> {
        if self.texts.is_empty() {
            return Ok(Vec::new());
        }
        let mut w = WireWriter::new();
        w.write_varint_u64(u64::try_from(self.texts.len()).unwrap_or(u64::MAX));
        for col in &self.texts {
            w.write_str_u32(&col.name)?;
            w.write_u8(1);
            w.write_varint_u64(u64::try_from(col.dictionary.len()).unwrap_or(u64::MAX));
            for entry in &col.dictionary {
                w.write_varint_u64(u64::try_from(entry.len()).unwrap_or(u64::MAX));
                w.write_raw(entry.as_bytes());
            }
        }
        let mut cur = WireCursor::new(w.as_slice());
        TextField::decode_all(&mut cur)
    }

    /// Materializes gene-level numeric columns as [`NumberColumn`]s appended to `numbers` on window decode.
    pub fn append_window_numbers(
        &self,
        rows: &[Option<Vec<GeneEffect>>],
        numbers: &mut Vec<NumberColumn>,
    ) {
        let count = rows.len();
        for col in &self.numbers {
            let mut draft = NumberDraft::new(NumberRule::Largest);
            let mut of_genes = Vec::new();
            for (site, row) in rows.iter().enumerate() {
                let Some(row) = row else { continue };
                if row.is_empty() {
                    continue;
                }
                of_genes.clear();
                of_genes.extend(row.iter().map(|e| (e.gene, col.get(e.gene))));
                draft.add([site, count], f32::NAN, &of_genes, &[]);
            }
            numbers.push(draft.build(rows));
        }
    }

    /// Decodes window text columns, materializing gene-level text columns onto [`WindowText`].
    ///
    /// # Errors
    /// Propagates decoding errors.
    pub fn decode_window_text(
        &self,
        cur: &mut WireCursor<'_>,
        raw: &[u8],
        rows: &[Option<Vec<GeneEffect>>],
        var_texts: &[TextField],
        all_texts: &[TextField],
    ) -> Result<WindowText, CoreError> {
        if self.texts.is_empty() {
            return WindowText::decode(cur, rows, var_texts);
        }
        let start = raw.len().saturating_sub(cur.remaining());
        let _ = WindowText::decode(cur, rows, var_texts)?;
        let end = raw.len().saturating_sub(cur.remaining());
        let var_raw = raw.get(start..end).unwrap_or_default();
        let mut combined = WireWriter::with_capacity(var_raw.len().saturating_add(64));
        combined.write_raw(var_raw);
        for col in &self.texts {
            for row in rows.iter().flatten() {
                combined.write_varint_u64(0);
                for entry in row {
                    combined.write_varint_u64(u64::from(col.get_id(entry.gene).is_some()));
                }
            }
            for row in rows.iter().flatten() {
                for entry in row {
                    if let Some(id) = col.get_id(entry.gene) {
                        combined.write_varint_u64(u64::from(id));
                    }
                }
            }
        }
        let mut combined_cur = WireCursor::new(combined.as_slice());
        WindowText::decode(&mut combined_cur, rows, all_texts)
    }
}

impl LayerHeader {
    /// Number of variant-level numeric fields (before gene-level numeric fields).
    #[must_use]
    pub fn variant_field_count(&self) -> usize {
        self.fields
            .len()
            .saturating_sub(self.gene_fields.numbers.len())
    }

    /// Variant-level numeric field names.
    #[must_use]
    pub fn variant_fields(&self) -> &[String] {
        self.fields
            .get(..self.variant_field_count())
            .unwrap_or_default()
    }

    /// Variant-level text field descriptors.
    #[must_use]
    pub fn variant_text_fields(&self) -> &[TextField] {
        let count = self
            .text_fields
            .len()
            .saturating_sub(self.gene_fields.texts.len());
        self.text_fields.get(..count).unwrap_or_default()
    }

    /// Replaces the gene-level fields and synchronizes [`Self::fields`] and [`Self::text_fields`].
    ///
    /// # Errors
    /// Returns encoding errors if a gene-level text dictionary is malformed.
    pub fn set_gene_fields(&mut self, gene_fields: GeneFields) -> Result<(), CoreError> {
        let var_nums = self.variant_field_count();
        let var_txts = self
            .text_fields
            .len()
            .saturating_sub(self.gene_fields.texts.len());
        self.fields.truncate(var_nums);
        self.text_fields.truncate(var_txts);
        self.fields
            .extend(gene_fields.numbers.iter().map(|c| c.name.clone()));
        self.text_fields.extend(gene_fields.as_text_fields()?);
        self.gene_fields = Arc::new(gene_fields);
        Ok(())
    }

    /// Detaches and returns gene-level fields, leaving only variant-level columns in `self`.
    pub fn detach_gene_fields(&mut self) -> GeneFields {
        let saved = (*self.gene_fields).clone();
        let var_nums = self.variant_field_count();
        let var_txts = self
            .text_fields
            .len()
            .saturating_sub(self.gene_fields.texts.len());
        self.fields.truncate(var_nums);
        self.text_fields.truncate(var_txts);
        self.gene_fields = Arc::default();
        saved
    }

    /// Clone of this header stripped of gene-level columns (for `--refresh` planning).
    #[must_use]
    pub fn without_gene_fields(&self) -> Self {
        let mut out = self.clone();
        let _ = out.detach_gene_fields();
        out
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn gene_fields_wire_roundtrip_and_validation() {
        let gf = GeneFields {
            numbers: vec![GeneNumberField {
                name: "ngs".to_owned(),
                values: vec![0.975, f32::NAN, 0.534],
            }],
            texts: vec![GeneTextField {
                name: "tier".to_owned(),
                dictionary: vec![Arc::from("T1"), Arc::from("T2")],
                ids: vec![0, u32::MAX, 1],
            }],
        };
        let mut w = WireWriter::new();
        gf.encode(3, &mut w).unwrap();
        let bytes = w.into_bytes();

        let mut cur = WireCursor::new(&bytes);
        let decoded = GeneFields::decode(&mut cur, 3, &["CADD".to_owned()], &[]).unwrap();
        assert!(cur.is_eof());
        assert_eq!(decoded.numbers.len(), 1);
        assert_eq!(decoded.numbers[0].get(0), 0.975);
        assert!(decoded.numbers[0].get(1).is_nan());
        assert_eq!(decoded.numbers[0].get(2), 0.534);
        assert_eq!(decoded.texts[0].get_id(0), Some(0));
        assert_eq!(decoded.texts[0].get_id(1), None);
        assert_eq!(decoded.texts[0].get_id(2), Some(1));

        // Variant-field collision is rejected on decode.
        let mut cur_col = WireCursor::new(&bytes);
        assert!(GeneFields::decode(&mut cur_col, 3, &["ngs".to_owned()], &[]).is_err());

        // Truncated payload is rejected before OOM allocation.
        let mut cur_short = WireCursor::new(&bytes[..bytes.len() - 1]);
        assert!(GeneFields::decode(&mut cur_short, 3, &[], &[]).is_err());

        // Wrong magic and wrong version are rejected.
        let mut bad_magic = bytes.clone();
        bad_magic[0] = b'X';
        assert!(GeneFields::decode(&mut WireCursor::new(&bad_magic), 3, &[], &[]).is_err());
        let mut bad_ver = bytes;
        bad_ver[4] = 99;
        assert!(GeneFields::decode(&mut WireCursor::new(&bad_ver), 3, &[], &[]).is_err());
    }
}
