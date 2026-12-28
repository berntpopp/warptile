//! Co-partitioned per-window `AlleleAnnotationTable` (`.wtl.ann`) with Roaring consequence
//! bitmaps for microsecond predicate pushdown.

use std::collections::{BTreeMap, HashMap};

use croaring::Bitmap;
use serde::{Deserialize, Serialize};
use warptile_core::wire::{MAGIC_ANNOTATION_V1, WireCursor, WireWriter};
use warptile_core::{AlleleUid, CoreError, FieldId, WindowId};
pub use warptile_core::{CONSEQUENCE_CLASS_COUNT, ConsequenceClass, ConsequenceSet};

use crate::wirefmt::{
    expect_eof, finish_with_crc, len_u32, read_bitmap, read_count, read_uid, read_window,
    split_verified, write_bitmap, write_count, write_uid, write_window,
};

/// Detached clinical annotation column: HGNC gene symbol.
pub const FIELD_GENE_SYMBOL: FieldId = FieldId(FieldId::ANNOTATION_BASE.0);
/// Detached clinical annotation column: `AlphaMissense` pathogenicity score (`0.0..=1.0`).
pub const FIELD_ALPHAMISSENSE: FieldId = FieldId(FieldId::ANNOTATION_BASE.0 + 1);
/// Detached clinical annotation column: `SpliceAI` max delta score (`DS_MAX`, `0.0..=1.0`).
pub const FIELD_SPLICEAI_DS_MAX: FieldId = FieldId(FieldId::ANNOTATION_BASE.0 + 2);
/// Detached clinical annotation column: `CADD` v1.7 PHRED-scaled deleteriousness score.
pub const FIELD_CADD_V17_PHRED: FieldId = FieldId(FieldId::ANNOTATION_BASE.0 + 3);
/// Detached clinical annotation column: `ClinVar` clinical significance (`CLNSIG`).
pub const FIELD_CLINVAR_CLNSIG: FieldId = FieldId(FieldId::ANNOTATION_BASE.0 + 4);
/// Detached clinical annotation column: `ClinVar` review status gold stars (`0..=4`).
pub const FIELD_CLINVAR_REVIEW_STARS: FieldId = FieldId(FieldId::ANNOTATION_BASE.0 + 5);
/// Detached clinical annotation column: external reference population frequency (`gnomAD` AF).
pub const FIELD_GNOMAD_AF: FieldId = FieldId(FieldId::ANNOTATION_BASE.0 + 6);

/// Canonical `ClinVar` clinical significance classification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum ClinVarSignificance {
    /// `ClinVar` Pathogenic.
    Pathogenic,
    /// `ClinVar` Likely pathogenic (including `Pathogenic/Likely_pathogenic`).
    LikelyPathogenic,
    /// Variant of uncertain significance (`VUS`).
    Uncertain,
    /// Conflicting classifications of pathogenicity.
    Conflicting,
    /// `ClinVar` Likely benign.
    LikelyBenign,
    /// `ClinVar` Benign.
    Benign,
    /// Other/non-pathogenicity classification (e.g., drug response, risk factor).
    Other,
}

impl ClinVarSignificance {
    /// Parses a `ClinVar` `CLNSIG` string (case-insensitive, handling `/` and `_` separators).
    #[must_use]
    pub fn from_clnsig_str(raw: &str) -> Option<Self> {
        let trimmed = raw.trim();
        if trimmed.is_empty() || trimmed == "." {
            return None;
        }
        let lower = trimmed.to_ascii_lowercase();
        if lower.contains("conflict") {
            return Some(Self::Conflicting);
        }
        if lower.contains("likely_pathogenic") || lower.contains("likely pathogenic") {
            return if lower.starts_with("pathogenic/") || lower.starts_with("pathogenic|") {
                Some(Self::Pathogenic)
            } else {
                Some(Self::LikelyPathogenic)
            };
        }
        if lower.contains("pathogenic") {
            return Some(Self::Pathogenic);
        }
        if lower.contains("likely_benign") || lower.contains("likely benign") {
            return Some(Self::LikelyBenign);
        }
        if lower.contains("benign") {
            return Some(Self::Benign);
        }
        if lower.contains("uncertain") || lower.contains("vus") {
            return Some(Self::Uncertain);
        }
        Some(Self::Other)
    }

    /// Canonical wire/TSV token.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Pathogenic => "Pathogenic",
            Self::LikelyPathogenic => "Likely_pathogenic",
            Self::Uncertain => "Uncertain_significance",
            Self::Conflicting => "Conflicting",
            Self::LikelyBenign => "Likely_benign",
            Self::Benign => "Benign",
            Self::Other => "Other",
        }
    }

    /// Returns `true` for Pathogenic or Likely pathogenic classifications.
    #[must_use]
    pub const fn is_pathogenic_or_likely(self) -> bool {
        matches!(self, Self::Pathogenic | Self::LikelyPathogenic)
    }

    /// Returns `true` for Benign or Likely benign classifications.
    #[must_use]
    pub const fn is_benign_or_likely(self) -> bool {
        matches!(self, Self::Benign | Self::LikelyBenign)
    }
}

/// Pre-indexed clinical pathogenicity annotations (`AlphaMissense`, `SpliceAI`, `CADD` v1.7,
/// `ClinVar`, `gnomAD` AF, and gene symbol) stored in detached columns of [`AlleleAnnotationTable`].
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ClinicalScores {
    /// HGNC gene symbol.
    pub gene_symbol: Option<String>,
    /// `AlphaMissense` pathogenicity score in `[0.0, 1.0]`.
    pub alpha_missense: Option<f32>,
    /// `SpliceAI` maximum delta score (`DS_MAX`) in `[0.0, 1.0]`.
    pub spliceai_ds_max: Option<f32>,
    /// `CADD` v1.7 PHRED-scaled deleteriousness score (`>= 0.0`).
    pub cadd_v17_phred: Option<f32>,
    /// `ClinVar` clinical significance.
    pub clinvar_clnsig: Option<ClinVarSignificance>,
    /// `ClinVar` review status gold stars (`0..=4`).
    pub clinvar_review_stars: Option<u8>,
    /// External population allele frequency (e.g., `gnomAD` AF).
    pub gnomad_af: Option<f64>,
}

/// Detached annotation column (one string per allele row).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AnnotationColumn {
    /// Swap generation (starts at `1`).
    pub generation: u64,
    /// Row-aligned values.
    pub values: Vec<String>,
}

/// One row per unique `AlleleUid` in a `64 kb` window.
#[derive(Debug, Clone)]
pub struct AlleleAnnotationTable {
    window: WindowId,
    uids: Vec<AlleleUid>,
    row_of: HashMap<AlleleUid, u32>,
    consequences: Vec<ConsequenceSet>,
    bitmaps: [Bitmap; CONSEQUENCE_CLASS_COUNT],
    columns: BTreeMap<FieldId, AnnotationColumn>,
}

impl PartialEq for AlleleAnnotationTable {
    fn eq(&self, other: &Self) -> bool {
        self.window == other.window
            && self.uids == other.uids
            && self.consequences == other.consequences
            && self.bitmaps == other.bitmaps
            && self.columns == other.columns
    }
}

impl Eq for AlleleAnnotationTable {}

impl AlleleAnnotationTable {
    /// Creates an empty table for `window`.
    #[must_use]
    pub fn new(window: WindowId) -> Self {
        Self {
            window,
            uids: Vec::new(),
            row_of: HashMap::new(),
            consequences: Vec::new(),
            bitmaps: std::array::from_fn(|_| Bitmap::new()),
            columns: BTreeMap::new(),
        }
    }

    /// Host window.
    #[must_use]
    pub const fn window(&self) -> WindowId {
        self.window
    }

    /// Number of rows.
    #[must_use]
    pub fn len(&self) -> usize {
        self.uids.len()
    }

    /// Returns `true` if the table has no rows.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.uids.is_empty()
    }

    /// Inserts `uid` (or merges consequences into its existing row) and returns its `row_id`.
    ///
    /// New rows extend every detached column with an empty string.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] past `u32::MAX` rows.
    pub fn insert_allele(
        &mut self,
        uid: AlleleUid,
        classes: &[ConsequenceClass],
    ) -> Result<u32, CoreError> {
        let set = ConsequenceSet::of(classes);
        let row = if let Some(&row) = self.row_of.get(&uid) {
            row
        } else {
            let row = len_u32(self.uids.len(), "annotation row count")?;
            if row == u32::MAX {
                return Err(CoreError::IntegerOverflow {
                    context: "annotation row count",
                });
            }
            self.uids.push(uid);
            self.consequences.push(ConsequenceSet::default());
            self.row_of.insert(uid, row);
            for column in self.columns.values_mut() {
                column.values.push(String::new());
            }
            row
        };
        let idx = crate::wirefmt::to_usize(row, "annotation row")?;
        if let Some(existing) = self.consequences.get_mut(idx) {
            *existing = existing.union(set);
        }
        for class in set.iter() {
            if let Some(bitmap) = self.bitmaps.get_mut(class.index()) {
                bitmap.add(row);
            }
        }
        Ok(row)
    }

    /// Row of `uid`.
    #[must_use]
    pub fn row_id(&self, uid: &AlleleUid) -> Option<u32> {
        self.row_of.get(uid).copied()
    }

    /// `AlleleUid` stored at `row`.
    #[must_use]
    pub fn allele_uid(&self, row: u32) -> Option<AlleleUid> {
        self.uids.get(usize::try_from(row).ok()?).copied()
    }

    /// Consequences of `row`.
    #[must_use]
    pub fn consequences(&self, row: u32) -> Option<ConsequenceSet> {
        self.consequences.get(usize::try_from(row).ok()?).copied()
    }

    /// Window-local row bitmap for `class`.
    #[must_use]
    pub fn consequence_bitmap(&self, class: ConsequenceClass) -> &Bitmap {
        static EMPTY: std::sync::OnceLock<Bitmap> = std::sync::OnceLock::new();
        self.bitmaps
            .get(class.index())
            .unwrap_or_else(|| EMPTY.get_or_init(Bitmap::new))
    }

    /// Rows matching any of `classes`.
    #[must_use]
    pub fn rows_any(&self, classes: &[ConsequenceClass]) -> Bitmap {
        let refs: Vec<&Bitmap> = classes
            .iter()
            .map(|c| self.consequence_bitmap(*c))
            .collect();
        Bitmap::fast_or(&refs)
    }

    /// Rows matching all of `classes` (empty input yields no rows).
    #[must_use]
    pub fn rows_all(&self, classes: &[ConsequenceClass]) -> Bitmap {
        let mut iter = classes.iter();
        let Some(first) = iter.next() else {
            return Bitmap::new();
        };
        let mut out = self.consequence_bitmap(*first).clone();
        for class in iter {
            out.and_inplace(self.consequence_bitmap(*class));
        }
        out
    }

    fn rows_to_uids(&self, rows: &Bitmap) -> Vec<AlleleUid> {
        rows.iter().filter_map(|row| self.allele_uid(row)).collect()
    }

    /// `AlleleUid`s annotated with `class`, in row order.
    #[must_use]
    pub fn query_by_consequence(&self, class: ConsequenceClass) -> Vec<AlleleUid> {
        self.rows_to_uids(self.consequence_bitmap(class))
    }

    /// `AlleleUid`s annotated with any of `classes`.
    #[must_use]
    pub fn query_by_consequences_or(&self, classes: &[ConsequenceClass]) -> Vec<AlleleUid> {
        self.rows_to_uids(&self.rows_any(classes))
    }

    /// `AlleleUid`s annotated with all of `classes`.
    #[must_use]
    pub fn query_by_consequences_and(&self, classes: &[ConsequenceClass]) -> Vec<AlleleUid> {
        self.rows_to_uids(&self.rows_all(classes))
    }

    /// Atomically swaps the detached annotation column `field_id`, returning the previous values.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `field_id < FieldId::ANNOTATION_BASE` or the value count
    /// differs from the row count.
    pub fn swap_column(
        &mut self,
        field_id: FieldId,
        values: Vec<String>,
    ) -> Result<Option<Vec<String>>, CoreError> {
        if field_id < FieldId::ANNOTATION_BASE {
            return Err(CoreError::Codec(format!(
                "annotation FieldId {} below ANNOTATION_BASE",
                field_id.0
            )));
        }
        if values.len() != self.uids.len() {
            return Err(CoreError::Codec(format!(
                "annotation column has {} values for {} rows",
                values.len(),
                self.uids.len()
            )));
        }
        let generation = self
            .columns
            .get(&field_id)
            .map_or(1, |c| c.generation.saturating_add(1));
        let previous = self
            .columns
            .insert(field_id, AnnotationColumn { generation, values });
        Ok(previous.map(|c| c.values))
    }

    /// Detached column `field_id`.
    #[must_use]
    pub fn column(&self, field_id: FieldId) -> Option<&AnnotationColumn> {
        self.columns.get(&field_id)
    }

    /// Value of column `field_id` at `row`.
    #[must_use]
    pub fn column_value(&self, field_id: FieldId, row: u32) -> Option<&str> {
        self.columns
            .get(&field_id)?
            .values
            .get(usize::try_from(row).ok()?)
            .map(String::as_str)
    }

    /// Sets a single cell in detached column `field_id`, initializing the column if absent.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `field_id < FieldId::ANNOTATION_BASE` or `row` is out of range.
    pub fn set_column_value(
        &mut self,
        field_id: FieldId,
        row: u32,
        value: String,
    ) -> Result<(), CoreError> {
        if field_id < FieldId::ANNOTATION_BASE {
            return Err(CoreError::Codec(format!(
                "annotation FieldId {} below ANNOTATION_BASE",
                field_id.0
            )));
        }
        let idx = crate::wirefmt::to_usize(row, "annotation row")?;
        if idx >= self.uids.len() {
            return Err(CoreError::Codec(format!(
                "annotation row {row} out of range for {} rows",
                self.uids.len()
            )));
        }
        let row_count = self.uids.len();
        let col = self
            .columns
            .entry(field_id)
            .or_insert_with(|| AnnotationColumn {
                generation: 1,
                values: vec![String::new(); row_count],
            });
        if col.values.len() < row_count {
            col.values.resize(row_count, String::new());
        }
        if let Some(cell) = col.values.get_mut(idx) {
            *cell = value;
        }
        Ok(())
    }

    /// Stores [`ClinicalScores`] (`AlphaMissense`, `SpliceAI`, `CADD` v1.7, `ClinVar`, `gnomAD` AF,
    /// and gene symbol) into the well-known detached columns of `row`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `row` is out of range.
    pub fn set_clinical_scores(
        &mut self,
        row: u32,
        scores: &ClinicalScores,
    ) -> Result<(), CoreError> {
        if let Some(gene) = &scores.gene_symbol {
            self.set_column_value(FIELD_GENE_SYMBOL, row, gene.clone())?;
        }
        if let Some(am) = scores.alpha_missense {
            self.set_column_value(FIELD_ALPHAMISSENSE, row, format!("{am:.4}"))?;
        }
        if let Some(spliceai) = scores.spliceai_ds_max {
            self.set_column_value(FIELD_SPLICEAI_DS_MAX, row, format!("{spliceai:.4}"))?;
        }
        if let Some(cadd) = scores.cadd_v17_phred {
            self.set_column_value(FIELD_CADD_V17_PHRED, row, format!("{cadd:.2}"))?;
        }
        if let Some(clnsig) = scores.clinvar_clnsig {
            self.set_column_value(FIELD_CLINVAR_CLNSIG, row, clnsig.as_str().to_owned())?;
        }
        if let Some(stars) = scores.clinvar_review_stars {
            self.set_column_value(FIELD_CLINVAR_REVIEW_STARS, row, stars.to_string())?;
        }
        if let Some(af) = scores.gnomad_af {
            self.set_column_value(FIELD_GNOMAD_AF, row, format!("{af:.6e}"))?;
        }
        Ok(())
    }

    /// Reads [`ClinicalScores`] from detached clinical columns at `row`.
    #[must_use]
    pub fn clinical_scores(&self, row: u32) -> ClinicalScores {
        let non_empty = |field: FieldId| {
            self.column_value(field, row)
                .map(str::trim)
                .filter(|s| !s.is_empty() && *s != ".")
        };
        ClinicalScores {
            gene_symbol: non_empty(FIELD_GENE_SYMBOL).map(ToOwned::to_owned),
            alpha_missense: non_empty(FIELD_ALPHAMISSENSE)
                .and_then(|s| s.parse::<f32>().ok())
                .filter(|v| v.is_finite()),
            spliceai_ds_max: non_empty(FIELD_SPLICEAI_DS_MAX)
                .and_then(|s| s.parse::<f32>().ok())
                .filter(|v| v.is_finite()),
            cadd_v17_phred: non_empty(FIELD_CADD_V17_PHRED)
                .and_then(|s| s.parse::<f32>().ok())
                .filter(|v| v.is_finite()),
            clinvar_clnsig: non_empty(FIELD_CLINVAR_CLNSIG)
                .and_then(ClinVarSignificance::from_clnsig_str),
            clinvar_review_stars: non_empty(FIELD_CLINVAR_REVIEW_STARS)
                .and_then(|s| s.parse::<u8>().ok()),
            gnomad_af: non_empty(FIELD_GNOMAD_AF)
                .and_then(|s| s.parse::<f64>().ok())
                .filter(|v| v.is_finite()),
        }
    }

    /// Reads [`ClinicalScores`] for `uid`, if present in this window's annotation table.
    #[must_use]
    pub fn clinical_scores_by_uid(&self, uid: &AlleleUid) -> Option<ClinicalScores> {
        let row = self.row_id(uid)?;
        Some(self.clinical_scores(row))
    }

    /// Returns a Roaring bitmap of rows satisfying any of the clinical pathogenicity thresholds
    /// (`AlphaMissense >= min_am`, `SpliceAI >= min_spliceai`, `CADD v1.7 >= min_cadd`, or `ClinVar`
    /// Pathogenic/Likely pathogenic when `include_clinvar_plp` is true).
    #[must_use]
    pub fn rows_matching_clinical(
        &self,
        min_am: Option<f32>,
        min_spliceai: Option<f32>,
        min_cadd: Option<f32>,
        include_clinvar_plp: bool,
    ) -> Bitmap {
        let mut out = Bitmap::new();
        for row_idx in 0..self.uids.len() {
            let Ok(row) = u32::try_from(row_idx) else {
                break;
            };
            let s = self.clinical_scores(row);
            let hit = min_am.is_some_and(|t| s.alpha_missense.is_some_and(|v| v >= t))
                || min_spliceai.is_some_and(|t| s.spliceai_ds_max.is_some_and(|v| v >= t))
                || min_cadd.is_some_and(|t| s.cadd_v17_phred.is_some_and(|v| v >= t))
                || (include_clinvar_plp
                    && s.clinvar_clnsig
                        .is_some_and(ClinVarSignificance::is_pathogenic_or_likely));
            if hit {
                out.add(row);
            }
        }
        out
    }

    /// Encodes the `.wtl.ann` wire form with a trailing CRC32.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized payloads.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        w.write_raw(&MAGIC_ANNOTATION_V1);
        write_window(&mut w, self.window);
        write_count(&mut w, self.uids.len(), "annotation row count")?;
        for (uid, set) in self.uids.iter().zip(&self.consequences) {
            write_uid(&mut w, *uid);
            w.write_u16(set.bits());
        }
        for bitmap in &self.bitmaps {
            write_bitmap(&mut w, bitmap)?;
        }
        write_count(&mut w, self.columns.len(), "annotation column count")?;
        for (field_id, column) in &self.columns {
            w.write_u32(field_id.0);
            w.write_u64(column.generation);
            for value in &column.values {
                w.write_str_u32(value)?;
            }
        }
        Ok(finish_with_crc(w))
    }

    /// Decodes a table written by [`Self::encode`], verifying CRC32 and bitmap consistency.
    ///
    /// # Errors
    /// Returns checksum, magic, wire, or consistency errors.
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        CoreError::reject_newer(MAGIC_ANNOTATION_V1, bytes)?;
        let mut cur = WireCursor::new(split_verified(bytes)?);
        cur.expect_magic(MAGIC_ANNOTATION_V1)?;
        let mut table = Self::new(read_window(&mut cur)?);
        let rows = read_count(&mut cur, 66, "annotation row count")?;
        for _ in 0..rows {
            let uid = read_uid(&mut cur)?;
            let set = ConsequenceSet::from_bits(cur.read_u16()?)?;
            let classes: Vec<ConsequenceClass> = set.iter().collect();
            let before = table.len();
            table.insert_allele(uid, &classes)?;
            if table.len() == before {
                return Err(CoreError::Codec("duplicate AlleleUid row".to_owned()));
            }
        }
        for class in ConsequenceClass::ALL {
            let stored = read_bitmap(&mut cur)?;
            if &stored != table.consequence_bitmap(class) {
                return Err(CoreError::Codec(format!(
                    "consequence bitmap mismatch for {class:?}"
                )));
            }
        }
        let column_count = read_count(&mut cur, 12, "annotation column count")?;
        for _ in 0..column_count {
            let field_id = FieldId(cur.read_u32()?);
            let generation = cur.read_u64()?;
            let values = (0..rows)
                .map(|_| cur.read_str_u32())
                .collect::<Result<Vec<_>, _>>()?;
            table.swap_column(field_id, values)?;
            if let Some(column) = table.columns.get_mut(&field_id) {
                column.generation = generation;
            }
        }
        expect_eof(&cur, "AlleleAnnotationTable")?;
        Ok(table)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use warptile_core::ContigId;

    #[test]
    fn clinical_scores_roundtrip_and_filtering() {
        let mut table = AlleleAnnotationTable::new(WindowId {
            contig: ContigId(0),
            window_idx: 1,
        });
        let cs = warptile_core::CoordSystemDigest::from_descriptor("GRCh38");
        let u1 = AlleleUid::compute_linear(cs, ContigId(0), 100, b"A", b"G");
        let u2 = AlleleUid::compute_linear(cs, ContigId(0), 200, b"C", b"T");
        let r1 = table
            .insert_allele(u1, &[ConsequenceClass::Missense])
            .unwrap();
        let r2 = table
            .insert_allele(u2, &[ConsequenceClass::Synonymous])
            .unwrap();
        let s1 = ClinicalScores {
            gene_symbol: Some("SCN1A".to_owned()),
            alpha_missense: Some(0.942),
            spliceai_ds_max: Some(0.12),
            cadd_v17_phred: Some(29.4),
            clinvar_clnsig: Some(ClinVarSignificance::Pathogenic),
            clinvar_review_stars: Some(3),
            gnomad_af: Some(1.5e-5),
        };
        let s2 = ClinicalScores {
            gene_symbol: Some("SCN1A".to_owned()),
            alpha_missense: Some(0.08),
            spliceai_ds_max: Some(0.01),
            cadd_v17_phred: Some(4.2),
            clinvar_clnsig: Some(ClinVarSignificance::Benign),
            clinvar_review_stars: Some(2),
            gnomad_af: Some(0.12),
        };
        table.set_clinical_scores(r1, &s1).unwrap();
        table.set_clinical_scores(r2, &s2).unwrap();

        let bytes = table.encode().unwrap();
        let decoded = AlleleAnnotationTable::decode(&bytes).unwrap();
        let got1 = decoded.clinical_scores_by_uid(&u1).unwrap();
        assert_eq!(got1.gene_symbol.as_deref(), Some("SCN1A"));
        assert!((got1.alpha_missense.unwrap() - 0.942).abs() < 1e-3);
        assert!((got1.cadd_v17_phred.unwrap() - 29.4).abs() < 1e-2);
        assert_eq!(got1.clinvar_clnsig, Some(ClinVarSignificance::Pathogenic));
        assert_eq!(got1.clinvar_review_stars, Some(3));

        let hits = decoded.rows_matching_clinical(Some(0.564), Some(0.5), Some(25.0), true);
        assert!(hits.contains(r1));
        assert!(!hits.contains(r2));
    }
}
