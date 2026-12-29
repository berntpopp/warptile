//! Detached `.wtl.col` vertical sub-columns, zero-copy column swaps, and rank cell overlays.
//!
//! Cells are addressed by a `u32` offset; the canonical convention is
//! [`cell_offset`]`(allele_row, local_subject) = allele_row << 16 | local_subject`.
//! Values are stored densely in coverage-rank order, so a lookup is
//! `values[coverage.rank(offset) - 1]` without touching the base `GT`/`LAD`/`LPL` planes.

use std::collections::BTreeMap;
use std::sync::Arc;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::wire::{MAGIC_COLUMN_V1, WireCursor, WireWriter};
use warptile_core::{CoreError, FieldId, LocalSubjectId, SubjectStripeId, WindowId};

use crate::wirefmt::{
    expect_eof, finish_with_crc, read_bitmap, read_count, read_window, split_verified,
    write_bitmap, write_count, write_window,
};

/// Magic header for rank-addressed sparse cell overlays inside `.wtl.col` files.
pub const MAGIC_OVERLAY_V1: [u8; 8] = *b"WOVL\x01\x00\x00\x00";

/// Returns the canonical cell offset `allele_row << 16 | local_subject` (`None` if `row >= 65,536`).
#[must_use]
pub fn cell_offset(allele_row: u32, local: LocalSubjectId) -> Option<u32> {
    if allele_row > u32::from(u16::MAX) {
        return None;
    }
    Some((allele_row << 16) | u32::from(local.0))
}

/// Rank of `offset` inside `coverage` as a zero-based dense index, if covered.
fn dense_index(coverage: &Bitmap, offset: u32) -> Option<usize> {
    if !coverage.contains(offset) {
        return None;
    }
    usize::try_from(coverage.rank(offset).checked_sub(1)?).ok()
}

/// Semantic kind of a detached column.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum DetachedColumnKind {
    /// `FILTER` labels (`Bytes`, e.g. `b"PASS"`).
    Filter = 1,
    /// Genotype quality (`U8`).
    Gq = 2,
    /// Read depth (`U32`).
    Dp = 3,
    /// Variant allele fraction (`F32`).
    Vaf = 4,
    /// `VCFv4.5` 5-methylcytosine probability (`U8`).
    M5mC = 5,
    /// `VCFv4.5` 5-hydroxymethylcytosine probability (`U8`).
    M5hmC = 6,
    /// Opaque per-cell bytes (`Bytes`).
    CustomBytes = 7,
}

impl DetachedColumnKind {
    /// Parses a wire discriminant.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for unknown discriminants.
    pub fn from_u8(value: u8) -> Result<Self, CoreError> {
        match value {
            1 => Ok(Self::Filter),
            2 => Ok(Self::Gq),
            3 => Ok(Self::Dp),
            4 => Ok(Self::Vaf),
            5 => Ok(Self::M5mC),
            6 => Ok(Self::M5hmC),
            7 => Ok(Self::CustomBytes),
            other => Err(CoreError::Codec(format!("invalid column kind {other}"))),
        }
    }

    /// Wire discriminant.
    #[must_use]
    pub const fn as_u8(self) -> u8 {
        self as u8
    }

    /// Well-known `FieldId` for this kind (`None` for `CustomBytes`).
    #[must_use]
    pub const fn default_field_id(self) -> Option<FieldId> {
        match self {
            Self::Filter => Some(FieldId::FILTER),
            Self::Gq => Some(FieldId::GQ),
            Self::Dp => Some(FieldId::DP),
            Self::Vaf => Some(FieldId::VAF),
            Self::M5mC => Some(FieldId::M5MC),
            Self::M5hmC => Some(FieldId::M5HMC),
            Self::CustomBytes => None,
        }
    }

    const fn value_tag(self) -> u8 {
        match self {
            Self::Gq | Self::M5mC | Self::M5hmC => 1,
            Self::Dp => 2,
            Self::Vaf => 3,
            Self::Filter | Self::CustomBytes => 4,
        }
    }
}

/// Borrowed typed cell value.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ColumnValue<'a> {
    /// 8-bit value.
    U8(u8),
    /// 32-bit value.
    U32(u32),
    /// 32-bit float.
    F32(f32),
    /// Opaque bytes.
    Bytes(&'a [u8]),
}

/// Dense typed value storage in coverage-rank order.
#[derive(Debug, Clone, PartialEq)]
pub enum ColumnValues {
    /// 8-bit values (`GQ`, `M5mC`, `M5hmC`).
    U8(Vec<u8>),
    /// 32-bit values (`DP`).
    U32(Vec<u32>),
    /// 32-bit floats (`VAF`).
    F32(Vec<f32>),
    /// Opaque byte strings (`FILTER`, custom).
    Bytes(Vec<Vec<u8>>),
}

impl ColumnValues {
    /// Empty storage matching `kind`.
    #[must_use]
    pub const fn empty_for(kind: DetachedColumnKind) -> Self {
        match kind.value_tag() {
            1 => Self::U8(Vec::new()),
            2 => Self::U32(Vec::new()),
            3 => Self::F32(Vec::new()),
            _ => Self::Bytes(Vec::new()),
        }
    }

    /// Number of stored values.
    #[must_use]
    pub fn len(&self) -> usize {
        match self {
            Self::U8(v) => v.len(),
            Self::U32(v) => v.len(),
            Self::F32(v) => v.len(),
            Self::Bytes(v) => v.len(),
        }
    }

    /// Returns `true` if no values are stored.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    const fn tag(&self) -> u8 {
        match self {
            Self::U8(_) => 1,
            Self::U32(_) => 2,
            Self::F32(_) => 3,
            Self::Bytes(_) => 4,
        }
    }

    fn get(&self, idx: usize) -> Option<ColumnValue<'_>> {
        match self {
            Self::U8(v) => v.get(idx).copied().map(ColumnValue::U8),
            Self::U32(v) => v.get(idx).copied().map(ColumnValue::U32),
            Self::F32(v) => v.get(idx).copied().map(ColumnValue::F32),
            Self::Bytes(v) => v.get(idx).map(|b| ColumnValue::Bytes(b.as_slice())),
        }
    }

    fn push(&mut self, value: ColumnValue<'_>) -> Result<(), CoreError> {
        match (self, value) {
            (Self::U8(v), ColumnValue::U8(x)) => v.push(x),
            (Self::U32(v), ColumnValue::U32(x)) => v.push(x),
            (Self::F32(v), ColumnValue::F32(x)) => v.push(x),
            (Self::Bytes(v), ColumnValue::Bytes(x)) => v.push(x.to_vec()),
            _ => return Err(CoreError::Codec("column value type mismatch".to_owned())),
        }
        Ok(())
    }

    fn encode_into(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        w.write_u8(self.tag());
        write_count(w, self.len(), "column value count")?;
        match self {
            Self::U8(v) => w.write_raw(v),
            Self::U32(v) => v.iter().for_each(|&x| w.write_u32(x)),
            Self::F32(v) => v.iter().for_each(|&x| w.write_f32(x)),
            Self::Bytes(v) => {
                for b in v {
                    w.write_bytes_u32(b)?;
                }
            }
        }
        Ok(())
    }

    fn decode_from(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        let tag = cur.read_u8()?;
        let width = match tag {
            1 => 1,
            2..=4 => 4,
            other => {
                return Err(CoreError::Codec(format!(
                    "invalid column value tag {other}"
                )));
            }
        };
        let count = read_count(cur, width, "column value count")?;
        Ok(match tag {
            1 => Self::U8(cur.read_slice(count)?.to_vec()),
            2 => Self::U32(
                (0..count)
                    .map(|_| cur.read_u32())
                    .collect::<Result<_, _>>()?,
            ),
            3 => Self::F32(
                (0..count)
                    .map(|_| cur.read_f32())
                    .collect::<Result<_, _>>()?,
            ),
            _ => Self::Bytes(
                (0..count)
                    .map(|_| cur.read_bytes_u32().map(<[u8]>::to_vec))
                    .collect::<Result<_, _>>()?,
            ),
        })
    }
}

/// One detached vertical sub-column for `(window, stripe, field_id)`.
#[derive(Debug, Clone, PartialEq)]
pub struct DetachedColumn {
    /// Monotonic field identifier.
    pub field_id: FieldId,
    /// Semantic kind.
    pub kind: DetachedColumnKind,
    /// Monotonic generation used for swap ordering.
    pub generation: u64,
    /// Genomic window.
    pub window: WindowId,
    /// Subject stripe.
    pub stripe: SubjectStripeId,
    coverage: Bitmap,
    values: ColumnValues,
}

impl DetachedColumn {
    /// Creates a column from a coverage bitmap and rank-ordered values.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the value type mismatches `kind` or the value count
    /// differs from the coverage cardinality.
    pub fn new(
        field_id: FieldId,
        kind: DetachedColumnKind,
        generation: u64,
        window: WindowId,
        stripe: SubjectStripeId,
        coverage: Bitmap,
        values: ColumnValues,
    ) -> Result<Self, CoreError> {
        if values.tag() != kind.value_tag() {
            return Err(CoreError::Codec(format!(
                "values do not match column kind {kind:?}"
            )));
        }
        if crate::wirefmt::count_u64(values.len()) != coverage.cardinality() {
            return Err(CoreError::Codec(format!(
                "column has {} values but coverage cardinality {}",
                values.len(),
                coverage.cardinality()
            )));
        }
        Ok(Self {
            field_id,
            kind,
            generation,
            window,
            stripe,
            coverage,
            values,
        })
    }

    /// Creates a column from unsorted `(offset, value)` cells; later duplicates win.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on value type mismatch.
    pub fn from_cells(
        field_id: FieldId,
        kind: DetachedColumnKind,
        generation: u64,
        window: WindowId,
        stripe: SubjectStripeId,
        cells: &[(u32, ColumnValue<'_>)],
    ) -> Result<Self, CoreError> {
        let mut sorted: BTreeMap<u32, ColumnValue<'_>> = BTreeMap::new();
        for &(offset, value) in cells {
            sorted.insert(offset, value);
        }
        let mut values = ColumnValues::empty_for(kind);
        for &value in sorted.values() {
            values.push(value)?;
        }
        let coverage: Bitmap = sorted.keys().copied().collect();
        Self::new(field_id, kind, generation, window, stripe, coverage, values)
    }

    /// Coverage bitmap of populated cell offsets.
    #[must_use]
    pub const fn coverage(&self) -> &Bitmap {
        &self.coverage
    }

    /// Rank-ordered values.
    #[must_use]
    pub const fn values(&self) -> &ColumnValues {
        &self.values
    }

    /// Looks up `offset` via `coverage.rank(offset) - 1`.
    #[must_use]
    pub fn get(&self, offset: u32) -> Option<ColumnValue<'_>> {
        self.values.get(dense_index(&self.coverage, offset)?)
    }

    /// Returns `true` if `bytes` already begins with a single [`MAGIC_COLUMN_V1`] header
    /// (and is not double-framed).
    #[must_use]
    pub fn is_framed(bytes: &[u8]) -> bool {
        bytes.starts_with(&MAGIC_COLUMN_V1)
            && bytes.get(8..16) != Some(&MAGIC_COLUMN_V1)
            && bytes.get(16..24) != Some(&MAGIC_COLUMN_V1)
    }

    /// Encodes the `.wtl.col` wire form framing [`MAGIC_COLUMN_V1`] once with a trailing CRC32.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized payloads.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        w.write_raw(&MAGIC_COLUMN_V1);
        w.write_u32(self.field_id.0);
        w.write_u8(self.kind.as_u8());
        w.write_u64(self.generation);
        write_window(&mut w, self.window);
        w.write_u32(self.stripe.0);
        write_bitmap(&mut w, &self.coverage)?;
        self.values.encode_into(&mut w)?;
        Ok(finish_with_crc(w))
    }

    /// Decodes a column written by [`Self::encode`], rejecting double-framed [`MAGIC_COLUMN_V1`]
    /// envelopes.
    ///
    /// # Errors
    /// Returns checksum, magic, wire, double-framing, or validation errors.
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        if bytes.starts_with(&MAGIC_COLUMN_V1)
            && (bytes.get(8..16) == Some(&MAGIC_COLUMN_V1)
                || bytes.get(16..24) == Some(&MAGIC_COLUMN_V1))
        {
            return Err(CoreError::Codec(
                "double-framed MAGIC_COLUMN_V1 detached column payload".to_owned(),
            ));
        }
        CoreError::reject_newer(MAGIC_COLUMN_V1, bytes)?;
        let mut cur = WireCursor::new(split_verified(bytes)?);
        cur.expect_magic(MAGIC_COLUMN_V1)?;
        let field_id = FieldId(cur.read_u32()?);
        let kind = DetachedColumnKind::from_u8(cur.read_u8()?)?;
        let generation = cur.read_u64()?;
        let window = read_window(&mut cur)?;
        let stripe = SubjectStripeId(cur.read_u32()?);
        let coverage = read_bitmap(&mut cur)?;
        let values = ColumnValues::decode_from(&mut cur)?;
        expect_eof(&cur, "DetachedColumn")?;
        Self::new(field_id, kind, generation, window, stripe, coverage, values)
    }
}

/// Store key `(window, stripe, field_id)`.
pub type ColumnKey = (WindowId, SubjectStripeId, FieldId);

/// First `FieldId` handed out by [`DetachedColumnStore::allocate_field_id`].
pub const FIRST_CUSTOM_FIELD_ID: FieldId = FieldId(FieldId::M5HMC.0 + 1);

/// Copy-on-write registry of detached columns supporting zero-copy atomic swaps.
///
/// Readers hold `Arc<DetachedColumn>` snapshots; a swap only replaces the pointer.
#[derive(Debug, Clone)]
pub struct DetachedColumnStore {
    columns: BTreeMap<ColumnKey, Arc<DetachedColumn>>,
    next_field_id: u32,
}

impl Default for DetachedColumnStore {
    fn default() -> Self {
        Self::new()
    }
}

impl DetachedColumnStore {
    /// Creates an empty store.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            columns: BTreeMap::new(),
            next_field_id: FIRST_CUSTOM_FIELD_ID.0,
        }
    }

    /// Allocates the next monotonic custom `FieldId` (below `FieldId::ANNOTATION_BASE`).
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] when the custom range is exhausted.
    pub fn allocate_field_id(&mut self) -> Result<FieldId, CoreError> {
        if self.next_field_id >= FieldId::ANNOTATION_BASE.0 {
            return Err(CoreError::IntegerOverflow {
                context: "custom FieldId range",
            });
        }
        let id = FieldId(self.next_field_id);
        self.next_field_id += 1;
        Ok(id)
    }

    /// Installs `column`, atomically replacing any previous generation; returns the old column.
    ///
    /// # Errors
    /// Returns [`CoreError::CasConflict`] if `column.generation` is not strictly newer.
    pub fn swap(
        &mut self,
        column: DetachedColumn,
    ) -> Result<Option<Arc<DetachedColumn>>, CoreError> {
        let key = (column.window, column.stripe, column.field_id);
        if let Some(existing) = self.columns.get(&key)
            && existing.generation >= column.generation
        {
            return Err(CoreError::CasConflict {
                expected: existing.generation.saturating_add(1),
                actual: column.generation,
            });
        }
        if column.field_id.0 >= self.next_field_id && column.field_id.0 < FieldId::ANNOTATION_BASE.0
        {
            self.next_field_id = column.field_id.0.saturating_add(1);
        }
        Ok(self.columns.insert(key, Arc::new(column)))
    }

    /// Returns a shared snapshot of the column for `key`.
    #[must_use]
    pub fn get(
        &self,
        window: WindowId,
        stripe: SubjectStripeId,
        field: FieldId,
    ) -> Option<Arc<DetachedColumn>> {
        self.columns.get(&(window, stripe, field)).cloned()
    }

    /// Removes and returns the column for `key`.
    pub fn remove(
        &mut self,
        window: WindowId,
        stripe: SubjectStripeId,
        field: FieldId,
    ) -> Option<Arc<DetachedColumn>> {
        self.columns.remove(&(window, stripe, field))
    }

    /// Iterates all keys in deterministic order.
    pub fn keys(&self) -> impl Iterator<Item = &ColumnKey> {
        self.columns.keys()
    }

    /// Number of installed columns.
    #[must_use]
    pub fn len(&self) -> usize {
        self.columns.len()
    }

    /// Returns `true` if no columns are installed.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.columns.is_empty()
    }
}

/// Rank-addressed sparse cell overlay patching individual cells without rewriting base planes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RankCellOverlay {
    /// Field the overlay patches.
    pub field_id: FieldId,
    /// Monotonic overlay generation.
    pub generation: u64,
    coverage: Bitmap,
    cells: Vec<Vec<u8>>,
}

impl RankCellOverlay {
    /// Builds an overlay from unsorted `(offset, bytes)` cells; later duplicates win.
    #[must_use]
    pub fn from_cells(field_id: FieldId, generation: u64, cells: Vec<(u32, Vec<u8>)>) -> Self {
        let sorted: BTreeMap<u32, Vec<u8>> = cells.into_iter().collect();
        let coverage: Bitmap = sorted.keys().copied().collect();
        Self {
            field_id,
            generation,
            coverage,
            cells: sorted.into_values().collect(),
        }
    }

    /// Coverage bitmap of patched offsets.
    #[must_use]
    pub const fn coverage(&self) -> &Bitmap {
        &self.coverage
    }

    /// Number of patched cells.
    #[must_use]
    pub fn len(&self) -> usize {
        self.cells.len()
    }

    /// Returns `true` if no cell is patched.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.cells.is_empty()
    }

    /// Returns the patched bytes at `offset` via `coverage.rank(offset) - 1`.
    #[must_use]
    pub fn lookup(&self, offset: u32) -> Option<&[u8]> {
        self.cells
            .get(dense_index(&self.coverage, offset)?)
            .map(Vec::as_slice)
    }

    /// Returns the overlay cell if patched, otherwise `base`.
    #[must_use]
    pub fn resolve<'a>(&'a self, offset: u32, base: &'a [u8]) -> &'a [u8] {
        self.lookup(offset).unwrap_or(base)
    }

    /// Merges `newer` on top of `self` (newer cells win; generation is the maximum).
    #[must_use]
    pub fn merged_with(&self, newer: &Self) -> Self {
        let mut map: BTreeMap<u32, Vec<u8>> = self
            .coverage
            .iter()
            .zip(self.cells.iter().cloned())
            .collect();
        for (offset, cell) in newer.coverage.iter().zip(newer.cells.iter()) {
            map.insert(offset, cell.clone());
        }
        Self::from_cells(
            self.field_id,
            self.generation.max(newer.generation),
            map.into_iter().collect(),
        )
    }

    /// Encodes the overlay with a trailing CRC32.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized payloads.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        w.write_raw(&MAGIC_OVERLAY_V1);
        w.write_u32(self.field_id.0);
        w.write_u64(self.generation);
        write_bitmap(&mut w, &self.coverage)?;
        write_count(&mut w, self.cells.len(), "overlay cell count")?;
        for cell in &self.cells {
            w.write_bytes_u32(cell)?;
        }
        Ok(finish_with_crc(w))
    }

    /// Decodes an overlay written by [`Self::encode`].
    ///
    /// # Errors
    /// Returns checksum, magic, wire, or validation errors.
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        CoreError::reject_newer(MAGIC_OVERLAY_V1, bytes)?;
        let mut cur = WireCursor::new(split_verified(bytes)?);
        cur.expect_magic(MAGIC_OVERLAY_V1)?;
        let field_id = FieldId(cur.read_u32()?);
        let generation = cur.read_u64()?;
        let coverage = read_bitmap(&mut cur)?;
        let count = read_count(&mut cur, 4, "overlay cell count")?;
        if crate::wirefmt::count_u64(count) != coverage.cardinality() {
            return Err(CoreError::Codec("overlay cell count mismatch".to_owned()));
        }
        let mut cells = Vec::with_capacity(count);
        for _ in 0..count {
            cells.push(cur.read_bytes_u32()?.to_vec());
        }
        expect_eof(&cur, "RankCellOverlay")?;
        Ok(Self {
            field_id,
            generation,
            coverage,
            cells,
        })
    }
}
