//! Co-partitioned per-window `AlleleAnnotationTable` (`.wtl.ann`) with Roaring consequence
//! bitmaps for microsecond predicate pushdown.

use std::collections::{BTreeMap, HashMap};

use croaring::Bitmap;
use warptile_core::wire::{MAGIC_ANNOTATION_V1, WireCursor, WireWriter};
use warptile_core::{AlleleUid, CoreError, FieldId, WindowId};
pub use warptile_core::{CONSEQUENCE_CLASS_COUNT, ConsequenceClass, ConsequenceSet};

use crate::wirefmt::{
    expect_eof, finish_with_crc, len_u32, read_bitmap, read_count, read_uid, read_window,
    split_verified, write_bitmap, write_count, write_uid, write_window,
};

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
