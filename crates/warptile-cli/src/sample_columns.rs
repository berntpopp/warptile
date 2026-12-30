//! The samples of one file of the sample table in memory, in columns: a store can have many millions
//! of samples, for which one object each would take far more space than the values.

use std::collections::BTreeMap;

use warptile_core::{CoreError, SexKaryotype};

use crate::subject_table::{SEX, sex_code};

/// Place of a value in the text of its column.
#[derive(Debug, Clone, Copy)]
pub struct Span {
    start: u32,
    end: u32,
}

impl Span {
    /// Place of a missing value, which is after the end of every text.
    pub const MISSING: Self = Self {
        start: u32::MAX,
        end: u32::MAX,
    };
}

/// One optional text per row. Rows can share it.
#[derive(Debug, Clone, Default)]
pub struct TextColumn {
    text: String,
    rows: Vec<Span>,
}

impl TextColumn {
    fn missing(rows: usize) -> Self {
        Self {
            text: String::new(),
            rows: vec![Span::MISSING; rows],
        }
    }

    /// Adds `value` to the text, for rows that will refer to it.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if the text gets too long.
    pub fn store(&mut self, value: &str) -> Result<Span, CoreError> {
        let end = self.text.len().saturating_add(value.len());
        let end = u32::try_from(end).ok().filter(|end| *end != u32::MAX);
        let (Ok(start), Some(end)) = (u32::try_from(self.text.len()), end) else {
            return Err(CoreError::IntegerOverflow {
                context: "text of the sample table (u32)",
            });
        };
        self.text.push_str(value);
        Ok(Span { start, end })
    }

    /// Adds a row.
    pub fn push(&mut self, value: Span) {
        self.rows.push(value);
    }

    fn get(&self, row: usize) -> Option<&str> {
        let span = self.rows.get(row)?;
        let place = |at: u32| usize::try_from(at).ok();
        self.text.get(place(span.start)?..place(span.end)?)
    }

    fn set(&mut self, row: usize, value: Option<&str>) -> Result<(), CoreError> {
        let span = match value {
            Some(value) => self.store(value)?,
            None => Span::MISSING,
        };
        if let Some(slot) = self.rows.get_mut(row) {
            *slot = span;
        }
        Ok(())
    }

    /// The values of all rows.
    pub fn values(&self) -> impl Iterator<Item = Option<&str>> + Clone {
        (0..self.rows.len()).map(|row| self.get(row))
    }

    fn has_values(&self) -> bool {
        self.values().any(|value| value.is_some())
    }
}

/// Samples of subjects that differ only in their last bits, in ascending order.
#[derive(Debug, Clone, Default)]
pub struct SampleColumns {
    /// Subjects without the bits that all share.
    pub(crate) locals: Vec<u16>,
    pub(crate) karyotypes: Vec<SexKaryotype>,
    pub(crate) names: TextColumn,
    /// By name. Those without any value are as good as absent.
    pub(crate) attributes: BTreeMap<String, TextColumn>,
}

/// Name, karyotype and attributes of a subject.
#[derive(Debug, Clone, Copy)]
pub struct Sample<'a> {
    columns: &'a SampleColumns,
    row: usize,
}

impl<'a> Sample<'a> {
    /// Original sample name (or synthetic `S<id>`).
    #[must_use]
    pub fn name(self) -> &'a str {
        self.columns.names.get(self.row).unwrap_or_default()
    }

    /// Registered sex karyotype.
    #[must_use]
    pub fn karyotype(self) -> SexKaryotype {
        let karyotype = self.columns.karyotypes.get(self.row);
        karyotype.copied().unwrap_or(SexKaryotype::Unknown)
    }

    /// Value of a column of the sample table, such as `batch`.
    #[must_use]
    pub fn attribute(self, name: &str) -> Option<&'a str> {
        if name == SEX {
            return sex_code(self.karyotype());
        }
        self.columns.attributes.get(name)?.get(self.row)
    }
}

impl SampleColumns {
    pub fn len(&self) -> usize {
        self.locals.len()
    }

    pub fn is_empty(&self) -> bool {
        self.locals.is_empty()
    }

    pub fn get(&self, local: u16) -> Option<Sample<'_>> {
        let row = self.locals.binary_search(&local).ok()?;
        Some(Sample { columns: self, row })
    }

    /// The last bits of the subjects, and the samples.
    pub fn iter(&self) -> impl Iterator<Item = (u16, Sample<'_>)> + Clone {
        let rows = self.locals.iter().enumerate();
        rows.map(|(row, local)| (*local, Sample { columns: self, row }))
    }

    /// Names of the attributes that have a value.
    pub fn attribute_names(&self) -> impl Iterator<Item = &str> {
        let used = self.attributes.iter().filter(|(_, c)| c.has_values());
        used.map(|(name, _)| name.as_str())
    }

    /// Adds a sample without attributes, or updates the karyotype of an existing subject.
    ///
    /// Refuses to silently overwrite an existing non-empty `sample_name` with a different name
    /// (`#83.1`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if `local` is already registered under a different sample
    /// name, or [`CoreError::IntegerOverflow`] if the names get too long.
    pub fn set(
        &mut self,
        local: u16,
        name: &str,
        karyotype: SexKaryotype,
    ) -> Result<(), CoreError> {
        match self.locals.binary_search(&local) {
            Ok(row) => {
                if let Some(existing) = self.names.get(row)
                    && !existing.is_empty()
                    && existing != name
                {
                    return Err(CoreError::Storage(format!(
                        "subject already registered as sample {existing:?}; refusing to overwrite with {name:?}"
                    )));
                }
                if self.names.get(row).is_none_or(str::is_empty) {
                    let span = self.names.store(name)?;
                    if let Some(slot) = self.names.rows.get_mut(row) {
                        *slot = span;
                    }
                }
                if let Some(slot) = self.karyotypes.get_mut(row) {
                    *slot = karyotype;
                }
            }
            Err(row) => {
                let span = self.names.store(name)?;
                self.locals.insert(row, local);
                self.names.rows.insert(row, span);
                self.karyotypes.insert(row, karyotype);
                for column in self.attributes.values_mut() {
                    column.rows.insert(row, Span::MISSING);
                }
            }
        }
        Ok(())
    }

    /// Adds a sample or explicitly renames an existing subject while preserving its attributes
    /// (used by `replace --allow-sample-rename` and interrupted-replace recovery).
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if the names get too long.
    pub fn set_replacing(
        &mut self,
        local: u16,
        name: &str,
        karyotype: SexKaryotype,
    ) -> Result<(), CoreError> {
        let span = self.names.store(name)?;
        match self.locals.binary_search(&local) {
            Ok(row) => {
                if let Some(slot) = self.names.rows.get_mut(row) {
                    *slot = span;
                }
                if let Some(slot) = self.karyotypes.get_mut(row) {
                    *slot = karyotype;
                }
            }
            Err(row) => {
                self.locals.insert(row, local);
                self.names.rows.insert(row, span);
                self.karyotypes.insert(row, karyotype);
                for column in self.attributes.values_mut() {
                    column.rows.insert(row, Span::MISSING);
                }
            }
        }
        Ok(())
    }

    /// Sets or removes an attribute of a sample, if there is the sample.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if the values get too long.
    pub fn set_attribute(
        &mut self,
        local: u16,
        name: &str,
        value: Option<&str>,
    ) -> Result<(), CoreError> {
        let Ok(row) = self.locals.binary_search(&local) else {
            return Ok(());
        };
        if let Some(column) = self.attributes.get_mut(name) {
            return column.set(row, value);
        }
        if value.is_some() {
            let mut column = TextColumn::missing(self.locals.len());
            column.set(row, value)?;
            self.attributes.insert(name.to_owned(), column);
        }
        Ok(())
    }

    /// Removes a sample and tells whether there was one.
    pub fn remove(&mut self, local: u16) -> bool {
        let Ok(row) = self.locals.binary_search(&local) else {
            return false;
        };
        self.locals.remove(row);
        self.karyotypes.remove(row);
        self.names.rows.remove(row);
        for column in self.attributes.values_mut() {
            column.rows.remove(row);
        }
        true
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    type Row = (String, SexKaryotype, BTreeMap<String, String>);

    /// Any changes give what they give in a map of objects.
    #[test]
    fn columns_change_like_a_map() {
        let mut rng = fastrand::Rng::with_seed(5);
        let mut columns = SampleColumns::default();
        let mut map: BTreeMap<u16, Row> = BTreeMap::new();
        for _ in 0..4_000 {
            let local = rng.u16(0..60);
            let text = "é".repeat(rng.usize(0..4));
            match rng.u8(0..10) {
                0 => assert_eq!(columns.remove(local), map.remove(&local).is_some()),
                1..=4 => {
                    let karyotype = [SexKaryotype::XX, SexKaryotype::XY][rng.usize(0..2)];
                    let res = columns.set(local, &text, karyotype);
                    if let Some(existing) = map.get_mut(&local) {
                        if !existing.0.is_empty() && existing.0 != text {
                            assert!(res.is_err());
                        } else {
                            res.unwrap();
                            if existing.0.is_empty() {
                                existing.0 = text;
                            }
                            existing.1 = karyotype;
                        }
                    } else {
                        res.unwrap();
                        map.insert(local, (text, karyotype, BTreeMap::new()));
                    }
                }
                _ => {
                    let name = ["batch", "age", "site"][rng.usize(0..3)];
                    let value = rng.bool().then_some(text);
                    columns
                        .set_attribute(local, name, value.as_deref())
                        .unwrap();
                    match (map.get_mut(&local), value) {
                        (Some(row), Some(value)) => _ = row.2.insert(name.to_owned(), value),
                        (Some(row), None) => _ = row.2.remove(name),
                        (None, _) => {}
                    }
                }
            }
            assert_eq!(columns.len(), map.len());
            assert!(
                columns
                    .iter()
                    .map(|(local, _)| local)
                    .eq(map.keys().copied())
            );
            for (local, (name, karyotype, attributes)) in &map {
                let sample = columns.get(*local).unwrap();
                assert_eq!((sample.name(), sample.karyotype()), (&**name, *karyotype));
                for column in ["batch", "age", "site", "other"] {
                    let value = attributes.get(column).map(String::as_str);
                    assert_eq!(sample.attribute(column), value);
                }
            }
            let used: Vec<&str> = columns.attribute_names().collect();
            let mut expected: Vec<&String> = map.values().flat_map(|r| r.2.keys()).collect();
            expected.sort_unstable();
            expected.dedup();
            assert_eq!(used, expected);
        }
    }
}
