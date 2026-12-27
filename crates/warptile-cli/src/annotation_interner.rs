//! Numbers for distinct genes and effects.

use std::collections::HashMap;
use std::hash::Hash;

use warptile_core::CoreError;

/// Distinct values and their indices.
#[derive(Debug)]
pub struct Interner<T> {
    pub values: Vec<T>,
    index: HashMap<T, u32>,
}

impl<T> Default for Interner<T> {
    fn default() -> Self {
        Self {
            values: Vec::new(),
            index: HashMap::new(),
        }
    }
}

impl<T: Clone + Eq + Hash> Interner<T> {
    /// The value with `index`.
    pub fn get(&self, index: u32) -> Option<&T> {
        self.values.get(usize::try_from(index).ok()?)
    }

    /// Index of `value`, which is added if it is new.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] past `u32::MAX` values.
    pub fn index_of(&mut self, value: T) -> Result<u32, CoreError> {
        if let Some(&index) = self.index.get(&value) {
            return Ok(index);
        }
        let index = u32::try_from(self.values.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "annotation dictionary",
        })?;
        self.values.push(value.clone());
        self.index.insert(value, index);
        Ok(index)
    }
}
