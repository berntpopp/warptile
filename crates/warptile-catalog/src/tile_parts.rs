//! Tiles of a window and stripe that are divided into parts.
//!
//! A small batch would have to rewrite the tile of everybody. Instead it adds a part with only its
//! own people. Parts never share people, and the older ones hold more of them: a new part is united
//! with those before it that are not at least twice as large, as in an LSM tree. A person is thus
//! rewritten at most about `log2(65,536 / batch)` times. See `docs/spec/tile-parts-v1.md`.

use std::borrow::Cow;

use croaring::Bitmap;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::{CoreError, LocalSubjectId};

use crate::manifest::StripeStateRef;
use crate::packed::data_id;

/// A further tile of a window and stripe, see [`StripeStateRef::parts`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TilePart {
    /// Object key of the `.wtl` tile.
    pub object_key: String,
    /// Object key of its `.wtl.col` sidecar, if it has one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aux_column_key: Option<String>,
    /// `.wtl` object length in bytes.
    pub byte_len: u64,
    /// See [`StripeStateRef::aux_needed_for_an`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aux_needed_for_an: Option<bool>,
    /// People that the batches of this part added to the stripe. It decides when parts are united.
    pub people: u64,
    /// Whether the store keeps sidecars, so that a part without one has nothing to tell there.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub has_sidecar: bool,
    /// Serialized Roaring bitmap of `LocalSubjectId`s superseded/deleted in this part so
    /// replacements and deletions append small delta parts instead of rewriting whole stripes (#29).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub superseded_subjects: Vec<u8>,
}

impl TilePart {
    /// Decodes the Roaring bitmap of superseded/masked subjects in this part.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the stored bitmap bytes are malformed.
    pub fn superseded_bitmap(&self) -> Result<Bitmap, CoreError> {
        if self.superseded_subjects.is_empty() {
            return Ok(Bitmap::new());
        }
        Bitmap::try_deserialize::<croaring::Portable>(&self.superseded_subjects).ok_or_else(|| {
            CoreError::Codec("invalid tile-part superseded_subjects bitmap".to_owned())
        })
    }

    /// Marks `subjects` as superseded/masked in this part without rewriting the `.wtl` tile.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if an existing mask is corrupt.
    pub fn mask_subjects(
        &mut self,
        subjects: impl IntoIterator<Item = LocalSubjectId>,
    ) -> Result<(), CoreError> {
        let mut bm = self.superseded_bitmap()?;
        for local in subjects {
            bm.add(u32::from(local.0));
        }
        bm.run_optimize();
        self.superseded_subjects = if bm.is_empty() {
            Vec::new()
        } else {
            bm.serialize::<croaring::Portable>()
        };
        Ok(())
    }

    /// Returns `true` when `local` is masked out (superseded or deleted) in this part.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the stored bitmap bytes are malformed.
    pub fn is_subject_superseded(&self, local: LocalSubjectId) -> Result<bool, CoreError> {
        if self.superseded_subjects.is_empty() {
            return Ok(false);
        }
        Ok(self.superseded_bitmap()?.contains(u32::from(local.0)))
    }
}

/// When a batch adds a part to a tile instead of rewriting it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TilePartLimits {
    /// Tiles up to this size are rewritten, as a further request costs readers more.
    pub min_bytes: u64,
    /// Tiles that a window and stripe have at most.
    pub max_parts: usize,
    /// Tiles with fewer than so many times the people added are rewritten.
    pub growth: u64,
}

impl TilePartLimits {
    const DEFAULT: Self = Self {
        min_bytes: 64 << 10,
        max_parts: 4,
        growth: 2,
    };
}

impl Default for TilePartLimits {
    /// A debug build takes `min_bytes` from `WARPTILE_TEST_PART_BYTES`, so that tests of the program
    /// can divide the tiles of a few people.
    fn default() -> Self {
        #[cfg(debug_assertions)]
        if let Ok(bytes) = std::env::var("WARPTILE_TEST_PART_BYTES")
            && let Ok(min_bytes) = bytes.parse()
        {
            return Self {
                min_bytes,
                ..Self::DEFAULT
            };
        }
        Self::DEFAULT
    }
}

impl TilePartLimits {
    /// How many of `tiles`, given as bytes and people from the oldest on, stay as they are when
    /// `added` people come. The others are united with them.
    pub(crate) fn kept(&self, tiles: &[(u64, u64)], added: u64) -> usize {
        let mut people = added;
        let mut kept = tiles.len();
        for &(bytes, before) in tiles.iter().rev() {
            let is_small = bytes <= self.min_bytes || before < people.saturating_mul(self.growth);
            if !is_small && kept < self.max_parts {
                break;
            }
            people = people.saturating_add(before);
            kept = kept.saturating_sub(1);
        }
        kept
    }
}

impl StripeStateRef {
    /// Returns `true` when `query_locus_an` must fetch `aux_column_key` for exact `AN`/`AC`.
    #[must_use]
    pub fn needs_aux_for_an(&self) -> bool {
        let is_needed =
            |key: &Option<String>, needed: Option<bool>| key.is_some() && needed.unwrap_or(true);
        is_needed(&self.aux_column_key, self.aux_needed_for_an)
            || self
                .parts
                .iter()
                .any(|p| is_needed(&p.aux_column_key, p.aux_needed_for_an))
    }

    /// Every tile as if it were alone, from the oldest on.
    pub(crate) fn tiles(&self) -> Cow<'_, [Self]> {
        if self.parts.is_empty() {
            return Cow::Borrowed(std::slice::from_ref(self));
        }
        let first = Self {
            parts: Vec::new(),
            window_summary: None,
            ..self.clone()
        };
        let mut out = vec![first];
        out.extend((0..self.parts.len()).filter_map(|i| self.part(i)));
        Cow::Owned(out)
    }

    fn part(&self, index: usize) -> Option<Self> {
        let part = self.parts.get(index)?;
        Some(Self {
            stripe: self.stripe,
            object_key: part.object_key.clone(),
            aux_column_key: part.aux_column_key.clone(),
            generation: self.generation,
            folded_lsn: self.folded_lsn,
            byte_len: part.byte_len,
            aux_needed_for_an: part.aux_needed_for_an,
            window_summary: None,
            parts: Vec::new(),
        })
    }

    /// What `read` finds in each tile. Several are read at the same time.
    pub(crate) fn of_each_tile<T: Send>(
        &self,
        read: &(impl Fn(&Self) -> Result<T, CoreError> + Sync),
    ) -> Result<Vec<T>, CoreError> {
        if self.parts.is_empty() {
            return Ok(vec![read(self)?]);
        }
        self.tiles().par_iter().map(read).collect()
    }

    /// The tile that the last batch wrote. It holds all people of that batch.
    pub(crate) fn newest(&self) -> Cow<'_, Self> {
        let last = self.parts.len().checked_sub(1);
        match last.and_then(|last| self.part(last)) {
            Some(newest) => Cow::Owned(newest),
            None => Cow::Borrowed(self),
        }
    }

    /// Names the data of all parts: other data never has the same name, and it does not change when a
    /// tile moves to another object. For a tile with an object of its own it is the key of that.
    pub(crate) fn data_key(&self) -> Cow<'_, str> {
        if self.parts.is_empty() {
            return Cow::Borrowed(data_id(&self.object_key));
        }
        let mut key = data_id(&self.object_key).to_owned();
        for part in &self.parts {
            key.push('+');
            key.push_str(data_id(&part.object_key));
        }
        Cow::Owned(key)
    }

    /// Whether the newest tile is stored already.
    pub(crate) fn is_placed(&self) -> bool {
        !self.newest().object_key.is_empty()
    }

    /// Takes over from `stored` where the newest tile and its sidecar are.
    pub(crate) fn place_newest(&mut self, stored: Self) {
        let (tile, sidecar) = match self.parts.last_mut() {
            Some(part) => (&mut part.object_key, &mut part.aux_column_key),
            None => (&mut self.object_key, &mut self.aux_column_key),
        };
        *tile = stored.object_key;
        *sidecar = stored.aux_column_key;
    }

    /// Object keys of all tiles and sidecars.
    pub(crate) fn object_keys(&self) -> impl Iterator<Item = &String> {
        let first = [Some(&self.object_key), self.aux_column_key.as_ref()];
        let parts = self.parts.iter();
        let parts = parts.flat_map(|p| [Some(&p.object_key), p.aux_column_key.as_ref()]);
        first.into_iter().chain(parts).flatten()
    }

    /// Stored bytes of all tiles, without sidecars.
    pub(crate) fn tile_bytes(&self) -> u64 {
        let parts = self.parts.iter().map(|p| p.byte_len);
        parts.fold(self.byte_len, u64::saturating_add)
    }

    /// Whether exact results may need a sidecar. Uniting parts can move qualities there.
    pub(crate) fn may_have_aux(&self) -> bool {
        self.aux_column_key.is_some()
            || self
                .parts
                .iter()
                .any(|p| p.has_sidecar || p.aux_column_key.is_some())
    }

    /// Bytes and people of each tile, from the oldest on, if the stripe had `registered` people
    /// before the batch.
    pub(crate) fn sizes(&self, registered: u64) -> Vec<(u64, u64)> {
        let later = self.parts.iter().map(|p| p.people);
        let first = registered.saturating_sub(later.fold(0, u64::saturating_add));
        let mut out = vec![(self.byte_len, first)];
        out.extend(self.parts.iter().map(|p| (p.byte_len, p.people)));
        out
    }

    /// The tiles after the first `n`, `None` if there are none.
    pub(crate) fn without_first(&self, n: usize) -> Option<Self> {
        let mut tiles = self.tiles().into_owned().into_iter().skip(n);
        let first = tiles.next()?;
        let parts = self.parts.get(n..).unwrap_or_default().to_vec();
        Some(Self { parts, ..first })
    }

    /// The first `kept` tiles of `self` followed by `new`, a single tile that has the data of all
    /// others and of `added` more people.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `kept` is zero or exceeds the number of tiles.
    pub(crate) fn followed_by(
        &self,
        kept: usize,
        new: Self,
        added: u64,
        has_sidecar: bool,
    ) -> Result<Self, CoreError> {
        let kept_parts = kept
            .checked_sub(1)
            .and_then(|n| self.parts.split_at_checked(n));
        let (before, united) =
            kept_parts.ok_or_else(|| CoreError::Codec("a tile lacks its first part".to_owned()))?;
        let united = united.iter().map(|p| p.people);
        let mut parts = before.to_vec();
        parts.push(TilePart {
            object_key: new.object_key,
            aux_column_key: new.aux_column_key,
            byte_len: new.byte_len,
            aux_needed_for_an: new.aux_needed_for_an,
            people: united.fold(added, u64::saturating_add),
            has_sidecar,
            superseded_subjects: Vec::new(),
        });
        Ok(Self {
            generation: new.generation,
            folded_lsn: new.folded_lsn,
            window_summary: None,
            parts,
            ..self.clone()
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// Adds batches of `batch` people and returns the largest number of parts and how many times
    /// the average person was written.
    fn simulate(limits: TilePartLimits, batch: u64, bytes_per_person: u64) -> (usize, f64) {
        let mut tiles: Vec<(u64, u64)> = Vec::new();
        let (mut most, mut written, mut total) = (0, 0, 0);
        while total + batch <= 65_536 {
            let kept = limits.kept(&tiles, batch);
            let united: u64 = tiles.drain(kept..).map(|t| t.1).sum();
            let people = united + batch;
            tiles.push((people * bytes_per_person, people));
            written += people;
            total += batch;
            most = most.max(tiles.len());
        }
        #[allow(clippy::cast_precision_loss)]
        let rewrites = written as f64 / total as f64;
        (most, rewrites)
    }

    #[test]
    fn people_are_rewritten_a_logarithmic_number_of_times() {
        for (batch, parts, times) in [(5_000, 3, 2.5), (2_000, 4, 4.0), (200, 4, 9.0)] {
            let (most, written) = simulate(TilePartLimits::DEFAULT, batch, 32);
            assert!(most <= parts, "{batch}: {most} parts");
            assert!(written < times, "{batch}: written {written} times");
        }
        // One tile per stripe, as before.
        let one = TilePartLimits {
            max_parts: 1,
            ..TilePartLimits::DEFAULT
        };
        let (most, written) = simulate(one, 200, 32);
        assert_eq!(most, 1);
        assert!(written > 100.0);
    }

    #[test]
    fn small_tiles_are_not_divided() {
        let (most, _) = simulate(TilePartLimits::DEFAULT, 200, 1);
        assert_eq!(most, 1);
    }
}
