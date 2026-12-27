//! Replaces packed objects of which too little is still used, see [`crate::packed`].
//!
//! A change never touches an object. The tiles that it replaces stay in theirs until this copies the
//! others to a new one and commits where they are now. Then nothing refers to the old object, and it is
//! deleted like any outdated one.

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{CoreError, SubjectStripeId, WindowId};

use crate::engine::WarptileEngine;
use crate::packed::{PackLimits, Packer, data_id, object_of, read_all_stored, stated_length};
use crate::partitions::{CatalogPartitions, DirtyPartitions};

/// Start of the names of packed summaries.
pub(crate) const SUMMARIES: &str = "data/summaries/";
pub(crate) const SUMMARY_EXTENSION: &str = "wsums";
/// Start of the names of packed annotation tables.
pub(crate) const ANNOTATIONS: &str = "data/annotations/";
pub(crate) const ANNOTATION_EXTENSION: &str = "wanns";
/// Start of the names of objects with copied tiles. These have no generation in their name: an equal or
/// later one of their stripe does not show that they are outdated.
const COPIED_TILES: &str = "data/tiles/m_";

/// Bytes read at a time.
const READ_BYTES: u64 = 16 << 20;
/// Entries read at a time.
const READ_ENTRIES: usize = 4_096;

/// What lies in the same objects.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Kind {
    Tiles(SubjectStripeId),
    Summaries,
    Annotations,
}

/// An entry of the catalog that names packed data.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Entry {
    kind: Kind,
    window: WindowId,
    /// The stripe that keeps a summary, or the stripe of a tile.
    stripe: SubjectStripeId,
    /// 0 for the first tile, and from 1 on for its parts.
    part: usize,
}

/// All entries with the keys of their pieces. Of a tile that is the tile, and its sidecar if it has one.
fn entries(parts: &CatalogPartitions) -> impl Iterator<Item = (Entry, [Option<&str>; 2])> {
    let tiles = parts.super_tiles.iter().flat_map(|(id, tile)| {
        let window = id.window;
        tile.stripes.values().flat_map(move |tile| {
            let stripe = tile.stripe;
            let entry = move |kind, part| Entry {
                kind,
                window,
                stripe,
                part,
            };
            let first = [
                Some(tile.object_key.as_str()),
                tile.aux_column_key.as_deref(),
            ];
            let parts = tile.parts.iter();
            let parts = parts.map(|p| [Some(p.object_key.as_str()), p.aux_column_key.as_deref()]);
            let tiles = [first].into_iter().chain(parts).enumerate();
            let tiles = tiles.map(move |(i, keys)| (entry(Kind::Tiles(stripe), i), keys));
            let summary = tile.window_summary.as_ref();
            let summary = summary.map(|s| [Some(s.object_key.as_str()), None]);
            tiles.chain(summary.map(|keys| (entry(Kind::Summaries, 0), keys)))
        })
    });
    let tables = parts.annotations.values().map(|table| {
        let entry = Entry {
            kind: Kind::Annotations,
            window: table.window,
            stripe: SubjectStripeId(0),
            part: 0,
        };
        (entry, [Some(table.object_key.as_str()), None])
    });
    tiles.chain(tables)
}

fn length_of(key: &str) -> u64 {
    let place = crate::packed::Place::of(key).ok();
    let range = place.and_then(|place| place.range);
    range.map_or(0, |range| range.end.saturating_sub(range.start))
}

/// The objects to replace. With `every_gap` these are all that have a part that is not used.
fn worth_replacing(
    parts: &CatalogPartitions,
    limits: PackLimits,
    every_gap: bool,
) -> BTreeSet<String> {
    let mut used: BTreeMap<&str, (Kind, u64)> = BTreeMap::new();
    for (entry, keys) in entries(parts) {
        for key in keys.into_iter().flatten() {
            let of_object = used.entry(object_of(key)).or_insert((entry.kind, 0));
            of_object.1 = of_object.1.saturating_add(length_of(key));
        }
    }
    let mut out = BTreeSet::new();
    let mut small: BTreeMap<Kind, Vec<&str>> = BTreeMap::new();
    for (object, (kind, used)) in used {
        // Objects with a single piece have no such name, and go with it.
        let Some(length) = stated_length(object).filter(|_| used > 0) else {
            continue;
        };
        let enough = length.saturating_mul(limits.min_used_percent);
        if used < length && (every_gap || used.saturating_mul(100) < enough) {
            out.insert(object.to_owned());
        } else if limits.is_small(length) {
            small.entry(kind).or_default().push(object);
        }
    }
    let many = small.into_values().filter(|s| s.len() > limits.max_small);
    out.extend(many.flatten().map(str::to_owned));
    out
}

/// Notes that the pieces of `entry` are now at `keys`.
fn relocate(
    parts: &mut CatalogPartitions,
    entry: Entry,
    keys: Vec<String>,
    dirty: &mut DirtyPartitions,
) {
    let mut keys = keys.into_iter();
    let Some(key) = keys.next() else { return };
    if entry.kind == Kind::Annotations {
        if let Some(table) = parts.annotations.get_mut(&entry.window) {
            table.object_key = key;
            dirty.ann_windows.insert(entry.window);
        }
        return;
    }
    let Some(mut tile) = parts.tile_stripe_ref(entry.window, entry.stripe).cloned() else {
        return;
    };
    if entry.kind == Kind::Summaries {
        if let Some(summary) = &mut tile.window_summary {
            summary.object_key = key;
        }
    } else {
        let (tile_key, sidecar) = match entry.part.checked_sub(1) {
            None => (&mut tile.object_key, &mut tile.aux_column_key),
            Some(i) => match tile.parts.get_mut(i) {
                Some(part) => (&mut part.object_key, &mut part.aux_column_key),
                None => return,
            },
        };
        // The data keeps its name, by which summaries and caches know it.
        *tile_key = format!("{key}-{}", data_id(tile_key));
        *sidecar = keys.next();
    }
    parts.set_tile_stripe(entry.window, entry.stripe, Some(tile), dirty);
}

impl WarptileEngine {
    /// Copies what is left of objects that are mostly unused to new ones, merges small objects if there
    /// are many, and commits. See [`PackLimits`]. Returns the bytes copied, which are fewer than those
    /// that become free, except for merged objects. The old objects stay until the next cleanup.
    ///
    /// Costs a look at every tile of the catalog if there is nothing to do.
    ///
    /// # Errors
    /// Returns storage and commit errors, after which the store is as it was.
    pub async fn repack(&mut self) -> Result<u64, CoreError> {
        self.replace_objects(false).await
    }

    /// Leaves no object with data that nothing refers to, as an erasure demands.
    pub(crate) async fn repack_every_gap(&mut self) -> Result<u64, CoreError> {
        self.replace_objects(true).await
    }

    async fn replace_objects(&mut self, every_gap: bool) -> Result<u64, CoreError> {
        self.ensure_no_bulk_session()?;
        let limits = self.config.pack_limits;
        let doomed = worth_replacing(&self.partitions, limits, every_gap);
        if doomed.is_empty() {
            return Ok(0);
        }
        let is_doomed = |key: Option<&str>| key.is_some_and(|key| doomed.contains(object_of(key)));
        let mut copied: Vec<(Entry, Vec<&str>)> = entries(&self.partitions)
            .filter(|(_, keys)| keys.iter().any(|key| is_doomed(*key)))
            .map(|(entry, keys)| (entry, keys.into_iter().flatten().collect()))
            .collect();
        copied.sort_unstable();

        let mut moved: Vec<(Entry, Vec<String>)> = Vec::with_capacity(copied.len());
        let mut bytes = 0_u64;
        for of_kind in copied.chunk_by(|a, b| a.0.kind == b.0.kind) {
            let kind = of_kind.first().map(|(entry, _)| entry.kind);
            let (prefix, extension) = match kind {
                None => continue,
                Some(Kind::Tiles(stripe)) => (format!("{COPIED_TILES}{:010}_", stripe.0), "wtls"),
                Some(Kind::Summaries) => (SUMMARIES.to_owned(), SUMMARY_EXTENSION),
                Some(Kind::Annotations) => (ANNOTATIONS.to_owned(), ANNOTATION_EXTENSION),
            };
            let mut packer = Packer::new(&self.store, prefix, extension, limits);
            let mut rest = of_kind;
            while !rest.is_empty() {
                let mut size = 0_u64;
                let few = rest.iter().take(READ_ENTRIES).take_while(|(_, keys)| {
                    let fits = size < READ_BYTES;
                    let lengths = keys.iter().map(|key| length_of(key));
                    size = lengths.fold(size, u64::saturating_add);
                    fits
                });
                let (now, later) = rest.split_at(few.count());
                rest = later;
                let keys: Vec<&str> = now.iter().flat_map(|(_, keys)| keys).copied().collect();
                let mut read = read_all_stored(&self.store, &keys).await?.into_iter();
                for (entry, keys) in now {
                    let pieces: Vec<_> = read.by_ref().take(keys.len()).collect();
                    let pieces: Vec<&[u8]> = pieces.iter().map(AsRef::as_ref).collect();
                    let lengths = pieces.iter().map(|p| u64::try_from(p.len()).unwrap_or(0));
                    bytes = lengths.fold(bytes, u64::saturating_add);
                    packer.add(*entry, &pieces).await?;
                }
            }
            moved.extend(packer.finish().await?);
        }

        let before = (self.partitions.clone(), self.dirty_partitions.clone());
        for (entry, keys) in moved {
            relocate(
                &mut self.partitions,
                entry,
                keys,
                &mut self.dirty_partitions,
            );
        }
        if let Err(e) = self.flush().await {
            (self.partitions, self.dirty_partitions) = before;
            return Err(e);
        }
        Ok(bytes)
    }
}
