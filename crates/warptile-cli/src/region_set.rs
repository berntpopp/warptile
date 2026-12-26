//! Named sets of regions, such as the targets of a capture kit, read from `BED` files.
//!
//! A set is one file, `regions/<name>.wreg` beside the site list. It refers to no sample, so nothing
//! of it is erased with a subject. The format is in `docs/spec/wreg-regions-v1.md`.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::io::ErrorKind;
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};
use warptile_catalog::frame::{decode_frame, encode_frame};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{ContigId, CoreError, WindowId};
use warptile_io::ContigRegistry;

use crate::cmd_annotate::sha256_of;
use crate::coverage_input::for_each_interval;
use crate::layer_file;
use crate::run_record::name_of;
use crate::store_lock::{atomic_write_bytes, sync_dir};

const MAGIC: [u8; 8] = *b"WREG\x01\x00\x00\x00";
const EXTENSION: &str = "wreg";

/// Where a set comes from.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RegionOrigin {
    /// Version of the writer.
    pub warptile: String,
    /// Name of the input file.
    pub file: String,
    pub sha256: String,
    /// Contigs of the file that the store did not know, with their number of intervals, which are
    /// left out.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub unknown_contigs: BTreeMap<String, u64>,
}

/// Regions by contig.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RegionSet {
    pub origin: RegionOrigin,
    /// 0-based half-open intervals, ascending, with at least one base between two of them.
    contigs: BTreeMap<ContigId, Vec<(u32, u32)>>,
}

/// Sorts and joins intervals that overlap or touch.
fn merge(mut intervals: Vec<(u32, u32)>) -> Vec<(u32, u32)> {
    intervals.sort_unstable();
    let mut out: Vec<(u32, u32)> = Vec::with_capacity(intervals.len());
    for (start, end) in intervals {
        match out.last_mut() {
            Some(last) if start <= last.1 => last.1 = last.1.max(end),
            _ => out.push((start, end)),
        }
    }
    out
}

impl RegionSet {
    /// Reads a `BED` file, which can be compressed. Its intervals may overlap and be in any order.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors, and [`CoreError::Codec`] on malformed lines and
    /// if no interval is on a contig that the store knows.
    pub fn read_bed(path: &Path, contigs: &ContigRegistry) -> Result<Self, CoreError> {
        let mut read: BTreeMap<ContigId, Vec<(u32, u32)>> = BTreeMap::new();
        let (unknown, sha256) = rayon::join(
            || {
                for_each_interval(path, contigs, |contig, (start, end), _| {
                    if start >= end {
                        return Err(format!("the interval {start}-{end} is empty"));
                    }
                    read.entry(contig).or_default().push((start, end));
                    Ok(())
                })
            },
            || sha256_of(path),
        );
        let unknown_contigs = unknown?;
        if read.is_empty() {
            let skipped: u64 = unknown_contigs.values().sum();
            return Err(CoreError::Codec(format!(
                "{}: no regions; {skipped} intervals are on contigs that the store does not know",
                path.display()
            )));
        }
        let merged = read.into_iter().map(|(contig, list)| (contig, merge(list)));
        Ok(Self {
            contigs: merged.collect(),
            origin: RegionOrigin {
                warptile: env!("CARGO_PKG_VERSION").to_owned(),
                file: name_of(path),
                sha256: sha256?,
                unknown_contigs,
            },
        })
    }

    /// Number of intervals.
    pub fn intervals(&self) -> usize {
        self.contigs.values().map(Vec::len).sum()
    }

    /// Number of bases.
    pub fn bases(&self) -> u64 {
        let intervals = self.contigs.values().flatten();
        intervals
            .map(|(start, end)| u64::from(end.saturating_sub(*start)))
            .sum()
    }

    /// The regions as lines of a BED file.
    pub fn to_bed(&self, contigs: &ContigRegistry) -> String {
        let mut out = String::new();
        for (contig, intervals) in &self.contigs {
            let name = contigs.name_or_fallback(*contig);
            for (start, end) in intervals {
                // Formatting into a `String` cannot fail.
                let _ = writeln!(out, "{name}\t{start}\t{end}");
            }
        }
        out
    }

    /// Contigs with regions, ascending.
    pub fn contigs(&self) -> impl Iterator<Item = ContigId> {
        self.contigs.keys().copied()
    }

    fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let count = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
        let origin = serde_json::to_string(&self.origin)
            .map_err(|e| CoreError::Codec(format!("encode region set: {e}")))?;
        let mut out = WireWriter::new();
        out.write_str_u32(&origin)?;
        out.write_varint_u64(count(self.contigs.len()));
        for (contig, intervals) in &self.contigs {
            out.write_u16(contig.0);
            out.write_varint_u64(count(intervals.len()));
            let mut previous = 0;
            for (start, end) in intervals {
                out.write_varint_u64(start.saturating_sub(previous).into());
                out.write_varint_u64(end.saturating_sub(*start).into());
                previous = *end;
            }
        }
        encode_frame(MAGIC, out.as_slice())
    }

    fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let damaged = || CoreError::Codec("the regions are inconsistent".to_owned());
        let mut cur = WireCursor::new(decode_frame(MAGIC, bytes)?);
        let origin = serde_json::from_str(&cur.read_str_u32()?)
            .map_err(|e| CoreError::Codec(format!("header: {e}")))?;
        let mut contigs: BTreeMap<ContigId, Vec<(u32, u32)>> = BTreeMap::new();
        for _ in 0..cur.read_varint_u64()? {
            let contig = ContigId(cur.read_u16()?);
            let mut intervals: Vec<(u32, u32)> = Vec::new();
            let mut previous = 0_u32;
            for i in 0..cur.read_varint_u64()? {
                let mut next = |from: u32, least: u64| {
                    let value = cur.read_varint_u64()?;
                    let value = u32::try_from(value).ok().filter(|v| u64::from(*v) >= least);
                    value.and_then(|v| from.checked_add(v)).ok_or_else(damaged)
                };
                let start = next(previous, u64::from(i > 0))?;
                previous = next(start, 1)?;
                intervals.push((start, previous));
            }
            if contigs.insert(contig, intervals).is_some() {
                return Err(damaged());
            }
        }
        if !cur.is_eof() {
            return Err(damaged());
        }
        Ok(Self { origin, contigs })
    }

    /// Opens the set `name` below `dir`; `None` if there is none.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors, and [`CoreError::Codec`] for a damaged file.
    pub fn open(dir: &Path, name: &str) -> Result<Option<Self>, CoreError> {
        let path = set_path(dir, name)?;
        match fs::read(&path) {
            Ok(bytes) => Self::decode(&bytes).map(Some).map_err(|e| {
                let path = path.display();
                CoreError::Codec(format!("{path} is damaged ({e}); add the region set again"))
            }),
            Err(e) if e.kind() == ErrorKind::NotFound => Ok(None),
            Err(e) => Err(CoreError::Storage(format!("read {}: {e}", path.display()))),
        }
    }

    /// Writes the set as `name` below `dir`, replacing one of the same name.
    ///
    /// # Errors
    /// Returns encoding errors and [`CoreError::Storage`] on I/O errors.
    pub fn save(&self, dir: &Path, name: &str) -> Result<(), CoreError> {
        atomic_write_bytes(&set_path(dir, name)?, &self.encode()?)
    }
}

/// Lookup for `in_bed(...)` of the filter language. No command uses it yet.
#[cfg_attr(not(test), allow(dead_code))]
impl RegionSet {
    /// Same as [`Self::open`], for a set that a command names.
    ///
    /// # Errors
    /// Same as [`Self::open`], and [`CoreError::NotFound`] with the known names.
    pub fn require(dir: &Path, name: &str) -> Result<Self, CoreError> {
        match Self::open(dir, name)? {
            Some(set) => Ok(set),
            None => Err(unknown_set(dir, name)?),
        }
    }

    /// Widens every region by `bases` on both sides.
    #[must_use]
    pub fn padded(mut self, bases: u32) -> Self {
        for intervals in self.contigs.values_mut() {
            for (start, end) in intervals.iter_mut() {
                *start = start.saturating_sub(bases);
                *end = end.saturating_add(bases);
            }
            *intervals = merge(std::mem::take(intervals));
        }
        self
    }

    /// Whether one of the `ref_len` bases from the 0-based `pos` on is in a region.
    pub fn overlaps(&self, contig: ContigId, pos: u32, ref_len: u32) -> bool {
        let Some(intervals) = self.contigs.get(&contig) else {
            return false;
        };
        let end = pos.saturating_add(ref_len.max(1));
        let first = intervals.partition_point(|region| region.1 <= pos);
        intervals.get(first).is_some_and(|region| region.0 < end)
    }

    /// Windows, ascending, in which an allele that overlaps a region can start if its `REF` has up
    /// to `longest_ref` bases. Alleles belong to the window of their first base, so that a deletion
    /// can reach into a region from the window before it.
    pub fn windows(&self, longest_ref: u32) -> Vec<WindowId> {
        let before = longest_ref.saturating_sub(1);
        let mut out: Vec<WindowId> = Vec::new();
        for (contig, intervals) in &self.contigs {
            let window = |pos| WindowId::from_linear_pos(*contig, pos).0.window_idx;
            let mut next = 0;
            for (start, end) in intervals {
                let last = window(end.saturating_sub(1));
                for window_idx in window(start.saturating_sub(before)).max(next)..=last {
                    out.push(WindowId {
                        contig: *contig,
                        window_idx,
                    });
                }
                next = next.max(last.saturating_add(1));
            }
        }
        out
    }
}

fn set_path(dir: &Path, name: &str) -> Result<PathBuf, CoreError> {
    layer_file::named_path(dir, name, "region set", EXTENSION)
}

/// Checks the name of a set.
///
/// # Errors
/// Returns [`CoreError::Codec`] for a name that is not made of letters, digits, `-`, `_` and `.`.
pub fn check_name(name: &str) -> Result<(), CoreError> {
    set_path(Path::new(""), name).map(|_| ())
}

/// Names of the sets below `dir`, sorted.
///
/// # Errors
/// Returns [`CoreError::Storage`] if the directory cannot be read.
pub fn set_names(dir: &Path) -> Result<Vec<String>, CoreError> {
    layer_file::names_in(dir, EXTENSION)
}

fn unknown_set(dir: &Path, name: &str) -> Result<CoreError, CoreError> {
    let known = set_names(dir)?.join(", ");
    let known = if known.is_empty() { "none" } else { &known };
    Ok(CoreError::NotFound(format!(
        "region set {name:?}; the store has: {known}. `warptile regions --add NAME=FILE` adds one"
    )))
}

/// Removes sets, which must all exist.
///
/// # Errors
/// Returns [`CoreError::NotFound`] with the known names, and [`CoreError::Storage`] on I/O errors.
pub fn remove_sets(dir: &Path, names: &[String]) -> Result<(), CoreError> {
    let known = set_names(dir)?;
    if let Some(name) = names.iter().find(|n| !known.contains(n)) {
        return Err(unknown_set(dir, name)?);
    }
    for name in names {
        let path = set_path(dir, name)?;
        match fs::remove_file(&path) {
            // Named twice.
            Err(e) if e.kind() == ErrorKind::NotFound => {}
            removed => removed
                .map_err(|e| CoreError::Storage(format!("remove {}: {e}", path.display())))?,
        }
    }
    if names.is_empty() {
        Ok(())
    } else {
        sync_dir(dir)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    const CHR1: ContigId = ContigId(1);
    const CHRX: ContigId = ContigId(23);

    fn read(text: &str) -> Result<RegionSet, String> {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("kit.bed");
        fs::write(&path, text).unwrap();
        let contigs = ContigRegistry::grch38_default();
        RegionSet::read_bed(&path, &contigs).map_err(|e| e.to_string())
    }

    #[test]
    fn intervals_are_merged_and_survive_a_round_trip() {
        let set = read(
            "track name=x\nX\t5\t9\nchr1\t100\t200\tA\nchr1\t0\t10\nchr1\t150\t250\n1\t250\t251\n\
             chrUn_1\t1\t2\nchrUn_1\t3\t4\nGL2\t1\t2\n",
        )
        .unwrap();
        assert_eq!(set.contigs[&CHR1], [(0, 10), (100, 251)]);
        assert_eq!(set.contigs[&CHRX], [(5, 9)]);
        assert_eq!((set.intervals(), set.bases()), (3, 165));
        let unknown = [("GL2".to_owned(), 1), ("chrUn_1".to_owned(), 2)];
        assert_eq!(set.origin.unknown_contigs, unknown.into());

        let dir = tempfile::tempdir().unwrap();
        assert_eq!(RegionSet::open(dir.path(), "a").unwrap(), None);
        set.save(dir.path(), "a").unwrap();
        assert_eq!(RegionSet::require(dir.path(), "a").unwrap(), set);
        let err = RegionSet::require(dir.path(), "b").unwrap_err().to_string();
        assert!(err.contains("the store has: a."), "{err}");
        assert!(set.save(dir.path(), "../a").is_err());

        // No changed byte goes unnoticed, and no prefix is accepted.
        let bytes = set.encode().unwrap();
        for i in 0..bytes.len() {
            let mut changed = bytes.clone();
            changed[i] ^= 4;
            assert!(RegionSet::decode(&changed).is_err(), "byte {i}");
            assert!(RegionSet::decode(&bytes[..i]).is_err(), "length {i}");
        }
        fs::write(dir.path().join("a.wreg"), &bytes[..9]).unwrap();
        let err = RegionSet::open(dir.path(), "a").unwrap_err().to_string();
        assert!(err.contains("a.wreg is damaged"), "{err}");
    }

    #[test]
    fn malformed_files_are_refused() {
        for (text, message) in [
            ("chr1\t1\t2\nchr1\t5\n", "line 2: no contig"),
            ("chr1\t1\t2\n\nchr1\t5\t-7\n", "line 3: no contig"),
            ("chr1\t5\t4\n", "line 1: the interval 5-4 is empty"),
            ("chr1\t5\t5000000000\n", "line 1"),
            ("chrUn_1\t5\t6\n", "no regions; 1 intervals are on contigs"),
            ("# nothing\n", "no regions"),
        ] {
            let err = read(text).unwrap_err();
            assert!(err.contains(message), "{text:?}: {err}");
        }
    }

    /// Lookup, padding and windows against a plain search over all regions.
    #[test]
    fn lookup_equals_a_plain_search() {
        let window = warptile_core::WINDOW_SIZE_BP;
        let regions = [
            (10, 12),
            (14, 15),
            (window - 2, window),
            (3 * window, 5 * window + 1),
            (9 * window + 5, 9 * window + 6),
        ];
        let lines = regions
            .iter()
            .map(|(start, end)| format!("chr1\t{start}\t{end}"));
        let text = lines.collect::<Vec<_>>().join("\n");
        let edges = regions.iter().flat_map(|(start, end)| [*start, *end]);
        let positions: Vec<u32> = edges.flat_map(|e| e.saturating_sub(8)..e + 8).collect();
        for padding in [0, 1, 2, 7, 70_000] {
            let set = read(&text).unwrap().padded(padding);
            for ref_len in [0, 1, 3, 9] {
                let windows = set.windows(ref_len);
                assert!(windows.is_sorted_by(|a, b| a < b), "{windows:?}");
                let mut reached = std::collections::BTreeSet::new();
                for &pos in &positions {
                    let hits = regions.iter().any(|(start, end)| {
                        start.saturating_sub(padding) < pos + ref_len.max(1) && pos < end + padding
                    });
                    let found = set.overlaps(CHR1, pos, ref_len);
                    assert_eq!(found, hits, "{pos} {ref_len} {padding}");
                    let of = WindowId::from_linear_pos(CHR1, pos).0;
                    if hits {
                        assert!(windows.contains(&of), "{pos} {ref_len} {padding}");
                        reached.insert(of);
                    }
                }
                if padding == 0 {
                    // No window is visited for nothing.
                    assert_eq!(windows.len(), reached.len(), "{ref_len}");
                }
            }
            assert!(!set.overlaps(CHRX, 10, 5));
        }
    }
}
