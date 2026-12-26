//! Reads the depth of coverage of a sample from `mosdepth` output, `bedGraph` and `bigWig` files,
//! and target regions from `BED` files.

use std::collections::BTreeMap;
use std::path::Path;

use warptile_core::{ContigId, CoreError, WINDOW_SIZE_BP, WindowId};
use warptile_io::{ContigRegistry, open_text};

use crate::bigwig::{BigWig, is_bigwig};
use crate::chromosome_depth::{ChromosomeDepth, Chromosomes};

/// Lowest and highest depth of an interval, the latter excluded.
type DepthRange = (f64, f64);

/// Where the depth reaches each of the levels.
pub struct Track {
    /// Changes by window: the offset from which on that many levels are reached. A window starts
    /// without any.
    pub windows: BTreeMap<WindowId, Vec<(u32, u8)>>,
    /// Bases with at least the depth of each level.
    pub bases: Vec<u64>,
    /// `None` for target regions.
    pub depths: Option<ChromosomeDepth>,
    /// Intervals on contigs that the store does not know.
    pub unknown_contig: u64,
}

/// Interval in which the same levels are reached.
#[derive(Clone, Copy)]
struct Run {
    contig: ContigId,
    start: u32,
    end: u32,
    level: u8,
}

struct Collector<'a> {
    levels: &'a [u32],
    track: Track,
    run: Option<Run>,
    /// Contigs that were left, which must not come again.
    left: Vec<ContigId>,
}

impl<'a> Collector<'a> {
    fn new(levels: &'a [u32]) -> Self {
        Self {
            levels,
            track: Track {
                windows: BTreeMap::new(),
                bases: vec![0; levels.len()],
                depths: None,
                unknown_contig: 0,
            },
            run: None,
            left: Vec::new(),
        }
    }

    /// Number of levels that all depths in a range reach.
    fn level_of(&self, (low, high): DepthRange) -> Result<u8, String> {
        let mut reached = 0_u8;
        for level in self.levels {
            let depth = f64::from(*level);
            if low >= depth {
                reached = reached.saturating_add(1);
            } else if high > depth {
                return Err(format!(
                    "the class {low}:{high} does not say whether the depth is at least {level}; \
                     choose --levels among the limits of `mosdepth --quantize`"
                ));
            }
        }
        Ok(reached)
    }

    /// Adds an interval. Those of a contig must ascend without overlap; gaps have depth 0.
    fn add(
        &mut self,
        contig: ContigId,
        (start, end): (u32, u32),
        depth: DepthRange,
    ) -> Result<(), String> {
        if start >= end {
            return Err(format!("the interval {start}-{end} is empty"));
        }
        let level = self.level_of(depth)?;
        match &mut self.run {
            Some(run) if run.contig == contig => {
                if start < run.end {
                    return Err("the intervals overlap or are not sorted".to_owned());
                }
                if start == run.end && run.level == level {
                    run.end = end;
                    return Ok(());
                }
            }
            last => {
                self.left.extend(last.map(|r| r.contig));
                if self.left.contains(&contig) {
                    return Err("the intervals are not sorted by contig".to_owned());
                }
            }
        }
        self.write_run();
        self.run = Some(Run {
            contig,
            start,
            end,
            level,
        });
        Ok(())
    }

    fn write_run(&mut self) {
        let Some(run) = self.run.filter(|r| r.level > 0) else {
            return;
        };
        for bases in self.track.bases.iter_mut().take(run.level.into()) {
            *bases = bases.saturating_add(run.end.saturating_sub(run.start).into());
        }
        let mut start = run.start;
        while start < run.end {
            let (window, offset) = WindowId::from_linear_pos(run.contig, start);
            let offset = u32::from(offset.0);
            let length = run.end.saturating_sub(start);
            let length = length.min(WINDOW_SIZE_BP.saturating_sub(offset));
            let changes = self.track.windows.entry(window).or_default();
            // The end of the previous run is not one if this run follows directly.
            changes.pop_if(|last| last.0 == offset);
            changes.push((offset, run.level));
            let end = offset.saturating_add(length);
            if end < WINDOW_SIZE_BP {
                changes.push((end, 0));
            }
            start = start.saturating_add(length);
        }
    }

    fn finish(mut self) -> Track {
        self.write_run();
        self.track
    }
}

/// Reads a depth file. `levels` must ascend.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and [`CoreError::Codec`] on malformed content.
pub fn read_depth(
    path: &Path,
    contigs: &ContigRegistry,
    levels: &[u32],
    chromosomes: &Chromosomes,
) -> Result<Track, CoreError> {
    let mut out = Collector::new(levels);
    let mut depths = ChromosomeDepth::default();
    if is_bigwig(path)? {
        let failed = |e: String| CoreError::Codec(format!("{}: {e}", path.display()));
        let mut file = BigWig::open(path)?;
        for (name, blocks) in file.contigs()? {
            let Some(contig) = contigs.id_of(&name) else {
                out.track.unknown_contig = out.track.unknown_contig.saturating_add(1);
                continue;
            };
            for block in blocks {
                for (range, depth) in file.read(&block)? {
                    let depth = f64::from(depth);
                    out.add(contig, range, (depth, depth)).map_err(failed)?;
                    chromosomes.add(&mut depths, contig, range, depth);
                }
            }
        }
        out.track.depths = Some(depths);
        return Ok(out.finish());
    }
    let unknown = for_each_interval(path, contigs, |contig, range, value| {
        let depth = depth_of(value)?;
        // The class 0:1 is a depth of 0, but 10:20 is none.
        depths.limits |= depth.0 < depth.1 && depth.1 > 1.0;
        chromosomes.add(&mut depths, contig, range, depth.0);
        out.add(contig, range, depth)
    })?;
    out.track.depths = Some(depths);
    out.track.unknown_contig = unknown.values().sum();
    Ok(out.finish())
}

/// Reads target regions, which count as covered at every depth. They can overlap.
///
/// # Errors
/// Same as [`read_depth`].
pub fn read_targets(
    path: &Path,
    contigs: &ContigRegistry,
    levels: &[u32],
) -> Result<Track, CoreError> {
    let mut regions = Vec::new();
    let unknown = for_each_interval(path, contigs, |contig, (start, end), _| {
        if start >= end {
            return Err(format!("the interval {start}-{end} is empty"));
        }
        regions.push((contig, start, end));
        Ok(())
    })?;
    regions.sort_unstable();
    let mut out = Collector::new(levels);
    let mut previous: Option<(ContigId, u32)> = None;
    for (contig, start, end) in regions {
        let done = previous.filter(|p| p.0 == contig).map_or(0, |p| p.1);
        if end > done {
            out.add(
                contig,
                (start.max(done), end),
                (f64::INFINITY, f64::INFINITY),
            )
            .map_err(CoreError::Codec)?;
            previous = Some((contig, end));
        }
    }
    out.track.unknown_contig = unknown.values().sum();
    Ok(out.finish())
}

/// Reads a depth, or a class of `mosdepth --quantize` such as `10:20` or `20:inf`.
fn depth_of(value: Option<&str>) -> Result<DepthRange, String> {
    let value =
        value.ok_or("the fourth column, the depth, is missing; use --targets for regions")?;
    let number = |text: &str| text.parse::<f64>().ok().filter(|v| *v >= 0.0);
    let range = match value.split_once(':') {
        Some((low, high)) => number(low).zip(number(high)),
        None => number(value).map(|v| (v, v)),
    };
    range.ok_or_else(|| format!("{value:?} is neither a depth nor a class such as 10:20"))
}

/// Calls `visit` with contig, 0-based half-open interval and fourth column of each line. Returns the
/// contigs that the store does not know, with their number of lines.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors, and [`CoreError::Codec`] with the line number on
/// malformed lines and on what `visit` refuses.
pub fn for_each_interval(
    path: &Path,
    contigs: &ContigRegistry,
    mut visit: impl FnMut(ContigId, (u32, u32), Option<&str>) -> Result<(), String>,
) -> Result<BTreeMap<String, u64>, CoreError> {
    let mut reader = open_text(path)?;
    let mut line = String::new();
    let mut last: (String, Option<ContigId>) = (String::new(), None);
    let mut unknown: BTreeMap<String, u64> = BTreeMap::new();
    let mut number = 0_u64;
    loop {
        number = number.saturating_add(1);
        let failed = |e: String| CoreError::Codec(format!("{} line {number}: {e}", path.display()));
        line.clear();
        let read = reader.read_line(&mut line);
        if read.map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))? == 0 {
            return Ok(unknown);
        }
        let text = line.trim_end();
        if text.is_empty()
            || ["#", "track", "browser"]
                .iter()
                .any(|p| text.starts_with(p))
        {
            continue;
        }
        let mut columns = text.split('\t');
        let name = columns.next().unwrap_or_default();
        let mut position = || columns.next().and_then(|c| c.parse::<u32>().ok());
        let range = position().zip(position());
        let range = range
            .ok_or_else(|| failed("no contig, start and end, separated by tabs".to_owned()))?;
        if name != last.0 {
            last = (name.to_owned(), contigs.id_of(name));
        }
        match last.1 {
            Some(contig) => visit(contig, range, columns.next()).map_err(failed)?,
            None => match unknown.get_mut(name) {
                Some(lines) => *lines = lines.saturating_add(1),
                None => _ = unknown.insert(name.to_owned(), 1),
            },
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    fn read(text: &str, levels: &[u32], targets: bool) -> Result<Track, String> {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a.bed");
        std::fs::write(&path, text).unwrap();
        let contigs = ContigRegistry::grch38_default();
        let track = if targets {
            read_targets(&path, &contigs, levels)
        } else {
            read_depth(&path, &contigs, levels, &Chromosomes::default())
        };
        track.map_err(|e| e.to_string())
    }

    fn windows(track: &Track) -> Vec<(u32, Vec<(u32, u8)>)> {
        let windows = track.windows.iter();
        windows.map(|(w, c)| (w.window_idx, c.clone())).collect()
    }

    #[test]
    fn depths_become_levels() {
        let text = "chr1\t0\t5\t9\nchr1\t5\t8\t10\nchr1\t8\t9\t19.5\nchr1\t9\t12\t20\n\
                    chr1\t20\t30\t99\nchr1\t65530\t131080\t12\nGL9\t1\t2\t3\n";
        let track = read(text, &[10, 20], false).unwrap();
        assert_eq!(
            windows(&track),
            [
                (
                    0,
                    vec![(5, 1), (9, 2), (12, 0), (20, 2), (30, 0), (65530, 1)]
                ),
                (1, vec![(0, 1)]),
                (2, vec![(0, 1), (8, 0)]),
            ]
        );
        assert_eq!(track.bases, [4 + 3 + 10 + 65550, 13]);
        assert_eq!(track.unknown_contig, 1);
    }

    #[test]
    fn classes_must_decide_every_level() {
        let text = "1\t0\t5\t0:10\n1\t5\t8\t10:20\n1\t8\t9\t20:inf\n";
        let track = read(text, &[10, 20], false).unwrap();
        assert_eq!(windows(&track), [(0, vec![(5, 1), (8, 2), (9, 0)])]);
        let err = read(text, &[10, 15], false).err().unwrap();
        assert!(
            err.contains("line 2") && err.contains("at least 15"),
            "{err}"
        );
    }

    #[test]
    fn targets_can_overlap() {
        let text = "track name=kit\nchr2\t5\t9\tx\nchr1\t10\t20\tGENE1\nchr1\t15\t18\n\
                    chr1\t18\t25\nchr1\t25\t26\n";
        let track = read(text, &[10, 20], true).unwrap();
        assert_eq!(
            windows(&track),
            [(0, vec![(10, 2), (26, 0)]), (0, vec![(5, 2), (9, 0)])]
        );
        assert_eq!(track.bases, [20, 20]);
    }

    #[test]
    fn malformed_files_are_refused() {
        for (text, message) in [
            (
                "chr1\t5\t9\t1\nchr1\t8\t10\t1\n",
                "line 2: the intervals overlap",
            ),
            ("chr1\t5\t9\t1\nchr2\t1\t2\t1\nchr1\t10\t11\t1\n", "line 3"),
            ("chr1\t5\t5\t1\n", "empty"),
            ("chr1\t5\t9\n", "--targets"),
            ("chr1\t5\t9\tCALLABLE\n", "neither a depth"),
            ("chr1\t5\t9\tnan\n", "neither a depth"),
            ("chr1\t5\t9\t-1\n", "neither a depth"),
            ("chr1 5 9 1\n", "no contig, start and end"),
        ] {
            let err = read(text, &[10], false).err().unwrap();
            assert!(err.contains(message), "{text}: {err}");
        }
    }
}
