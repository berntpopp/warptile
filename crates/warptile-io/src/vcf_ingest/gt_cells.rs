//! Compact, lossless form of the genotypes of a line: its cells other than the usual hom-ref call,
//! which is `0|0` or `0/0` for the whole line.
//!
//! The form keeps the text of every listed cell, so a line can still go through the general parser
//! after its input buffer is gone.

use super::bulk_sparse::first_ref_phased;

/// Bytes of one `a|b` cell with its tab.
const CELL: usize = 4;
/// Bytes compared at once while scanning.
const BLOCK: usize = 16 * CELL;

/// One listed cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct GtCell {
    pub(super) sample: u32,
    /// Cell text, padded with zeros.
    text: [u8; 3],
}

/// What a listed cell says.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum GtKind {
    /// Both alleles are called.
    Diploid { first: u8, second: u8, phased: bool },
    /// No allele is called.
    Missing,
    /// Haploid or half-called.
    Other,
}

impl GtCell {
    pub(super) fn text(&self) -> &str {
        let len = self.text.iter().take_while(|b| **b != 0).count();
        let bytes = self.text.get(..len).unwrap_or(&[]);
        std::str::from_utf8(bytes).unwrap_or("")
    }

    /// `true` for `|`.
    pub(super) const fn is_phased(self) -> bool {
        matches!(self.text, [_, b'|', _])
    }

    pub(super) const fn kind(self) -> GtKind {
        match self.text {
            [b'.', 0, 0] | [b'.', _, b'.'] => GtKind::Missing,
            [first @ b'0'..=b'9', sep, second @ b'0'..=b'9'] => GtKind::Diploid {
                first: first - b'0',
                second: second - b'0',
                phased: sep == b'|',
            },
            _ => GtKind::Other,
        }
    }
}

/// Genotypes of the columns in `tail`, whose cells start with `GT`.
fn genotypes(tail: &[u8]) -> impl Iterator<Item = &[u8]> {
    let mut start = 0_usize;
    let ends = memchr::memchr_iter(b'\t', tail).chain(std::iter::once(tail.len()));
    ends.map(move |end| {
        let cell = tail.get(start..end).unwrap_or_default();
        start = end.saturating_add(1);
        let colon = cell.iter().position(|b| *b == b':');
        colon.and_then(|at| cell.get(..at)).unwrap_or(cell)
    })
}

/// Lists the cells of `tail` and tells whether the cells left out are `0|0` rather than `0/0`.
/// Only the first field of a cell is looked at, which must be its genotype.
/// Returns `None` when `tail` does not have `expected` columns that are all one or two single-digit
/// alleles up to `max_allele`.
pub(super) fn scan_gt_cells(
    tail: &str,
    expected: usize,
    max_allele: usize,
) -> Option<(Vec<GtCell>, bool)> {
    let last = b'0'.checked_add(u8::try_from(max_allele.min(9)).ok()?)?;
    let bytes = tail.as_bytes();
    if expected == 0 || u32::try_from(expected).is_err() {
        return None;
    }
    let phased = first_ref_phased(genotypes(bytes).filter_map(|c| <[u8; 3]>::try_from(c).ok()));
    let separator = if phased { b'|' } else { b'/' };
    if bytes.len() == expected.checked_mul(CELL)?.checked_sub(1)?
        && let Some(cells) = scan_fixed(bytes, last, separator)
    {
        return Some((cells, phased));
    }
    let mut cells = Vec::new();
    let mut count = 0_u32;
    for cell in genotypes(bytes) {
        push_cell(&mut cells, count, cell, last, separator)?;
        count = count.checked_add(1)?;
    }
    (usize::try_from(count).ok()? == expected).then_some((cells, phased))
}

/// [`scan_gt_cells`] when every cell has three bytes.
fn scan_fixed(bytes: &[u8], last: u8, separator: u8) -> Option<Vec<GtCell>> {
    let plain = u32::from_le_bytes([b'0', separator, b'0', b'\t']);
    // Compares all cells before looking at the result, which vectorises.
    let all_plain = |block: &[u8; BLOCK]| {
        let cells = block.as_chunks::<CELL>().0;
        let words = cells.iter().map(|c| u32::from_le_bytes(*c));
        words.fold(0, |other, word| other | (word ^ plain)) == 0
    };
    let mut cells = Vec::with_capacity(16);
    let (blocks, rest) = bytes.as_chunks::<BLOCK>();
    let mut sample = 0_u32;
    for block in blocks {
        if !all_plain(block) {
            for (at, cell) in (sample..).zip(block.as_chunks::<CELL>().0) {
                if u32::from_le_bytes(*cell) == plain {
                    continue;
                }
                let [a, sep, b, b'\t'] = *cell else {
                    return None;
                };
                push_cell(&mut cells, at, &[a, sep, b], last, separator)?;
            }
        }
        sample = sample.checked_add(16)?;
    }
    for (at, cell) in (sample..).zip(rest.chunks(CELL)) {
        let cell = match cell {
            [a, sep, b] | [a, sep, b, b'\t'] => [*a, *sep, *b],
            _ => return None,
        };
        push_cell(&mut cells, at, &cell, last, separator)?;
    }
    Some(cells)
}

/// Adds `cell` unless it is the usual hom-ref call; `None` when it is not a plain genotype.
#[inline]
fn push_cell(
    cells: &mut Vec<GtCell>,
    sample: u32,
    cell: &[u8],
    last: u8,
    separator: u8,
) -> Option<()> {
    let allele = |b: u8| b == b'.' || (b'0'..=last).contains(&b);
    let text = match *cell {
        [b'0', sep, b'0'] if sep == separator => return Some(()),
        [a, sep @ (b'|' | b'/'), b] if allele(a) && allele(b) => [a, sep, b],
        [a] if allele(a) => [a, 0, 0],
        _ => return None,
    };
    cells.push(GtCell { sample, text });
    Some(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    fn scan(cells: &[&str], max_allele: usize) -> Option<Vec<(u32, String)>> {
        let (found, _) = scan_gt_cells(&cells.join("\t"), cells.len(), max_allele)?;
        Some(
            found
                .iter()
                .map(|c| (c.sample, c.text().to_owned()))
                .collect(),
        )
    }

    #[test]
    fn every_position_and_width_is_found() {
        for count in [1_usize, 15, 16, 17, 33, 48] {
            for (at, text) in (0..count).zip(["0|1", "1/1", "./.", ".|1", "1|0"].iter().cycle()) {
                for plain in ["0|0", "0/0"] {
                    let mut cells = vec![plain; count];
                    cells[at] = text;
                    let want = vec![(u32::try_from(at).unwrap(), (*text).to_owned())];
                    assert_eq!(scan(&cells, 1), Some(want), "{count} {at} {text}");
                }
            }
            let mut cells = vec!["0|0"; count];
            assert_eq!(scan(&cells, 1), Some(Vec::new()));
            cells[count - 1] = "1";
            let at = u32::try_from(count - 1).unwrap();
            assert_eq!(scan(&cells, 1), Some(vec![(at, "1".to_owned())]));
            cells[0] = "0";
            assert_eq!(scan(&cells, 1).unwrap()[0].0, 0);
        }
    }

    #[test]
    fn unusual_lines_are_left_to_the_general_parser() {
        for bad in [
            "0|2", "10|0", "10|0:3", ":0|0", "0|:0", "", "0|", "a|b", "0-1", "0|0|1", " ",
        ] {
            let mut cells = vec!["0|0"; 20];
            cells[18] = bad;
            assert_eq!(scan(&cells, 1), None, "{bad:?}");
        }
        assert_eq!(scan_gt_cells("0|0\t0|1", 3, 1), None);
        assert_eq!(scan_gt_cells("0|0\t0|1", 1, 1), None);
        // Four-byte aligned text that is not made of four-byte cells.
        assert_eq!(scan(&["0", "0", "0|1"], 1).unwrap().len(), 3);
    }

    #[test]
    fn fields_after_the_genotype_are_skipped() {
        let texts = ["0/0", "0/1:9", ".:.", "0/0:", "./.:3:0,1", "1", "0/0:12:3"];
        for repeat in 1..4 {
            let cells = texts.repeat(repeat);
            let plain: Vec<&str> = cells.iter().map(|c| c.split(':').next().unwrap()).collect();
            assert_eq!(scan(&cells, 1), scan(&plain, 1));
            assert_eq!(scan(&cells, 1).unwrap().len(), 4 * repeat);
        }
        assert_eq!(scan_gt_cells("0/0:1\t0/0:1", 3, 1), None);
        // As long as three-byte cells would be.
        assert_eq!(scan(&["0:1", "1", "0/1:3"], 1).unwrap().len(), 3);
    }

    #[test]
    fn hom_ref_cells_with_the_other_separator_are_listed() {
        for (usual, other) in [("0|0", "0/0"), ("0/0", "0|0")] {
            for count in [2_usize, 17, 40] {
                let mut cells = vec![usual; count];
                cells[count - 1] = other;
                let (found, phased) = scan_gt_cells(&cells.join("\t"), count, 1).unwrap();
                assert_eq!(phased, usual == "0|0");
                let texts: Vec<&str> = found.iter().map(GtCell::text).collect();
                assert_eq!(texts, [other]);
                // Same when the line has cells of other widths.
                cells[0] = "0";
                let (found, phased) = scan_gt_cells(&cells.join("\t"), count, 1).unwrap();
                let texts: Vec<&str> = found.iter().map(GtCell::text).collect();
                if count > 2 {
                    assert_eq!((phased, texts), (usual == "0|0", vec!["0", other]));
                }
            }
        }
    }

    #[test]
    fn kinds() {
        let kind = |text: &str| scan_gt_cells(text, 1, 3).unwrap().0[0].kind();
        let two = GtKind::Diploid {
            first: 2,
            second: 0,
            phased: true,
        };
        assert_eq!(kind("2|0"), two);
        for missing in [".", "./.", ".|."] {
            assert_eq!(kind(missing), GtKind::Missing);
        }
        for other in ["1", "0", "./1", "0|."] {
            assert_eq!(kind(other), GtKind::Other);
        }
    }
}
