//! Compact, lossless form of a genotype-only line: its cells other than `0|0` and `0/0`.
//!
//! The form keeps the text of every listed cell, so a line can still go through the general parser
//! after its input buffer is gone.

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

/// Lists the cells of `tail`, or returns `None` when it does not have `expected` columns that are
/// all one or two single-digit alleles up to `max_allele`.
pub(super) fn scan_gt_cells(tail: &str, expected: usize, max_allele: usize) -> Option<Vec<GtCell>> {
    let last = b'0'.checked_add(u8::try_from(max_allele.min(9)).ok()?)?;
    let bytes = tail.as_bytes();
    if expected == 0 || u32::try_from(expected).is_err() {
        return None;
    }
    if bytes.len() == expected.checked_mul(CELL)?.checked_sub(1)?
        && let Some(cells) = scan_fixed(bytes, last)
    {
        return Some(cells);
    }
    let mut cells = Vec::new();
    let mut count = 0_u32;
    for cell in bytes.split(|b| *b == b'\t') {
        push_cell(&mut cells, count, cell, last)?;
        count = count.checked_add(1)?;
    }
    (usize::try_from(count).ok()? == expected).then_some(cells)
}

/// [`scan_gt_cells`] when every cell has three bytes.
fn scan_fixed(bytes: &[u8], last: u8) -> Option<Vec<GtCell>> {
    const REF: [&[u8; CELL]; 2] = [b"0|0\t", b"0/0\t"];
    let plain_words = REF.map(|c| u32::from_le_bytes(*c));
    // Compares all cells before looking at the result, which vectorises.
    let all_plain = |block: &[u8; BLOCK]| {
        let cells = block.as_chunks::<CELL>().0;
        let other = |plain: u32| {
            let words = cells.iter().map(|c| u32::from_le_bytes(*c));
            words.fold(0, |other, word| other | (word ^ plain))
        };
        plain_words.iter().any(|w| other(*w) == 0)
    };
    let mut cells = Vec::with_capacity(16);
    let (blocks, rest) = bytes.as_chunks::<BLOCK>();
    let mut sample = 0_u32;
    for block in blocks {
        if !all_plain(block) {
            for (at, cell) in (sample..).zip(block.as_chunks::<CELL>().0) {
                if plain_words.contains(&u32::from_le_bytes(*cell)) {
                    continue;
                }
                let [a, sep, b, b'\t'] = *cell else {
                    return None;
                };
                push_cell(&mut cells, at, &[a, sep, b], last)?;
            }
        }
        sample = sample.checked_add(16)?;
    }
    for (at, cell) in (sample..).zip(rest.chunks(CELL)) {
        let cell = match cell {
            [a, sep, b] | [a, sep, b, b'\t'] => [*a, *sep, *b],
            _ => return None,
        };
        push_cell(&mut cells, at, &cell, last)?;
    }
    Some(cells)
}

/// Adds `cell` unless it is a diploid hom-ref call; `None` when it is not a plain genotype.
#[inline]
fn push_cell(cells: &mut Vec<GtCell>, sample: u32, cell: &[u8], last: u8) -> Option<()> {
    let allele = |b: u8| b == b'.' || (b'0'..=last).contains(&b);
    let text = match *cell {
        [b'0', b'|' | b'/', b'0'] => return Some(()),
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
        let found = scan_gt_cells(&cells.join("\t"), cells.len(), max_allele)?;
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
        for bad in ["0|2", "10|0", "0|0:3", "", "0|", "a|b", "0-1", "0|0|1", " "] {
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
    fn kinds() {
        let kind = |text: &str| scan_gt_cells(text, 1, 3).unwrap()[0].kind();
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
