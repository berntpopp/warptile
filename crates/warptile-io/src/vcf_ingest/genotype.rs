//! Genotype of a cell in three bytes, and the list of those of a line that are not the usual one.

use std::borrow::Cow;

use warptile_core::GenotypeCall;

use super::gt_planes::GtPlanes;

/// A genotype of one or two alleles, or the mark [`Gt::LONG`] for any other.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Gt {
    /// Allele number plus one, or 0 if it is missing.
    first: u8,
    second: u8,
    form: Form,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Form {
    Haploid,
    Unphased,
    Phased,
    Long,
}

/// What a genotype says.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum GtKind {
    /// Both alleles are called.
    Diploid { first: u8, second: u8, phased: bool },
    /// No allele is called.
    Missing,
    /// Haploid or half-called, or [`Gt::LONG`].
    Other,
}

impl Gt {
    /// `.`
    pub(super) const MISSING: Self = Self::haploid(None);
    /// A genotype that does not fit, or is malformed.
    pub(super) const LONG: Self = Self {
        first: 0,
        second: 0,
        form: Form::Long,
    };

    /// `0|0` or `0/0`.
    pub(super) const fn hom_ref(phased: bool) -> Self {
        Self::diploid(Some(0), Some(0), phased)
    }

    pub(super) const fn haploid(allele: Option<u8>) -> Self {
        Self {
            first: stored(allele),
            second: 0,
            form: Form::Haploid,
        }
    }

    /// `alleles` are at most 254.
    pub(super) const fn diploid(first: Option<u8>, second: Option<u8>, phased: bool) -> Self {
        Self {
            first: stored(first),
            second: stored(second),
            form: if phased { Form::Phased } else { Form::Unphased },
        }
    }

    /// The genotype with the text `gt`; none is a missing one.
    #[inline]
    pub(super) fn of_text(gt: &[u8]) -> Self {
        let separator = |b: &u8| matches!(b, b'/' | b'|');
        let one = |first| Self {
            first,
            second: 0,
            form: Form::Haploid,
        };
        let two = |first, second, phased| Self {
            first,
            second,
            form: if phased { Form::Phased } else { Form::Unphased },
        };
        let known = match gt {
            [] => Some(Self::MISSING),
            // By far the most frequent.
            b"0/0" => Some(Self::hom_ref(false)),
            b"0|0" => Some(Self::hom_ref(true)),
            [a] => stored_of_text(&[*a]).map(one),
            [a, sep, b] if separator(sep) => stored_of_text(&[*a])
                .zip(stored_of_text(&[*b]))
                .map(|(a, b)| two(a, b, *sep == b'|')),
            _ => {
                let mut parts = gt.split(separator);
                let first = parts.next().and_then(stored_of_text);
                let second = parts.next().map(stored_of_text);
                match (first, second, parts.next()) {
                    (Some(a), None, _) => Some(one(a)),
                    (Some(a), Some(Some(b)), None) => Some(two(a, b, gt.contains(&b'|'))),
                    _ => None,
                }
            }
        };
        known.unwrap_or(Self::LONG)
    }

    /// `true` for two alleles after another with `|`.
    pub(super) const fn is_phased(self) -> bool {
        matches!(self.form, Form::Phased)
    }

    /// `true` if its text has three bytes: two alleles of one digit or a dot.
    pub(super) const fn is_short_diploid(self) -> bool {
        matches!(self.form, Form::Unphased | Form::Phased) && self.first <= 10 && self.second <= 10
    }

    pub(super) const fn is_long(self) -> bool {
        matches!(self.form, Form::Long)
    }

    /// `true` for one allele, which may be missing.
    pub(super) const fn is_haploid(self) -> bool {
        matches!(self.form, Form::Haploid)
    }

    /// `true` if no allele is called.
    pub(super) const fn is_no_call(self) -> bool {
        !self.is_long() && self.first == 0 && self.second == 0
    }

    /// Copies of a genotype that calls the reference only, without a missing allele.
    pub(super) const fn ref_copies(self) -> Option<u8> {
        match self {
            Self {
                first: 1,
                form: Form::Haploid,
                ..
            } => Some(1),
            Self {
                first: 1,
                second: 1,
                form: Form::Unphased | Form::Phased,
            } => Some(2),
            _ => None,
        }
    }

    /// Number of called alleles; `None` for [`Self::LONG`].
    pub(super) fn called_copies(self) -> Option<u8> {
        let called = u8::from(self.first > 0) + u8::from(self.second > 0);
        (!self.is_long()).then_some(called)
    }

    /// Largest allele number, 0 without one.
    pub(super) fn max_allele(self) -> u8 {
        self.first.max(self.second).saturating_sub(1)
    }

    pub(super) const fn kind(self) -> GtKind {
        match (self.first, self.second, self.form) {
            (_, _, Form::Long) => GtKind::Other,
            (0, 0, _) => GtKind::Missing,
            (0, _, _) | (_, 0, _) => GtKind::Other,
            (first, second, form) => GtKind::Diploid {
                first: first - 1,
                second: second - 1,
                phased: matches!(form, Form::Phased),
            },
        }
    }

    /// The genotype with its alleles in a list; `None` for [`Self::LONG`].
    pub(super) fn call(self) -> Option<GenotypeCall> {
        let allele = |stored: u8| stored.checked_sub(1).map(u16::from);
        let alleles = match self.form {
            Form::Long => return None,
            Form::Haploid => vec![allele(self.first)],
            Form::Unphased | Form::Phased => vec![allele(self.first), allele(self.second)],
        };
        Some(GenotypeCall {
            alleles,
            phased: self.is_phased(),
        })
    }
}

const fn stored(allele: Option<u8>) -> u8 {
    match allele {
        None => 0,
        Some(n) => n.saturating_add(1),
    }
}

/// The allele with the text `text` as [`Gt`] stores it. `None` for numbers that do not fit, and for those that are not
/// written the usual way, which differ from it as text.
fn stored_of_text(text: &[u8]) -> Option<u8> {
    match text {
        [b'.'] => Some(0),
        [digit @ b'0'..=b'9'] => Some(digit - b'0' + 1),
        [b'1'..=b'9', rest @ ..] if rest.iter().all(u8::is_ascii_digit) => {
            let number: u8 = std::str::from_utf8(text).ok()?.parse().ok()?;
            number.checked_add(1)
        }
        _ => None,
    }
}

/// One listed cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct GtCell {
    pub(super) sample: u32,
    pub(super) gt: Gt,
}

/// The genotypes of a line that are not its usual one.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct ListedGts {
    /// By ascending sample, without those in `planes`.
    pub(super) cells: Vec<GtCell>,
    /// Genotype of all other samples, `0|0` or `0/0`.
    pub(super) usual: Gt,
    /// Plain carriers of the first `ALT` if they are many.
    pub(super) planes: Option<GtPlanes>,
}

/// The first of `0|0` and `0/0` among `gts`, or `0|0` if there is none.
pub(super) fn first_hom_ref(gts: impl IntoIterator<Item = Gt>) -> Gt {
    let mut diploid = gts.into_iter().filter(|gt| gt.ref_copies() == Some(2));
    diploid.next().unwrap_or(Gt::hom_ref(true))
}

impl ListedGts {
    /// Lists all of `gts` but the usual ones. `None` if one is malformed or has an allele above
    /// `max_allele`.
    pub(super) fn new(
        gts: impl IntoIterator<Item = (u32, Gt)>,
        usual: Gt,
        max_allele: usize,
    ) -> Option<Self> {
        let mut cells = Vec::new();
        for (sample, gt) in gts {
            if gt.is_long() || usize::from(gt.max_allele()) > max_allele {
                return None;
            }
            if gt != usual {
                cells.push(GtCell { sample, gt });
            }
        }
        Some(Self {
            cells,
            usual,
            planes: None,
        })
    }

    /// The same list with the plain carriers among `samples` as planes, if they are many.
    pub(super) fn with_planes(mut self, samples: usize) -> Self {
        if self.planes.is_none() && GtPlanes::are_worth_it(self.cells.len(), samples) {
            let mut planes = GtPlanes::empty(samples);
            self.cells.retain(|cell| !planes.add(*cell, self.usual));
            self.planes = Some(planes);
        }
        self
    }

    /// The same without planes.
    pub(super) fn without_planes(self) -> Self {
        Self {
            cells: self.all_cells().into_owned(),
            planes: None,
            ..self
        }
    }

    /// Number of samples whose genotype is not the usual one.
    pub(super) fn len(&self) -> usize {
        let of_planes = self.planes.as_ref().map_or(0, GtPlanes::len);
        self.cells.len().saturating_add(of_planes)
    }

    /// The genotypes of all samples that do not have the usual one.
    pub(super) fn all_cells(&self) -> Cow<'_, [GtCell]> {
        let Some(planes) = &self.planes else {
            return Cow::Borrowed(&self.cells);
        };
        let mut cells = planes.cells(self.usual);
        cells.extend(&self.cells);
        // Finds the two sorted parts.
        cells.sort_by_key(|cell| cell.sample);
        Cow::Owned(cells)
    }

    pub(super) fn get(&self, sample: usize) -> Gt {
        let sample = u32::try_from(sample).unwrap_or(u32::MAX);
        let planes = self.planes.as_ref();
        if let Some(gt) = planes.and_then(|planes| planes.get(sample, self.usual)) {
            return gt;
        }
        let found = self.cells.binary_search_by_key(&sample, |c| c.sample);
        let cell = found.ok().and_then(|at| self.cells.get(at));
        cell.map_or(self.usual, |c| c.gt)
    }

    /// Lists the cell of `sample`, even if it is the usual one.
    pub(super) fn add(&mut self, sample: u32) {
        if let Err(at) = self.cells.binary_search_by_key(&sample, |c| c.sample) {
            let gt = self.usual;
            self.cells.insert(at, GtCell { sample, gt });
        }
    }
}

/// The cells of `N` bytes in `bytes` that differ from `usual`, not counting the bits `ignored`, with
/// their samples. Sixteen are compared before looking at the result, which vectorises.
pub(super) fn unusual_cells<const N: usize>(
    bytes: &[u8],
    usual: [u8; N],
    ignored: [u8; N],
) -> impl Iterator<Item = (u32, [u8; N])> {
    let differs = move |cell: &[u8; N]| {
        let bits = cell.iter().zip(&usual).zip(&ignored);
        bits.fold(0, |any, ((a, b), ignored)| any | ((a ^ b) & !ignored))
    };
    let blocks = bytes.as_chunks::<N>().0.chunks(16);
    let blocks = (0_u32..).step_by(16).zip(blocks);
    let unusual =
        blocks.filter(move |(_, cells)| cells.iter().fold(0, |any, cell| any | differs(cell)) != 0);
    unusual.flat_map(move |(start, cells)| {
        let cells = (start..).zip(cells.iter().copied());
        cells.filter(move |(_, cell)| differs(cell) != 0)
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use crate::vcf_ingest::format_fields::parse_gt_str;

    #[test]
    fn genotypes_say_the_same_as_their_text() {
        let alleles = [".", "0", "1", "9", "10", "62", "254"];
        let mut texts: Vec<String> = alleles.iter().map(|a| (*a).to_owned()).collect();
        for a in alleles {
            for b in alleles {
                texts.extend([format!("{a}/{b}"), format!("{a}|{b}")]);
            }
        }
        for text in &texts {
            let (gt, want) = (Gt::of_text(text.as_bytes()), parse_gt_str(text).unwrap());
            assert_eq!(gt.call().unwrap(), want, "{text}");
            assert_eq!(gt.called_copies(), Some(want.called_ploidy()), "{text}");
            assert_eq!(gt.is_no_call(), want.called_ploidy() == 0, "{text}");
            assert_eq!(gt.is_phased(), want.phased, "{text}");
            let is_ref = matches!(text.as_str(), "0" | "0/0" | "0|0");
            assert_eq!(gt.ref_copies().is_some(), is_ref, "{text}");
            let max = want.alleles.iter().flatten().max().copied().unwrap_or(0);
            assert_eq!(u16::from(gt.max_allele()), max, "{text}");
            match (gt.kind(), want.alleles.as_slice()) {
                (GtKind::Missing, alleles) => assert!(alleles.iter().all(Option::is_none)),
                (GtKind::Diploid { first, second, .. }, alleles) => {
                    assert_eq!(alleles, [Some(first.into()), Some(second.into())]);
                }
                (GtKind::Other, alleles) => assert!(alleles.len() == 1 || alleles.contains(&None)),
            }
        }
        assert_eq!(Gt::of_text(b""), Gt::MISSING);
        for long in [
            "00", "0/00", "255", "0/1/1", "/0/1", "0/", "/", "x", "0-1", "+1", " ", "0|:",
        ] {
            assert!(Gt::of_text(long.as_bytes()).is_long(), "{long}");
        }
    }

    #[test]
    fn every_unusual_cell_is_found() {
        for count in [1_usize, 15, 16, 17, 33, 48] {
            for at in 0..count {
                let mut cells = vec![*b"0|0\t"; count];
                cells[at][2] = b'1';
                let found: Vec<_> =
                    unusual_cells(cells.as_flattened(), *b"0|0\t", [0; 4]).collect();
                assert_eq!(found, [(u32::try_from(at).unwrap(), *b"0|1\t")]);
                cells[at] = *b"1|0\t";
                let mut found = unusual_cells(cells.as_flattened(), *b"0|0\t", [1, 0, 0, 0]);
                assert_eq!(found.next(), None);
            }
        }
    }

    #[test]
    fn a_list_has_all_but_the_usual_genotype() {
        let gts = |texts: &[&str]| -> Vec<(u32, Gt)> {
            let gts = texts.iter().map(|t| Gt::of_text(t.as_bytes()));
            (0..).zip(gts).collect()
        };
        for (usual, other) in [("0|0", "0/0"), ("0/0", "0|0")] {
            let gts = gts(&[".|.", usual, other, "0", usual, "1/2"]);
            let first = first_hom_ref(gts.iter().map(|g| g.1));
            assert_eq!(first, Gt::of_text(usual.as_bytes()));
            assert_eq!(ListedGts::new(gts.clone(), first, 1), None);
            let mut list = ListedGts::new(gts.clone(), first, 2).unwrap();
            let samples =
                |list: &ListedGts| list.cells.iter().map(|c| c.sample).collect::<Vec<_>>();
            assert_eq!(samples(&list), [0, 2, 3, 5]);
            list.add(4);
            list.add(5);
            assert_eq!(samples(&list), [0, 2, 3, 4, 5]);
            for (sample, gt) in &gts {
                assert_eq!(list.get(usize::try_from(*sample).unwrap()), *gt);
            }
        }
        assert_eq!(first_hom_ref([Gt::MISSING]), Gt::hom_ref(true));
        assert_eq!(ListedGts::new(gts(&["0/1/1"]), Gt::hom_ref(true), 2), None);
    }
}
