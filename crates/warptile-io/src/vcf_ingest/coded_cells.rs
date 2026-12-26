//! Sample columns whose hom-ref and missing genotypes are parsed while the line is in the cache.
//!
//! Samples are processed one after another, through all lines of a batch. Reading the text at that
//! time means a jump in memory for every cell, and most cells are plain hom-ref calls. Four bytes
//! per cell are enough for those; only the others are looked up in the text.

use warptile_capsule::WarpCapsuleData;
use warptile_core::{CoreError, OneCopy};

use super::VcfIngestOptions;
use super::bulk_parse::FormatLayout;
use super::bulk_runs::{CallabilityRun, RefEvidence};
use super::record::ploidy_override;
use super::site::SiteContext;

const MISSING_GQ: u32 = 1 << 24;
const MISSING_DP: u32 = 1 << 25;
const KIND: u32 = 7 << 26;
const REF: u32 = 1 << 26;
const REF_PHASED: u32 = 2 << 26;
const REF_HAPLOID: u32 = 3 << 26;
const NO_CALL: u32 = 4 << 26;
const NO_CALL_PHASED: u32 = 5 << 26;
/// `AD` has a number for every allele.
const HAS_AD: u32 = 1 << 29;
/// `DP` is above 0.
const HAS_DEPTH: u32 = 1 << 30;

/// Meaning of one cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Coded {
    Ref(CodedRef),
    NoCall {
        phased: bool,
    },
    /// Anything else, or a value that the general parser has to judge.
    Text,
}

/// Text of a hom-ref genotype.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum RefGt {
    Unphased,
    Phased,
    Haploid,
}

impl RefGt {
    pub(super) const fn text(self) -> &'static str {
        match self {
            Self::Unphased => "0/0",
            Self::Phased => "0|0",
            Self::Haploid => "0",
        }
    }
}

/// A hom-ref genotype without reads that would make it a witness.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct CodedRef {
    pub(super) gq: Option<u8>,
    /// `MIN_DP`, or else `DP`.
    pub(super) min_dp: Option<u32>,
    pub(super) gt: RefGt,
    /// `AD` has a number for every allele.
    pub(super) has_ad: bool,
    /// `DP` is above 0.
    pub(super) has_depth: bool,
}

/// All cells of a line.
pub(super) struct CodedCells<'a> {
    text: &'a str,
    /// Where each cell starts in `text`.
    starts: Vec<u32>,
    codes: Vec<u32>,
    /// Whether more cells start with `0|0` than with `0/0`.
    pub(super) mostly_phased: bool,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Role {
    Gq,
    Dp,
    MinDp,
    Ad,
    Unused,
}

impl<'a> CodedCells<'a> {
    /// Codes of the cells of a line without general filters, if there can be some.
    pub(super) fn of_line(
        text: &'a str,
        site: &SiteContext,
        format: &FormatLayout,
        expected: usize,
        options: &VcfIngestOptions,
    ) -> Option<Self> {
        let gt_only = options.storage_profile.is_gt_only();
        // The depth of the site counts for cells of a line without depths.
        let codable = format.gt == Some(0)
            && (gt_only || format.has_no_extra_tags)
            && (format.dp.is_some() || site.info_dp.is_none());
        let alleles = site.alts.len().saturating_add(1);
        codable
            .then(|| Self::new(text, format, expected, alleles, !gt_only))
            .flatten()
    }

    /// Reads the cells of a line with `alleles` alleles. `None` if the text is too long. `GT` must
    /// be the first field. Without `check_ad`, reads of other alleles do not matter.
    fn new(
        text: &'a str,
        format: &FormatLayout,
        expected: usize,
        alleles: usize,
        check_ad: bool,
    ) -> Option<Self> {
        u32::try_from(text.len()).ok()?;
        let roles: Vec<Role> = (1..format.keys)
            .map(|at| match Some(at) {
                i if i == format.gq => Role::Gq,
                i if i == format.dp => Role::Dp,
                i if i == format.min_dp => Role::MinDp,
                i if i == format.ad && check_ad => Role::Ad,
                _ => Role::Unused,
            })
            .collect();
        let used = roles.iter().rposition(|r| *r != Role::Unused);
        let used = used.map_or(0, |at| at + 1);
        let unused = roles.len() - used;
        let roles = roles.get(..used)?;
        let mut starts = Vec::with_capacity(expected);
        let mut codes = Vec::with_capacity(expected);
        let (mut slashes, mut bars) = (0_usize, 0_usize);
        let bytes = text.as_bytes();
        let mut rest = bytes;
        loop {
            starts.push(u32::try_from(bytes.len() - rest.len()).ok()?);
            match rest {
                [b'0', b'/', b'0', ..] => slashes += 1,
                [b'0', b'|', b'0', ..] => bars += 1,
                _ => {}
            }
            let (code, after) = code_cell(rest, roles, unused, alleles);
            codes.push(code);
            match after {
                Some(next) => rest = next,
                None => break,
            }
        }
        Some(Self {
            text,
            starts,
            codes,
            mostly_phased: bars > slashes,
        })
    }

    pub(super) const fn len(&self) -> usize {
        self.codes.len()
    }

    /// Text of a cell.
    pub(super) fn get(&self, sample: usize) -> Option<&str> {
        let place = |at: usize| usize::try_from(*self.starts.get(at)?).ok();
        let start = place(sample)?;
        // The next cell starts after a tab.
        let end = place(sample.checked_add(1)?).map_or(self.text.len(), |next| next - 1);
        self.text.get(start..end)
    }

    pub(super) fn coded(&self, sample: usize) -> Coded {
        self.codes.get(sample).map_or(Coded::Text, |c| decode(*c))
    }

    /// Applies the cell of `sample` if it is a coded hom-ref call, and with the text `usual` if one
    /// is given. `false`, changing nothing, for all others.
    pub(super) fn push_ref(
        &self,
        sample: usize,
        site: &SiteContext,
        usual: Option<&str>,
        options: &VcfIngestOptions,
        run: &mut CallabilityRun,
        capsule: &mut WarpCapsuleData,
    ) -> Result<bool, CoreError> {
        let Coded::Ref(call) = self.coded(sample) else {
            return Ok(false);
        };
        if usual.is_some_and(|usual| usual != call.gt.text()) {
            return Ok(false);
        }
        let (copies, one_copy) = if call.gt == RefGt::Haploid {
            (1, OneCopy::Haploid)
        } else {
            (2, OneCopy::Unknown)
        };
        let ploidy = ploidy_override(site, copies)?;
        let evidence = RefEvidence::new(call.gq, call.min_dp, ploidy, options)
            .with_phased(call.gt == RefGt::Phased)
            .with_one_copy(one_copy);
        run.push_call(site, evidence, capsule, |_| false);
        Ok(true)
    }

    /// Meaning of every cell.
    pub(super) fn all(&self) -> impl Iterator<Item = Coded> {
        self.codes.iter().map(|c| decode(*c))
    }
}

fn decode(code: u32) -> Coded {
    let kind = code & KIND;
    if kind == 0 {
        return Coded::Text;
    }
    if kind >= NO_CALL {
        return Coded::NoCall {
            phased: kind == NO_CALL_PHASED,
        };
    }
    let [gq, low, high, _] = code.to_le_bytes();
    Coded::Ref(CodedRef {
        gq: (code & MISSING_GQ == 0).then_some(gq),
        min_dp: (code & MISSING_DP == 0).then(|| u32::from(u16::from_le_bytes([low, high]))),
        gt: match kind {
            REF_PHASED => RefGt::Phased,
            REF_HAPLOID => RefGt::Haploid,
            _ => RefGt::Unphased,
        },
        has_ad: code & HAS_AD != 0,
        has_depth: code & HAS_DEPTH != 0,
    })
}

/// A value as the parser of numbers understands it.
#[derive(Clone, Copy)]
enum Number {
    Missing,
    /// Of at most nine digits.
    Is(u32),
    Other,
}

fn number(field: &[u8]) -> Number {
    match field {
        [] | [b'.'] => Number::Missing,
        _ if field.len() <= 9 && field.iter().all(u8::is_ascii_digit) => {
            let value = field.iter();
            Number::Is(value.fold(0, |n, digit| n * 10 + u32::from(digit - b'0')))
        }
        _ => Number::Other,
    }
}

/// Code of the first cell of `rest`, and what follows its tab. The last `unused` of the fields need
/// no look.
fn code_cell<'t>(
    rest: &'t [u8],
    roles: &[Role],
    unused: usize,
    alleles: usize,
) -> (u32, Option<&'t [u8]>) {
    let is_end = |b: &u8| matches!(b, b':' | b'\t');
    let (kind, mut rest) = match rest {
        [b'0', b'/', b'0', rest @ ..] => (REF, rest),
        [b'0', b'|', b'0', rest @ ..] => (REF_PHASED, rest),
        [b'.', b'|', b'.', rest @ ..] => (NO_CALL_PHASED, rest),
        [b'0', rest @ ..] => (REF_HAPLOID, rest),
        [b'.', b'/', b'.', rest @ ..] | [b'.', rest @ ..] => (NO_CALL, rest),
        _ => (0, rest),
    };
    if kind == 0 || !rest.first().is_none_or(is_end) {
        return (0, next_cell(rest));
    }
    let (mut gq, mut dp, mut min_dp) = (Number::Missing, Number::Missing, Number::Missing);
    let mut flags = 0;
    for role in roles {
        let Some((b':', field)) = rest.split_first() else {
            break;
        };
        let len = field.iter().position(is_end).unwrap_or(field.len());
        let (value, after) = field.split_at_checked(len).unwrap_or((field, &[]));
        rest = after;
        match role {
            Role::Gq => gq = number(value),
            Role::Dp => dp = number(value),
            Role::MinDp => min_dp = number(value),
            Role::Ad => match only_reference_reads(value) {
                Some(count) if count == alleles => flags |= HAS_AD,
                None if kind < NO_CALL => return (0, next_cell(rest)),
                _ => {}
            },
            Role::Unused => {}
        }
    }
    // More fields than names are an error, which the general parser reports.
    let end = rest.iter().position(|b| *b == b'\t').unwrap_or(rest.len());
    let (tail, after) = rest.split_at_checked(end).unwrap_or((rest, &[]));
    let next = after.split_first().map(|(_, next)| next);
    if tail.iter().filter(|b| **b == b':').nth(unused).is_some() {
        return (0, next);
    }
    if kind >= NO_CALL {
        return (kind, next);
    }
    if matches!(dp, Number::Is(1..)) {
        flags |= HAS_DEPTH;
    }
    let gq = match gq {
        Number::Missing => MISSING_GQ,
        Number::Is(gq @ 0..=255) => gq,
        _ => return (0, next),
    };
    let min_dp = match (min_dp, dp) {
        (Number::Other, _) | (_, Number::Other) => return (0, next),
        (Number::Missing, Number::Missing) => MISSING_DP,
        (Number::Is(dp), _) | (_, Number::Is(dp)) if u16::try_from(dp).is_ok() => dp << 8,
        _ => return (0, next),
    };
    (kind | flags | gq | min_dp, next)
}

fn next_cell(rest: &[u8]) -> Option<&[u8]> {
    let tab = rest.iter().position(|b| *b == b'\t')?;
    rest.get(tab + 1..)
}

/// How many alleles have a number, if the field is missing or has none above 0 but for the first.
fn only_reference_reads(ad: &[u8]) -> Option<usize> {
    if matches!(ad, [] | [b'.']) {
        return Some(0);
    }
    let digits = ad.iter().take_while(|b| b.is_ascii_digit()).count();
    let (_, alts) = ad
        .split_at_checked(digits)
        .filter(|_| (1..=9).contains(&digits))?;
    let (pairs, []) = alts.as_chunks::<2>() else {
        return None;
    };
    pairs
        .iter()
        .all(|p| p == b",0")
        .then_some(pairs.len().saturating_add(1))
}

#[cfg(test)]
#[path = "coded_cells_tests.rs"]
mod tests;
