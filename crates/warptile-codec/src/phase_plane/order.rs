//! Predicts which haplotype carries an allele from the haplotypes sorted next to it.
//!
//! The two haplotypes of every subject are kept in positional prefix order (Durbin 2014): sorted
//! by their alleles at the preceding common sites, most recent first. Neighbours in that order
//! usually share a haplotype and therefore the next allele. Carriers and hom-alt calls are known
//! before the order bits are read, so only heterozygotes have to be resolved.

use croaring::Bitmap;
use warptile_core::CoreError;

use super::range_coder::{Decoder, Encoder, Prob};
use crate::wire_ext::codec_err;

/// Sites with fewer carriers are predicted, but do not reorder the haplotypes.
const MIN_ORDERING_CARRIERS: u64 = 16;
/// Unresolved neighbours skipped on each side before giving up.
const MAX_SKIP: usize = 8;
/// Score differences `-4..=4`.
const SCORES: usize = 9;
/// Contexts by carrier count: `<16`, `<128`, `<1024`, more.
const RARITIES: usize = 4;

pub(super) enum Coder<'a> {
    Write(Encoder),
    Read(Decoder<'a>),
}

impl Coder<'_> {
    fn code(&mut self, prob: &mut Prob, bit: bool) -> bool {
        match self {
            Self::Write(enc) => {
                enc.encode(prob, bit);
                bit
            }
            Self::Read(dec) => dec.decode(prob),
        }
    }
}

/// Genotypes of one site without haplotype order.
pub(super) struct SiteCalls<'a> {
    pub(super) carriers: &'a Bitmap,
    pub(super) hom_alt: &'a Bitmap,
    /// Heterozygotes whose order is coded.
    pub(super) phased_het: &'a Bitmap,
}

pub(super) struct HaplotypeOrder {
    subjects: u32,
    /// Haplotypes in prefix order. Haplotype `s` is written first, `subjects + s` second.
    sorted: Vec<u32>,
    /// Position of each haplotype in `sorted`; valid unless `stale`.
    rank: Vec<u32>,
    stale: bool,
    ones: Vec<u32>,
    alleles: Vec<u64>,
    unresolved: Vec<u64>,
    contexts: [[Prob; SCORES]; RARITIES],
}

fn bit_at(words: &[u64], at: u32) -> bool {
    let word = usize::try_from(at >> 6).unwrap_or(usize::MAX);
    words.get(word).is_some_and(|w| (w >> (at & 63)) & 1 == 1)
}

fn put_bit(words: &mut [u64], at: u32, on: bool) {
    let word = usize::try_from(at >> 6).unwrap_or(usize::MAX);
    if let Some(w) = words.get_mut(word) {
        *w = (*w & !(1 << (at & 63))) | (u64::from(on) << (at & 63));
    }
}

impl HaplotypeOrder {
    pub(super) fn new(subjects: u32) -> Result<Self, CoreError> {
        let both = subjects
            .checked_mul(2)
            .filter(|n| *n <= 2 * warptile_core::STRIPE_WIDTH)
            .ok_or_else(|| codec_err("haplotype order needs at most 65536 subjects"))?;
        let words = usize::try_from(both.div_ceil(64)).unwrap_or(0);
        Ok(Self {
            subjects,
            sorted: (0..both).collect(),
            rank: (0..both).collect(),
            stale: false,
            ones: Vec::new(),
            alleles: vec![0; words],
            unresolved: vec![0; words],
            contexts: [[Prob::EVEN; SCORES]; RARITIES],
        })
    }

    /// Codes the order bit of every phased heterozygote of `site`. When writing, `first` holds the
    /// subjects whose first haplotype carries the allele; when reading it is filled in.
    pub(super) fn code_site(
        &mut self,
        site: &SiteCalls<'_>,
        first: &mut Vec<u16>,
        coder: &mut Coder<'_>,
    ) {
        let count = site.carriers.cardinality();
        let ordering = count >= MIN_ORDERING_CARRIERS;
        if site.phased_het.is_empty() && !ordering {
            return;
        }
        self.load(site);
        if !site.phased_het.is_empty() {
            self.refresh_ranks();
            let rarity = match count {
                0..16 => 0_usize,
                16..128 => 1,
                128..1024 => 2,
                _ => 3,
            };
            let mut contexts = self
                .contexts
                .get(rarity)
                .copied()
                .unwrap_or([Prob::EVEN; SCORES]);
            let writing = matches!(coder, Coder::Write(_));
            let known = std::mem::take(first);
            let mut known = known.into_iter().peekable();
            for subject in site.phased_het.iter() {
                let second = self.subjects + subject;
                let score = 4 + self.score(subject) - self.score(second);
                let slot = usize::try_from(score).unwrap_or(0);
                let is_first = known.next_if(|s| u32::from(*s) == subject).is_some();
                let is_first = match contexts.get_mut(slot) {
                    Some(prob) => coder.code(prob, is_first),
                    None => is_first,
                };
                if is_first && !writing {
                    first.extend(u16::try_from(subject).ok());
                }
                put_bit(&mut self.alleles, subject, is_first);
                put_bit(&mut self.alleles, second, !is_first);
                put_bit(&mut self.unresolved, subject, false);
                put_bit(&mut self.unresolved, second, false);
            }
            if let Some(slot) = self.contexts.get_mut(rarity) {
                *slot = contexts;
            }
        }
        if ordering {
            self.advance();
        }
    }

    /// Alleles as far as the genotypes tell them. An unphased heterozygote counts as `0/1`.
    fn load(&mut self, site: &SiteCalls<'_>) {
        self.alleles.fill(0);
        self.unresolved.fill(0);
        for subject in site.carriers.iter().filter(|s| *s < self.subjects) {
            put_bit(&mut self.alleles, self.subjects + subject, true);
        }
        for subject in site.hom_alt.iter().filter(|s| *s < self.subjects) {
            put_bit(&mut self.alleles, subject, true);
        }
        for subject in site.phased_het.iter().filter(|s| *s < self.subjects) {
            put_bit(&mut self.unresolved, subject, true);
            put_bit(&mut self.unresolved, self.subjects + subject, true);
        }
    }

    fn refresh_ranks(&mut self) {
        if !std::mem::take(&mut self.stale) {
            return;
        }
        for (rank, &hap) in (0_u32..).zip(&self.sorted) {
            if let Some(slot) = self
                .rank
                .get_mut(usize::try_from(hap).unwrap_or(usize::MAX))
            {
                *slot = rank;
            }
        }
    }

    /// Adds up the nearest known alleles on both sides: `+1` for the allele, `-1` without it.
    fn score(&self, hap: u32) -> i8 {
        let index = usize::try_from(hap).unwrap_or(usize::MAX);
        let Some(rank) = self.rank.get(index).and_then(|r| usize::try_from(*r).ok()) else {
            return 0;
        };
        let value = |hap: Option<&u32>| match hap {
            Some(&h) if bit_at(&self.alleles, h) => 1,
            Some(_) => -1,
            None => 0,
        };
        let known = |h: &&u32| !bit_at(&self.unresolved, **h);
        let before = self.sorted.get(..rank).unwrap_or_default();
        let after = self.sorted.get(rank + 1..).unwrap_or_default();
        value(before.iter().rev().take(MAX_SKIP).find(known))
            + value(after.iter().take(MAX_SKIP).find(known))
    }

    /// Moves haplotypes without the allele before those with it, keeping their order.
    fn advance(&mut self) {
        self.ones.resize(self.sorted.len(), 0);
        let (mut zeros, mut ones) = (0_usize, 0_usize);
        for read in 0..self.sorted.len() {
            let hap = self.sorted.get(read).copied().unwrap_or(0);
            let bit = bit_at(&self.alleles, hap);
            if let Some(slot) = self.ones.get_mut(ones) {
                *slot = hap;
            }
            // Never ahead of `read`.
            if let Some(slot) = self.sorted.get_mut(zeros) {
                *slot = hap;
            }
            ones += usize::from(bit);
            zeros += usize::from(!bit);
        }
        if let (Some(tail), Some(moved)) = (self.sorted.get_mut(zeros..), self.ones.get(..ones)) {
            tail.copy_from_slice(moved);
        }
        self.stale = true;
    }
}
