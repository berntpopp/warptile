//! Writes the order bits of sites that many carry, with the same bits as one subject after another.
//!
//! All genotypes are known when writing. What a heterozygote sees of a neighbour depends only on
//! which of the two comes first, so one pass over the haplotypes in their order finds the scores of
//! all. It reads them one after another, where looking up the neighbours of each subject would miss
//! the cache for most.

use warptile_core::bits::{copy_bits, numbers, set_bit};

use super::{Coder, HaplotypeOrder, MAX_SKIP, SiteCalls, index};

/// Sites with more carriers than one in so many subjects go through all haplotypes.
const DENSE_SHARE: u64 = 32;

/// Buffers of [`HaplotypeOrder::write_dense`].
#[derive(Default)]
pub(super) struct DenseScratch {
    /// Of each haplotype in the prefix order twice the number from which on its allele is known,
    /// plus one if it is this one. The numbers are 0 or the subject plus one.
    seen: Vec<u32>,
    /// Score of each haplotype of a heterozygote.
    scores: Vec<i8>,
}

impl HaplotypeOrder {
    pub(super) const fn is_dense(&self, carriers: u64) -> bool {
        carriers.saturating_mul(DENSE_SHARE) > self.subjects as u64
    }

    /// Sets the alleles of all haplotypes. An unphased heterozygote counts as `0/1`.
    pub(super) fn set_alleles(&mut self, site: &SiteCalls<'_>, first: &[u16]) {
        let words = index(self.subjects).div_ceil(64);
        let [mut written_first, mut one, mut two] = [(); 3].map(|()| vec![0_u64; words]);
        for subject in first {
            set_bit(&mut written_first, (*subject).into());
        }
        if let Some(first) = site.known_first {
            first.word_range_to_bitset(0, &mut written_first);
        }
        site.carriers.word_range_to_bitset(0, &mut two);
        site.hom_alt.word_range_to_bitset(0, &mut one);
        for ((one, two), first) in one.iter_mut().zip(&mut two).zip(&written_first) {
            *one |= first;
            *two &= !first;
        }
        self.alleles.fill(0);
        let subjects = index(self.subjects);
        copy_bits(&one, 0, &mut self.alleles, 0, subjects);
        copy_bits(&two, 0, &mut self.alleles, subjects, subjects);
    }

    /// [`Self::code_site`] where all haplotypes are known. `first` are heterozygotes of the site.
    pub(super) fn write_dense(
        &mut self,
        site: &SiteCalls<'_>,
        first: &[u16],
        rarity: usize,
        coder: &mut Coder<'_>,
    ) {
        self.set_alleles(site, first);
        if !site.phased_het.is_empty() {
            self.score_all(site);
            let subjects = index(self.subjects);
            let mut hets = vec![0_u64; subjects.div_ceil(64)];
            site.phased_het.word_range_to_bitset(0, &mut hets);
            let scores = std::mem::take(&mut self.dense.scores);
            let (one, two) = scores.split_at_checked(subjects).unwrap_or_default();
            for subject in numbers(&hets).map(index).take_while(|s| *s < subjects) {
                let score = |of: &[i8]| of.get(subject).copied().unwrap_or(0);
                let word = self.alleles.get(subject / 64).copied().unwrap_or(0);
                let is_first = (word >> (subject % 64)) & 1 == 1;
                coder.write(
                    &mut self.contexts,
                    rarity,
                    score(one) - score(two),
                    is_first,
                );
            }
            self.dense.scores = scores;
        }
        self.move_all();
    }

    /// Scores of the haplotypes of all phased heterozygotes of `site`.
    fn score_all(&mut self, site: &SiteCalls<'_>) {
        let subjects = index(self.subjects);
        let mut of_subjects = vec![0_u64; subjects.div_ceil(64)];
        site.phased_het.word_range_to_bitset(0, &mut of_subjects);
        let mut hets = vec![0_u64; self.alleles.len()];
        copy_bits(&of_subjects, 0, &mut hets, 0, subjects);
        copy_bits(&of_subjects, 0, &mut hets, subjects, subjects);
        let bit = |words: &[u64], hap: u32| {
            let word = words.get(index(hap >> 6)).copied().unwrap_or(0);
            u32::from((word >> (hap & 63)) & 1 == 1)
        };
        let DenseScratch { seen, scores } = &mut self.dense;
        seen.clear();
        seen.extend(self.sorted.iter().map(|&hap| {
            let second = u32::from(hap >= self.subjects) * self.subjects;
            let from = bit(&hets, hap) * (hap - second + 1);
            from << 1 | bit(&self.alleles, hap)
        }));
        scores.resize(self.sorted.len(), 0);
        for (rank, (&hap, &own)) in self.sorted.iter().zip(&*seen).enumerate() {
            let own = own >> 1;
            if own == 0 {
                continue;
            }
            let nearest = |mut haps: std::slice::Iter<'_, u32>, back: bool| {
                for _ in 0..MAX_SKIP {
                    let next = if back { haps.next_back() } else { haps.next() };
                    match next {
                        Some(seen) if seen >> 1 < own => return if seen & 1 == 1 { 1 } else { -1 },
                        Some(_) => {}
                        None => break,
                    }
                }
                0
            };
            let before = seen.get(..rank).unwrap_or_default();
            let after = seen.get(rank + 1..).unwrap_or_default();
            if let Some(score) = scores.get_mut(index(hap)) {
                *score = nearest(before.iter(), true) + nearest(after.iter(), false);
            }
        }
    }

    /// Moves haplotypes without the allele before those with it, keeping their order. The ranks are
    /// not known afterwards.
    pub(super) fn move_all(&mut self) {
        let carries = |hap: u32| {
            let word = self.alleles.get(index(hap >> 6)).copied().unwrap_or(0);
            (word >> (hap & 63)) & 1 == 1
        };
        self.next.clear();
        self.next.resize(self.sorted.len(), 0);
        let (mut zeros, mut ones) = (0, 0);
        // The haplotypes that stay are never ahead of what has been read. Does not branch on the
        // alleles, which follow no pattern.
        for read in 0..self.sorted.len() {
            let hap = self.sorted.get(read).copied().unwrap_or(0);
            let carries = usize::from(carries(hap));
            if let Some(slot) = self.next.get_mut(ones) {
                *slot = hap;
            }
            if let Some(slot) = self.sorted.get_mut(zeros) {
                *slot = hap;
            }
            ones += carries;
            zeros += 1 - carries;
        }
        if let (Some(tail), Some(moved)) = (self.sorted.get_mut(zeros..), self.next.get(..ones)) {
            tail.copy_from_slice(moved);
        }
        let done = self.moves.drain(..).map(|step| step.words);
        self.spare.extend(done);
        self.has_ranks = false;
    }
}
