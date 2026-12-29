//! Predicts which haplotype carries an allele from the haplotypes sorted next to it.
//!
//! The two haplotypes of every subject are kept in positional prefix order (Durbin 2014): sorted
//! by their alleles at the preceding common sites, most recent first. Neighbours in that order
//! usually share a haplotype and therefore the next allele. Carriers and hom-alt calls are known
//! before the order bits are read, so only heterozygotes have to be resolved.

mod dense;
mod segments;

use crate::RoaringBitmap as Bitmap;
use warptile_core::CoreError;

use self::dense::DenseScratch;
pub(super) use self::segments::encode_order;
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
/// Subjects whose haplotypes [`Scrubber`] follows separately.
const MAX_REMOVED: usize = 8;

/// Sites after which the ranks of all haplotypes are brought up to date.
const MAX_MOVES: usize = 24;

/// One reordering: haplotypes without the allele before those with it.
#[derive(Default)]
struct Move {
    /// Per 64 positions, which of them carry the allele and how many before them do.
    words: Vec<(u64, u32)>,
    /// Number of haplotypes without the allele.
    without: u32,
}

impl Move {
    fn new(carrying: &[u64], haplotypes: u32, mut words: Vec<(u64, u32)>) -> Self {
        let mut before = 0_u32;
        words.clear();
        words.extend(carrying.iter().map(|&word| {
            let entry = (word, before);
            before += word.count_ones();
            entry
        }));
        Self {
            words,
            without: haplotypes - before,
        }
    }

    /// Where the haplotype at `rank` goes.
    #[inline]
    fn apply(&self, rank: u32) -> u32 {
        let (word, before) = self.words.get(index(rank >> 6)).copied().unwrap_or((0, 0));
        let bit = 1_u64 << (rank & 63);
        let before = before + (word & (bit - 1)).count_ones();
        if word & bit == 0 {
            rank - before
        } else {
            self.without + before
        }
    }
}

type Contexts = [[Prob; SCORES]; RARITIES];

pub(super) enum Coder<'a> {
    Write(Encoder),
    Read(Decoder<'a>),
    /// Notes each bit with its context, for an encoder that gets them later: the context in the
    /// upper bits, the bit in the lowest.
    Note(Vec<u8>),
}

impl Coder<'_> {
    /// Writes `bit` with the context of `score`.
    fn write(&mut self, contexts: &mut Contexts, rarity: usize, score: i8, bit: bool) {
        if let Self::Note(notes) = self {
            let context = rarity * SCORES + usize::try_from(4 + score).unwrap_or(0);
            notes.push(u8::try_from(2 * context).unwrap_or(0) | u8::from(bit));
        } else {
            code_order(contexts, rarity, score, |prob| self.code(prob, bit));
        }
    }

    fn code(&mut self, prob: &mut Prob, bit: bool) -> bool {
        match self {
            Self::Write(enc) => {
                enc.encode(prob, bit);
                bit
            }
            Self::Read(dec) => dec.decode(prob),
            Self::Note(_) => bit,
        }
    }
}

/// Genotypes of one site without haplotype order.
pub(super) struct SiteCalls<'a> {
    pub(super) carriers: &'a Bitmap,
    pub(super) hom_alt: &'a Bitmap,
    /// Heterozygotes whose order is coded.
    pub(super) phased_het: &'a Bitmap,
    /// Heterozygotes with the allele on the first haplotype, where that is known without order bits.
    pub(super) known_first: Option<&'a Bitmap>,
}

pub(super) struct HaplotypeOrder {
    subjects: u32,
    /// Haplotypes in prefix order. Haplotype `s` is written first, `subjects + s` second.
    sorted: Vec<u32>,
    /// Position of each haplotype in `sorted` before the last `moves`, of which the second number
    /// is already applied. Only carriers need theirs, see [`Self::update_rank`].
    rank: Vec<(u32, u32)>,
    moves: Vec<Move>,
    /// Allocations of earlier moves.
    spare: Vec<Vec<(u64, u32)>>,
    /// Next `sorted`, while it is built.
    next: Vec<u32>,
    /// Positions in `sorted` whose haplotypes carry the allele, as a bit set.
    carrying: Vec<u64>,
    alleles: Vec<u64>,
    /// Per haplotype `1` if it carries the allele, `-1` if not, `0` while that is not known.
    known: Vec<i8>,
    contexts: Contexts,
    /// Whether `rank` and `moves` belong to `sorted`.
    has_ranks: bool,
    dense: DenseScratch,
}

fn index(value: u32) -> usize {
    usize::try_from(value).unwrap_or(usize::MAX)
}

fn set_bit(words: &mut [u64], at: u32) {
    if let Some(w) = words.get_mut(index(at >> 6)) {
        *w |= 1 << (at & 63);
    }
}

fn clear_bit(words: &mut [u64], at: u32) {
    if let Some(w) = words.get_mut(index(at >> 6)) {
        *w &= !(1 << (at & 63));
    }
}

fn for_each_bit(words: &[u64], mut f: impl FnMut(u32)) {
    for (base, &word) in (0_u32..).step_by(64).zip(words) {
        let mut left = word;
        while left != 0 {
            f(base + left.trailing_zeros());
            left &= left - 1;
        }
    }
}

fn for_each_below(set: &Bitmap, bound: u32, mut f: impl FnMut(u32)) {
    let mut ids = [0_u32; 128];
    let mut iter = set.iter();
    loop {
        let read = iter.next_many(&mut ids);
        for &id in ids.iter().take(read).filter(|id| **id < bound) {
            f(id);
        }
        if read < ids.len() {
            return;
        }
    }
}

const fn rarity(carriers: u64) -> usize {
    match carriers {
        0..16 => 0,
        16..128 => 1,
        128..1024 => 2,
        _ => 3,
    }
}

/// Codes `bit` with the context of `score`, which is a difference of two sums of neighbours.
fn code_order(
    contexts: &mut Contexts,
    rarity: usize,
    score: i8,
    code: impl FnOnce(&mut Prob) -> bool,
) -> bool {
    let slot = usize::try_from(4 + score).unwrap_or(0);
    let context = contexts.get_mut(rarity).and_then(|c| c.get_mut(slot));
    // Scores and rarities are always in range.
    context.is_some_and(code)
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
            rank: (0..both).map(|hap| (hap, 0)).collect(),
            moves: Vec::with_capacity(MAX_MOVES),
            spare: Vec::new(),
            next: Vec::with_capacity(index(both)),
            carrying: vec![0; words],
            alleles: vec![0; words],
            known: vec![-1; index(both)],
            contexts: [[Prob::EVEN; SCORES]; RARITIES],
            has_ranks: true,
            dense: DenseScratch::default(),
        })
    }

    /// Starts with the haplotypes in the order `sorted`.
    fn start_with(&mut self, sorted: Vec<u32>) {
        self.sorted = sorted;
        for (rank, &hap) in (0_u32..).zip(&self.sorted) {
            if let Some(slot) = self.rank.get_mut(index(hap)) {
                *slot = (rank, 0);
            }
        }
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
        let rarity = rarity(count);
        let writing = !matches!(coder, Coder::Read(_));
        let has_all = writing || site.known_first.is_some();
        if has_all && ordering && self.is_dense(count) {
            return self.write_dense(site, first, rarity, coder);
        }
        self.load(site);
        if !site.phased_het.is_empty() {
            let known = std::mem::take(first);
            let mut known = known.into_iter().peekable();
            for_each_below(site.phased_het, self.subjects, |subject| {
                let score = self.score(subject) - self.score(self.subjects + subject);
                let is_first = known.next_if(|s| u32::from(*s) == subject).is_some();
                let is_first = if writing {
                    coder.write(&mut self.contexts, rarity, score, is_first);
                    is_first
                } else {
                    let is_first = code_order(&mut self.contexts, rarity, score, |prob| {
                        coder.code(prob, false)
                    });
                    first.extend(is_first.then(|| u16::try_from(subject).ok()).flatten());
                    is_first
                };
                self.resolve(subject, is_first);
            });
        }
        if ordering {
            self.advance(&mut []);
        }
    }

    /// Alleles as far as the genotypes tell them. An unphased heterozygote counts as `0/1`.
    fn load(&mut self, site: &SiteCalls<'_>) {
        let subjects = self.subjects;
        let is_common = site.carriers.cardinality().saturating_mul(4) > u64::from(subjects);
        if is_common || !self.has_ranks {
            self.update_all_ranks();
        } else if !self.moves.is_empty() {
            for_each_below(site.carriers, subjects, |s| self.update_ranks_of(s));
        }
        self.alleles.fill(0);
        self.known.fill(-1);
        let (alleles, known) = (&mut self.alleles, &mut self.known);
        let mut set_known = |hap: u32, value: i8| {
            if let Some(slot) = known.get_mut(index(hap)) {
                *slot = value;
            }
        };
        for_each_below(site.carriers, subjects, |s| {
            set_bit(alleles, subjects + s);
            set_known(subjects + s, 1);
        });
        for_each_below(site.hom_alt, subjects, |s| {
            set_bit(alleles, s);
            set_known(s, 1);
        });
        for_each_below(site.phased_het, subjects, |s| {
            set_known(s, 0);
            set_known(subjects + s, 0);
        });
        if let Some(first) = site.known_first {
            for_each_below(first, subjects, |s| self.resolve(s, true));
        }
    }

    /// Notes which haplotype of a heterozygote carries the allele; [`Self::load`] assumed the
    /// second.
    fn resolve(&mut self, subject: u32, is_first: bool) {
        let second = self.subjects + subject;
        if is_first {
            set_bit(&mut self.alleles, subject);
            clear_bit(&mut self.alleles, second);
        }
        for (hap, carries) in [(subject, is_first), (second, !is_first)] {
            if let Some(slot) = self.known.get_mut(index(hap)) {
                *slot = if carries { 1 } else { -1 };
            }
        }
    }

    /// Position of a haplotype whose rank is up to date.
    fn rank_of(&self, hap: u32) -> usize {
        let rank = self.rank.get(index(hap)).copied().unwrap_or_default();
        debug_assert_eq!(index(rank.1), self.moves.len());
        index(rank.0)
    }

    fn update_ranks_of(&mut self, subject: u32) {
        for hap in [subject, self.subjects + subject] {
            if let Some((rank, applied)) = self.rank.get_mut(index(hap)) {
                for step in self.moves.get(index(*applied)..).unwrap_or_default() {
                    *rank = step.apply(*rank);
                    *applied += 1;
                }
            }
        }
    }

    fn update_all_ranks(&mut self) {
        if self.moves.is_empty() && self.has_ranks {
            return;
        }
        self.has_ranks = true;
        for (rank, &hap) in (0_u32..).zip(&self.sorted) {
            if let Some(slot) = self.rank.get_mut(index(hap)) {
                *slot = (rank, 0);
            }
        }
        self.spare
            .extend(self.moves.drain(..).map(|step| step.words));
    }

    /// `+1` if `hap` carries the allele, `-1` if not, `0` while that is not known.
    fn known(&self, hap: u32) -> i8 {
        self.known.get(index(hap)).copied().unwrap_or(0)
    }

    fn nearest<'a>(&self, haps: impl Iterator<Item = &'a u32>) -> i8 {
        let mut known = haps.take(MAX_SKIP).map(|hap| self.known(*hap));
        known.find(|k| *k != 0).unwrap_or(0)
    }

    /// Adds up the nearest known alleles on both sides: `+1` for the allele, `-1` without it.
    fn score(&self, hap: u32) -> i8 {
        let rank = self.rank_of(hap);
        let before = self.sorted.get(..rank).unwrap_or_default();
        let after = self.sorted.get(rank + 1..).unwrap_or_default();
        self.nearest(before.iter().rev()) + self.nearest(after.iter())
    }

    /// Moves haplotypes without the allele before those with it, keeping their order. `gaps` are
    /// positions between haplotypes, and move like haplotypes without the allele.
    fn advance(&mut self, gaps: &mut [usize]) {
        self.carrying.fill(0);
        for_each_bit(&self.alleles, |hap| {
            let rank = self.rank.get(index(hap)).map_or(0, |rank| rank.0);
            set_bit(&mut self.carrying, rank);
        });
        for gap in gaps {
            let mut left = *gap;
            let before = self.carrying.iter().map(|word| {
                let bits = left.min(64);
                left -= bits;
                let below = 1_u64.checked_shl(u32::try_from(bits).unwrap_or(64));
                (word & below.map_or(u64::MAX, |b| b - 1)).count_ones()
            });
            *gap -= index(before.sum());
        }
        // Copies the stretches between carriers, which are few at most sites.
        self.next.clear();
        let mut from = 0_usize;
        let (sorted, next) = (&self.sorted, &mut self.next);
        for_each_bit(&self.carrying, |rank| {
            let rank = index(rank);
            next.extend_from_slice(sorted.get(from..rank).unwrap_or_default());
            from = rank + 1;
        });
        next.extend_from_slice(sorted.get(from..).unwrap_or_default());
        for_each_bit(&self.carrying, |rank| {
            next.extend(sorted.get(index(rank)).copied());
        });
        std::mem::swap(&mut self.sorted, &mut self.next);
        let words = self.spare.pop().unwrap_or_default();
        self.moves
            .push(Move::new(&self.carrying, 2 * self.subjects, words));
        if self.moves.len() >= MAX_MOVES {
            self.update_all_ranks();
        }
    }
}

/// Reads the order bits of a block and writes those that its encoder would write without some
/// subjects.
///
/// Without a subject's genotypes, its two haplotypes never carry an allele. The other haplotypes
/// keep their order among each other, so one [`HaplotypeOrder`] serves both sides. Only the places
/// that the two haplotypes would take instead are followed separately, as gaps in that order.
pub(super) struct Scrubber {
    order: HaplotypeOrder,
    removed: Vec<u32>,
    /// Two per removed subject, ascending. The haplotype stands before that position of `sorted`.
    gaps: Vec<usize>,
    contexts: Contexts,
}

impl Scrubber {
    /// `None` if the order without `removed`, which are ascending, cannot be followed.
    pub(super) fn new(order: HaplotypeOrder, removed: Vec<u32>) -> Option<Self> {
        // Without the last subject the other haplotypes would be numbered differently.
        if removed.len() > MAX_REMOVED || removed.last().is_some_and(|s| s + 1 >= order.subjects) {
            return None;
        }
        let second = removed.iter().map(|s| order.subjects + s);
        let gaps = removed.iter().copied().chain(second).map(index).collect();
        Some(Self {
            contexts: order.contexts,
            order,
            removed,
            gaps,
        })
    }

    /// Codes the order bits of `site`, which still has the removed subjects. Returns `false` if
    /// the two orders part here.
    pub(super) fn recode_site(
        &mut self,
        site: &SiteCalls<'_>,
        decoder: &mut Decoder<'_>,
        encoder: &mut Encoder,
    ) -> bool {
        let before = site.carriers.cardinality();
        let carriers = self.removed.iter().filter(|s| site.carriers.contains(**s));
        let after = before.saturating_sub(carriers.fold(0, |n, _| n + 1));
        let ordering = before >= MIN_ORDERING_CARRIERS;
        if ordering != (after >= MIN_ORDERING_CARRIERS) {
            return false;
        }
        if site.phased_het.is_empty() && !ordering {
            return true;
        }
        self.order.load(site);
        if !site.phased_het.is_empty() {
            for subject in &self.removed {
                self.order.update_ranks_of(*subject);
            }
            let special = self.special_places();
            let (rarity_before, rarity_after) = (rarity(before), rarity(after));
            let subjects = self.order.subjects;
            for_each_below(site.phased_het, subjects, |subject| {
                let second = subjects + subject;
                let score = self.order.score(subject) - self.order.score(second);
                let removed = self.removed.contains(&subject);
                let recoded = if removed {
                    0
                } else if [subject, second].iter().any(|hap| {
                    let rank = self.order.rank_of(*hap);
                    special.iter().any(|p| p.abs_diff(rank) <= MAX_SKIP + 1)
                }) {
                    let score = |hap| score_without(&self.order, &self.removed, &self.gaps, hap);
                    score(subject) - score(second)
                } else {
                    score
                };
                let is_first = code_order(&mut self.order.contexts, rarity_before, score, |prob| {
                    decoder.decode(prob)
                });
                if !removed {
                    code_order(&mut self.contexts, rarity_after, recoded, |prob| {
                        encoder.encode(prob, is_first);
                        is_first
                    });
                }
                self.order.resolve(subject, is_first);
            });
        }
        if ordering {
            self.order.advance(&mut self.gaps);
        }
        true
    }

    /// Positions next to which the two orders differ.
    fn special_places(&self) -> Vec<usize> {
        let second = self.removed.iter().map(|s| self.order.subjects + s);
        let removed = self.removed.iter().copied().chain(second);
        let ranks = removed.map(|hap| self.order.rank_of(hap));
        ranks.chain(self.gaps.iter().copied()).collect()
    }
}

/// [`HaplotypeOrder::score`] in the order without the genotypes of `removed`.
fn score_without(order: &HaplotypeOrder, removed: &[u32], gaps: &[usize], hap: u32) -> i8 {
    let rank = order.rank_of(hap);
    // `None` stands for a haplotype of a removed subject, which does not carry the allele.
    let at_gap = |place: usize| {
        let here = gaps.iter().filter(move |gap| **gap == place);
        here.map(|_| None)
    };
    let at = |place: usize| {
        let hap = order.sorted.get(place).copied();
        let is_removed = |h: &u32| {
            let subject = h.checked_sub(order.subjects).unwrap_or(*h);
            removed.contains(&subject)
        };
        hap.filter(|h| !is_removed(h)).map(Some)
    };
    let nearest = |haps: &mut dyn Iterator<Item = Option<u32>>| {
        haps.take(MAX_SKIP)
            .map(|hap| hap.map_or(-1, |h| order.known(h)))
            .find(|known| *known != 0)
            .unwrap_or(0)
    };
    let mut before = (0..=rank)
        .rev()
        .flat_map(|place| at_gap(place).chain(place.checked_sub(1).and_then(at)));
    let mut after = (rank + 1..=order.sorted.len()).flat_map(|p| at_gap(p).chain(at(p)));
    nearest(&mut before) + nearest(&mut after)
}
