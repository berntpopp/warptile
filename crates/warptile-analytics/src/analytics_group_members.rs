//! The subjects of one group in one stripe, and how many of them have each kind of genotype.

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::SubjectSet;
use warptile_core::LocalSubjectId;
use warptile_stripe::SitePlane;

use warptile_catalog::query_stripe::StripeScan;

/// Subjects of one group in one stripe.
pub(crate) struct Members {
    /// Empty words of the mask before the first one of `words`.
    skipped: usize,
    words: Vec<u64>,
    set: Bitmap,
    pub(crate) size: u32,
}

/// Subjects of one group in one stripe by genotype.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct ClassCounts {
    /// Calls that fail and pass `FILTER`. If nobody asks, all count as passing.
    pub(crate) het: [u32; 2],
    pub(crate) hom: [u32; 2],
    pub(crate) noncarrier: u32,
    pub(crate) nocall: u32,
    pub(crate) no_copy: u32,
}

impl ClassCounts {
    pub(crate) fn carriers(&self) -> u32 {
        self.het.iter().chain(&self.hom).sum()
    }
}

/// Alleles of the subjects of one group that have a genotype.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct AlleleTally {
    /// Copies of the allele.
    pub ac: u32,
    /// Copies of the locus, with those of `*`.
    pub an: u32,
    /// Subjects without, with one, and with two copies, as [`warptile_catalog::SiteCounts::hwe`].
    pub hwe: [u32; 3],
    /// Copies of `*`.
    pub star: u32,
    /// Subjects with two copies of the allele.
    pub two: u32,
}

impl AlleleTally {
    pub(crate) fn add(&mut self, more: Self) {
        self.ac = self.ac.saturating_add(more.ac);
        self.an = self.an.saturating_add(more.an);
        for (n, more) in self.hwe.iter_mut().zip(more.hwe) {
            *n = n.saturating_add(more);
        }
        self.star = self.star.saturating_add(more.star);
        self.two = self.two.saturating_add(more.two);
    }

    /// Where all subjects have two copies and a genotype.
    pub(crate) fn of_called(counts: &ClassCounts) -> Self {
        let [het, hom] = [counts.het, counts.hom].map(|c| c.iter().sum::<u32>());
        let all = counts.noncarrier.saturating_add(het).saturating_add(hom);
        Self {
            ac: het.saturating_add(hom.saturating_mul(2)),
            an: all.saturating_mul(2),
            hwe: [counts.noncarrier, het, hom],
            star: 0,
            two: hom,
        }
    }
}

fn count(value: u64) -> u32 {
    u32::try_from(value).unwrap_or(u32::MAX)
}

pub(crate) fn insert(words: &mut Vec<u64>, local: LocalSubjectId) {
    let word = usize::from(local.0 >> 6);
    if word >= words.len() {
        words.resize(word.saturating_add(1), 0);
    }
    if let Some(word) = words.get_mut(word) {
        *word |= 1 << (local.0 & 63);
    }
}

pub(crate) fn is_in(words: &[u64], local: LocalSubjectId) -> bool {
    let word = words.get(usize::from(local.0 >> 6));
    word.is_some_and(|word| word >> (local.0 & 63) & 1 == 1)
}

fn word(words: &[u64], nth: usize) -> u64 {
    words.get(nth).copied().unwrap_or(0)
}

impl Members {
    pub(crate) fn new(mask: &[u64]) -> Self {
        let skipped = mask.iter().take_while(|w| **w == 0).count();
        let words = mask.get(skipped..).unwrap_or_default().to_vec();
        let mut set = Bitmap::new();
        for (&word, start) in mask.iter().zip((0_u32..).step_by(64)) {
            let mut left = word;
            while left != 0 {
                set.add(start.saturating_add(left.trailing_zeros()));
                left &= left - 1;
            }
        }
        set.run_optimize();
        let size = count(set.cardinality());
        Self {
            skipped,
            words,
            set,
            size,
        }
    }

    pub(crate) fn contains(&self, local: LocalSubjectId) -> bool {
        let nth = usize::from(local.0 >> 6).checked_sub(self.skipped);
        nth.is_some_and(|nth| word(&self.words, nth) >> (local.0 & 63) & 1 == 1)
    }

    /// Word `nth` of the mask.
    pub(crate) fn word(&self, nth: usize) -> u64 {
        let nth = nth.checked_sub(self.skipped);
        nth.map_or(0, |nth| word(&self.words, nth))
    }

    /// The part of a mask of the stripe that belongs to `words`.
    fn part<'w>(&self, mask: &'w [u64]) -> &'w [u64] {
        mask.get(self.skipped..).unwrap_or_default()
    }

    /// Number of members in `set`.
    fn count_in(&self, set: &SubjectSet) -> u32 {
        let Some(words) = set.words() else {
            return count(self.set.and_cardinality(set.bitmap()));
        };
        let both = self.part(words).iter().zip(&self.words);
        both.map(|(a, b)| (a & b).count_ones()).sum()
    }

    /// Counts where everybody has two copies and a genotype, which is missing for the subjects in
    /// `rejected`.
    pub(crate) fn in_called(
        &self,
        plane: Option<&SitePlane>,
        rejected: &[u16],
        by_filter: bool,
    ) -> ClassCounts {
        let mut out = ClassCounts::default();
        if let Some(plane) = plane {
            let among = |set: &Bitmap| count(self.set.and_cardinality(set));
            let [all, hom] = plane.sets();
            let all = self.count_in(all);
            let hom = if all == 0 { 0 } else { self.count_in(hom) };
            let (mut passing, mut passing_hom) = (all, hom);
            if by_filter && all > 0 && plane.pass() != plane.carriers() {
                passing = among(plane.pass());
                passing_hom = among(&plane.pass().and(plane.hom_alt()));
            }
            out.hom = [hom.saturating_sub(passing_hom), passing_hom];
            let passing_het = passing.saturating_sub(passing_hom);
            let het = all.saturating_sub(hom);
            out.het = [het.saturating_sub(passing_het), passing_het];
        }
        out.noncarrier = self.size.saturating_sub(out.carriers());
        for local in rejected.iter().copied() {
            if !self.contains(LocalSubjectId(local)) {
                continue;
            }
            let has = |set: &Bitmap| set.contains(local.into());
            let class = match plane.filter(|plane| has(plane.carriers())) {
                Some(plane) => {
                    let pass = !by_filter || has(plane.pass());
                    let [failing, passing] = if has(plane.hom_alt()) {
                        &mut out.hom
                    } else {
                        &mut out.het
                    };
                    if pass { passing } else { failing }
                }
                None => &mut out.noncarrier,
            };
            *class = class.saturating_sub(1);
            out.nocall = out.nocall.saturating_add(1);
        }
        out
    }

    /// Counts at the position and allele of `scan`, among the subjects of `among` if given.
    /// `no_copy` are the subjects whose karyotype has no copy of the locus.
    pub(crate) fn in_scan(
        &self,
        scan: &StripeScan<'_>,
        no_copy: &[u64],
        among: Option<&[u64]>,
        by_filter: bool,
    ) -> ClassCounts {
        let (state, dose) = (&scan.state, &scan.dose);
        let hap: &[u64] = if state.has_hap {
            state.hap.as_words()
        } else {
            &[]
        };
        let [hap, pass, no_copy] = [hap, dose.pass.as_words(), no_copy].map(|m| self.part(m));
        let among = among.map(|m| self.part(m));
        let doses = [&dose.one, &dose.two].map(|b| self.part(b.as_words()));
        let states = [&state.dip, &state.taken].map(|b| self.part(b.as_words()));
        let doses = doses[0].iter().zip(doses[1]);
        let states = states[0].iter().zip(states[1]);
        // Subjects beyond the masks have no callset in the scan.
        let nothing = (&0, &0);
        let planes = doses
            .zip(states)
            .chain(std::iter::repeat((nothing, nothing)));
        let mut out = ClassCounts::default();
        let mut add = |to: fn(&mut ClassCounts) -> &mut u32, word: u64| {
            let to = to(&mut out);
            *to = to.saturating_add(word.count_ones());
        };
        for (nth, (group, ((one, two), (dip, taken)))) in self.words.iter().zip(planes).enumerate()
        {
            let group = group & among.map_or(u64::MAX, |m| word(m, nth));
            let called = group & (dip | word(hap, nth));
            // Evidence without a copy is a recorded absence of the locus.
            let absent = group & !called & (taken | word(no_copy, nth));
            add(|c| &mut c.no_copy, absent);
            add(|c| &mut c.nocall, group & !called & !absent);
            add(|c| &mut c.noncarrier, called & !one & !two);
            let (het, hom) = (group & one & dip, group & (two | (one & !dip)));
            if het | hom != 0 {
                let pass = if by_filter { word(pass, nth) } else { u64::MAX };
                add(|c| &mut c.het[0], het & !pass);
                add(|c| &mut c.het[1], het & pass);
                add(|c| &mut c.hom[0], hom & !pass);
                add(|c| &mut c.hom[1], hom & pass);
            }
        }
        out
    }

    /// Alleles at the position and allele of `scan`, among the subjects of `among` if given.
    pub(crate) fn alleles_in_scan(
        &self,
        scan: &StripeScan<'_>,
        among: Option<&[u64]>,
    ) -> AlleleTally {
        let (state, dose) = (&scan.state, &scan.dose);
        let hap = if state.has_hap {
            state.hap.as_words()
        } else {
            &[]
        };
        let stars = [&state.star_one, &state.star_two].map(|plane| {
            let plane = if state.has_star {
                plane.as_words()
            } else {
                &[]
            };
            self.part(plane)
        });
        let planes = [
            dose.one.as_words(),
            dose.two.as_words(),
            state.dip.as_words(),
            state.hwe.as_words(),
            hap,
        ];
        let planes = planes.map(|plane| self.part(plane));
        let among = among.map(|mask| self.part(mask));
        let mut out = AlleleTally::default();
        for (nth, group) in self.words.iter().enumerate() {
            let group = group & among.map_or(u64::MAX, |mask| word(mask, nth));
            let [one, two, dip, hwe, hap] = planes.map(|plane| group & word(plane, nth));
            let [star_one, star_two] = stars.map(|plane| group & word(plane, nth));
            let [het, hom] = [one, two].map(|dose| (hwe & dose).count_ones());
            out.add(AlleleTally {
                ac: one.count_ones() + 2 * two.count_ones(),
                an: hap.count_ones() + 2 * dip.count_ones(),
                hwe: [hwe.count_ones() - het - hom, het, hom],
                star: star_one.count_ones() + 2 * star_two.count_ones(),
                two: two.count_ones(),
            });
        }
        out
    }

    /// Counts in a stripe without any data.
    pub(crate) fn in_nothing(&self, no_copy: &[u64], among: Option<&[u64]>) -> ClassCounts {
        let (no_copy, among) = (self.part(no_copy), among.map(|m| self.part(m)));
        let mut out = ClassCounts::default();
        for (nth, group) in self.words.iter().enumerate() {
            let group = group & among.map_or(u64::MAX, |m| word(m, nth));
            let absent = group & word(no_copy, nth);
            out.no_copy = out.no_copy.saturating_add(absent.count_ones());
            let nocall = (group & !absent).count_ones();
            out.nocall = out.nocall.saturating_add(nocall);
        }
        out
    }
}
