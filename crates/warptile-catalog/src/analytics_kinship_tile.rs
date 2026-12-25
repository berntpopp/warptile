//! Counts of shared genotypes for all pairs of two blocks of subjects.
//!
//! The counts of a pair of blocks fit the processor cache. A genotype is 0 (homozygous for the
//! reference), 1 (heterozygous), 2 (homozygous for the other allele) or 3 (missing).

use fearless_simd::{Level, Simd as _, dispatch};

/// Subjects whose pairs are counted together.
pub(crate) const SUBJECTS_PER_BLOCK: usize = 128;
/// Words of 64 sites that are stored together for each subject.
const WORDS: usize = 32;
const SITES_PER_CHUNK: usize = 64 * WORDS;
const PAIRS: usize = SUBJECTS_PER_BLOCK * SUBJECTS_PER_BLOCK;

/// Bits of a subject for the sites of a chunk.
type Words = [u64; WORDS];

/// Genotypes as bits: planes for heterozygous, homozygous for the other allele, and, if there are
/// three, missing.
#[derive(Default)]
pub(crate) struct Dense<const PLANES: usize> {
    sites: usize,
    /// Per chunk of sites, the planes of each subject.
    chunks: Vec<Vec<[Words; PLANES]>>,
}

impl<const PLANES: usize> Dense<PLANES> {
    /// Adds a site from the subjects that are not 0, each times four plus the genotype.
    pub(crate) fn push(&mut self, entries: &[u32], subjects: usize) {
        let within = self.sites % SITES_PER_CHUNK;
        if within == 0 {
            self.chunks.push(vec![[[0; WORDS]; PLANES]; subjects]);
        }
        self.sites = self.sites.saturating_add(1);
        let (word, bit) = (within / 64, 1_u64 << (within % 64));
        let Some(chunk) = self.chunks.last_mut() else {
            return;
        };
        for entry in entries {
            let (subject, plane) = split(*entry);
            let words = chunk.get_mut(subject).and_then(|p| p.get_mut(plane));
            if let Some(word) = words.and_then(|w| w.get_mut(word)) {
                *word |= bit;
            }
        }
    }

    fn block(chunk: &[[Words; PLANES]], nth: usize) -> &[[Words; PLANES]] {
        let start = nth.saturating_mul(SUBJECTS_PER_BLOCK);
        let end = start.saturating_add(SUBJECTS_PER_BLOCK).min(chunk.len());
        chunk.get(start..end).unwrap_or_default()
    }
}

/// Subject and genotype less one.
fn split(entry: u32) -> (usize, usize) {
    let index = |v: u32| usize::try_from(v).unwrap_or(usize::MAX);
    (index(entry >> 2), index((entry & 3).saturating_sub(1)))
}

/// Genotypes of the subjects of a block at sites where few are not 0, and totals over all sites.
#[derive(Default)]
pub(crate) struct Block {
    /// Sites with entries, and where these end.
    sites: Vec<(u32, u32)>,
    /// Subject within the block and genotype less one.
    entries: Vec<(u8, u8)>,
    het: Vec<u32>,
    /// Sites of `entries` with genotype 2.
    listed_hom: Vec<u32>,
    pub(crate) missing: Vec<u32>,
}

impl Block {
    /// Distributes the entries of sites, in the coding of [`Dense::push`], over blocks.
    pub(crate) fn from_lists<'a>(
        lists: impl Iterator<Item = &'a [u32]>,
        blocks: usize,
    ) -> Vec<Self> {
        let mut out: Vec<Self> = Vec::with_capacity(blocks);
        out.resize_with(blocks, || Self {
            het: vec![0; SUBJECTS_PER_BLOCK],
            listed_hom: vec![0; SUBJECTS_PER_BLOCK],
            missing: vec![0; SUBJECTS_PER_BLOCK],
            ..Self::default()
        });
        for (site, list) in (0_u32..).zip(lists) {
            for entry in list {
                let (subject, genotype) = split(*entry);
                let Some(block) = out.get_mut(subject / SUBJECTS_PER_BLOCK) else {
                    continue;
                };
                let within = subject % SUBJECTS_PER_BLOCK;
                let totals = match genotype {
                    0 => &mut block.het,
                    1 => &mut block.listed_hom,
                    _ => &mut block.missing,
                };
                if let Some(total) = totals.get_mut(within) {
                    *total = total.saturating_add(1);
                }
                let small = |v: usize| u8::try_from(v).unwrap_or(u8::MAX);
                block.entries.push((small(within), small(genotype)));
                let end = u32::try_from(block.entries.len()).unwrap_or(u32::MAX);
                match block.sites.last_mut() {
                    Some(last) if last.0 == site => last.1 = end,
                    _ => block.sites.push((site, end)),
                }
            }
        }
        out
    }

    /// Adds the sites of `dense` to the totals of this block, which is the `nth`.
    pub(crate) fn add_totals<const PLANES: usize>(&mut self, nth: usize, dense: &Dense<PLANES>) {
        let ones =
            |words: Option<&Words>| words.map_or(0, |w| w.iter().map(|w| w.count_ones()).sum());
        for chunk in &dense.chunks {
            let subjects = Dense::block(chunk, nth).iter();
            for (planes, (het, missing)) in subjects.zip(self.het.iter_mut().zip(&mut self.missing))
            {
                *het = het.saturating_add(ones(planes.first()));
                *missing = missing.saturating_add(ones(planes.get(2)));
            }
        }
    }
}

/// Fields of the counts of a pair.
const HET_HET: usize = 0;
const IBS0: usize = 1;
/// Heterozygous in the first subject and missing in the second, and the other way around.
const LOST: [usize; 2] = [2, 3];
const BOTH_MISSING: usize = 4;
const FIELDS: usize = 5;
/// Bits of a field while sites from lists are counted. No site adds more than 2.
const FIELD_BITS: usize = 12;
const SITES_PER_FLUSH: usize = (1 << FIELD_BITS) / 2 - 1;

/// What a pair of entries adds, by the genotypes less one. For [`IBS0`] it is what to subtract from
/// the number of sites where either has genotype 2.
const ADDED: [[u64; 3]; 3] = {
    const fn one(field: usize) -> u64 {
        1 << (field * FIELD_BITS)
    }
    let ibs0 = one(IBS0);
    [
        [one(HET_HET), ibs0, one(LOST[0])],
        [ibs0, 2 * ibs0, ibs0],
        [one(LOST[1]), ibs0, one(BOTH_MISSING)],
    ]
};

/// Counts for the pairs of two blocks.
pub(crate) struct PairCounts {
    /// Fields side by side, for the sites from lists since the last flush.
    packed: Vec<u64>,
    from_lists: Vec<[u32; FIELDS]>,
    from_bits: Vec<[u32; FIELDS]>,
}

/// Counts over the sites where both subjects of a pair have a genotype.
pub(crate) struct Shared {
    /// Heterozygous sites of each.
    pub(crate) het: [u32; 2],
    pub(crate) het_het: u32,
    pub(crate) ibs0: u32,
    /// Sites without a genotype of either.
    pub(crate) missing: u32,
}

impl Default for PairCounts {
    fn default() -> Self {
        Self {
            packed: vec![0; PAIRS],
            from_lists: vec![[0; FIELDS]; PAIRS],
            from_bits: vec![[0; FIELDS]; PAIRS],
        }
    }
}

impl PairCounts {
    pub(crate) fn reset(&mut self) {
        self.from_lists.fill([0; FIELDS]);
        self.from_bits.fill([0; FIELDS]);
    }

    pub(crate) fn add_lists(&mut self, a: &Block, b: &Block) {
        let mut others = b.sites.iter().scan(0, |start, &(site, end)| {
            Some((site, std::mem::replace(start, end), end))
        });
        let mut other = others.next();
        let (mut start, mut since) = (0, 0_usize);
        for &(site, end) in &a.sites {
            let first = std::mem::replace(&mut start, end);
            while other.is_some_and(|o| o.0 < site) {
                other = others.next();
            }
            let Some((_, from, to)) = other.filter(|o| o.0 == site) else {
                if other.is_none() {
                    break;
                }
                continue;
            };
            let part = |block: &'_ Block, from: u32, to: u32| {
                let index = |v: u32| usize::try_from(v).unwrap_or(usize::MAX);
                index(from)..index(to).min(block.entries.len())
            };
            let columns = b.entries.get(part(b, from, to)).unwrap_or_default();
            for (i, x) in a.entries.get(part(a, first, end)).unwrap_or_default() {
                let row = usize::from(*i).saturating_mul(SUBJECTS_PER_BLOCK);
                let row = self
                    .packed
                    .get_mut(row..row.saturating_add(SUBJECTS_PER_BLOCK));
                let (Some(row), Some(added)) = (row, ADDED.get(usize::from(*x))) else {
                    continue;
                };
                for (j, y) in columns {
                    if let (Some(sum), Some(added)) =
                        (row.get_mut(usize::from(*j)), added.get(usize::from(*y)))
                    {
                        *sum = sum.wrapping_add(*added);
                    }
                }
            }
            since = since.saturating_add(1);
            if since == SITES_PER_FLUSH {
                self.flush();
                since = 0;
            }
        }
        self.flush();
    }

    fn flush(&mut self) {
        for (packed, sums) in self.packed.iter_mut().zip(&mut self.from_lists) {
            let mut fields = std::mem::take(packed);
            for sum in sums {
                let field = fields & ((1 << FIELD_BITS) - 1);
                *sum = sum.wrapping_add(u32::try_from(field).unwrap_or(0));
                fields >>= FIELD_BITS;
            }
        }
    }

    /// Adds the sites of `dense` for the subjects of blocks number `a` and `b`.
    pub(crate) fn add_dense<const PLANES: usize>(
        &mut self,
        a: usize,
        b: usize,
        dense: &Dense<PLANES>,
    ) {
        // The best instructions that this processor has.
        let level = Level::new();
        for chunk in &dense.chunks {
            let (rows, columns) = (Dense::block(chunk, a), Dense::block(chunk, b));
            let task = CountChunk {
                rows,
                columns,
                same: a == b,
                sums: &mut self.from_bits,
            };
            dispatch!(level, simd => simd.vectorize(
                #[inline(always)]
                || task.run()
            ));
        }
    }

    /// Calls `visit` with the counts of every pair of subjects within the blocks.
    pub(crate) fn for_each(&self, a: &Block, b: &Block, mut visit: impl FnMut((u32, u32), Shared)) {
        let (rows, _) = self.from_lists.as_chunks::<SUBJECTS_PER_BLOCK>();
        let (bits, _) = self.from_bits.as_chunks::<SUBJECTS_PER_BLOCK>();
        let rows = rows.iter().zip(bits);
        let totals = |block: &'_ Block| -> Vec<[u32; 3]> {
            let het = block.het.iter().zip(&block.listed_hom).zip(&block.missing);
            het.map(|((het, hom), missing)| [*het, *hom, *missing])
                .collect()
        };
        let columns = totals(b);
        for ((i, [het_i, hom_i, missing_i]), (lists, bits)) in (0..).zip(totals(a)).zip(rows) {
            let pairs = lists.iter().zip(bits).zip(&columns);
            for (j, ((lists, bits), [het_j, hom_j, missing_j])) in (0..).zip(pairs) {
                let [shared, equal, lost_i, lost_j, both] = *lists;
                let [more_shared, ibs0, more_lost_i, more_lost_j, more_both] = *bits;
                visit(
                    (i, j),
                    Shared {
                        het: [
                            het_i.wrapping_sub(lost_i).wrapping_sub(more_lost_i),
                            het_j.wrapping_sub(lost_j).wrapping_sub(more_lost_j),
                        ],
                        het_het: shared.wrapping_add(more_shared),
                        ibs0: hom_i
                            .wrapping_add(*hom_j)
                            .wrapping_sub(equal)
                            .wrapping_add(ibs0),
                        missing: missing_i
                            .wrapping_add(*missing_j)
                            .wrapping_sub(both)
                            .wrapping_sub(more_both),
                    },
                );
            }
        }
    }
}

/// The pairs of two blocks at the sites of a chunk.
struct CountChunk<'a, const PLANES: usize> {
    rows: &'a [[Words; PLANES]],
    columns: &'a [[Words; PLANES]],
    /// Within a block, a pair counts once.
    same: bool,
    sums: &'a mut [[u32; FIELDS]],
}

impl<const PLANES: usize> CountChunk<'_, PLANES> {
    #[allow(
        clippy::inline_always,
        reason = "it must become a part of the vectorised caller"
    )]
    #[inline(always)]
    fn run(self) {
        let (sums, _) = self.sums.as_chunks_mut::<SUBJECTS_PER_BLOCK>();
        for ((i, x), row) in self.rows.iter().enumerate().zip(sums) {
            let skip = if self.same { i.saturating_add(1) } else { 0 };
            for (y, sums) in self.columns.iter().zip(row).skip(skip) {
                count(x, y, sums);
            }
        }
    }
}

/// Number of set bits.
#[allow(
    clippy::inline_always,
    reason = "it must become a part of the vectorised caller"
)]
#[inline(always)]
fn ones(words: impl Iterator<Item = u64>) -> u32 {
    // Checks for overflow would keep the compiler from using vectors.
    words.fold(0, |sum: u32, word| sum.wrapping_add(word.count_ones()))
}

/// Adds the sites of a chunk for one pair.
#[allow(
    clippy::inline_always,
    reason = "it must become a part of the vectorised caller"
)]
#[inline(always)]
fn count<const PLANES: usize>(
    x: &[Words; PLANES],
    y: &[Words; PLANES],
    [het_het, ibs0, lost_x, lost_y, both]: &mut [u32; FIELDS],
) {
    let (Some((het_x, rest_x)), Some((het_y, rest_y))) = (x.split_first(), y.split_first()) else {
        return;
    };
    let (Some(hom_x), Some(hom_y)) = (rest_x.first(), rest_y.first()) else {
        return;
    };
    let het = het_x.iter().zip(het_y);
    let hom = hom_x.iter().zip(hom_y);
    *het_het += ones(het.clone().map(|(x, y)| x & y));
    if let (Some(missing_x), Some(missing_y)) = (rest_x.get(1), rest_y.get(1)) {
        let missing = missing_x.iter().zip(missing_y);
        let either = het.clone().zip(missing.clone());
        let either = either.map(|((a, b), (c, d))| a | b | c | d);
        *ibs0 += ones(hom.zip(either).map(|((x, y), other)| (x ^ y) & !other));
        *lost_x += ones(het_x.iter().zip(missing_y).map(|(x, y)| x & y));
        *lost_y += ones(het_y.iter().zip(missing_x).map(|(x, y)| x & y));
        *both += ones(missing.map(|(x, y)| x & y));
    } else {
        *ibs0 += ones(hom.zip(het).map(|((x, y), (a, b))| (x ^ y) & !(a | b)));
    }
}
