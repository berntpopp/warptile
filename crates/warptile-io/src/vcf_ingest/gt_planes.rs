//! Genotypes of a line as sets of samples, for lines on which many carry the first `ALT`.

use warptile_core::bits::{count_bits, has_bit, numbers, set_bit};

use super::genotype::{Gt, GtCell};

/// Samples with `0`, `1` and the usual separator of their line, less those with `0` twice.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct GtPlanes {
    /// Samples whose first allele is 1.
    pub(super) first: Vec<u64>,
    pub(super) second: Vec<u64>,
}

impl GtPlanes {
    /// Lines with fewer such samples are smaller as a list.
    pub(super) const fn are_worth_it(carriers: usize, samples: usize) -> bool {
        carriers > samples / 32
    }

    pub(super) fn empty(samples: usize) -> Self {
        let words = samples.div_ceil(64);
        Self {
            first: vec![0; words],
            second: vec![0; words],
        }
    }

    /// Adds a cell, or returns `false` if it is of another kind. `usual` is the usual hom-ref.
    pub(super) fn add(&mut self, cell: GtCell, usual: Gt) -> bool {
        let [first, second] = match cell.gt {
            gt if gt == carrying([true, false], usual) => [true, false],
            gt if gt == carrying([false, true], usual) => [false, true],
            gt if gt == carrying([true, true], usual) => [true, true],
            _ => return false,
        };
        if first {
            set_bit(&mut self.first, cell.sample);
        }
        if second {
            set_bit(&mut self.second, cell.sample);
        }
        true
    }

    pub(super) fn get(&self, sample: u32, usual: Gt) -> Option<Gt> {
        let alleles = [&self.first, &self.second].map(|set| has_bit(set, sample));
        alleles.contains(&true).then(|| carrying(alleles, usual))
    }

    /// Samples in one of the sets.
    pub(super) fn carriers(&self) -> Vec<u64> {
        let words = self.first.iter().zip(&self.second);
        words.map(|(first, second)| first | second).collect()
    }

    pub(super) fn len(&self) -> usize {
        count_bits(&self.carriers())
    }

    pub(super) fn cells(&self, usual: Gt) -> Vec<GtCell> {
        let samples = self.carriers();
        let cell = |sample| {
            Some(GtCell {
                sample,
                gt: self.get(sample, usual)?,
            })
        };
        numbers(&samples).filter_map(cell).collect()
    }
}

const fn carrying([first, second]: [bool; 2], usual: Gt) -> Gt {
    Gt::diploid(Some(first as u8), Some(second as u8), usual.is_phased())
}

/// Sorts the genotypes in `data`, two `BCF` codes for each sample, into planes and the samples of all
/// others that are not the usual hom-ref.
pub(super) fn planes_of_codes(data: &[u8], usual: Gt) -> (GtPlanes, Vec<u64>) {
    // Codes are twice the allele number plus two. The phase bit of the first says nothing.
    let phase = u8::from(usual.is_phased());
    let cells = data.as_chunks::<2>().0;
    let mut planes = GtPlanes::empty(cells.len());
    let mut others = vec![0_u64; cells.len().div_ceil(64)];
    let words = planes.first.iter_mut().zip(&mut planes.second);
    let words = words.zip(&mut others).zip(cells.chunks(64));
    for (((first, second), others), cells) in words {
        let mut is_one = [[0_u8; 64]; 2];
        let mut is_other = [0_u8; 64];
        let [ones, twos] = &mut is_one;
        let slots = ones.iter_mut().zip(twos).zip(&mut is_other);
        for (((one, two), other), [a, b]) in slots.zip(cells) {
            let (a, b) = (a & !1, b ^ phase);
            *one = u8::from(a == 4);
            *two = u8::from(b == 4);
            let is_plain = (u8::from(a == 2) | *one) & (u8::from(b == 2) | *two);
            *other = 1 ^ is_plain;
        }
        let [ones, twos, rest] = [&is_one[0], &is_one[1], &is_other].map(pack);
        *others = rest;
        *first = ones & !rest;
        *second = twos & !rest;
    }
    (planes, others)
}

/// One bit for each byte, which are 0 or 1.
fn pack(bytes: &[u8; 64]) -> u64 {
    let eights = bytes.as_chunks::<8>().0.iter().rev();
    // Moves the lowest bit of byte `n` to bit `56 + n`.
    let bits =
        eights.map(|eight| u64::from_le_bytes(*eight).wrapping_mul(0x0102_0408_1020_4080) >> 56);
    bits.fold(0, |word, bits| word << 8 | bits)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use crate::vcf_ingest::genotype::ListedGts;

    /// The genotypes of the codes below, as text.
    const CODES: [([u8; 2], &str); 9] = [
        ([2, 3], "0|0"),
        ([3, 3], "0|0"),
        ([2, 5], "0|1"),
        ([4, 3], "1|0"),
        ([5, 5], "1|1"),
        ([2, 4], "0/1"),
        ([6, 5], "2|1"),
        ([0, 1], ".|."),
        ([4, 0x81], "1"),
    ];

    #[test]
    fn planes_say_the_same_as_the_list() {
        let usual = Gt::hom_ref(true);
        for samples in [1, 63, 64, 65, 200] {
            let codes = (0..samples).map(|n: usize| CODES[n * n % 11 % 9]);
            let data: Vec<u8> = codes.clone().flat_map(|(code, _)| code).collect();
            let gts = codes.map(|(_, text)| Gt::of_text(text.as_bytes()));
            let gts: Vec<Gt> = gts.collect();
            let list = ListedGts::new((0..).zip(gts.iter().copied()), usual, 2).unwrap();

            let (planes, others) = planes_of_codes(&data, usual);
            for (sample, gt) in (0..).zip(&gts) {
                let listed = has_bit(&others, sample).then_some(*gt);
                let found = planes.get(sample, usual).or(listed).unwrap_or(usual);
                assert_eq!(found, *gt, "sample {sample} of {samples}");
                assert!(planes.get(sample, usual).is_none() || !has_bit(&others, sample));
            }
            let packed = list.clone().with_planes(samples);
            if packed.planes.is_some() {
                assert_eq!(packed.planes.as_ref(), Some(&planes));
                assert_eq!(packed.cells.len(), count_bits(&others));
            }
            assert_eq!(packed.planes.is_some(), samples > 1);
            assert_eq!(packed.len(), list.cells.len());
            assert_eq!(packed.without_planes(), list);
        }
    }
}
