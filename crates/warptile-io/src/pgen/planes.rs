//! Encodes a biallelic `.pgen` record from bit planes, 64 samples at a time.

use warptile_catalog::GenotypePlanes;
use warptile_core::CoreError;

use super::encode::encode_difflist_record;
use super::phase::HPHASE;
use super::{PGEN_MAX_DIFFLIST_DIVISOR, PgenGenotype};

/// Encodes the genotypes of `sample_ct` samples into `(vrtype, payload_bytes)`: the bytes that
/// [`encode_pgen_phased_genotypes`](super::encode_pgen_phased_genotypes) makes of the same calls.
/// [`GenotypePlanes::one_copy`] is ignored; see [`GenotypePlanes::set_haploid`].
///
/// # Errors
/// Returns [`CoreError::Codec`] if the planes do not have `sample_ct` columns.
pub fn encode_pgen_planes(
    sample_ct: u32,
    planes: &GenotypePlanes,
) -> Result<(u8, Vec<u8>), CoreError> {
    let samples = usize::try_from(sample_ct).map_err(|_| CoreError::IntegerOverflow {
        context: "PGEN sample_ct",
    })?;
    if planes.het.len() != samples.div_ceil(64) {
        return Err(CoreError::Codec(format!(
            "genotype planes of {} words do not fit {sample_ct} samples",
            planes.het.len()
        )));
    }
    let (mut hom_ref, mut het, mut hom_alt) = (0_u64, 0_u64, 0_u64);
    for (_, _, r, h, a) in words(planes, sample_ct) {
        hom_ref += u64::from(r.count_ones());
        het += u64::from(h.count_ones());
        hom_alt += u64::from(a.count_ones());
    }
    let all = u64::from(sample_ct);
    let missing = all.saturating_sub(hom_ref + het + hom_alt);
    let allowed = u64::from(sample_ct / PGEN_MAX_DIFFLIST_DIVISOR);
    let sparse = [
        (PgenGenotype::HomRef, hom_ref),
        (PgenGenotype::HomAlt, hom_alt),
        (PgenGenotype::Missing, missing),
    ];
    let sparse = sparse
        .into_iter()
        .filter(|_| allowed > 0)
        .find(|&(_, n)| all - n <= allowed);
    let (vrtype, mut payload) =
        match sparse.and_then(|(majority, _)| Some((majority, majority.difflist_vrtype()?))) {
            Some((majority, vrtype)) => {
                let exceptions = exceptions(planes, sample_ct, majority);
                (vrtype, encode_difflist_record(sample_ct, &exceptions)?)
            }
            None => (0, genovec(planes, sample_ct, samples.div_ceil(4))),
        };
    let phased: u64 = words(planes, sample_ct)
        .zip(&planes.phased)
        .map(|((_, _, _, h, _), &p)| u64::from((h & p).count_ones()))
        .sum();
    if phased == 0 {
        return Ok((vrtype, payload));
    }
    let explicit = phased < het;
    let mut first = BitWriter::default();
    first.push(explicit);
    let mut second = BitWriter::default();
    for (((_, _, _, het, _), &phased), &alt_first) in words(planes, sample_ct)
        .zip(&planes.phased)
        .zip(&planes.allele_first)
    {
        for bit in bits_of(het) {
            let (is_phased, alt_first) = (phased & bit != 0, alt_first & bit != 0);
            if !explicit {
                first.push(alt_first);
                continue;
            }
            first.push(is_phased);
            if is_phased {
                second.push(alt_first);
            }
        }
    }
    payload.extend(first.finish());
    payload.extend(second.finish());
    Ok((vrtype | HPHASE, payload))
}

/// `(first sample, samples as a mask, hom_ref, het, hom_alt)` of each word, masked to `sample_ct`.
fn words(
    planes: &GenotypePlanes,
    sample_ct: u32,
) -> impl Iterator<Item = (u32, u64, u64, u64, u64)> + '_ {
    let rows = planes.hom_ref.iter().zip(&planes.het).zip(&planes.hom_alt);
    let starts = (0..sample_ct).step_by(64);
    starts.zip(rows).map(move |(start, ((&r, &h), &a))| {
        let left = sample_ct - start;
        let mask = if left < 64 { (1 << left) - 1 } else { u64::MAX };
        (start, mask, r & mask, h & mask, a & mask)
    })
}

fn exceptions(
    planes: &GenotypePlanes,
    sample_ct: u32,
    majority: PgenGenotype,
) -> Vec<(u32, PgenGenotype)> {
    let mut out = Vec::new();
    for (start, mask, hom_ref, het, hom_alt) in words(planes, sample_ct) {
        let usual = match majority {
            PgenGenotype::HomRef => hom_ref,
            PgenGenotype::Het => het,
            PgenGenotype::HomAlt => hom_alt,
            PgenGenotype::Missing => !(hom_ref | het | hom_alt),
        };
        out.extend(bits_of(mask & !usual).map(|bit| {
            let genotype = if het & bit != 0 {
                PgenGenotype::Het
            } else if hom_alt & bit != 0 {
                PgenGenotype::HomAlt
            } else if hom_ref & bit != 0 {
                PgenGenotype::HomRef
            } else {
                PgenGenotype::Missing
            };
            (start + bit.trailing_zeros(), genotype)
        }));
    }
    out
}

/// Two bits per sample: `00` hom-ref, `01` het, `10` hom-alt, `11` missing.
fn genovec(planes: &GenotypePlanes, sample_ct: u32, len: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(len.next_multiple_of(16));
    for (_, mask, hom_ref, het, hom_alt) in words(planes, sample_ct) {
        let missing = mask & !(hom_ref | het | hom_alt);
        let (low, high) = (het | missing, hom_alt | missing);
        for shift in [0, 32] {
            let pairs = spaced(low >> shift) | (spaced(high >> shift) << 1);
            out.extend_from_slice(&pairs.to_le_bytes());
        }
    }
    out.truncate(len);
    out
}

/// Moves bit `i` of the lower half to bit `2 i`.
const fn spaced(word: u64) -> u64 {
    let mut x = word & 0xFFFF_FFFF;
    x = (x | (x << 16)) & 0x0000_FFFF_0000_FFFF;
    x = (x | (x << 8)) & 0x00FF_00FF_00FF_00FF;
    x = (x | (x << 4)) & 0x0F0F_0F0F_0F0F_0F0F;
    x = (x | (x << 2)) & 0x3333_3333_3333_3333;
    (x | (x << 1)) & 0x5555_5555_5555_5555
}

/// The set bits of `word`, lowest first, each as a mask.
fn bits_of(mut word: u64) -> impl Iterator<Item = u64> {
    std::iter::from_fn(move || {
        let bit = word & word.wrapping_neg();
        word ^= bit;
        (bit != 0).then_some(bit)
    })
}

/// Packs bits from the least significant one on; unused bits are zero.
#[derive(Default)]
struct BitWriter {
    out: Vec<u8>,
    byte: u8,
    used: u8,
}

impl BitWriter {
    fn push(&mut self, bit: bool) {
        self.byte |= u8::from(bit) << self.used;
        self.used += 1;
        if self.used == 8 {
            self.out.push(self.byte);
            (self.byte, self.used) = (0, 0);
        }
    }

    fn finish(mut self) -> Vec<u8> {
        if self.used > 0 {
            self.out.push(self.byte);
        }
        self.out
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use crate::pgen::{PgenHetPhase, encode_pgen_phased_genotypes};

    /// Every mix of genotypes, phase and cohort size gives the bytes of the sample-wise encoder.
    #[test]
    fn planes_give_the_same_record_as_single_genotypes() {
        let mut seed = 7_u64;
        let mut random = |n: u64| {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            (seed >> 33) % n
        };
        let mut types = std::collections::BTreeSet::new();
        for samples in [1_u32, 3, 7, 8, 9, 63, 64, 65, 127, 128, 300, 1_000] {
            for round in 0..200_u64 {
                let usual = round % 4;
                let rare = [1, 3, 20, 200][usize::try_from(round / 4 % 4).unwrap()];
                let phase = round / 16 % 3;
                let words = usize::try_from(samples).unwrap().div_ceil(64);
                let mut planes = GenotypePlanes::empty(words * 64);
                let mut calls = Vec::new();
                for i in 0..usize::try_from(samples).unwrap() {
                    let code = if random(rare) == 0 { random(4) } else { usual };
                    let bit = 1_u64 << (i % 64);
                    let genotype = PgenGenotype::from_code(u8::try_from(code).unwrap());
                    let mut het = PgenHetPhase::Unphased;
                    match genotype {
                        PgenGenotype::HomRef => planes.hom_ref[i / 64] |= bit,
                        PgenGenotype::HomAlt => planes.hom_alt[i / 64] |= bit,
                        PgenGenotype::Missing => {}
                        PgenGenotype::Het => {
                            planes.het[i / 64] |= bit;
                            if phase == 1 || phase == 2 && random(2) == 0 {
                                planes.phased[i / 64] |= bit;
                                het = PgenHetPhase::RefFirst;
                                if random(2) == 0 {
                                    planes.allele_first[i / 64] |= bit;
                                    het = PgenHetPhase::AltFirst;
                                }
                            }
                        }
                    }
                    calls.push((genotype, het));
                }
                let expected = encode_pgen_phased_genotypes(&calls).unwrap();
                types.insert(expected.0);
                assert_eq!(encode_pgen_planes(samples, &planes).unwrap(), expected);
            }
        }
        assert_eq!(
            types.into_iter().collect::<Vec<_>>(),
            [0, 4, 6, 7, 16, 20, 22, 23]
        );
        assert!(encode_pgen_planes(65, &GenotypePlanes::empty(64)).is_err());
    }

    #[test]
    fn dirty_tail_bits_past_sample_ct_are_masked() {
        for samples in [1_u32, 3, 7, 63, 65] {
            let n = usize::try_from(samples).unwrap();
            let word_ct = n.div_ceil(64);
            let mut planes = GenotypePlanes::empty(word_ct * 64);
            let mut calls = Vec::with_capacity(n);
            for i in 0..n {
                let bit = 1_u64 << (i % 64);
                let (gt, het) = match i % 4 {
                    0 => {
                        planes.hom_ref[i / 64] |= bit;
                        (PgenGenotype::HomRef, PgenHetPhase::Unphased)
                    }
                    1 => {
                        planes.het[i / 64] |= bit;
                        planes.phased[i / 64] |= bit;
                        planes.allele_first[i / 64] |= bit;
                        (PgenGenotype::Het, PgenHetPhase::AltFirst)
                    }
                    2 => {
                        planes.hom_alt[i / 64] |= bit;
                        (PgenGenotype::HomAlt, PgenHetPhase::Unphased)
                    }
                    _ => (PgenGenotype::Missing, PgenHetPhase::Unphased),
                };
                calls.push((gt, het));
            }
            // Corrupt every tail bit past `sample_ct` in every plane.
            let tail = !((1_u64 << (samples % 64)) - 1);
            let last = word_ct - 1;
            planes.hom_ref[last] |= tail;
            planes.het[last] |= tail;
            planes.hom_alt[last] |= tail;
            planes.phased[last] |= tail;
            planes.allele_first[last] |= tail;

            let expected = encode_pgen_phased_genotypes(&calls).unwrap();
            assert_eq!(encode_pgen_planes(samples, &planes).unwrap(), expected);
        }
    }
}
