//! Hardcall phase track of biallelic `.pgen` records (`vrtype` bit `0x10`).
//!
//! The track follows the genotypes and describes the heterozygous calls in sample order. Bit 0 of its
//! first part is clear when all of them are phased; the following bits are then `1` for `1|0` and
//! `0` for `0|1`. Otherwise those bits tell which calls are phased, and the orientations of the
//! phased ones follow in a second, byte-aligned part.

use warptile_core::CoreError;

use super::PgenGenotype;
use super::encode::encode_pgen_genotypes;

/// Record type bit of a hardcall phase track.
pub(super) const HPHASE: u8 = 0x10;

/// Order of the alleles in a heterozygous hardcall.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PgenHetPhase {
    /// `0/1`.
    #[default]
    Unphased,
    /// `0|1`.
    RefFirst,
    /// `1|0`.
    AltFirst,
}

/// Encodes one genotype per sample with the phase of its heterozygous calls into
/// `(vrtype, payload_bytes)`. The phase of other calls is ignored, as the format cannot hold it.
///
/// # Errors
/// Returns [`CoreError::IntegerOverflow`] when the sample count exceeds `u32`.
pub fn encode_pgen_phased_genotypes(
    calls: &[(PgenGenotype, PgenHetPhase)],
) -> Result<(u8, Vec<u8>), CoreError> {
    let genotypes: Vec<PgenGenotype> = calls.iter().map(|(g, _)| *g).collect();
    let (vrtype, mut payload) = encode_pgen_genotypes(&genotypes)?;
    let hets = calls.iter().filter(|(g, _)| *g == PgenGenotype::Het);
    let hets: Vec<PgenHetPhase> = hets.map(|(_, phase)| *phase).collect();
    let is_phased = |p: &PgenHetPhase| *p != PgenHetPhase::Unphased;
    if !hets.iter().any(is_phased) {
        return Ok((vrtype, payload));
    }
    let partial = !hets.iter().all(is_phased);
    let phased = hets.iter().filter(|p| is_phased(p));
    let orientations = phased.map(|p| *p == PgenHetPhase::AltFirst);
    if partial {
        let present = std::iter::once(true).chain(hets.iter().map(is_phased));
        payload.extend(pack_bits(present));
        payload.extend(pack_bits(orientations));
    } else {
        payload.extend(pack_bits(std::iter::once(false).chain(orientations)));
    }
    Ok((vrtype | HPHASE, payload))
}

/// Packs bits from the least significant one on; unused bits are zero.
fn pack_bits(bits: impl Iterator<Item = bool>) -> Vec<u8> {
    let mut out = Vec::new();
    for (i, bit) in bits.enumerate() {
        if i % 8 == 0 {
            out.push(0);
        }
        if let Some(last) = out.last_mut() {
            *last |= u8::from(bit) << (i % 8);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use PgenGenotype::{Het, HomRef};
    use PgenHetPhase::{AltFirst, RefFirst, Unphased};

    /// Expected bytes follow section 2.3.5 ("hardcall-phase") of the `PLINK 2` format draft.
    #[test]
    fn phase_track_follows_the_genotypes() {
        // 0|1 0|0 1|0 1|0: genovec 0b01_01_00_01, then bits 0 (all phased), 0, 1, 1.
        let all = [
            (Het, RefFirst),
            (HomRef, Unphased),
            (Het, AltFirst),
            (Het, AltFirst),
        ];
        let got = encode_pgen_phased_genotypes(&all).unwrap();
        assert_eq!(got, (0x10, vec![0b0101_0001, 0b1100]));
        // 0/1 0|0 1|0 0|1: bits 1 (explicit), 0, 1, 1, then orientations 1, 0.
        let some = [
            (Het, Unphased),
            (HomRef, Unphased),
            (Het, AltFirst),
            (Het, RefFirst),
        ];
        let got = encode_pgen_phased_genotypes(&some).unwrap();
        assert_eq!(got, (0x10, vec![0b0101_0001, 0b1101, 0b01]));
        let none = [(Het, Unphased), (HomRef, RefFirst)];
        let got = encode_pgen_phased_genotypes(&none).unwrap();
        assert_eq!(got, (0, vec![0b01]));
    }
}
