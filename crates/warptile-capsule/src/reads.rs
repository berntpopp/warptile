//! Read depths of a stored call, with what a quantized capsule still knows of them.

use warptile_core::{AlleleUid, CapsuleVariantRecord, MissingQuality};

use crate::quantize::PackedQuality;

/// A number of reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReadCount {
    /// As in the source file.
    Exact(u32),
    /// The capsule has no larger numbers, or no exact one.
    AtLeast(u32),
}

/// Reads of the allele divided by `DP`, at most 1.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ReadShare {
    /// From exact numbers.
    Exact(f64),
    /// In steps of 1 / 65535.
    Rounded(u16),
}

/// Read depths of a call. What the source file did not have is `None`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct CallReads {
    /// `DP`
    pub depth: Option<ReadCount>,
    /// `AD` of the allele.
    pub allele: Option<ReadCount>,
    /// Quotient of both.
    pub share: Option<ReadShare>,
}

/// The reads of a record of a capsule.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StoredReads {
    /// Zero-based position, 0 for graph alleles.
    pub pos_0based: u32,
    /// Allele, or `None` if this is the only record at the position and one allele was asked for there.
    pub allele_uid: Option<AlleleUid>,
    /// What the record says.
    pub reads: CallReads,
}

/// The largest `DP` of a quantized call, which stands for every larger one, too.
pub const LARGEST_ROUNDED_DEPTH: u8 = u8::MAX;

impl CallReads {
    /// Depths of a lossless record.
    #[must_use]
    pub fn of_record(record: &CapsuleVariantRecord) -> Self {
        Self::of_counts(record.dp_opt(), record.alt_depth)
    }

    /// Depths as in the source file.
    #[must_use]
    pub fn of_counts(depth: Option<u32>, allele: Option<u32>) -> Self {
        let share = |ad: u32| {
            let dp = depth.filter(|dp| *dp > 0)?;
            Some(ReadShare::Exact(f64::from(ad.min(dp)) / f64::from(dp)))
        };
        Self {
            depth: depth.map(ReadCount::Exact),
            allele: allele.map(ReadCount::Exact),
            share: allele.and_then(share),
        }
    }

    /// Depths of a quantized call.
    #[must_use]
    pub fn of_quality(quality: PackedQuality) -> Self {
        let dp = quality.dp;
        let is_exact = dp < LARGEST_ROUNDED_DEPTH;
        let count = if is_exact {
            ReadCount::Exact
        } else {
            ReadCount::AtLeast
        };
        let depth = !quality.missing.contains(MissingQuality::DP);
        let depth = depth.then(|| count(dp.into()));
        let vaf = u32::from(quality.vaf);
        // More reads of the allele than `DP` are marked as missing, but have the largest fraction.
        let is_above = quality.missing.contains(MissingQuality::AD);
        if depth.is_none() || dp == 0 || (is_above && quality.vaf < u16::MAX) {
            // Without a mark, an `AD` of 0 was there, too.
            let is_zero = depth.is_some() && !is_above;
            return Self {
                depth,
                allele: is_zero.then_some(ReadCount::Exact(0)),
                share: None,
            };
        }
        let dp = u32::from(dp);
        let allele = if is_above {
            ReadCount::AtLeast(dp.saturating_add(1))
        } else if is_exact {
            ReadCount::Exact(vaf.saturating_mul(dp).saturating_add(32_767) / 65_535)
        } else {
            // The fraction was rounded by at most half a step.
            let twice = vaf.saturating_mul(2).saturating_sub(1);
            ReadCount::AtLeast(twice.saturating_mul(dp).div_ceil(2 * 65_535))
        };
        let share = if is_exact && !is_above {
            let (ReadCount::Exact(ad) | ReadCount::AtLeast(ad)) = allele;
            ReadShare::Exact(f64::from(ad) / f64::from(dp))
        } else {
            ReadShare::Rounded(quality.vaf)
        };
        Self {
            depth,
            allele: Some(allele),
            share: Some(share),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use super::*;

    fn quality(dp: Option<u8>, vaf: u16, has_ad: bool) -> PackedQuality {
        let mut missing = MissingQuality::empty();
        missing.set(MissingQuality::DP, dp.is_none());
        missing.set(MissingQuality::AD, !has_ad);
        PackedQuality {
            dp: dp.unwrap_or(0),
            vaf,
            missing,
            gq_bin: 0,
            lpl: 0,
            gt_code: 0,
            phased: false,
            pass: true,
            other_alt: false,
        }
    }

    /// The fraction as it is stored.
    fn scaled(ad: u32, dp: u32) -> u16 {
        u16::try_from((u64::from(ad) * 65_535 + u64::from(dp) / 2) / u64::from(dp)).unwrap()
    }

    #[test]
    fn rounded_reads_are_exact_below_the_largest_depth() {
        for dp in 1..=254_u8 {
            for ad in 0..=u32::from(dp) {
                let reads = CallReads::of_quality(quality(Some(dp), scaled(ad, dp.into()), true));
                assert_eq!(reads.depth, Some(ReadCount::Exact(dp.into())));
                assert_eq!(reads.allele, Some(ReadCount::Exact(ad)), "{ad} of {dp}");
                let share = f64::from(ad) / f64::from(dp);
                assert_eq!(reads.share, Some(ReadShare::Exact(share)));
            }
        }
    }

    #[test]
    fn a_large_depth_gives_a_lower_limit_that_is_never_too_high() {
        for dp in [255, 256, 300, 999, 65_535, 1_000_000] {
            for ad in (0..=dp).step_by(usize::try_from(dp / 200 + 1).unwrap()) {
                let vaf = scaled(ad, dp);
                let reads = CallReads::of_quality(quality(Some(255), vaf, true));
                assert_eq!(reads.depth, Some(ReadCount::AtLeast(255)));
                assert_eq!(reads.share, Some(ReadShare::Rounded(vaf)));
                let Some(ReadCount::AtLeast(least)) = reads.allele else {
                    panic!("{reads:?}");
                };
                assert!(least <= ad, "{least} for {ad} of {dp}");
                assert!(dp > 255 || least == ad, "{least} for {ad} of {dp}");
            }
        }
    }

    #[test]
    fn missing_reads_stay_missing() {
        let reads = |dp, vaf, has_ad| CallReads::of_quality(quality(dp, vaf, has_ad));
        assert_eq!(reads(None, 0, false), CallReads::default());
        assert_eq!(reads(None, 0, true), CallReads::default());
        let depth = |n| Some(ReadCount::Exact(n));
        let only_depth = |n| CallReads {
            depth: depth(n),
            ..CallReads::default()
        };
        assert_eq!(reads(Some(9), 0, false), only_depth(9));
        // `AD` above a `DP` of 0.
        assert_eq!(reads(Some(0), 0, false), only_depth(0));
        let both = CallReads {
            allele: depth(0),
            ..only_depth(0)
        };
        assert_eq!(reads(Some(0), 0, true), both);
        // More reads of the allele than `DP`.
        let above = CallReads {
            allele: Some(ReadCount::AtLeast(10)),
            share: Some(ReadShare::Rounded(u16::MAX)),
            ..only_depth(9)
        };
        assert_eq!(reads(Some(9), u16::MAX, false), above);
    }
}
