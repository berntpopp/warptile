//! Read depths of a stored call, with what a quantized capsule still knows of them.

use warptile_core::{CapsuleVariantRecord, MissingQuality};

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

/// The largest `DP` of a quantized call, which stands for every larger one, too.
pub const LARGEST_ROUNDED_DEPTH: u8 = u8::MAX;

impl CallReads {
    /// Depths of a lossless record.
    #[must_use]
    pub fn of_record(record: &CapsuleVariantRecord) -> Self {
        let depth = record.dp_opt();
        let share = |ad: u32| {
            let dp = depth.filter(|dp| *dp > 0)?;
            Some(ReadShare::Exact(f64::from(ad.min(dp)) / f64::from(dp)))
        };
        Self {
            depth: depth.map(ReadCount::Exact),
            allele: record.alt_depth.map(ReadCount::Exact),
            share: record.alt_depth.and_then(share),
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
            return Self {
                depth,
                ..Self::default()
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
