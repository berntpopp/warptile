//! `SubthresholdAltWitness` plane: `GT == 0/0` calls with alternate-read support.
//!
//! A witness is stored only when `AD_alt >= 2 || VAF >= 3%` (`300` basis points). Entries
//! are kept sorted by `(site_key, LocalSubjectId)` so each lookup is an `O(log m)` binary
//! search, which keeps trio *de novo* mosaicism checks (is there parental alt support?) and
//! Bayesian cohort rescue scans at millisecond latency.

use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, LocalSubjectId, SubthresholdWitness};

use crate::wire_ext::{
    codec_err, expect_tag, read_count, read_varint_u16, read_varint_u32, write_len, write_tag,
};

const WITNESS_TAG: [u8; 4] = *b"WWIT";
/// Basis-point scale of `vaf_bps` (`10_000 == 100%`).
pub const VAF_BPS_SCALE: u16 = 10_000;

/// One sub-threshold alternate-read witness on a hom-ref call.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct WitnessEntry {
    /// Site key (same key space as the Common/Rare planes).
    pub site_key: u32,
    /// Stripe-local subject.
    pub subject: LocalSubjectId,
    /// Supporting alternate read count.
    pub ad_alt: u16,
    /// Total read depth.
    pub dp: u16,
    /// Variant allele fraction in basis points (`300 == 3.00%`).
    pub vaf_bps: u16,
}

impl WitnessEntry {
    /// Builds an entry computing `vaf_bps = floor(ad_alt * 10_000 / dp)` (capped at `10_000`).
    #[must_use]
    pub fn from_depths(site_key: u32, subject: LocalSubjectId, ad_alt: u16, dp: u16) -> Self {
        let vaf = if dp == 0 {
            0
        } else {
            (u32::from(ad_alt) * u32::from(VAF_BPS_SCALE) / u32::from(dp))
                .min(u32::from(VAF_BPS_SCALE))
        };
        Self {
            site_key,
            subject,
            ad_alt,
            dp,
            vaf_bps: u16::try_from(vaf).unwrap_or(VAF_BPS_SCALE),
        }
    }

    /// Returns `true` if `AD_alt >= 2 || VAF >= 3%`.
    #[must_use]
    pub const fn qualifies(&self) -> bool {
        SubthresholdWitness::qualifies(self.ad_alt, self.vaf_bps)
    }

    const fn key(&self) -> (u32, LocalSubjectId) {
        (self.site_key, self.subject)
    }
}

/// Sorted, binary-searchable witness plane.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct WitnessPlane {
    entries: Vec<WitnessEntry>,
}

impl WitnessPlane {
    /// Builds a plane, silently dropping candidates that fail the qualification rule.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for duplicate `(site, subject)` pairs or `vaf_bps > 10_000`.
    pub fn build(candidates: impl IntoIterator<Item = WitnessEntry>) -> Result<Self, CoreError> {
        let mut entries: Vec<WitnessEntry> = Vec::new();
        for entry in candidates {
            if entry.vaf_bps > VAF_BPS_SCALE {
                return Err(codec_err(format!(
                    "witness VAF {} bps > 100%",
                    entry.vaf_bps
                )));
            }
            if entry.qualifies() {
                entries.push(entry);
            }
        }
        entries.sort_by_key(WitnessEntry::key);
        if entries
            .windows(2)
            .any(|w| w.first().map(WitnessEntry::key) == w.get(1).map(WitnessEntry::key))
        {
            return Err(codec_err("duplicate (site, subject) witness"));
        }
        Ok(Self { entries })
    }

    /// Returns all entries in `(site, subject)` order.
    #[must_use]
    pub fn entries(&self) -> &[WitnessEntry] {
        &self.entries
    }

    /// Returns the number of witnesses.
    #[must_use]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Returns `true` if the plane has no witnesses.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// `O(log m)` lookup of one `(site, subject)` witness.
    #[must_use]
    pub fn lookup(&self, site_key: u32, subject: LocalSubjectId) -> Option<&WitnessEntry> {
        self.entries
            .binary_search_by_key(&(site_key, subject), WitnessEntry::key)
            .ok()
            .and_then(|i| self.entries.get(i))
    }

    /// Returns every witness at `site_key` (Bayesian cohort rescue input).
    #[must_use]
    pub fn site_witnesses(&self, site_key: u32) -> &[WitnessEntry] {
        let lo = self.entries.partition_point(|e| e.site_key < site_key);
        let hi = self.entries.partition_point(|e| e.site_key <= site_key);
        self.entries.get(lo..hi).unwrap_or_default()
    }

    /// Looks up several subjects at one site (e.g. `[proband, mother, father]`).
    #[must_use]
    pub fn lookup_many(
        &self,
        site_key: u32,
        subjects: &[LocalSubjectId],
    ) -> Vec<Option<WitnessEntry>> {
        subjects
            .iter()
            .map(|&s| self.lookup(site_key, s).copied())
            .collect()
    }

    /// Serializes `tag | count | entries` with site/subject delta coding.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if the count cannot be framed.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        write_tag(&mut w, WITNESS_TAG);
        write_len(&mut w, self.entries.len(), "witness count")?;
        let mut prev: Option<(u32, u16)> = None;
        for e in &self.entries {
            match prev {
                Some((site, subject)) if site == e.site_key => {
                    w.write_varint_u64(0);
                    w.write_varint_u64(u64::from(e.subject.0 - subject));
                }
                Some((site, _)) => {
                    w.write_varint_u64(u64::from(e.site_key - site));
                    w.write_varint_u64(u64::from(e.subject.0));
                }
                None => {
                    w.write_varint_u64(u64::from(e.site_key));
                    w.write_varint_u64(u64::from(e.subject.0));
                }
            }
            w.write_varint_u64(u64::from(e.ad_alt));
            w.write_varint_u64(u64::from(e.dp));
            w.write_varint_u64(u64::from(e.vaf_bps));
            prev = Some((e.site_key, e.subject.0));
        }
        Ok(w.into_bytes())
    }

    /// Parses a plane written by [`Self::encode_wire`], re-validating every invariant.
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed, unordered, or non-qualifying entries.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(bytes);
        expect_tag(&mut cur, WITNESS_TAG)?;
        let count = read_count(&mut cur, 5, "witness count")?;
        let mut entries = Vec::with_capacity(count);
        let mut prev: Option<(u32, u16)> = None;
        for _ in 0..count {
            let site_gap = read_varint_u32(&mut cur, "witness site gap")?;
            let subject_raw = read_varint_u16(&mut cur, "witness subject")?;
            let (site_key, subject) = match prev {
                None => (site_gap, subject_raw),
                Some((site, subject)) if site_gap == 0 => {
                    if subject_raw == 0 {
                        return Err(codec_err("duplicate witness subject"));
                    }
                    let next = subject
                        .checked_add(subject_raw)
                        .ok_or_else(|| codec_err("witness subject overflow"))?;
                    (site, next)
                }
                Some((site, _)) => {
                    let next = site
                        .checked_add(site_gap)
                        .ok_or_else(|| codec_err("witness site overflow"))?;
                    (next, subject_raw)
                }
            };
            let entry = WitnessEntry {
                site_key,
                subject: LocalSubjectId(subject),
                ad_alt: read_varint_u16(&mut cur, "witness AD_alt")?,
                dp: read_varint_u16(&mut cur, "witness DP")?,
                vaf_bps: read_varint_u16(&mut cur, "witness VAF")?,
            };
            if !entry.qualifies() || entry.vaf_bps > VAF_BPS_SCALE {
                return Err(codec_err("stored witness violates qualification rule"));
            }
            entries.push(entry);
            prev = Some((site_key, subject));
        }
        if !cur.is_eof() {
            return Err(codec_err("trailing bytes after witness plane"));
        }
        Ok(Self { entries })
    }
}
