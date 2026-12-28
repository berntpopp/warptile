//! Haplotype-resolved `bedMethyl` (`5mC` / `5hmC`) region tracks (`FieldId::M5MC` / `FieldId::M5HMC`)
//! with allele-specific methylation (ASM) and cohort epi-outlier queries.

#[path = "analytics_meth_io.rs"]
mod io;

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::{CoreError, FieldId, GlobalSubjectId};

pub use io::parse_bedmethyl;

/// Magic header for binary `.wmeth` haplotype-resolved methylation catalogs.
pub const MAGIC_METH_V1: [u8; 8] = *b"WMTH\x01\x00\x00\x00";
const MAX_MOD_BPS: u16 = 10_000;
const MAD_TO_SIGMA: f64 = 1.482_602_218_505_602;

/// Modified cytosine base tracked in `bedMethyl` inputs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum MethModKind {
    /// 5-methylcytosine (`bedMethyl` code `m`), mapped to [`FieldId::M5MC`].
    M5mC = 0,
    /// 5-hydroxymethylcytosine (`bedMethyl` code `h`), mapped to [`FieldId::M5HMC`].
    M5hmC = 1,
}

impl MethModKind {
    /// Corresponding canonical [`FieldId`].
    #[must_use]
    pub const fn field_id(self) -> FieldId {
        match self {
            Self::M5mC => FieldId::M5MC,
            Self::M5hmC => FieldId::M5HMC,
        }
    }

    /// Parses a `bedMethyl` modified-base code (`m`, `5mC`, `h`, `5hmC`).
    #[must_use]
    pub fn from_bedmethyl_code(code: &str) -> Option<Self> {
        let base = code.trim().trim_end_matches(['+', '-']);
        match base {
            "m" | "5mC" | "5mc" | "m5mc" | "M" => Some(Self::M5mC),
            "h" | "5hmC" | "5hmc" | "m5hmc" | "H" => Some(Self::M5hmC),
            _ => None,
        }
    }

    /// Canonical label for TSV/JSON output.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::M5mC => "5mC",
            Self::M5hmC => "5hmC",
        }
    }

    pub(crate) fn from_u8(v: u8) -> Result<Self, CoreError> {
        match v {
            0 => Ok(Self::M5mC),
            1 => Ok(Self::M5hmC),
            _ => Err(CoreError::Codec(format!("unknown MethModKind tag {v}"))),
        }
    }
}

/// Haplotype assignment for a `bedMethyl` track (`modkit pileup --partition-tag HP`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum HaplotypeTrack {
    /// Combined / unphased reads.
    Unphased = 0,
    /// Paternal/haplotype 1 (`HP1`).
    Hap1 = 1,
    /// Maternal/haplotype 2 (`HP2`).
    Hap2 = 2,
}

impl HaplotypeTrack {
    /// Canonical label.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Unphased => "unphased",
            Self::Hap1 => "hap1",
            Self::Hap2 => "hap2",
        }
    }

    pub(crate) fn from_u8(v: u8) -> Result<Self, CoreError> {
        match v {
            0 => Ok(Self::Unphased),
            1 => Ok(Self::Hap1),
            2 => Ok(Self::Hap2),
            _ => Err(CoreError::Codec(format!("unknown HaplotypeTrack tag {v}"))),
        }
    }
}

/// One `CpG` site methylation measurement (8 bytes in memory).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct MethSite {
    /// 0-based genomic coordinate of the cytosine.
    pub pos_0based: u32,
    /// Valid read coverage (`Nvalid_cov`, saturated at `u16::MAX`).
    pub valid_cov: u16,
    /// Modified base fraction in basis points (`0..=10_000` => `0.00%..=100.00%`).
    pub mod_bps: u16,
}

/// One sample's methylation track for a specific `(mod_kind, haplotype)` combination.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MethSampleTrack {
    pub subject_id: GlobalSubjectId,
    pub sample_name: String,
    pub mod_kind: MethModKind,
    pub haplotype: HaplotypeTrack,
    /// Sorted `CpG` measurements per contig name.
    pub contigs: BTreeMap<String, Vec<MethSite>>,
}

impl MethSampleTrack {
    /// Summarizes covered sites within `[start_0based, end_0based_excl)` on `contig`.
    #[must_use]
    pub fn region_stats(
        &self,
        contig: &str,
        start_0based: u32,
        end_0based_excl: u32,
        min_cov: u16,
    ) -> Option<TrackRegionStats> {
        let sites = self.contigs.get(contig)?;
        let lo = sites.partition_point(|s| s.pos_0based < start_0based);
        let hi = sites.partition_point(|s| s.pos_0based < end_0based_excl);
        let slice = sites.get(lo..hi)?;
        let mut n_sites = 0_u32;
        let mut cov_sum = 0_u64;
        let mut weighted_bps = 0_u64;
        let mut bps_sum = 0_u64;
        for site in slice {
            if site.valid_cov < min_cov {
                continue;
            }
            n_sites = n_sites.saturating_add(1);
            let c = u64::from(site.valid_cov);
            let b = u64::from(site.mod_bps);
            cov_sum = cov_sum.saturating_add(c);
            bps_sum = bps_sum.saturating_add(b);
            weighted_bps = weighted_bps.saturating_add(c.saturating_mul(b));
        }
        if n_sites == 0 {
            return None;
        }
        let mean_cov = u64_to_f64(cov_sum) / f64::from(n_sites);
        let mean_frac = u64_to_f64(bps_sum) / (f64::from(n_sites) * f64::from(MAX_MOD_BPS));
        let weighted_frac = if cov_sum > 0 {
            u64_to_f64(weighted_bps) / (u64_to_f64(cov_sum) * f64::from(MAX_MOD_BPS))
        } else {
            mean_frac
        };
        Some(TrackRegionStats {
            n_sites,
            mean_cov,
            mean_frac,
            weighted_frac,
        })
    }
}

/// Aggregated `CpG` statistics for one track over a genomic region.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TrackRegionStats {
    pub n_sites: u32,
    pub mean_cov: f64,
    pub mean_frac: f64,
    pub weighted_frac: f64,
}

/// Region query summary combining unphased and haplotype-resolved (`HP1`/`HP2`) tracks for one sample.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MethRegionSummary {
    pub region_name: String,
    pub contig: String,
    pub start_0based: u32,
    pub end_0based_excl: u32,
    pub mod_kind: MethModKind,
    pub sample_name: String,
    pub subject_id: GlobalSubjectId,
    pub n_cpg: u32,
    pub mean_cov: f64,
    pub mod_frac: f64,
    pub hap1_frac: Option<f64>,
    pub hap2_frac: Option<f64>,
    pub hap_delta: Option<f64>,
    pub asm_flag: bool,
    pub cohort_z_score: f64,
}

/// Named genomic interval for [`MethCatalog::query_region`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MethRegion {
    pub name: String,
    pub contig: String,
    pub start_0based: u32,
    pub end_0based_excl: u32,
}

/// Query parameters for [`MethCatalog::query_region`].
#[derive(Debug, Clone)]
pub struct MethQueryOptions {
    pub mod_kind: MethModKind,
    pub min_cov: u16,
    pub asm_threshold: f64,
    pub samples: Option<BTreeSet<String>>,
}

impl Default for MethQueryOptions {
    fn default() -> Self {
        Self {
            mod_kind: MethModKind::M5mC,
            min_cov: 5,
            asm_threshold: 0.30,
            samples: None,
        }
    }
}

/// Track key: `(sample_name, mod_kind, haplotype)`.
pub type MethTrackKey = (String, MethModKind, HaplotypeTrack);

/// Persistent haplotype-resolved methylation catalog.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MethCatalog {
    /// Tracks keyed deterministically by `(sample_name, mod_kind, haplotype)`.
    pub tracks: BTreeMap<MethTrackKey, MethSampleTrack>,
}

impl MethCatalog {
    /// Creates an empty methylation catalog.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of stored `(sample, mod_kind, haplotype)` tracks.
    #[must_use]
    pub fn len(&self) -> usize {
        self.tracks.len()
    }

    /// Returns `true` if the catalog has no tracks.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.tracks.is_empty()
    }

    /// Total `CpG` observations stored across all tracks.
    #[must_use]
    pub fn total_sites(&self) -> usize {
        self.tracks
            .values()
            .flat_map(|t| t.contigs.values())
            .map(Vec::len)
            .sum()
    }

    /// Inserts or merges a track into the catalog, keeping `CpG` positions sorted and deduplicated.
    pub fn upsert_track(&mut self, incoming: MethSampleTrack) {
        let key = (
            incoming.sample_name.clone(),
            incoming.mod_kind,
            incoming.haplotype,
        );
        if let Some(existing) = self.tracks.get_mut(&key) {
            existing.subject_id = incoming.subject_id;
            for (contig, sites) in incoming.contigs {
                let entry = existing.contigs.entry(contig).or_default();
                entry.extend(sites);
                entry.sort_unstable_by_key(|s| s.pos_0based);
                entry.dedup_by_key(|s| s.pos_0based);
            }
        } else {
            self.tracks.insert(key, incoming);
        }
    }

    /// Merges all tracks from `other` into `self`.
    pub fn merge(&mut self, other: Self) {
        for track in other.tracks.into_values() {
            self.upsert_track(track);
        }
    }

    /// Queries one genomic region across samples, computing haplotype ASM and cohort epi-outlier Z-scores.
    #[must_use]
    pub fn query_region(
        &self,
        region: &MethRegion,
        opts: &MethQueryOptions,
    ) -> Vec<MethRegionSummary> {
        let raw_rows = self.collect_region_rows(region, opts);
        let (median, scale) = cohort_median_scale(&raw_rows);
        let mut out = Vec::new();
        for row in raw_rows {
            if opts
                .samples
                .as_ref()
                .is_some_and(|set| !set.contains(&row.sample_name))
            {
                continue;
            }
            let hap_delta = row.hap1_frac.zip(row.hap2_frac).map(|(a, b)| (a - b).abs());
            let asm_flag = hap_delta.is_some_and(|d| d >= opts.asm_threshold);
            let cohort_z_score = (row.mod_frac - median) / scale;
            out.push(MethRegionSummary {
                region_name: region.name.clone(),
                contig: region.contig.clone(),
                start_0based: region.start_0based,
                end_0based_excl: region.end_0based_excl,
                mod_kind: opts.mod_kind,
                sample_name: row.sample_name,
                subject_id: row.subject_id,
                n_cpg: row.n_cpg,
                mean_cov: row.mean_cov,
                mod_frac: row.mod_frac,
                hap1_frac: row.hap1_frac,
                hap2_frac: row.hap2_frac,
                hap_delta,
                asm_flag,
                cohort_z_score,
            });
        }
        out
    }

    fn collect_region_rows(&self, region: &MethRegion, opts: &MethQueryOptions) -> Vec<RawMethRow> {
        let mut by_sample: BTreeMap<&str, (GlobalSubjectId, [Option<TrackRegionStats>; 3])> =
            BTreeMap::new();
        for track in self.tracks.values() {
            if track.mod_kind != opts.mod_kind {
                continue;
            }
            let Some(stats) = track.region_stats(
                &region.contig,
                region.start_0based,
                region.end_0based_excl,
                opts.min_cov,
            ) else {
                continue;
            };
            let entry = by_sample
                .entry(track.sample_name.as_str())
                .or_insert((track.subject_id, [None; 3]));
            let slot = usize::from(track.haplotype as u8);
            if let Some(dst) = entry.1.get_mut(slot) {
                *dst = Some(stats);
            }
        }
        let mut rows = Vec::with_capacity(by_sample.len());
        for (sample, (subject_id, [unphased, hap1, hap2])) in by_sample {
            let (n_cpg, mean_cov, mod_frac) = if let Some(u) = unphased {
                (u.n_sites, u.mean_cov, u.weighted_frac)
            } else if let (Some(h1), Some(h2)) = (hap1, hap2) {
                (
                    h1.n_sites.max(h2.n_sites),
                    h1.mean_cov + h2.mean_cov,
                    f64::midpoint(h1.weighted_frac, h2.weighted_frac),
                )
            } else if let Some(h) = hap1.or(hap2) {
                (h.n_sites, h.mean_cov, h.weighted_frac)
            } else {
                continue;
            };
            rows.push(RawMethRow {
                sample_name: sample.to_owned(),
                subject_id,
                n_cpg,
                mean_cov,
                mod_frac,
                hap1_frac: hap1.map(|s| s.weighted_frac),
                hap2_frac: hap2.map(|s| s.weighted_frac),
            });
        }
        rows
    }
}

struct RawMethRow {
    sample_name: String,
    subject_id: GlobalSubjectId,
    n_cpg: u32,
    mean_cov: f64,
    mod_frac: f64,
    hap1_frac: Option<f64>,
    hap2_frac: Option<f64>,
}

fn cohort_median_scale(rows: &[RawMethRow]) -> (f64, f64) {
    let mut all_fracs: Vec<f64> = rows.iter().map(|r| r.mod_frac).collect();
    all_fracs.sort_by(f64::total_cmp);
    let median = sorted_median_f64(&all_fracs);
    let mut devs: Vec<f64> = all_fracs.iter().map(|v| (v - median).abs()).collect();
    devs.sort_by(f64::total_cmp);
    let mad = sorted_median_f64(&devs);
    let mean = if all_fracs.is_empty() {
        0.0
    } else {
        all_fracs.iter().sum::<f64>() / u32_to_f64_len(all_fracs.len())
    };
    let std = if all_fracs.is_empty() {
        0.0
    } else {
        let var = all_fracs.iter().map(|v| (v - mean).powi(2)).sum::<f64>()
            / u32_to_f64_len(all_fracs.len());
        var.sqrt()
    };
    let scale = if MAD_TO_SIGMA * mad > 1e-4 {
        MAD_TO_SIGMA * mad
    } else if std > 1e-4 {
        std
    } else {
        0.05
    };
    (median, scale)
}

fn sorted_median_f64(sorted: &[f64]) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return 0.0;
    }
    let mid = n / 2;
    if n.is_multiple_of(2) {
        let a = sorted.get(mid.saturating_sub(1)).copied().unwrap_or(0.0);
        let b = sorted.get(mid).copied().unwrap_or(0.0);
        f64::midpoint(a, b)
    } else {
        sorted.get(mid).copied().unwrap_or(0.0)
    }
}

fn u64_to_f64(value: u64) -> f64 {
    let hi = u32::try_from(value >> 32).unwrap_or(0);
    let lo = u32::try_from(value & 0xFFFF_FFFF).unwrap_or(0);
    f64::from(hi).mul_add(4_294_967_296.0, f64::from(lo))
}

fn u32_to_f64_len(n: usize) -> f64 {
    f64::from(u32::try_from(n).unwrap_or(u32::MAX))
}
