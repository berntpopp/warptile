//! Haplotype-resolved `bedMethyl` (`5mC` / `5hmC`) region tracks (`FieldId::M5MC` / `FieldId::M5HMC`)
//! with shared-CpG Fisher exact ASM tests and sex-stratified cohort epi-outlier queries.

#[path = "analytics_meth_assoc.rs"]
mod assoc;
#[path = "analytics_meth_bed.rs"]
mod bed;
#[path = "analytics_meth_io.rs"]
mod io;
#[path = "analytics_meth_stats.rs"]
mod stats;

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::{CoreError, FieldId, GlobalSubjectId};

pub use assoc::{
    MethAssocOptions, MethAssocReport, MethAssocRow, MethAssocScale, MethSubjectCounts,
    compute_lambda_gc, fwl_ols_hc3, run_meth_assoc,
};
pub use bed::{
    BedMethylParseOptions, ParsedMethSite, ParsedMethTrack, parse_bedmethyl,
    parse_bedmethyl_exact_reader, parse_bedmethyl_reader, parse_bedmethyl_reader_with_options,
    parse_bedmethyl_with_options,
};
use stats::{cohort_median_scale, is_chrx_contig, shared_cpg_asm, u64_to_f64};

/// Magic header for multi-chunk binary `.wmeth` haplotype-resolved methylation catalogs.
pub const MAGIC_METH_V1: [u8; 8] = *b"WMTH\x01\x00\x00\x00";
const MAX_MOD_BPS: u16 = 10_000;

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

    /// Parses a `bedMethyl` modified-base code (`m`, `m,CG,0`, `5mC`, `h`, `h,CG,0`, `5hmC`).
    ///
    /// Rejects non-CpG sequence contexts (`CHH`, `CHG`, `C`, etc.) when a context field is present.
    #[must_use]
    pub fn from_bedmethyl_code(code: &str) -> Option<Self> {
        let mut parts = code.trim().split(',');
        let head = parts.next().unwrap_or_default();
        if let Some(ctx) = parts.next() {
            let ctx_clean = ctx.trim();
            if !ctx_clean.is_empty()
                && !ctx_clean.eq_ignore_ascii_case("CG")
                && !ctx_clean.eq_ignore_ascii_case("CpG")
            {
                return None;
            }
        }
        let base = head.trim().trim_end_matches(['+', '-']);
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
    /// Combined all-reads track (legacy wire tag `0` / `unphased`).
    Unphased = 0,
    /// Paternal/haplotype 1 (`HP1`).
    Hap1 = 1,
    /// Maternal/haplotype 2 (`HP2`).
    Hap2 = 2,
    /// Reads lacking an `HP` tag (`modkit --partition-tag HP` ungrouped; disjoint from `HP1`/`HP2`).
    Unassigned = 3,
}

impl HaplotypeTrack {
    /// Canonical label.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Unphased => "combined",
            Self::Hap1 => "hap1",
            Self::Hap2 => "hap2",
            Self::Unassigned => "unassigned",
        }
    }

    pub(crate) fn from_u8(v: u8) -> Result<Self, CoreError> {
        match v {
            0 => Ok(Self::Unphased),
            1 => Ok(Self::Hap1),
            2 => Ok(Self::Hap2),
            3 => Ok(Self::Unassigned),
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
    /// Sample name (cleared to empty string in persisted `.wmeth` shards; hydrated on query).
    pub sample_name: String,
    pub mod_kind: MethModKind,
    pub haplotype: HaplotypeTrack,
    /// Sorted `CpG` measurements per contig name.
    pub contigs: BTreeMap<String, Vec<MethSite>>,
}

impl MethSampleTrack {
    /// Slice of sites within `[start_0based, end_0based_excl)` on `contig`.
    #[must_use]
    pub fn region_slice(
        &self,
        contig: &str,
        start_0based: u32,
        end_0based_excl: u32,
    ) -> &[MethSite] {
        let Some(sites) = self.contigs.get(contig) else {
            return &[];
        };
        let lo = sites.partition_point(|s| s.pos_0based < start_0based);
        let hi = sites.partition_point(|s| s.pos_0based < end_0based_excl);
        sites.get(lo..hi).unwrap_or_default()
    }

    /// Summarizes covered sites within `[start_0based, end_0based_excl)` on `contig`.
    #[must_use]
    pub fn region_stats(
        &self,
        contig: &str,
        start_0based: u32,
        end_0based_excl: u32,
        min_cov: u16,
    ) -> Option<TrackRegionStats> {
        let slice = self.region_slice(contig, start_0based, end_0based_excl);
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
    pub asm_shared_cpg: u32,
    pub asm_p_value: Option<f64>,
    pub asm_flag: bool,
    /// Cohort epi-outlier Z-score (`None` if cohort has fewer than `min_cohort_size` samples).
    pub cohort_z_score: Option<f64>,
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
    /// Minimum shared `CpG` sites covered on both `HP1` and `HP2` required to flag ASM.
    pub min_asm_cpg: u32,
    /// Minimum summed reads per haplotype across shared `CpG`s required to flag ASM.
    pub min_asm_reads: u64,
    /// Maximum two-sided Fisher exact p-value required to flag ASM.
    pub asm_max_p: f64,
    /// Minimum cohort size (within sex group on `chrX`) to report `cohort_z_score`.
    pub min_cohort_size: usize,
    pub samples: Option<BTreeSet<String>>,
    /// If set, excludes erased/inactive subjects from cohort stats and output.
    pub live_subjects: Option<BTreeSet<GlobalSubjectId>>,
    /// Optional subject sex bucket (`0` = unknown, `1` = 1-X/XY, `2` = 2-X/XX) for sex-matched
    /// `chrX` epi-outlier Z-scores.
    pub subject_sex_bucket: Option<BTreeMap<GlobalSubjectId, u8>>,
}

impl Default for MethQueryOptions {
    fn default() -> Self {
        Self {
            mod_kind: MethModKind::M5mC,
            min_cov: 5,
            asm_threshold: 0.30,
            min_asm_cpg: 3,
            min_asm_reads: 10,
            asm_max_p: 0.01,
            min_cohort_size: 4,
            samples: None,
            live_subjects: None,
            subject_sex_bucket: None,
        }
    }
}

/// Track key: `(subject_id, mod_kind, haplotype)`.
pub type MethTrackKey = (GlobalSubjectId, MethModKind, HaplotypeTrack);

/// Persistent haplotype-resolved methylation catalog.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MethCatalog {
    /// Tracks keyed deterministically by `(subject_id, mod_kind, haplotype)`.
    pub tracks: BTreeMap<MethTrackKey, MethSampleTrack>,
}

impl MethCatalog {
    /// Creates an empty methylation catalog.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of stored `(subject, mod_kind, haplotype)` tracks.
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

    /// Clears `sample_name` from all tracks before persisting so zero patient names touch disk.
    pub fn strip_sample_names(&mut self) {
        for track in self.tracks.values_mut() {
            track.sample_name.clear();
        }
    }

    /// Populates `sample_name` on all tracks via `resolve(subject_id)`.
    pub fn hydrate_sample_names(&mut self, resolve: impl Fn(GlobalSubjectId) -> Option<String>) {
        for track in self.tracks.values_mut() {
            if let Some(name) = resolve(track.subject_id) {
                track.sample_name = name;
            }
        }
    }

    /// Retains only tracks belonging to subjects where `keep(subject_id)` returns `true`.
    pub fn retain_subjects_where(&mut self, keep: impl Fn(GlobalSubjectId) -> bool) -> bool {
        let before = self.tracks.len();
        self.tracks.retain(|(sid, _, _), _| keep(*sid));
        self.tracks.len() != before
    }

    /// Retains only tracks belonging to subjects in `keep`. Returns `true` if any were removed.
    pub fn retain_subjects(&mut self, keep: &BTreeSet<GlobalSubjectId>) -> bool {
        self.retain_subjects_where(|sid| keep.contains(&sid))
    }

    /// Inserts or replaces per-contig sites for a track (A-M9: re-ingesting a contig replaces
    /// stale sites on that contig rather than keeping deleted/old coordinates).
    pub fn upsert_track(&mut self, incoming: MethSampleTrack) {
        let key = (incoming.subject_id, incoming.mod_kind, incoming.haplotype);
        if let Some(existing) = self.tracks.get_mut(&key) {
            if !incoming.sample_name.is_empty() {
                existing.sample_name = incoming.sample_name;
            }
            for (contig, sites) in incoming.contigs {
                existing.contigs.insert(contig, sites);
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

    /// Queries one genomic region across samples, computing shared-CpG Fisher ASM and
    /// sex-stratified (on `chrX`) cohort epi-outlier Z-scores.
    #[must_use]
    pub fn query_region(
        &self,
        region: &MethRegion,
        opts: &MethQueryOptions,
    ) -> Vec<MethRegionSummary> {
        let raw_rows = self.collect_region_rows(region, opts);
        let on_x = is_chrx_contig(&region.contig);
        let mut by_group: BTreeMap<u8, Vec<f64>> = BTreeMap::new();
        for row in &raw_rows {
            let group = if on_x {
                opts.subject_sex_bucket
                    .as_ref()
                    .and_then(|m| m.get(&row.subject_id).copied())
                    .unwrap_or(0)
            } else {
                0
            };
            by_group.entry(group).or_default().push(row.mod_frac);
        }
        let group_stats: BTreeMap<u8, Option<(f64, f64)>> = by_group
            .into_iter()
            .map(|(g, vals)| (g, cohort_median_scale(&vals, opts.min_cohort_size)))
            .collect();

        let mut out = Vec::new();
        for row in raw_rows {
            if opts
                .samples
                .as_ref()
                .is_some_and(|set| !set.contains(&row.sample_name))
            {
                continue;
            }
            let group = if on_x {
                opts.subject_sex_bucket
                    .as_ref()
                    .and_then(|m| m.get(&row.subject_id).copied())
                    .unwrap_or(0)
            } else {
                0
            };
            let cohort_z_score = group_stats
                .get(&group)
                .copied()
                .flatten()
                .map(|(median, scale)| (row.mod_frac - median) / scale);
            let asm_flag = row.asm_shared_cpg >= opts.min_asm_cpg
                && row.asm_hp1_reads >= opts.min_asm_reads
                && row.asm_hp2_reads >= opts.min_asm_reads
                && row.hap_delta.is_some_and(|d| d >= opts.asm_threshold)
                && row.asm_p_value.is_some_and(|p| p <= opts.asm_max_p);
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
                hap_delta: row.hap_delta,
                asm_shared_cpg: row.asm_shared_cpg,
                asm_p_value: row.asm_p_value,
                asm_flag,
                cohort_z_score,
            });
        }
        out
    }

    fn collect_region_rows(&self, region: &MethRegion, opts: &MethQueryOptions) -> Vec<RawMethRow> {
        let mut by_sub: BTreeMap<GlobalSubjectId, [Option<&MethSampleTrack>; 4]> = BTreeMap::new();
        for track in self.tracks.values() {
            if track.mod_kind != opts.mod_kind
                || opts
                    .live_subjects
                    .as_ref()
                    .is_some_and(|live| !live.contains(&track.subject_id))
            {
                continue;
            }
            let entry = by_sub.entry(track.subject_id).or_insert([None; 4]);
            let slot = usize::from(track.haplotype as u8);
            if let Some(dst) = entry.get_mut(slot) {
                *dst = Some(track);
            }
        }
        let mut rows = Vec::with_capacity(by_sub.len());
        for (subject_id, [t_combined, t_hap1, t_hap2, t_unassigned]) in by_sub {
            let sample_name = t_combined
                .or(t_hap1)
                .or(t_hap2)
                .or(t_unassigned)
                .map(|t| t.sample_name.clone())
                .unwrap_or_default();
            let stats_of = |t: Option<&MethSampleTrack>| {
                t.and_then(|tr| {
                    tr.region_stats(
                        &region.contig,
                        region.start_0based,
                        region.end_0based_excl,
                        opts.min_cov,
                    )
                })
            };
            let c_stats = stats_of(t_combined);
            let h1_stats = stats_of(t_hap1);
            let h2_stats = stats_of(t_hap2);
            let ua_stats = stats_of(t_unassigned);
            let (n_cpg, mean_cov, mod_frac) = if let Some(c) = c_stats {
                (c.n_sites, c.mean_cov, c.weighted_frac)
            } else {
                // Pool coverage-weighted across disjoint partitions (`hap1`, `hap2`, `unassigned`).
                let parts: Vec<TrackRegionStats> = [h1_stats, h2_stats, ua_stats]
                    .into_iter()
                    .flatten()
                    .collect();
                if parts.is_empty() {
                    continue;
                }
                let max_sites = parts.iter().map(|p| p.n_sites).max().unwrap_or(0);
                let total_cov: f64 = parts
                    .iter()
                    .map(|p| p.mean_cov * f64::from(p.n_sites))
                    .sum();
                let weighted_mod: f64 = parts
                    .iter()
                    .map(|p| p.weighted_frac * p.mean_cov * f64::from(p.n_sites))
                    .sum();
                let mean_c = if max_sites > 0 {
                    total_cov / f64::from(max_sites)
                } else {
                    0.0
                };
                let frac = if total_cov > 0.0 {
                    weighted_mod / total_cov
                } else {
                    0.0
                };
                (max_sites, mean_c, frac)
            };
            // A-H11: compute ASM strictly on shared CpGs covered on both HP1 and HP2.
            let asm = match (t_hap1, t_hap2) {
                (Some(t1), Some(t2)) => shared_cpg_asm(
                    t1.region_slice(&region.contig, region.start_0based, region.end_0based_excl),
                    t2.region_slice(&region.contig, region.start_0based, region.end_0based_excl),
                    opts.min_cov,
                ),
                _ => None,
            };
            rows.push(RawMethRow {
                sample_name,
                subject_id,
                n_cpg,
                mean_cov,
                mod_frac,
                hap1_frac: asm
                    .map(|a| a.hp1_frac)
                    .or_else(|| h1_stats.map(|s| s.weighted_frac)),
                hap2_frac: asm
                    .map(|a| a.hp2_frac)
                    .or_else(|| h2_stats.map(|s| s.weighted_frac)),
                hap_delta: asm.map(|a| (a.hp1_frac - a.hp2_frac).abs()),
                asm_shared_cpg: asm.map_or(0, |a| a.shared_cpg),
                asm_hp1_reads: asm.map_or(0, |a| a.n1),
                asm_hp2_reads: asm.map_or(0, |a| a.n2),
                asm_p_value: asm.map(|a| a.p_value),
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
    hap_delta: Option<f64>,
    asm_shared_cpg: u32,
    asm_hp1_reads: u64,
    asm_hp2_reads: u64,
    asm_p_value: Option<f64>,
}
