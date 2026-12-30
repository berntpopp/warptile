//! Deterministic ingest-time reciprocal-overlap cohort SV clustering (`--sv-cluster-ro`, `#87.2`).
//!
//! Performs a fast fixed-column pre-scan across one or more `VCF`/`BGZF`/`BCF` files (skipping
//! `FORMAT`/sample columns), clusters symbolic interval SVs (`<DEL>`, `<DUP>`, `<CNV>`, `<INV>`)
//! per `(contig, SVTYPE)` using sorted single-pass reciprocal overlap
//! (`overlap / max(len_a, len_b) >= threshold`), and produces a deterministic [`SvClusterMap`]
//! that maps each member SV to its cluster's canonical `(pos, end)` representative before
//! capsule/tile emission.

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use warptile_core::{ContigId, CoreError, SvClaim};

use super::region::IngestRegion;
use super::source::{LineBatch, NumberedLine};
use super::source_open::{is_stdin_path, open_path_with_regions};
use super::sv::{SymbolicSvInput, is_symbolic_sv_alt};
use crate::contig::ContigRegistry;

/// Normalized key identifying a raw symbolic interval SV call before clustering.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct SvClusterKey {
    contig: ContigId,
    pos_0based: u32,
    end_1based: u32,
    svtype_family: String,
    alt_str: String,
}

/// Canonical cluster representative substituted for member SVs during ingest.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ClusterCanonical {
    /// Representative 0-based `POS`.
    pub pos_0based: u32,
    /// Representative `REF` bases.
    pub ref_bases: Vec<u8>,
    /// Representative symbolic `ALT` token (e.g. `<DEL>`).
    pub alt_str: String,
    /// Representative 1-based `INFO/END`.
    pub info_end: Option<u32>,
    /// Representative signed `INFO/SVLEN`.
    pub info_svlen: Option<i32>,
    /// Representative uppercased `SVTYPE`.
    pub info_svtype: String,
    /// Representative `INFO/SVCLAIM`, if declared.
    pub info_svclaim: Option<SvClaim>,
}

/// One unique raw symbolic interval SV observed during pre-scan.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawSvSite {
    /// Contig identifier.
    pub contig: ContigId,
    /// 0-based `POS`.
    pub pos_0based: u32,
    /// 1-based `END` (strictly `> pos_0based + 1`).
    pub end_1based: u32,
    /// `REF` bases (uppercased).
    pub ref_bases: Vec<u8>,
    /// Symbolic `ALT` token (e.g. `<DEL>`, `<DUP>`).
    pub alt_str: String,
    /// Raw `INFO/END` if present.
    pub info_end: Option<u32>,
    /// Raw signed `INFO/SVLEN` if present.
    pub info_svlen: Option<i32>,
    /// Uppercased `SVTYPE` (e.g. `DEL`, `DUP`, `CNV`, `INV`).
    pub svtype_upper: String,
    /// Optional `INFO/SVCLAIM`.
    pub info_svclaim: Option<SvClaim>,
}

/// Deterministic reciprocal-overlap SV cluster lookup table used during ingest.
#[derive(Debug, Clone, Default)]
pub struct SvClusterMap {
    threshold: f64,
    remaps: HashMap<SvClusterKey, ClusterCanonical>,
    raw_sites_seen: usize,
    clusters_formed: usize,
}

impl SvClusterMap {
    /// Reciprocal-overlap threshold in `(0.0, 1.0]` used to build this map.
    #[must_use]
    pub const fn threshold(&self) -> f64 {
        self.threshold
    }

    /// Number of unique raw symbolic interval SV sites seen during pre-scan.
    #[must_use]
    pub const fn raw_sites_seen(&self) -> usize {
        self.raw_sites_seen
    }

    /// Number of canonical SV clusters formed.
    #[must_use]
    pub const fn clusters_formed(&self) -> usize {
        self.clusters_formed
    }

    /// Number of non-representative raw SV sites remapped onto a cluster representative.
    #[must_use]
    pub fn remapped_sites(&self) -> usize {
        self.remaps.len()
    }

    /// Looks up the canonical cluster representative for `sv`, returning `None` if `sv` is
    /// already canonical or not a clustered interval SV.
    #[must_use]
    pub fn lookup(&self, sv: &SymbolicSvInput<'_>) -> Option<&ClusterCanonical> {
        let svtype_upper = resolve_svtype_upper(sv.alt_str, sv.info_svtype);
        let end_1based =
            symbolic_interval_end_1based(sv.pos_0based, sv.info_end, sv.info_svlen, &svtype_upper)?;
        let key = SvClusterKey {
            contig: sv.contig,
            pos_0based: sv.pos_0based,
            end_1based,
            svtype_family: svtype_family(&svtype_upper).to_owned(),
            alt_str: sv.alt_str.to_owned(),
        };
        self.remaps.get(&key)
    }
}

/// Validates a `--sv-cluster-ro` threshold (`0.0 < ro <= 1.0`).
///
/// # Errors
/// Returns [`CoreError::Codec`] if `ro` is non-finite or outside `(0.0, 1.0]`.
pub fn validate_sv_cluster_ro(ro: f64) -> Result<f64, CoreError> {
    if !ro.is_finite() || ro <= 0.0 || ro > 1.0 {
        return Err(CoreError::Codec(format!(
            "--sv-cluster-ro must be in (0.0, 1.0], got {ro}"
        )));
    }
    Ok(ro)
}

/// Computes reciprocal overlap `overlap / max(len_a, len_b)` for half-open intervals
/// `[start_a, end_a)` and `[start_b, end_b)`.
#[must_use]
pub fn reciprocal_overlap(start_a: u32, end_a: u32, start_b: u32, end_b: u32) -> f64 {
    let len_a = end_a.saturating_sub(start_a);
    let len_b = end_b.saturating_sub(start_b);
    let max_len = len_a.max(len_b);
    if max_len == 0 {
        return 0.0;
    }
    let ov_start = start_a.max(start_b);
    let ov_end = end_a.min(end_b);
    let overlap = ov_end.saturating_sub(ov_start);
    f64::from(overlap) / f64::from(max_len)
}

/// Deterministically clusters `sites` per `(contig, svtype_family)` using sorted single-pass
/// reciprocal overlap (`RO(site, rep) >= threshold`).
///
/// # Errors
/// Returns [`CoreError::Codec`] if `threshold` is outside `(0.0, 1.0]`.
pub fn cluster_sv_sites(sites: Vec<RawSvSite>, threshold: f64) -> Result<SvClusterMap, CoreError> {
    let threshold = validate_sv_cluster_ro(threshold)?;
    let mut grouped: BTreeMap<(ContigId, String), Vec<RawSvSite>> = BTreeMap::new();
    for site in sites {
        let fam = svtype_family(&site.svtype_upper).to_owned();
        grouped.entry((site.contig, fam)).or_default().push(site);
    }

    let mut remaps = HashMap::new();
    let mut raw_sites_seen = 0_usize;
    let mut clusters_formed = 0_usize;

    for ((contig, fam), mut group) in grouped {
        group.sort_by(|a, b| {
            a.pos_0based
                .cmp(&b.pos_0based)
                .then_with(|| a.end_1based.cmp(&b.end_1based))
                .then_with(|| a.alt_str.cmp(&b.alt_str))
        });
        group.dedup_by(|a, b| {
            a.pos_0based == b.pos_0based && a.end_1based == b.end_1based && a.alt_str == b.alt_str
        });
        raw_sites_seen = raw_sites_seen.saturating_add(group.len());

        let mut active: Vec<RawSvSite> = Vec::new();
        for cur in group {
            let cur_start = cur.pos_0based;
            let cur_end = cur.end_1based;
            // Sorted by start: clusters ending at or before cur_start can never overlap again.
            active.retain(|rep| rep.end_1based > cur_start);

            let mut best_idx: Option<usize> = None;
            let mut best_ro = 0.0_f64;
            for (idx, rep) in active.iter().enumerate() {
                let ro = reciprocal_overlap(rep.pos_0based, rep.end_1based, cur_start, cur_end);
                if ro >= threshold && ro > best_ro {
                    best_ro = ro;
                    best_idx = Some(idx);
                }
            }

            if let Some(idx) = best_idx
                && let Some(rep) = active.get(idx)
            {
                let key = SvClusterKey {
                    contig,
                    pos_0based: cur.pos_0based,
                    end_1based: cur.end_1based,
                    svtype_family: fam.clone(),
                    alt_str: cur.alt_str,
                };
                remaps.insert(
                    key,
                    ClusterCanonical {
                        pos_0based: rep.pos_0based,
                        ref_bases: rep.ref_bases.clone(),
                        alt_str: rep.alt_str.clone(),
                        info_end: rep.info_end,
                        info_svlen: rep.info_svlen,
                        info_svtype: rep.svtype_upper.clone(),
                        info_svclaim: rep.info_svclaim,
                    },
                );
            } else {
                active.push(cur);
                clusters_formed = clusters_formed.saturating_add(1);
            }
        }
    }

    Ok(SvClusterMap {
        threshold,
        remaps,
        raw_sites_seen,
        clusters_formed,
    })
}

/// Scans the fixed columns (`CHROM..INFO`) of `paths` (`VCF`/`BGZF`/`BCF`) and builds a
/// deterministic [`SvClusterMap`] for `--sv-cluster-ro`.
///
/// # Errors
/// Returns [`CoreError::Codec`] for invalid `threshold`, stdin input, or malformed headers/lines,
/// and [`CoreError::Storage`] on I/O errors.
pub fn build_sv_cluster_map(
    paths: &[&Path],
    regions: &[IngestRegion],
    contigs: &mut ContigRegistry,
    threshold: f64,
) -> Result<SvClusterMap, CoreError> {
    let threshold = validate_sv_cluster_ro(threshold)?;
    let mut sites = Vec::new();
    let mut batch = LineBatch::default();

    for path in paths {
        if is_stdin_path(path) {
            return Err(CoreError::Codec(
                "--sv-cluster-ro requires seekable file input(s), not stdin (`-`)".to_owned(),
            ));
        }
        let mut src = open_path_with_regions(path, regions)?;
        while src.next_batch(&mut batch)? {
            batch.with_lines(|lines| {
                collect_batch_sv_sites(lines, contigs, &mut sites);
                Ok(())
            })?;
        }
    }

    cluster_sv_sites(sites, threshold)
}

fn collect_batch_sv_sites(
    lines: &[NumberedLine<'_>],
    contigs: &mut ContigRegistry,
    out: &mut Vec<RawSvSite>,
) {
    for line in lines {
        let mut cols = line.text.split('\t');
        let (Some(chrom), Some(pos_s), Some(_id), Some(ref_s), Some(alt_s)) = (
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
        ) else {
            continue;
        };
        if !alt_s.contains('<') {
            continue;
        }
        let (Some(_qual), Some(_filter), Some(info_s)) = (cols.next(), cols.next(), cols.next())
        else {
            continue;
        };
        let Ok(pos_1based) = pos_s.parse::<u32>() else {
            continue;
        };
        let Some(pos_0based) = pos_1based.checked_sub(1) else {
            continue;
        };

        let (info_end, info_svlen_all, info_svtype, info_svclaim) = parse_sv_info(info_s);
        let Ok(contig) = contigs.register(chrom) else {
            continue;
        };
        let ref_bases = ref_s.as_bytes().to_ascii_uppercase();

        for (alt_idx, alt_tok) in alt_s.split(',').enumerate() {
            if !is_symbolic_sv_alt(alt_tok) {
                continue;
            }
            let svtype_upper = resolve_svtype_upper(alt_tok, info_svtype);
            let info_svlen = info_svlen_all
                .get(alt_idx)
                .copied()
                .flatten()
                .or_else(|| info_svlen_all.first().copied().flatten());
            let Some(end_1based) =
                symbolic_interval_end_1based(pos_0based, info_end, info_svlen, &svtype_upper)
            else {
                continue;
            };
            out.push(RawSvSite {
                contig,
                pos_0based,
                end_1based,
                ref_bases: ref_bases.clone(),
                alt_str: alt_tok.to_owned(),
                info_end: Some(end_1based),
                info_svlen,
                svtype_upper,
                info_svclaim,
            });
        }
    }
}

type ParsedSvInfo<'a> = (
    Option<u32>,
    Vec<Option<i32>>,
    Option<&'a str>,
    Option<SvClaim>,
);

fn parse_sv_info(info: &str) -> ParsedSvInfo<'_> {
    let mut info_end = None;
    let mut info_svlen = Vec::new();
    let mut info_svtype = None;
    let mut info_svclaim = None;
    if info.is_empty() || info == "." {
        return (info_end, info_svlen, info_svtype, info_svclaim);
    }
    for entry in info.split(';') {
        let Some((k, v)) = entry.split_once('=') else {
            continue;
        };
        match k {
            "END" => info_end = v.parse::<u32>().ok(),
            "SVTYPE" if !v.is_empty() => info_svtype = Some(v),
            "SVLEN" => {
                info_svlen = v.split(',').map(|tok| tok.parse::<i32>().ok()).collect();
            }
            "SVCLAIM" => {
                info_svclaim = match v {
                    "D" => Some(SvClaim::Abundance),
                    "J" => Some(SvClaim::Junction),
                    "DJ" | "JD" => Some(SvClaim::AbundanceAndJunction),
                    _ => None,
                };
            }
            _ => {}
        }
    }
    (info_end, info_svlen, info_svtype, info_svclaim)
}

fn resolve_svtype_upper(alt_str: &str, info_svtype: Option<&str>) -> String {
    let raw_sym = alt_str
        .strip_prefix('<')
        .and_then(|s| s.strip_suffix('>'))
        .unwrap_or("");
    if !raw_sym.is_empty() {
        let upper = raw_sym.to_ascii_uppercase();
        if upper.starts_with("DEL")
            || upper.starts_with("DUP")
            || upper.starts_with("INV")
            || upper.starts_with("INS")
            || upper.starts_with("BND")
            || upper.starts_with("CNV")
        {
            return upper;
        }
    }
    info_svtype
        .filter(|s| !s.is_empty())
        .unwrap_or(raw_sym)
        .to_ascii_uppercase()
}

fn svtype_family(svtype_upper: &str) -> &str {
    if svtype_upper.starts_with("DEL") {
        "DEL"
    } else if svtype_upper.starts_with("DUP") {
        "DUP"
    } else if svtype_upper.starts_with("CNV") {
        "CNV"
    } else if svtype_upper.starts_with("INV") {
        "INV"
    } else {
        svtype_upper
    }
}

pub(super) fn symbolic_interval_end_1based(
    pos_0based: u32,
    info_end: Option<u32>,
    info_svlen: Option<i32>,
    svtype_upper: &str,
) -> Option<u32> {
    if svtype_upper.starts_with("INS") || svtype_upper.starts_with("BND") {
        return None;
    }
    let start_1based = pos_0based.saturating_add(1);
    if let Some(end) = info_end
        && end > start_1based
    {
        return Some(end);
    }
    if let Some(len) = info_svlen
        && len != 0
    {
        return Some(start_1based.saturating_add(len.unsigned_abs()));
    }
    None
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn del_site(contig: u16, pos: u32, end: u32) -> RawSvSite {
        RawSvSite {
            contig: ContigId(contig),
            pos_0based: pos,
            end_1based: end,
            ref_bases: b"N".to_vec(),
            alt_str: "<DEL>".to_owned(),
            info_end: Some(end),
            info_svlen: Some(-i32::try_from(end.saturating_sub(pos + 1)).unwrap()),
            svtype_upper: "DEL".to_owned(),
            info_svclaim: None,
        }
    }

    #[test]
    fn clusters_reciprocal_overlap_and_separates_low_ro_or_type() {
        let mut dup = del_site(0, 10_000, 20_000);
        dup.alt_str = "<DUP>".to_owned();
        dup.svtype_upper = "DUP".to_owned();
        dup.info_svlen = Some(9_999);

        let sites = vec![
            del_site(0, 10_000, 20_000), // rep
            del_site(0, 10_500, 19_500), // 90% RO -> merges into rep
            del_site(0, 11_000, 21_000), // 81.8% RO -> merges into rep
            del_site(0, 10_000, 13_000), // 30% RO -> distinct cluster
            dup,                         // different SVTYPE -> distinct cluster
        ];
        let map = cluster_sv_sites(sites, 0.5).unwrap();
        assert_eq!(map.raw_sites_seen(), 5);
        assert_eq!(map.clusters_formed(), 3);
        assert_eq!(map.remapped_sites(), 2);

        let q = SymbolicSvInput {
            contig: ContigId(0),
            pos_0based: 10_500,
            ref_bases: b"N",
            alt_str: "<DEL>",
            info_end: Some(19_500),
            info_svlen: Some(-8_999),
            info_svtype: Some("DEL"),
            info_svclaim: None,
        };
        let rep = map.lookup(&q).unwrap();
        assert_eq!(rep.pos_0based, 10_000);
        assert_eq!(rep.info_end, Some(20_000));
    }

    #[test]
    fn symbolic_alt_takes_precedence_over_generic_info_svtype_cnv() {
        let mut del = del_site(0, 10_000, 20_000);
        del.svtype_upper = resolve_svtype_upper("<DEL>", Some("CNV"));
        let mut dup = del_site(0, 10_000, 20_000);
        dup.alt_str = "<DUP>".to_owned();
        dup.svtype_upper = resolve_svtype_upper("<DUP>", Some("CNV"));
        dup.info_svlen = Some(9_999);
        assert_eq!(del.svtype_upper, "DEL");
        assert_eq!(dup.svtype_upper, "DUP");
        let map = cluster_sv_sites(vec![del, dup], 0.5).unwrap();
        assert_eq!(map.clusters_formed(), 2);
        assert_eq!(map.remapped_sites(), 0);
    }

    #[test]
    fn rejects_invalid_ro_thresholds() {
        for bad in [0.0, -0.5, 1.01, f64::NAN, f64::INFINITY] {
            assert!(validate_sv_cluster_ro(bad).is_err());
        }
        assert!(validate_sv_cluster_ro(0.5).is_ok());
        assert!(validate_sv_cluster_ro(1.0).is_ok());
    }
}
