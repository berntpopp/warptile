//! Clinical tandem-repeat pathogenic thresholds keyed by `(gene, canonical_motif)` with
//! inheritance mode and premutation ranges.

use serde::{Deserialize, Serialize};

use crate::analytics::usize_to_f64;

/// Clinical inheritance mode for a pathogenic repeat expansion locus.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[repr(u8)]
pub enum RepeatInheritance {
    /// Autosomal dominant (single expanded allele is pathogenic).
    Dominant = 0,
    /// Autosomal recessive (both alleles must meet threshold; single expanded allele is carrier).
    Recessive = 1,
    /// X-linked (dominant / variable penetrance: single expanded allele meets threshold, e.g. `FMR1`).
    XLinked = 2,
    /// X-linked recessive (hemizygous male or homozygous female is pathogenic; het female is carrier, e.g. `AR`).
    XLinkedRecessive = 3,
}

impl RepeatInheritance {
    /// Canonical string label.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Dominant => "AD",
            Self::Recessive => "AR",
            Self::XLinked => "XL",
            Self::XLinkedRecessive => "XLR",
        }
    }
}

/// Clinical pathogenicity classification for a tandem-repeat sample call.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[repr(u8)]
pub enum TrClinicalClass {
    /// Locus has no built-in or configured clinical threshold.
    Unknown = 0,
    /// Below premutation/pathogenic threshold at a recognized clinical locus.
    Benign = 1,
    /// Single expanded allele at an autosomal or X-linked recessive locus (`RFC1`, `FXN`, `AR`).
    Carrier = 2,
    /// Premutation / intermediate expansion range (e.g., `FMR1` `55..=200` `CGG` repeats).
    Premutation = 3,
    /// Full pathogenic repeat expansion matching locus inheritance and pathogenic motif.
    Pathogenic = 4,
}

impl TrClinicalClass {
    /// Canonical string label.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Unknown => "unknown",
            Self::Benign => "benign",
            Self::Carrier => "carrier",
            Self::Premutation => "premutation",
            Self::Pathogenic => "pathogenic",
        }
    }
}

/// Built-in clinical repeat expansion threshold keyed by `(gene, motif)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct ClinicalRepeatThreshold {
    pub gene: &'static str,
    pub motif: &'static str,
    pub inheritance: RepeatInheritance,
    /// Inclusive lower bound for full pathogenic expansion (e.g., `FMR1` `> 200` => `201`).
    pub pathogenic_units: u32,
    /// Optional inclusive lower bound for premutation / reduced-penetrance range.
    pub premutation_units: Option<u32>,
}

const fn entry(
    gene: &'static str,
    motif: &'static str,
    inheritance: RepeatInheritance,
    pathogenic_units: u32,
    premutation_units: Option<u32>,
) -> ClinicalRepeatThreshold {
    ClinicalRepeatThreshold {
        gene,
        motif,
        inheritance,
        pathogenic_units,
        premutation_units,
    }
}

use RepeatInheritance::{Dominant as AD, Recessive as AR, XLinked as XL, XLinkedRecessive as XLR};

const CLINICAL_TR_THRESHOLDS: &[ClinicalRepeatThreshold] = &[
    entry("FMR1", "CGG", XL, 201, Some(55)),
    entry("HTT", "CAG", AD, 40, Some(36)),
    entry("C9ORF72", "GGCCCC", AD, 60, Some(30)),
    entry("RFC1", "AAGGG", AR, 400, None),
    entry("FXN", "GAA", AR, 66, Some(34)),
    entry("CSTB", "CCCCGCCCCGCG", AR, 30, None),
    entry("EPM1", "CCCCGCCCCGCG", AR, 30, None),
    entry("PRDM12", "GCC", AR, 18, None),
    entry("ATXN1", "CAG", AD, 39, None),
    entry("ATXN2", "CAG", AD, 33, None),
    entry("ATXN3", "CAG", AD, 60, None),
    entry("CACNA1A", "CAG", AD, 20, None),
    entry("ATXN7", "CAG", AD, 37, None),
    entry("ATXN8OS", "CTG", AD, 80, None),
    entry("ATXN10", "ATTCT", AD, 800, None),
    entry("DMPK", "CTG", AD, 50, None),
    entry("CNBP", "CCTG", AD, 75, None),
    entry("PABPN1", "GCG", AD, 11, None),
    entry("AR", "CAG", XLR, 38, None),
    entry("ATN1", "CAG", AD, 48, None),
    entry("NOTCH2NLC", "GGC", AD, 60, None),
    entry("FGF14", "GAA", AD, 250, None),
    entry("JPH3", "CTG", AD, 41, None),
    entry("TBP", "CAG", AD, 47, None),
];

/// Canonicalizes a DNA repeat motif under cyclic rotation and reverse complement so strand/phase
/// representations (e.g., `GGGGCC` vs `GGCCCC`) match while distinct motifs (`AAAAG` vs `AAGGG`,
/// `CAG` vs `CCG`) never collide.
#[must_use]
pub fn canonical_motif(motif: &str) -> String {
    let fwd: Vec<u8> = motif
        .trim()
        .bytes()
        .map(|b| b.to_ascii_uppercase())
        .filter(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
        .collect();
    if fwd.is_empty() {
        return motif.trim().to_ascii_uppercase();
    }
    let rev: Vec<u8> = fwd
        .iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            other => other,
        })
        .collect();
    let mut best: Option<Vec<u8>> = None;
    for seq in [&fwd, &rev] {
        let n = seq.len();
        for shift in 0..n {
            let mut rot = Vec::with_capacity(n);
            if let Some(tail) = seq.get(shift..) {
                rot.extend_from_slice(tail);
            }
            if let Some(head) = seq.get(..shift) {
                rot.extend_from_slice(head);
            }
            if best.as_ref().is_none_or(|b| rot < *b) {
                best = Some(rot);
            }
        }
    }
    String::from_utf8(best.unwrap_or(fwd)).unwrap_or_default()
}

/// Returns the matching [`ClinicalRepeatThreshold`] and its index in `motifs` if `trid` and
/// `motifs` match a known pathogenic locus without prefix/motif collisions (matching `HD_HTT`,
/// `FXS_FMR1`, `C9orf72_GGGGCC`, `FMR1_CGG`, while rejecting `HTT_CCG`, `FXN_A`, or `RFC1`
/// carrying only benign `AAAAG`).
#[must_use]
pub fn match_clinical_threshold(
    trid: &str,
    motifs: &[String],
) -> Option<(ClinicalRepeatThreshold, usize)> {
    let upper = trid.trim().to_ascii_uppercase();
    let tokens: Vec<&str> = upper.split(['_', '-', ':']).collect();
    for &t in CLINICAL_TR_THRESHOLDS {
        let want_canon = canonical_motif(t.motif);
        let id_matches =
            tokens
                .iter()
                .position(|&tok| tok == t.gene)
                .is_some_and(|pos| match tokens.get(pos + 1) {
                    None => true,
                    Some(next) => {
                        let is_dna = !next.is_empty()
                            && next.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'));
                        !is_dna || canonical_motif(next) == want_canon
                    }
                });
        if !id_matches {
            continue;
        }
        if let Some(idx) = motifs.iter().position(|m| canonical_motif(m) == want_canon) {
            return Some((t, idx));
        }
    }
    None
}

/// Returns the built-in pathogenic unit threshold for `(trid, motifs)` if recognized.
#[must_use]
pub fn known_pathogenic_units(trid: &str, motifs: &[String]) -> Option<u32> {
    match_clinical_threshold(trid, motifs).map(|(t, _)| t.pathogenic_units)
}

/// Sentinel stored in [`super::TrAlleleCall::motif_counts`] when a motif was not measured on an
/// allele (e.g. after cross-caller merge of single-motif and multi-motif loci).
pub const UNMEASURED_MOTIF_COUNT: u32 = u32::MAX;

/// Remaps `incoming` per-motif counts by exact motif first, then canonical motif (each destination
/// slot used at most once), extending `existing_motifs` with any new motifs. Unmeasured motifs are
/// marked with [`UNMEASURED_MOTIF_COUNT`] so they remain `None` (`unknown`) rather than `0`.
pub(super) fn remap_incoming_motifs(
    existing_motifs: &mut Vec<String>,
    incoming_motifs: &[String],
    incoming_calls: &mut [super::TrSampleCall],
) {
    if existing_motifs.as_slice() == incoming_motifs {
        return;
    }
    let mut used = vec![false; existing_motifs.len()];
    let mut map_idx = Vec::with_capacity(incoming_motifs.len());
    for m in incoming_motifs {
        let exact = existing_motifs
            .iter()
            .enumerate()
            .position(|(i, em)| !used.get(i).copied().unwrap_or(false) && em == m);
        let dst = if let Some(pos) = exact {
            if let Some(u) = used.get_mut(pos) {
                *u = true;
            }
            pos
        } else {
            let canon = canonical_motif(m);
            let by_canon = existing_motifs.iter().enumerate().position(|(i, em)| {
                !used.get(i).copied().unwrap_or(false) && canonical_motif(em) == canon
            });
            if let Some(pos) = by_canon {
                if let Some(u) = used.get_mut(pos) {
                    *u = true;
                }
                pos
            } else {
                existing_motifs.push(m.clone());
                used.push(true);
                existing_motifs.len().saturating_sub(1)
            }
        };
        map_idx.push(dst);
    }
    let max_motifs = existing_motifs.len();
    if incoming_motifs.len() == max_motifs && map_idx.iter().enumerate().all(|(i, &d)| i == d) {
        return;
    }
    for call in incoming_calls {
        for slot in &mut call.alleles {
            if let Some(a) = slot.as_mut() {
                let mut remapped = vec![UNMEASURED_MOTIF_COUNT; max_motifs];
                let mut any = false;
                for (src_i, &dst_i) in map_idx.iter().enumerate() {
                    if let Some(&cnt) = a.motif_counts.get(src_i)
                        && cnt != UNMEASURED_MOTIF_COUNT
                        && let Some(slot_mc) = remapped.get_mut(dst_i)
                    {
                        *slot_mc = cnt;
                        any = true;
                    }
                }
                a.motif_counts = if any { remapped } else { Vec::new() };
            }
        }
    }
}

pub(super) fn classify_with_threshold(
    thresh: ClinicalRepeatThreshold,
    counts: &[u32],
    is_one_x: Option<bool>,
) -> TrClinicalClass {
    if counts.is_empty() {
        return TrClinicalClass::Unknown;
    }
    let expanded = counts
        .iter()
        .filter(|&&c| c >= thresh.pathogenic_units)
        .count();
    let has_pre = thresh
        .premutation_units
        .is_some_and(|p| counts.iter().any(|&c| c >= p));
    match thresh.inheritance {
        RepeatInheritance::Recessive => {
            if expanded >= 2 {
                TrClinicalClass::Pathogenic
            } else if expanded == 1 {
                TrClinicalClass::Carrier
            } else if has_pre {
                TrClinicalClass::Premutation
            } else {
                TrClinicalClass::Benign
            }
        }
        RepeatInheritance::XLinkedRecessive => {
            // M1: Only fall back to `counts.len() == 1` when sex is unknown (`None`).
            let hemizygous = is_one_x == Some(true) || (is_one_x.is_none() && counts.len() == 1);
            if (hemizygous && expanded >= 1) || expanded >= 2 {
                TrClinicalClass::Pathogenic
            } else if expanded == 1 {
                TrClinicalClass::Carrier
            } else if has_pre {
                TrClinicalClass::Premutation
            } else {
                TrClinicalClass::Benign
            }
        }
        RepeatInheritance::Dominant | RepeatInheritance::XLinked => {
            if expanded >= 1 {
                TrClinicalClass::Pathogenic
            } else if has_pre {
                TrClinicalClass::Premutation
            } else {
                TrClinicalClass::Benign
            }
        }
    }
}

const MAD_TO_SIGMA: f64 = 1.482_602_218_505_602;

/// `O(1)` leave-one-out scale using precomputed shifted sums `(n, sum_d, sum_d2)` where `d = bp - median`.
pub(super) fn robust_scale_loo_sums(
    mad_bp: f64,
    total: (usize, f64, f64),
    excluded: (usize, f64, f64),
    motif_floor: f64,
) -> f64 {
    let mad_sigma = MAD_TO_SIGMA * mad_bp;
    if mad_sigma > 1e-6 {
        return mad_sigma.max(motif_floor);
    }
    let rem_n = total.0.saturating_sub(excluded.0);
    if rem_n >= 2 {
        let n = usize_to_f64(rem_n);
        let rem_sum = total.1 - excluded.1;
        let rem_sq = total.2 - excluded.2;
        let mean = rem_sum / n;
        let var = (rem_sq / n - mean * mean).max(0.0);
        let sd = var.sqrt();
        if sd > 1e-6 {
            return sd.max(motif_floor);
        }
    }
    motif_floor
}

pub(super) fn sorted_median(sorted: &[u32]) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return 0.0;
    }
    let mid = n / 2;
    if n.is_multiple_of(2) {
        let a = sorted.get(mid.saturating_sub(1)).copied().unwrap_or(0);
        let b = sorted.get(mid).copied().unwrap_or(0);
        f64::midpoint(f64::from(a), f64::from(b))
    } else {
        f64::from(sorted.get(mid).copied().unwrap_or(0))
    }
}

pub(super) fn sorted_median_f64(sorted: &[f64]) -> f64 {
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

pub(super) fn sorted_quantile(sorted: &[u32], q: f64) -> u32 {
    if sorted.is_empty() {
        return 0;
    }
    let max_idx = sorted.len().saturating_sub(1);
    let pos = (usize_to_f64(max_idx) * q.clamp(0.0, 1.0)).round();
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "clamped within 0..=sorted.len()-1"
    )]
    let idx = (pos as usize).min(max_idx);
    sorted.get(idx).copied().unwrap_or(0)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]
#[path = "analytics_tr_clinical_tests.rs"]
mod tests;
