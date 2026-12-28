//! Clinical tandem-repeat pathogenic thresholds keyed by `(gene, canonical_motif)` with
//! inheritance mode and premutation ranges.

use serde::{Deserialize, Serialize};

/// Clinical inheritance mode for a pathogenic repeat expansion locus.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[repr(u8)]
pub enum RepeatInheritance {
    /// Autosomal dominant (single expanded allele is pathogenic).
    Dominant = 0,
    /// Autosomal recessive (both alleles must meet threshold; single expanded allele is carrier).
    Recessive = 1,
    /// X-linked (single expanded allele in hemizygous or heterozygous state meets threshold).
    XLinked = 2,
}

impl RepeatInheritance {
    /// Canonical string label.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Dominant => "AD",
            Self::Recessive => "AR",
            Self::XLinked => "XL",
        }
    }
}

/// Clinical pathogenicity classification for a tandem-repeat sample call.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[repr(u8)]
pub enum TrClinicalClass {
    /// Below premutation/pathogenic threshold (or locus has no clinical threshold).
    Benign = 0,
    /// Single expanded allele at an autosomal recessive locus (`RFC1`, `FXN`, `CSTB`, `PRDM12`).
    Carrier = 1,
    /// Premutation / intermediate expansion range (e.g., `FMR1` `55..=200` `CGG` repeats).
    Premutation = 2,
    /// Full pathogenic repeat expansion matching locus inheritance and pathogenic motif.
    Pathogenic = 3,
}

impl TrClinicalClass {
    /// Canonical string label.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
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

use RepeatInheritance::{Dominant as AD, Recessive as AR, XLinked as XL};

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
    entry("AR", "CAG", XL, 38, None),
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
/// `motifs` match a known pathogenic locus without prefix/motif collisions (rejecting `HTT_CCG`,
/// `FXN_A`, or `RFC1` carrying only benign `AAAAG`).
#[must_use]
pub fn match_clinical_threshold(
    trid: &str,
    motifs: &[String],
) -> Option<(ClinicalRepeatThreshold, usize)> {
    let upper = trid.trim().to_ascii_uppercase();
    for &t in CLINICAL_TR_THRESHOLDS {
        let want_canon = canonical_motif(t.motif);
        let id_matches = if upper == t.gene {
            true
        } else if let Some(rest) = upper.strip_prefix(t.gene)
            && let Some(suffix) = rest
                .strip_prefix('_')
                .or_else(|| rest.strip_prefix('-'))
                .or_else(|| rest.strip_prefix(':'))
        {
            let is_dna = !suffix.is_empty()
                && suffix
                    .bytes()
                    .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'));
            !is_dna || canonical_motif(suffix) == want_canon
        } else {
            false
        };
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

const MAD_TO_SIGMA: f64 = 1.482_602_218_505_602;

pub(super) fn robust_scale_loo(
    mad_bp: f64,
    all_alleles: &[(warptile_core::GlobalSubjectId, u32)],
    exclude_subject: warptile_core::GlobalSubjectId,
    motif_floor: f64,
) -> f64 {
    let mad_sigma = MAD_TO_SIGMA * mad_bp;
    if mad_sigma > 1e-6 {
        return mad_sigma.max(motif_floor);
    }
    let others: Vec<f64> = all_alleles
        .iter()
        .filter(|&&(sid, _)| sid != exclude_subject)
        .map(|&(_, bp)| f64::from(bp))
        .collect();
    if others.len() >= 2 {
        let n = u32_to_f64_len(others.len());
        let mean = others.iter().sum::<f64>() / n;
        let var = others.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n;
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
    let pos = (u32_to_f64_len(max_idx) * q.clamp(0.0, 1.0)).round();
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "clamped within 0..=sorted.len()-1"
    )]
    let idx = (pos as usize).min(max_idx);
    sorted.get(idx).copied().unwrap_or(0)
}

pub(super) fn u32_to_f64_len(n: usize) -> f64 {
    f64::from(u32::try_from(n).unwrap_or(u32::MAX))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use warptile_core::{ContigId, GlobalSubjectId};

    use crate::analytics_tr::{TrCatalog, TrClinicalClass, TrOutlierQuery, parse_trgt_vcf};

    const SAMPLE_TRGT: &str = "\
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tPROBAND
chrX\t147912051\t.\tCGG\t<STR30>,<STR260>\t.\tPASS\tTRID=FMR1_CGG;END=147912110;MOTIFS=CGG\tGT:AL:MC:SD:AM\t1|1:90,90:30,30:18,16:0.08,0.10\t1|1:90,90:30,30:14,15:0.09,0.07\t1|1:90,90:30,30:20,19:0.11,0.12\t1|2:90,780:30,260:15,12:0.11,0.92
chr4\t3074877\t.\tCAG\t<STR30>\t.\tPASS\tTRID=HTT;END=3074933;MOTIFS=CAG,CCG\tGT:AL:MC:SD:AM\t1|1:120,120:30_10,30_10:15,15:0.1,0.1\t1|1:120,120:30_10,30_10:15,15:0.1,0.1\t1|1:120,120:30_10,30_10:15,15:0.1,0.1\t1|1:120,120:30_10,30_10:15,15:0.1,0.1
chr4\t39350045\t.\tAAAAG\t<STR500>\t.\tPASS\tTRID=RFC1;END=39350100;MOTIFS=AAAAG,AAGGG\tGT:AL:MC:SD:AM\t1|1:2500,2500:500_0,500_0:15,15:0.1,0.1\t1|1:50,2500:10_0,0_500:15,15:0.1,0.1\t1|1:2500,2500:0_500,0_500:15,15:0.1,0.1\t.|1:.,100:.,20_0:.,12:.,0.85
";

    #[test]
    fn trgt_per_motif_recessive_missing_alignment_and_wire_safety() {
        let cat = parse_trgt_vcf(
            SAMPLE_TRGT,
            &|name| Ok(GlobalSubjectId(u64::from(crc32fast::hash(name.as_bytes())))),
            &|_| Ok(ContigId(1)),
        )
        .unwrap();
        let bytes = cat.encode().unwrap();
        let dec = TrCatalog::decode(&bytes).unwrap();
        assert_eq!(cat, dec);

        let htt = dec.query_outliers(&TrOutlierQuery {
            trid: Some("HTT".to_owned()),
            ..TrOutlierQuery::default()
        });
        assert!(htt.iter().all(|h| !h.pathogenic_flag && h.max_units == 30));

        let rfc = dec.query_outliers(&TrOutlierQuery {
            trid: Some("RFC1".to_owned()),
            ..TrOutlierQuery::default()
        });
        let s1 = rfc.iter().find(|h| h.sample_name == "S1").unwrap();
        let s2 = rfc.iter().find(|h| h.sample_name == "S2").unwrap();
        let s3 = rfc.iter().find(|h| h.sample_name == "S3").unwrap();
        let pr = rfc.iter().find(|h| h.sample_name == "PROBAND").unwrap();
        assert_eq!(s1.clinical_class, TrClinicalClass::Benign);
        assert_eq!(s2.clinical_class, TrClinicalClass::Carrier);
        assert!(!s2.pathogenic_flag);
        assert_eq!(s3.clinical_class, TrClinicalClass::Pathogenic);
        assert!(s3.pathogenic_flag);
        assert_eq!(pr.hap1_bp, None);
        assert_eq!(pr.hap2_bp, Some(100));
        assert!((pr.hap2_meth.unwrap() - 0.85).abs() < 1e-3);

        let fmr1 = dec.query_outliers(&TrOutlierQuery {
            trid: Some("FMR1_CGG".to_owned()),
            min_z_score: Some(5.0),
            ..TrOutlierQuery::default()
        });
        assert_eq!(fmr1.len(), 1);
        assert_eq!(fmr1[0].sample_name, "PROBAND");
        assert!(fmr1[0].z_score > 100.0);

        let mut flipped = bytes.clone();
        let last = flipped.len() - 1;
        flipped[last] ^= 0xFF;
        assert!(TrCatalog::decode(&flipped).is_err());
        assert!(TrCatalog::decode(&bytes[..4]).is_err());
    }
}
