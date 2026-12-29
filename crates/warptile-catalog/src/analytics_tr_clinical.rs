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
        let n = u32_to_f64_len(rem_n);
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
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]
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

        // Multi-chunk roundtrip (small target bytes -> >= 2 chunks).
        let multi = cat.encode_with_target_chunk_bytes(64).unwrap();
        assert!(u32::from_le_bytes(multi[8..12].try_into().unwrap()) >= 2);
        assert_eq!(TrCatalog::decode(&multi).unwrap(), cat);
    }

    #[test]
    fn tr_cross_caller_merge_x_linked_recessive_ar_and_unknown_locus() {
        let mut eh = parse_trgt_vcf(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
             chr9\t69037287\t.\tGAA\t<STR80>\t.\tPASS\tTRID=FXN;END=69037304;RU=GAA\tGT:REPCN\t1/1:80/80\n\
             chr4\t39350045\t.\tAAAAG\t<STR500>\t.\tPASS\tTRID=RFC1;END=39350100;RU=AAAAG\tGT:REPCN\t1/1:500/500\n\
             chr1\t1000\t.\tAT\t<STR20>\t.\tPASS\tTRID=NOVEL_LOCUS;END=1040;RU=AT\tGT:REPCN\t1/1:20/20\n",
            &|_| Ok(GlobalSubjectId(1)),
            &|_| Ok(ContigId(1)),
        )
        .unwrap();
        let trgt = parse_trgt_vcf(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\tS3\n\
             chr9\t69037287\t.\tA\t<STR80>\t.\tPASS\tTRID=FXN;END=69037304;MOTIFS=A,GAA\tGT:AL:MC\t1|1:260,260:20_80,20_80\t1|1:100,100:80_6,80_6\n\
             chr4\t39350045\t.\tAAAAG\t<STR500>\t.\tPASS\tTRID=RFC1;END=39350100;MOTIFS=AAAAG,AAGGG\tGT:AL:MC\t1|1:2500,2500:0_500,0_500\t1|1:2500,2500:500_0,500_0\n\
             chrX\t67545317\t.\tCAG\t<STR45>\t.\tPASS\tTRID=AR;END=67545385;MOTIFS=CAG\tGT:AL:MC\t1|2:66,135:22,45\t1|1:135,135:45,45\n",
            &|name| Ok(GlobalSubjectId(if name == "S2" { 2 } else { 3 })),
            &|_| Ok(ContigId(1)),
        )
        .unwrap();
        eh.merge(trgt);

        // FXN: S1 (EH GAA=80/80) & S2 (TRGT A=20,GAA=80) pathogenic; S3 (TRGT A=80,GAA=6) benign!
        let fxn = eh.query_outliers(&TrOutlierQuery {
            trid: Some("FXN".to_owned()),
            ..TrOutlierQuery::default()
        });
        assert_eq!(
            fxn.iter()
                .find(|h| h.sample_name == "S1")
                .unwrap()
                .clinical_class,
            TrClinicalClass::Pathogenic
        );
        assert_eq!(
            fxn.iter()
                .find(|h| h.sample_name == "S2")
                .unwrap()
                .clinical_class,
            TrClinicalClass::Pathogenic
        );
        assert_eq!(
            fxn.iter()
                .find(|h| h.sample_name == "S3")
                .unwrap()
                .clinical_class,
            TrClinicalClass::Benign
        );

        // RFC1: S1 (EH AAAAG=500 only, no AAGGG measured) -> Unknown (NOT Pathogenic!);
        // S2 (AAGGG=500/500) -> Pathogenic; S3 (AAAAG=500/500, AAGGG=0/0) -> Benign.
        let rfc = eh.query_outliers(&TrOutlierQuery {
            trid: Some("RFC1".to_owned()),
            ..TrOutlierQuery::default()
        });
        assert_eq!(
            rfc.iter()
                .find(|h| h.sample_name == "S1")
                .unwrap()
                .clinical_class,
            TrClinicalClass::Unknown
        );
        assert_eq!(
            rfc.iter()
                .find(|h| h.sample_name == "S2")
                .unwrap()
                .clinical_class,
            TrClinicalClass::Pathogenic
        );
        assert_eq!(
            rfc.iter()
                .find(|h| h.sample_name == "S3")
                .unwrap()
                .clinical_class,
            TrClinicalClass::Benign
        );

        // Unmatched locus reports Unknown (not Benign).
        let novel = eh.query_outliers(&TrOutlierQuery {
            trid: Some("NOVEL_LOCUS".to_owned()),
            ..TrOutlierQuery::default()
        });
        assert_eq!(novel[0].clinical_class, TrClinicalClass::Unknown);

        // X-linked recessive AR: female het S2 (22/45) -> Carrier; male S3 (is_one_x=true) -> Pathogenic.
        let mut one_x = std::collections::BTreeMap::new();
        one_x.insert(GlobalSubjectId(2), false);
        one_x.insert(GlobalSubjectId(3), true);
        let ar = eh.query_outliers(&TrOutlierQuery {
            trid: Some("AR".to_owned()),
            subject_is_one_x: Some(one_x),
            ..TrOutlierQuery::default()
        });
        assert_eq!(
            ar.iter()
                .find(|h| h.sample_name == "S2")
                .unwrap()
                .clinical_class,
            TrClinicalClass::Carrier
        );
        assert_eq!(
            ar.iter()
                .find(|h| h.sample_name == "S3")
                .unwrap()
                .clinical_class,
            TrClinicalClass::Pathogenic
        );

        // H1: same-caller merge on `CA,TG` (revcomp pair) preserves [25, 15].
        let mut ca = parse_trgt_vcf(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
             chr1\t5000\t.\tCA\t<STR40>\t.\tPASS\tTRID=CA_TG;END=5080;MOTIFS=CA,TG\tGT:AL:MC\t1|1:80,80:30_10,30_10\n",
            &|_| Ok(GlobalSubjectId(1)), &|_| Ok(ContigId(1)),
        ).unwrap();
        ca.merge(parse_trgt_vcf(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n\
             chr1\t5000\t.\tCA\t<STR40>\t.\tPASS\tTRID=CA_TG;END=5080;MOTIFS=CA,TG\tGT:AL:MC\t1|1:80,80:25_15,25_15\n",
            &|_| Ok(GlobalSubjectId(2)), &|_| Ok(ContigId(1)),
        ).unwrap());
        let s2c = ca.loci["CA_TG"]
            .calls
            .iter()
            .find(|c| c.subject_id == GlobalSubjectId(2))
            .unwrap();
        assert_eq!(
            (
                s2c.hap1().unwrap().units_for(0),
                s2c.hap1().unwrap().units_for(1)
            ),
            (Some(25), Some(15))
        );

        // H2: merging EH `AAAAG`-only into `[AAGGG, AAAAG]` leaves AAGGG unmeasured (`Unknown`).
        let mut rfc2 = parse_trgt_vcf(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n\
             chr4\t39350045\t.\tAAGGG\t<STR500>\t.\tPASS\tTRID=RFC1;END=39350100;MOTIFS=AAGGG,AAAAG\tGT:AL:MC\t1|1:2500,2500:500_0,500_0\n",
            &|_| Ok(GlobalSubjectId(2)), &|_| Ok(ContigId(1)),
        ).unwrap();
        rfc2.merge(parse_trgt_vcf(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
             chr4\t39350045\t.\tAAAAG\t<STR500>\t.\tPASS\tTRID=RFC1;END=39350100;RU=AAAAG\tGT:REPCN\t1/1:500/500\n",
            &|_| Ok(GlobalSubjectId(1)), &|_| Ok(ContigId(1)),
        ).unwrap());
        let h_s1 = rfc2.query_outliers(&TrOutlierQuery {
            trid: Some("RFC1".to_owned()),
            ..TrOutlierQuery::default()
        });
        assert_eq!(
            h_s1.iter()
                .find(|h| h.sample_name == "S1")
                .unwrap()
                .clinical_class,
            TrClinicalClass::Unknown
        );

        // M1: XX female (`is_one_x=Some(false)`) with 1 missing + 1 expanded AR allele -> Carrier.
        let ar_p = parse_trgt_vcf(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF1\n\
             chrX\t67545317\t.\tCAG\t<STR45>\t.\tPASS\tTRID=AR;END=67545385;MOTIFS=CAG\tGT:AL:MC\t.|1:.,135:.,45\n",
            &|_| Ok(GlobalSubjectId(9)), &|_| Ok(ContigId(1)),
        ).unwrap();
        let f_map = std::collections::BTreeMap::from([(GlobalSubjectId(9), false)]);
        let ar_f = ar_p.query_outliers(&TrOutlierQuery {
            trid: Some("AR".to_owned()),
            subject_is_one_x: Some(f_map),
            ..TrOutlierQuery::default()
        });
        assert_eq!(ar_f[0].clinical_class, TrClinicalClass::Carrier);
    }
}
