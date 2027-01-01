//! Parsed per-sample `FORMAT` values and their projection onto one alternate allele.
//!
//! Allele-indexed integers keep missing entries (`.`) in place. When the capsule projection cannot
//! hold them exactly (missing entries, `PL` above `65,535`, unexpected arity), the source text is
//! kept verbatim in a `FORMAT:` tag instead of being rounded, clamped, or shifted.

use warptile_core::{
    ContigPloidyKind, CoreError, ExtTagValue, GenotypeCall, LocalAlleleProjection, PhaseInfo,
};

use super::notes::SvFormatMetrics;
use super::site::{PrecomputedAlt, SiteContext};

/// Allele-indexed integers with missing entries preserved.
pub(super) type IntList = Vec<Option<u32>>;

/// Per-sample `FORMAT` values of one record.
#[derive(Debug, Clone, Default)]
pub(super) struct SampleFields {
    pub(super) gt: GenotypeCall,
    pub(super) phase: PhaseInfo,
    pub(super) gq: Option<u8>,
    pub(super) dp: Option<u32>,
    pub(super) min_dp: Option<u32>,
    /// `VCFv4.5` reference block length (`FORMAT/LEN`).
    pub(super) ref_block_len: Option<u32>,
    pub(super) ad: IntList,
    pub(super) pl: IntList,
    pub(super) laa: IntList,
    pub(super) lad: IntList,
    pub(super) lpl: IntList,
    /// Whether `LAA`/`LAD`/`LPL` have a value.
    pub(super) has_local_fields: bool,
    pub(super) m5mc: Option<u8>,
    pub(super) m5hmc: Option<u8>,
    /// `FORMAT/VAF` or `FORMAT/AF`, one value per `ALT`.
    pub(super) vaf: Vec<Option<f64>>,
    /// `FORMAT/HF`, one value per `ALT`.
    pub(super) heteroplasmy: Vec<Option<f64>>,
    pub(super) somatic_flag: bool,
    pub(super) sv_metrics: SvFormatMetrics,
    pub(super) ext_tags: Vec<(String, ExtTagValue)>,
}

impl SampleFields {
    pub(super) fn missing_call() -> Self {
        Self {
            gt: GenotypeCall::diploid(None, None, false),
            ..Self::default()
        }
    }

    /// A cell with nothing but a genotype.
    pub(super) fn of_genotype(gt: GenotypeCall) -> Self {
        let phase = PhaseInfo {
            phased: gt.phased,
            ..PhaseInfo::default()
        };
        Self {
            gt,
            phase,
            ..Self::default()
        }
    }

    /// Normalizes GATK `PostprocessGermlineCNVCalls` genotypes on symbolic CNV records (`<DEL>`,
    /// `<DUP>`, `<CNV>`) when `FORMAT/CN` is present (#87.3):
    /// - Single-digit autosomal `GT` (`0` -> `0/0`, `1` -> `0/1`, `2` -> `1/1`) becomes diploid so
    ///   it does not trigger false `PloidyException::Haploid` (`AN=1`), while keeping true non-PAR
    ///   sex-chromosome haploid calls intact.
    /// - Missing `GT` (`./.` or `.`) with explicit non-missing `FORMAT/CN` is rescued if `is_gcnv`.
    ///   A no-call of other callers is a decision, and `<CNV>` does not tell what an allele is.
    ///   - On `<DUP>`: `CN == 3` -> `0/1`, `CN >= 4` -> `1/1`.
    ///   - On `<DEL>`: `CN == 1` -> `0/1`, `CN == 0` -> `1/1`.
    ///   - When `FORMAT/CN` is also missing (`.`), `./.` remains missing (`Band0Uncallable`).
    ///
    /// Returns `true` when a previously uncalled (`./.`) genotype was rescued into a called `GT`.
    pub(super) fn normalize_gcnv_gt(&mut self, site: &SiteContext, is_gcnv: bool) -> bool {
        if site.contig_kind != ContigPloidyKind::Autosome
            || !site
                .precomputed_alts
                .iter()
                .any(|a| cnv_alt_kind(a).is_some())
        {
            return false;
        }
        if self.gt.alleles.len() == 1 {
            let phased = self.gt.phased;
            match self.gt.alleles.first().copied().flatten() {
                Some(0) => {
                    self.gt = GenotypeCall::diploid(Some(0), Some(0), phased);
                    return false;
                }
                Some(1) => {
                    let first_kind = site.precomputed_alts.first().and_then(cnv_alt_kind);
                    let is_hom = self
                        .sv_metrics
                        .cn
                        .filter(|v| v.is_finite() && *v >= 0.0)
                        .is_some_and(|cn| match first_kind {
                            Some(CnvKind::Del) => cn < 0.5,
                            Some(CnvKind::Dup | CnvKind::Cnv) => cn >= 3.5,
                            None => false,
                        });
                    self.gt = if is_hom {
                        GenotypeCall::diploid(Some(1), Some(1), phased)
                    } else {
                        GenotypeCall::diploid(Some(0), Some(1), phased)
                    };
                    return false;
                }
                Some(2) => {
                    self.gt = if site.real_alts.len() == 1 {
                        GenotypeCall::diploid(Some(1), Some(1), phased)
                    } else if self.sv_metrics.cn.is_some_and(|cn| cn >= 3.5) {
                        GenotypeCall::diploid(Some(2), Some(2), phased)
                    } else {
                        GenotypeCall::diploid(Some(0), Some(2), phased)
                    };
                    return false;
                }
                Some(_) => return false,
                None => {}
            }
        }
        if !is_gcnv || self.gt.called_ploidy() > 0 {
            return false;
        }
        let Some(cn) = self.sv_metrics.cn.filter(|v| v.is_finite() && *v >= 0.0) else {
            return false;
        };
        let find_alt = |matches_kind: fn(CnvKind) -> bool| {
            site.precomputed_alts
                .iter()
                .find(|a| cnv_alt_kind(a).is_some_and(matches_kind))
                .map(|a| a.alt_idx_1based)
        };
        let rescued = if cn >= 3.5 {
            find_alt(|k| matches!(k, CnvKind::Dup))
                .map(|idx| GenotypeCall::diploid(Some(idx), Some(idx), false))
        } else if cn >= 2.5 {
            find_alt(|k| matches!(k, CnvKind::Dup))
                .map(|idx| GenotypeCall::diploid(Some(0), Some(idx), false))
        } else if (0.5..1.5).contains(&cn) {
            find_alt(|k| matches!(k, CnvKind::Del))
                .map(|idx| GenotypeCall::diploid(Some(0), Some(idx), false))
        } else if cn < 0.5 {
            find_alt(|k| matches!(k, CnvKind::Del))
                .map(|idx| GenotypeCall::diploid(Some(idx), Some(idx), false))
        } else {
            None
        };
        if let Some(gt) = rescued {
            self.gt = gt;
            return true;
        }
        false
    }

    /// Depth that qualifies the call: `MIN_DP` of a reference block, else `DP`.
    pub(super) fn min_depth(&self) -> Option<u32> {
        self.min_dp.or(self.dp)
    }

    /// Read depth for 1-based `alt` allele without deriving the full local-allele projection.
    pub(super) fn alt_depth(&self, alt: u16) -> Option<u32> {
        if self.has_local_fields {
            let slot = self.laa.iter().position(|&a| a == Some(u32::from(alt)))?;
            self.lad.get(slot.saturating_add(1)).copied().flatten()
        } else {
            self.ad.get(usize::from(alt)).copied().flatten()
        }
    }

    /// Derives the sample's allele-indexed projection once for all alternate alleles of the site,
    /// returning the local-allele projection and any verbatim fallback tags.
    ///
    /// # Errors
    /// Propagates [`LocalAlleleProjection`] validation errors.
    pub(super) fn project_site(&self, total_alts: u16) -> Result<SiteProjection, CoreError> {
        if self.has_local_fields {
            return Ok(self.project_local_site());
        }
        if self.ad.is_empty() && self.pl.is_empty() {
            return Ok(SiteProjection::default());
        }
        let alleles = usize::from(total_alts).saturating_add(1);
        let genotypes = alleles.saturating_mul(alleles.saturating_add(1)) / 2;
        let ploidy = if self.gt.alleles.len() == 1 && self.pl.len() != genotypes {
            1
        } else {
            2
        };
        let pl_len = if ploidy == 1 { alleles } else { genotypes };
        let mut out = SiteProjection::default();
        let ad = exact(&self.ad, alleles);
        // Residual `PL` entries store global genotype indices in `u16`, so `PL` vectors longer
        // than `u16::MAX + 1` (e.g., >= 362 diploid ALTs) are kept verbatim in `FORMAT:PL`.
        let pl = (self.pl.len() <= usize::from(u16::MAX).saturating_add(1))
            .then(|| exact(&self.pl, pl_len).and_then(|v| to_u16(&v)))
            .flatten();
        if ad.is_none() {
            out.raw.push(raw_tag("FORMAT:AD", &self.ad));
        }
        if pl.is_none() {
            out.raw.push(raw_tag("FORMAT:PL", &self.pl));
        }
        let (ad, pl) = (ad.unwrap_or_default(), pl.unwrap_or_default());
        if !ad.is_empty() || !pl.is_empty() {
            out.local = Some(LocalAlleleProjection::derive_from_global_with_ploidy(
                &self.gt, &ad, &pl, ploidy,
            )?);
        }
        Ok(out)
    }

    fn project_local_site(&self) -> SiteProjection {
        let alleles = self.laa.len().saturating_add(1);
        let genotypes = alleles.saturating_mul(alleles.saturating_add(1)) / 2;
        let lpl_len = if self.gt.alleles.len() == 1 && self.lpl.len() != genotypes {
            alleles
        } else {
            genotypes
        };
        let laa = exact(&self.laa, self.laa.len()).and_then(|v| to_u16(&v));
        let lad = exact(&self.lad, alleles);
        let lpl = exact(&self.lpl, lpl_len).and_then(|v| to_u16(&v));
        if let (Some(laa), Some(lad), Some(lpl)) = (laa, lad, lpl) {
            return SiteProjection {
                local: Some(LocalAlleleProjection {
                    laa,
                    lad,
                    lpl,
                    residual_pl: Vec::new(),
                }),
                raw: Vec::new(),
            };
        }
        let raw = [
            ("FORMAT:LAA", &self.laa),
            ("FORMAT:LAD", &self.lad),
            ("FORMAT:LPL", &self.lpl),
        ]
        .into_iter()
        .filter(|(_, v)| !v.is_empty())
        .map(|(k, v)| raw_tag(k, v))
        .collect();
        SiteProjection { local: None, raw }
    }

    /// Renumbers alleles when `<NON_REF>`/`<*>` was not the last `ALT`; `map[old] = new`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] when an allele-indexed field has an unexpected length, because
    /// its entries could not be reordered.
    pub(super) fn remap_alleles(&mut self, map: &[u16]) -> Result<(), CoreError> {
        for a in self.gt.alleles.iter_mut().flatten() {
            *a = map.get(usize::from(*a)).copied().unwrap_or(*a);
        }
        for a in self.laa.iter_mut().flatten() {
            let old = usize::try_from(*a).unwrap_or(usize::MAX);
            *a = map.get(old).map_or(*a, |&n| u32::from(n));
        }
        let n = map.len();
        let new_of = |old: usize| usize::from(map.get(old).copied().unwrap_or(0));
        if !self.ad.is_empty() {
            self.ad = permute("AD", &self.ad, n, new_of)?;
        }
        if !self.pl.is_empty() {
            let genotypes = n.saturating_mul(n.saturating_add(1)) / 2;
            self.pl = if self.gt.alleles.len() == 1 && self.pl.len() == n {
                permute("PL", &self.pl, n, new_of)?
            } else {
                let targets: Vec<usize> = (0..n)
                    .flat_map(|b| (0..=b).map(move |a| (a, b)))
                    .map(|(a, b)| LocalAlleleProjection::diploid_pl_index(new_of(a), new_of(b)))
                    .collect();
                permute("PL", &self.pl, genotypes, |old| {
                    targets.get(old).copied().unwrap_or(0)
                })?
            };
        }
        for values in [&mut self.vaf, &mut self.heteroplasmy] {
            if values.len().saturating_add(1) == n {
                let mut out = vec![None; values.len()];
                for (i, &v) in values.iter().enumerate() {
                    let new = new_of(i.saturating_add(1)).saturating_sub(1);
                    if let Some(dst) = out.get_mut(new) {
                        *dst = v;
                    }
                }
                *values = out;
            }
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
enum CnvKind {
    Del,
    Dup,
    Cnv,
}

fn cnv_alt_kind(alt: &PrecomputedAlt) -> Option<CnvKind> {
    if !alt.is_sym_sv {
        return None;
    }
    let inner = alt.alt_str.trim_start_matches('<').trim_end_matches('>');
    let head = inner.split(':').next().unwrap_or(inner);
    if head.eq_ignore_ascii_case("DEL") {
        Some(CnvKind::Del)
    } else if head.eq_ignore_ascii_case("DUP") {
        Some(CnvKind::Dup)
    } else if head.eq_ignore_ascii_case("CNV") {
        Some(CnvKind::Cnv)
    } else {
        None
    }
}

fn permute(
    key: &str,
    values: &[Option<u32>],
    expected: usize,
    new_of: impl Fn(usize) -> usize,
) -> Result<IntList, CoreError> {
    if values.len() != expected {
        return Err(CoreError::Codec(format!(
            "FORMAT/{key} has {} values, expected {expected}",
            values.len()
        )));
    }
    let mut out = vec![None; expected];
    for (old, &v) in values.iter().enumerate() {
        if let Some(dst) = out.get_mut(new_of(old)) {
            *dst = v;
        }
    }
    Ok(out)
}

/// Fraction for `alt` from a `Number=A` list; a single value applies to every allele.
pub(super) fn fraction_for_alt(values: &[Option<f64>], alt: u16) -> Option<f64> {
    match values {
        [one] => *one,
        many => many
            .get(usize::from(alt).saturating_sub(1))
            .copied()
            .flatten(),
    }
}

/// Allele-indexed values of one sample shared across every alternate allele of a site.
#[derive(Debug, Default)]
pub(super) struct SiteProjection {
    pub(super) local: Option<LocalAlleleProjection>,
    pub(super) raw: Vec<(String, ExtTagValue)>,
}

/// All values when none is missing and the list is empty or has `expected` entries.
fn exact(values: &[Option<u32>], expected: usize) -> Option<Vec<u32>> {
    if !values.is_empty() && values.len() != expected {
        return None;
    }
    values.iter().copied().collect()
}

fn to_u16(values: &[u32]) -> Option<Vec<u16>> {
    values.iter().map(|&v| u16::try_from(v).ok()).collect()
}

fn raw_tag(key: &str, values: &[Option<u32>]) -> (String, ExtTagValue) {
    let text = values
        .iter()
        .map(|v| v.map_or_else(|| ".".to_owned(), |n| n.to_string()))
        .collect::<Vec<_>>()
        .join(",");
    (key.to_owned(), ExtTagValue::Str(text))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn pl_projection_handles_high_multiallelic_fallback_above_u16_max() {
        // 362 ALTs => 363 alleles => 363 * 364 / 2 = 66,066 diploid PL entries (> u16::MAX + 1).
        let total_alts: u16 = 362;
        let alleles = usize::from(total_alts) + 1;
        let genotypes = alleles * (alleles + 1) / 2;
        assert!(genotypes > usize::from(u16::MAX) + 1);
        let mut ad = vec![Some(0); alleles];
        if let Some(slot) = ad.get_mut(0) {
            *slot = Some(10);
        }
        if let Some(slot) = ad.get_mut(362) {
            *slot = Some(12);
        }
        let mut pl = vec![Some(99); genotypes];
        let gt_idx = LocalAlleleProjection::diploid_pl_index(0, 362);
        if let Some(slot) = pl.get_mut(gt_idx) {
            *slot = Some(0);
        }
        let fields = SampleFields {
            gt: GenotypeCall::diploid(Some(0), Some(362), false),
            ad,
            pl,
            ..SampleFields::default()
        };
        assert_eq!(fields.alt_depth(362), Some(12));
        let proj = fields.project_site(total_alts).unwrap();
        // AD stays projected cleanly, while PL falls back to raw `FORMAT:PL` instead of aborting.
        let local = proj.local.unwrap();
        assert_eq!(local.laa, vec![362]);
        assert_eq!(local.lad, vec![10, 12]);
        assert_eq!(local.lpl, Vec::<u16>::new());
        assert_eq!(local.residual_pl, Vec::<(u16, u16)>::new());
        assert!(proj.raw.iter().any(|(k, _)| k == "FORMAT:PL"));
    }

    #[test]
    fn pl_projection_roundtrips_at_exact_u16_boundary() {
        // 20 ALTs => 21 * 22 / 2 = 231 PL entries, well within u16::MAX.
        let total_alts: u16 = 20;
        let alleles = usize::from(total_alts) + 1;
        let genotypes = alleles * (alleles + 1) / 2;
        let ad: IntList = (0..alleles)
            .map(|i| Some(if i == 0 || i == 7 { 15 } else { 0 }))
            .collect();
        let pl: IntList = (0..genotypes)
            .map(|i| Some(u32::try_from((i * 11) % 500).unwrap()))
            .collect();
        let fields = SampleFields {
            gt: GenotypeCall::diploid(Some(0), Some(7), false),
            ad,
            pl,
            ..SampleFields::default()
        };
        let proj = fields.project_site(total_alts).unwrap();
        assert_eq!(proj.raw, Vec::new());
        let (re_ad, re_pl) = proj.local.unwrap().reconstruct_global(total_alts).unwrap();
        assert_eq!(re_ad.len(), alleles);
        assert_eq!(re_pl.len(), genotypes);
        assert_eq!(re_pl.get(15).copied(), Some(165));
    }
}
