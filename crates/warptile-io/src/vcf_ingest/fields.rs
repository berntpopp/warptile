//! Parsed per-sample `FORMAT` values and their projection onto one alternate allele.
//!
//! Allele-indexed integers keep missing entries (`.`) in place. When the capsule projection cannot
//! hold them exactly (missing entries, `PL` above `65,535`, unexpected arity), the source text is
//! kept verbatim in a `FORMAT:` tag instead of being rounded, clamped, or shifted.

use warptile_core::{
    CoreError, ExtTagValue, GenotypeCall, LocalAlleleProjection, MissingQuality, PhaseInfo,
};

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
    /// Whether `LAA`/`LAD`/`LPL` were given (including `LAA=.` on `0/0`).
    pub(super) has_local_fields: bool,
    pub(super) m5mc: Option<u8>,
    pub(super) m5hmc: Option<u8>,
    /// `FORMAT/VAF` or `FORMAT/AF`, one value per `ALT`.
    pub(super) vaf: Vec<Option<f64>>,
    /// `FORMAT/HF`, one value per `ALT`.
    pub(super) heteroplasmy: Vec<Option<f64>>,
    pub(super) somatic_flag: bool,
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

    /// Depth that qualifies the call: `MIN_DP` of a reference block, else `DP`.
    pub(super) fn min_depth(&self) -> Option<u32> {
        self.min_dp.or(self.dp)
    }

    pub(super) fn missing(&self) -> MissingQuality {
        MissingQuality::of(self.gq, self.dp)
    }

    /// Projects the allele-indexed fields onto `alt`, returning the projection, the allele's read
    /// depth, and verbatim tags for values the projection cannot hold.
    ///
    /// # Errors
    /// Propagates [`LocalAlleleProjection`] validation errors.
    pub(super) fn project(&self, alt: u16, total_alts: u16) -> Result<Projection, CoreError> {
        if self.has_local_fields {
            return Ok(self.project_local(alt));
        }
        if self.ad.is_empty() && self.pl.is_empty() {
            return Ok(Projection::default());
        }
        let alleles = usize::from(total_alts).saturating_add(1);
        let genotypes = alleles.saturating_mul(alleles.saturating_add(1)) / 2;
        let ploidy = if self.gt.alleles.len() == 1 && self.pl.len() != genotypes {
            1
        } else {
            2
        };
        let pl_len = if ploidy == 1 { alleles } else { genotypes };
        let mut out = Projection {
            alt_depth: self.ad.get(usize::from(alt)).copied().flatten(),
            ..Projection::default()
        };
        let ad = exact(&self.ad, alleles);
        let pl = exact(&self.pl, pl_len).and_then(|v| to_u16(&v));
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

    fn project_local(&self, alt: u16) -> Projection {
        let slot = self.laa.iter().position(|&a| a == Some(u32::from(alt)));
        let alt_depth = slot
            .and_then(|pos| self.lad.get(pos.saturating_add(1)).copied())
            .flatten();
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
            return Projection {
                local: Some(LocalAlleleProjection {
                    laa,
                    lad,
                    lpl,
                    residual_pl: Vec::new(),
                }),
                alt_depth,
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
        Projection {
            local: None,
            alt_depth,
            raw,
        }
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

/// Allele-indexed values of one sample as seen from one alternate allele.
#[derive(Debug, Default)]
pub(super) struct Projection {
    pub(super) local: Option<LocalAlleleProjection>,
    pub(super) alt_depth: Option<u32>,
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
