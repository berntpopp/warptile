//! `VCFv4.5` genotype, phase, and lossless local-allele (`LAA`/`LAD`/`LPL`) algebra.

use serde::{Deserialize, Serialize};

use crate::error::CoreError;
use crate::records::OneCopy;

/// Diploid, haploid, or uncalled genotype using 0-based allele indices (`0 = REF`).
#[derive(Debug, Clone, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct GenotypeCall {
    /// Allele calls (`None` represents `.` missing). Length 1 = haploid, 2 = diploid.
    pub alleles: Vec<Option<u16>>,
    /// `true` for phased separator `|`, `false` for unphased `/`.
    pub phased: bool,
}

impl GenotypeCall {
    /// Creates a diploid homozygous reference call (`0/0` or `0|0`).
    #[must_use]
    pub fn hom_ref(phased: bool) -> Self {
        Self {
            alleles: vec![Some(0), Some(0)],
            phased,
        }
    }

    /// Creates a diploid call from two optional allele indices.
    #[must_use]
    pub fn diploid(a: Option<u16>, b: Option<u16>, phased: bool) -> Self {
        Self {
            alleles: vec![a, b],
            phased,
        }
    }

    /// Creates a haploid call.
    #[must_use]
    pub fn haploid(a: Option<u16>) -> Self {
        Self {
            alleles: vec![a],
            phased: false,
        }
    }

    /// Counts occurrences of `allele_1based` in this genotype.
    #[must_use]
    pub fn alt_dosage_for(&self, allele_1based: u16) -> u8 {
        let mut count: u8 = 0;
        for &a in &self.alleles {
            if a == Some(allele_1based) {
                count = count.saturating_add(1);
            }
        }
        count
    }

    /// `true` if the genotype holds one copy of `allele_1based` and writes it first, as `1|0` and
    /// `1/.` do. A haploid call has no order.
    #[must_use]
    pub fn is_written_first(&self, allele_1based: u16) -> bool {
        self.alleles.len() > 1
            && self.alt_dosage_for(allele_1based) == 1
            && self.alleles.first() == Some(&Some(allele_1based))
    }

    /// `true` for a half-call that writes its called copy before the missing one, as `0/.` and
    /// `1|.` do.
    #[must_use]
    pub fn is_called_first(&self) -> bool {
        self.one_copy() == OneCopy::Half && self.alleles.first().is_some_and(Option::is_some)
    }

    /// How the genotype is written if exactly one copy is called.
    #[must_use]
    pub fn one_copy(&self) -> OneCopy {
        match (self.called_ploidy(), self.alleles.len()) {
            (1, 1) => OneCopy::Haploid,
            (1, _) => OneCopy::Half,
            _ => OneCopy::Unknown,
        }
    }

    /// Returns `true` if all alleles are called and equal to `0` (`REF`).
    #[must_use]
    pub fn is_hom_ref(&self) -> bool {
        !self.alleles.is_empty() && self.alleles.iter().all(|&a| a == Some(0))
    }

    /// Returns `true` if at least one allele is called and every called allele is `REF` (`0/0`,
    /// `0`, or a half-call `0/.`).
    #[must_use]
    pub fn is_called_ref_only(&self) -> bool {
        self.called_ploidy() > 0 && self.alleles.iter().flatten().all(|&a| a == 0)
    }

    /// Returns `true` if all alleles are called and equal to `allele_1based`.
    #[must_use]
    pub fn is_hom_alt(&self, allele_1based: u16) -> bool {
        !self.alleles.is_empty() && self.alleles.iter().all(|&a| a == Some(allele_1based))
    }

    /// Counts how many haplotypes carry the spanning deletion `*` allele.
    #[must_use]
    pub fn has_spanning_star(&self, star_allele_1based: Option<u16>) -> u8 {
        match star_allele_1based {
            Some(star_idx) => self.alt_dosage_for(star_idx),
            None => 0,
        }
    }

    /// Number of called (non-missing) haplotypes in this genotype.
    #[must_use]
    pub fn called_ploidy(&self) -> u8 {
        let mut count: u8 = 0;
        for a in &self.alleles {
            if a.is_some() {
                count = count.saturating_add(1);
            }
        }
        count
    }
}

/// Extended `VCFv4.5` phasing metadata (`PS`, `PSL`, `PSO`).
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct PhaseInfo {
    /// Whether the genotype carries explicit phasing.
    pub phased: bool,
    /// Optional phase-set identifier (`FORMAT/PS`).
    pub phase_set: Option<u32>,
    /// Optional phase-set locus positions (`FORMAT/PSL`).
    pub psl: Vec<u32>,
    /// Optional phase-set orientations (`FORMAT/PSO`).
    pub pso: Vec<u32>,
}

/// Lossless `VCFv4.5` local-allele projection (`LAA`/`LAD`/`LPL`) plus residual `PL` entries.
///
/// Local alt indices are defined canonically as:
/// `LAA = sort_dedup({a in GT : a >= 1} ∪ {a >= 1 : AD[a] > 0})`.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct LocalAlleleProjection {
    /// Sorted unique 1-based global ALT indices retained locally (`VCFv4.5` `LAA`).
    pub laa: Vec<u16>,
    /// Local allelic depths (`[REF_depth, AD[laa[0]], ...]`, `VCFv4.5` `LAD`).
    pub lad: Vec<u32>,
    /// Local diploid genotype likelihoods indexed by canonical `GL` order (`VCFv4.5` `LPL`).
    pub lpl: Vec<u16>,
    /// Any non-zero global `PL` entries outside the `(REF ∪ LAA)` subspace so reconstruction is
    /// strictly lossless: `(global_gl_index, pl_value)`.
    pub residual_pl: Vec<(u16, u16)>,
}

impl LocalAlleleProjection {
    /// Computes the canonical diploid VCF `GL`/`PL` index `b * (b + 1) / 2 + a` for `a <= b`.
    #[must_use]
    pub const fn diploid_pl_index(a: usize, b: usize) -> usize {
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        hi * (hi + 1) / 2 + lo
    }

    /// Derives a lossless diploid [`LocalAlleleProjection`] from global `GT`, `AD`, and diploid
    /// `PL`. For haploid `PL` vectors of length `N`, call [`Self::derive_from_global_with_ploidy`].
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidVcf45LocalAllele`] if index arithmetic overflows.
    pub fn derive_from_global(
        gt: &GenotypeCall,
        ad: &[u32],
        pl: &[u16],
    ) -> Result<Self, CoreError> {
        Self::derive_from_global_with_ploidy(gt, ad, pl, 2)
    }

    /// Derives a lossless [`LocalAlleleProjection`] from global `GT`, `AD`, and `PL` for explicit
    /// `ploidy` (`1` = haploid linear `PL` of length `N`; `2` = diploid `N*(N+1)/2` `PL`).
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidVcf45LocalAllele`] if `ploidy` is unsupported or index
    /// arithmetic overflows.
    pub fn derive_from_global_with_ploidy(
        gt: &GenotypeCall,
        ad: &[u32],
        pl: &[u16],
        ploidy: u8,
    ) -> Result<Self, CoreError> {
        if ploidy != 1 && ploidy != 2 {
            return Err(CoreError::InvalidVcf45LocalAllele(format!(
                "unsupported ploidy {ploidy} for LocalAlleleProjection"
            )));
        }
        let mut laa: Vec<u16> = Vec::new();
        for &opt_allele in &gt.alleles {
            if let Some(a) = opt_allele
                && a >= 1
            {
                laa.push(a);
            }
        }
        for (idx, &depth) in ad.iter().enumerate().skip(1) {
            if depth > 0 {
                let allele_idx = u16::try_from(idx).map_err(|_| {
                    CoreError::InvalidVcf45LocalAllele("allele index exceeded u16::MAX".to_owned())
                })?;
                laa.push(allele_idx);
            }
        }
        laa.sort_unstable();
        laa.dedup();

        let mut lad: Vec<u32> = Vec::with_capacity(laa.len().saturating_add(1));
        if !ad.is_empty() {
            lad.push(ad.first().copied().unwrap_or(0));
            for &global_alt in &laa {
                lad.push(ad.get(usize::from(global_alt)).copied().unwrap_or(0));
            }
        }

        let mut local_globals: Vec<usize> = Vec::with_capacity(laa.len().saturating_add(1));
        local_globals.push(0);
        for &global_alt in &laa {
            local_globals.push(usize::from(global_alt));
        }

        let mut lpl: Vec<u16> = Vec::new();
        let mut residual_pl: Vec<(u16, u16)> = Vec::new();
        if !pl.is_empty() {
            if ploidy == 1 {
                lpl.resize(local_globals.len(), 0);
                for (a_local, &a_global) in local_globals.iter().enumerate() {
                    if let (Some(dst), Some(&val)) = (lpl.get_mut(a_local), pl.get(a_global)) {
                        *dst = val;
                    }
                }
                for (g_idx, &val) in pl.iter().enumerate() {
                    if val == 0 {
                        continue;
                    }
                    if local_globals.binary_search(&g_idx).is_err() {
                        let g_u16 = u16::try_from(g_idx).map_err(|_| {
                            CoreError::InvalidVcf45LocalAllele(
                                "residual PL global index exceeded u16::MAX".to_owned(),
                            )
                        })?;
                        residual_pl.push((g_u16, val));
                    }
                }
            } else {
                derive_diploid_pl(&local_globals, pl, &mut lpl, &mut residual_pl)?;
            }
        }

        Ok(Self {
            laa,
            lad,
            lpl,
            residual_pl,
        })
    }

    /// Reconstructs exact global `AD` and diploid `PL` arrays for `total_alts` alternate alleles.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidVcf45LocalAllele`] if any local allele exceeds `total_alts`.
    pub fn reconstruct_global(&self, total_alts: u16) -> Result<(Vec<u32>, Vec<u16>), CoreError> {
        self.reconstruct_global_with_ploidy(total_alts, 2)
    }

    /// Reconstructs exact global `AD` and `PL` arrays for `total_alts` alternate alleles and
    /// explicit `ploidy` (`1` = haploid linear `PL`, `2` = diploid `N*(N+1)/2` `PL`).
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidVcf45LocalAllele`] if any local allele exceeds `total_alts` or
    /// `ploidy` is unsupported.
    pub fn reconstruct_global_with_ploidy(
        &self,
        total_alts: u16,
        ploidy: u8,
    ) -> Result<(Vec<u32>, Vec<u16>), CoreError> {
        if ploidy != 1 && ploidy != 2 {
            return Err(CoreError::InvalidVcf45LocalAllele(format!(
                "unsupported ploidy {ploidy} for LocalAlleleProjection"
            )));
        }
        let total_alleles = usize::from(total_alts).saturating_add(1);
        for &a in &self.laa {
            if a == 0 || a > total_alts {
                return Err(CoreError::InvalidVcf45LocalAllele(format!(
                    "local allele index {a} out of range 1..={total_alts}"
                )));
            }
        }

        let mut ad = if self.lad.is_empty() {
            Vec::new()
        } else {
            let mut full = vec![0_u32; total_alleles];
            if let (Some(dst), Some(&ref_depth)) = (full.first_mut(), self.lad.first()) {
                *dst = ref_depth;
            }
            for (pos, &global_alt) in self.laa.iter().enumerate() {
                if let (Some(dst), Some(&depth)) = (
                    full.get_mut(usize::from(global_alt)),
                    self.lad.get(pos.saturating_add(1)),
                ) {
                    *dst = depth;
                }
            }
            full
        };

        let mut pl = if self.lpl.is_empty() && self.residual_pl.is_empty() {
            Vec::new()
        } else if ploidy == 1 {
            let mut full = vec![0_u16; total_alleles];
            let mut local_globals: Vec<usize> =
                Vec::with_capacity(self.laa.len().saturating_add(1));
            local_globals.push(0);
            for &g in &self.laa {
                local_globals.push(usize::from(g));
            }
            for (a_local, &a_global) in local_globals.iter().enumerate() {
                if let (Some(dst), Some(&val)) = (full.get_mut(a_global), self.lpl.get(a_local)) {
                    *dst = val;
                }
            }
            for &(g_idx, val) in &self.residual_pl {
                if let Some(dst) = full.get_mut(usize::from(g_idx)) {
                    *dst = val;
                }
            }
            full
        } else {
            let full_len = total_alleles
                .checked_mul(total_alleles.saturating_add(1))
                .map(|x| x / 2)
                .ok_or_else(|| {
                    CoreError::InvalidVcf45LocalAllele("global PL length overflow".to_owned())
                })?;
            let mut full = vec![0_u16; full_len];
            let mut local_globals: Vec<usize> =
                Vec::with_capacity(self.laa.len().saturating_add(1));
            local_globals.push(0);
            for &g in &self.laa {
                local_globals.push(usize::from(g));
            }
            for (b_local, &b_global) in local_globals.iter().enumerate() {
                for (a_local, &a_global) in local_globals.iter().enumerate().take(b_local + 1) {
                    let l_idx = Self::diploid_pl_index(a_local, b_local);
                    let g_idx = Self::diploid_pl_index(a_global, b_global);
                    if let (Some(dst), Some(&val)) = (full.get_mut(g_idx), self.lpl.get(l_idx)) {
                        *dst = val;
                    }
                }
            }
            for &(g_idx, val) in &self.residual_pl {
                if let Some(dst) = full.get_mut(usize::from(g_idx)) {
                    *dst = val;
                }
            }
            full
        };

        if self.lad.is_empty() {
            ad.clear();
        }
        if self.lpl.is_empty() && self.residual_pl.is_empty() {
            pl.clear();
        }
        Ok((ad, pl))
    }
}

fn derive_diploid_pl(
    local_globals: &[usize],
    pl: &[u16],
    lpl: &mut Vec<u16>,
    residual_pl: &mut Vec<(u16, u16)>,
) -> Result<(), CoreError> {
    let local_n = local_globals.len();
    let local_len = local_n
        .checked_mul(local_n.saturating_add(1))
        .map(|x| x / 2)
        .ok_or_else(|| CoreError::InvalidVcf45LocalAllele("LPL length overflow".to_owned()))?;
    lpl.resize(local_len, 0);
    for (b_local, &b_global) in local_globals.iter().enumerate() {
        for (a_local, &a_global) in local_globals.iter().enumerate().take(b_local + 1) {
            let g_idx = LocalAlleleProjection::diploid_pl_index(a_global, b_global);
            let l_idx = LocalAlleleProjection::diploid_pl_index(a_local, b_local);
            if let (Some(dst), Some(&val)) = (lpl.get_mut(l_idx), pl.get(g_idx)) {
                *dst = val;
            }
        }
    }
    let mut g_idx: usize = 0;
    'outer: for b_g in 0.. {
        let b_in_local = local_globals.binary_search(&b_g).is_ok();
        for a_g in 0..=b_g {
            let Some(&val) = pl.get(g_idx) else {
                break 'outer;
            };
            if val != 0 && !(b_in_local && local_globals.binary_search(&a_g).is_ok()) {
                let g_u16 = u16::try_from(g_idx).map_err(|_| {
                    CoreError::InvalidVcf45LocalAllele(
                        "residual PL global index exceeded u16::MAX".to_owned(),
                    )
                })?;
                residual_pl.push((g_u16, val));
            }
            g_idx = g_idx.saturating_add(1);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn diploid_pl_projection_roundtrips_multi_allelic_residuals() {
        let total_alts: u16 = 40;
        let n = usize::from(total_alts) + 1;
        let gt = GenotypeCall::diploid(Some(3), Some(27), false);
        let mut ad = vec![0_u32; n];
        if let Some(slot) = ad.get_mut(0) {
            *slot = 5;
        }
        if let Some(slot) = ad.get_mut(3) {
            *slot = 12;
        }
        if let Some(slot) = ad.get_mut(27) {
            *slot = 14;
        }
        let pl_len = n * (n + 1) / 2;
        let pl: Vec<u16> = (0..pl_len)
            .map(|i| u16::try_from((i * 13 + 7) % 1000).unwrap())
            .collect();
        let proj = LocalAlleleProjection::derive_from_global(&gt, &ad, &pl).unwrap();
        assert_eq!(proj.laa, vec![3, 27]);
        assert_eq!(proj.lad, vec![5, 12, 14]);
        let (re_ad, re_pl) = proj.reconstruct_global(total_alts).unwrap();
        assert_eq!(re_ad, ad);
        assert_eq!(re_pl, pl);
    }
}
