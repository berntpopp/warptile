//! Mapping between source `ALT` indices and the `ALT` list actually exported.
//!
//! Bulk and `--collapse-hom-ref` capsules keep only the called alleles of a multi-allelic line, so
//! a source index such as `2` may be exported at position `1`. Every allele-indexed value (`GT`,
//! `AD`, `PL`, `LAA`, `Number=A/R/G` tags) goes through one [`AltMap`].

use warptile_core::{CapsuleVariantRecord, CoreError, GenotypeCall, LocalAlleleProjection};

/// How an array-valued tag is indexed by allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum AlleleArity {
    /// One value per `ALT` (`Number=A`).
    Alt,
    /// One value per allele including `REF` (`Number=R`).
    RefAlt,
    /// One value per genotype (`Number=G`).
    Genotype,
}

/// Source `ALT` indices (1-based) of the exported alleles, in export order (ascending).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct AltMap {
    sources: Vec<u16>,
}

impl AltMap {
    /// Builds the map for records of one source line; `has_gvcf_alt` appends the co-listed
    /// `<NON_REF>`/`<*>` allele, which ingest always places behind the real `ALT`s.
    pub(super) fn new(recs: &[&CapsuleVariantRecord], has_gvcf_alt: bool) -> Self {
        let mut sources: Vec<u16> = recs.iter().map(|r| r.source_alt_index.max(1)).collect();
        if let [own, companion] = sources.as_mut_slice()
            && own == companion
        {
            // Mirrored quantized pair: the first record numbers its companion allele `2`.
            (*own, *companion) = (1, 2);
        }
        if has_gvcf_alt {
            let called = recs
                .iter()
                .flat_map(|r| r.gt.alleles.iter().copied().flatten())
                .max()
                .unwrap_or(0);
            let observed = recs
                .iter()
                .filter_map(|r| r.local_alleles.as_ref())
                .map(highest_allele)
                .max()
                .unwrap_or(0);
            let last_real = sources.last().copied().unwrap_or(0);
            sources.push(called.max(observed).max(last_real.saturating_add(1)));
        }
        Self { sources }
    }

    /// Builds the map from ascending source indices.
    pub(super) const fn of_sources(sources: Vec<u16>) -> Self {
        Self { sources }
    }

    /// Number of exported `ALT` alleles.
    pub(super) const fn len(&self) -> usize {
        self.sources.len()
    }

    /// `true` when source and exported indices coincide.
    fn is_identity(&self) -> bool {
        (1_u16..).zip(&self.sources).all(|(want, &got)| want == got)
    }

    /// Exported index of source allele `a` (`0` = `REF`).
    pub(super) fn exported(&self, a: u16) -> Option<u16> {
        if a == 0 {
            return Some(0);
        }
        let pos = self.sources.binary_search(&a).ok()?;
        u16::try_from(pos).ok()?.checked_add(1)
    }

    /// Rewrites a genotype onto exported indices.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidAllele`] when a called allele is not exported: writing any
    /// other allele in its place would change the genotype.
    pub(super) fn genotype(&self, gt: &GenotypeCall) -> Result<GenotypeCall, CoreError> {
        let mut out = gt.clone();
        for slot in out.alleles.iter_mut().flatten() {
            *slot = self.exported(*slot).ok_or_else(|| {
                CoreError::InvalidAllele(format!(
                    "genotype calls ALT {slot} but the capsule has no record of that allele"
                ))
            })?;
        }
        Ok(out)
    }

    /// Restricts a projection to the exported alleles and renumbers it.
    pub(super) fn projection(
        &self,
        proj: &LocalAlleleProjection,
        ploidy: u8,
    ) -> LocalAlleleProjection {
        let total = u16::try_from(self.sources.len()).unwrap_or(u16::MAX);
        if self.is_identity() && highest_allele(proj) <= total {
            return proj.clone();
        }
        // Local slots kept (0 = REF) and their exported allele numbers.
        let mut kept = vec![0_usize];
        let mut laa = Vec::new();
        for (pos, &a) in proj.laa.iter().enumerate() {
            if let Some(new) = self.exported(a).filter(|&n| n > 0) {
                kept.push(pos.saturating_add(1));
                laa.push(new);
            }
        }
        let lad = if proj.lad.is_empty() {
            Vec::new()
        } else {
            pick(&proj.lad, kept.iter().copied())
        };
        let lpl = if proj.lpl.is_empty() {
            Vec::new()
        } else {
            pick(&proj.lpl, genotype_slots(&kept, ploidy))
        };
        let residual_pl = proj
            .residual_pl
            .iter()
            .filter_map(|&(idx, val)| {
                let new_idx = if ploidy == 1 {
                    usize::from(self.exported(idx)?)
                } else {
                    let (a, b) = diploid_pair(idx);
                    LocalAlleleProjection::diploid_pl_index(
                        usize::from(self.exported(a)?),
                        usize::from(self.exported(b)?),
                    )
                };
                Some((u16::try_from(new_idx).ok()?, val))
            })
            .collect();
        LocalAlleleProjection {
            laa,
            lad,
            lpl,
            residual_pl,
        }
    }

    /// Selects the exported entries of an allele-indexed array. Returns `None` when the array does
    /// not cover every exported allele, in which case the tag cannot be exported truthfully.
    pub(super) fn select<T: Clone>(
        &self,
        values: &[T],
        arity: AlleleArity,
        ploidy: u8,
    ) -> Option<Vec<T>> {
        if self.is_identity() {
            return Some(values.to_vec());
        }
        let alleles: Vec<usize> = std::iter::once(0)
            .chain(self.sources.iter().map(|&s| usize::from(s)))
            .collect();
        let slots: Vec<usize> = match arity {
            AlleleArity::Alt => alleles.iter().skip(1).map(|&a| a - 1).collect(),
            AlleleArity::RefAlt => alleles,
            AlleleArity::Genotype => genotype_slots(&alleles, ploidy).collect(),
        };
        slots.iter().map(|&i| values.get(i).cloned()).collect()
    }
}

fn pick<T: Copy + Default>(values: &[T], slots: impl Iterator<Item = usize>) -> Vec<T> {
    slots
        .map(|i| values.get(i).copied().unwrap_or_default())
        .collect()
}

/// Source genotype indices of every genotype over `alleles`, in canonical `GL` order.
fn genotype_slots(alleles: &[usize], ploidy: u8) -> Box<dyn Iterator<Item = usize> + '_> {
    if ploidy == 1 {
        return Box::new(alleles.iter().copied());
    }
    Box::new(alleles.iter().enumerate().flat_map(move |(n, &b)| {
        alleles
            .iter()
            .take(n.saturating_add(1))
            .map(move |&a| LocalAlleleProjection::diploid_pl_index(a, b))
    }))
}

/// Alleles `(a, b)` with `a <= b` of diploid genotype index `idx`.
fn diploid_pair(idx: u16) -> (u16, u16) {
    let mut b: u16 = 0;
    let mut rest = idx;
    while rest > b {
        rest -= b + 1;
        b += 1;
    }
    (rest, b)
}

/// Highest allele index observed by a projection (its `PL` read as diploid).
fn highest_allele(proj: &LocalAlleleProjection) -> u16 {
    let local = proj.laa.iter().copied().max().unwrap_or(0);
    let residual = proj
        .residual_pl
        .iter()
        .map(|&(idx, _)| diploid_pair(idx).1)
        .max()
        .unwrap_or(0);
    local.max(residual)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diploid_pair_inverts_the_canonical_index() {
        for b in 0_u16..40 {
            for a in 0..=b {
                let idx = LocalAlleleProjection::diploid_pl_index(a.into(), b.into());
                assert_eq!(u16::try_from(idx).map(diploid_pair), Ok((a, b)));
            }
        }
    }

    #[test]
    fn projection_keeps_only_exported_alleles() {
        // Source ALT=C,G,T, GT=0/3; only T (3) is exported.
        let map = AltMap { sources: vec![3] };
        let gt = GenotypeCall::diploid(Some(0), Some(3), false);
        // PL order: 00 01 11 02 12 22 03 13 23 33
        let pl = [50, 61, 62, 63, 64, 65, 0, 66, 67, 40];
        let proj =
            LocalAlleleProjection::derive_from_global(&gt, &[10, 0, 2, 9], &pl).unwrap_or_default();
        let out = map.projection(&proj, 2);
        let rebuilt = out.reconstruct_global(1).unwrap_or_default();
        assert_eq!(rebuilt, (vec![10, 9], vec![50, 0, 40]));
        assert_eq!(
            map.genotype(&gt).ok(),
            Some(GenotypeCall::diploid(Some(0), Some(1), false))
        );
        let other = GenotypeCall::diploid(Some(0), Some(2), false);
        assert!(map.genotype(&other).is_err());
    }
}
