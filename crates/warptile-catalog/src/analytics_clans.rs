//! Large groups of relatives, linked by relatives of relatives.
//!
//! The inverse of their covariance has an entry for every pair, but few of the pairs are related. So
//! only a sparse factor is kept, from which a test calculates what it needs.

use std::collections::BTreeMap;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

use warptile_core::CoreError;

use crate::analytics::usize_to_f64;
use crate::analytics_pcg::{PcgPrecision, SparseCsr};
use crate::analytics_sparse::{Factor, SparseMatrix};

/// A large group.
#[derive(Debug)]
pub(crate) struct Clan {
    /// Ascending.
    pub(crate) members: Vec<usize>,
    /// Twice the kinship by position in `members` (AMD sparse Cholesky structure).
    shared: Arc<SparseMatrix>,
    /// Matrix-free CSR representation for PCG fallback when Cholesky fill-in exceeds memory.
    csr: Arc<SparseCsr>,
    /// When set, `precision()` uses Jacobi-PCG + SLQ instead of direct Cholesky factorization.
    use_pcg: AtomicBool,
}

/// The inverse of its covariance for one trait.
#[derive(Debug, Clone)]
pub(crate) struct ClanPrecision {
    clan: Arc<Clan>,
    backend: ClanBackend,
}

#[derive(Debug, Clone)]
enum ClanBackend {
    Cholesky(Factor),
    Pcg(PcgPrecision),
}

impl Clan {
    /// `related` has twice the kinship of each pair in both orders.
    pub(crate) fn new(
        members: Vec<usize>,
        related: &BTreeMap<usize, BTreeMap<usize, f64>>,
    ) -> Self {
        let mut pairs = Vec::new();
        for (nth, member) in members.iter().enumerate() {
            for (other, shared) in related.get(member).into_iter().flatten() {
                if let Ok(other) = members.binary_search(other)
                    && other < nth
                {
                    pairs.push((nth, other, *shared));
                }
            }
        }
        let shared = Arc::new(SparseMatrix::new(members.len(), &pairs));
        let csr = Arc::new(SparseCsr::new(members.len(), &pairs));
        Self {
            members,
            shared,
            csr,
            use_pcg: AtomicBool::new(false),
        }
    }

    /// Switches this clan to matrix-free Jacobi-PCG solves (`O(nnz)` memory).
    pub(crate) fn enable_pcg(&self) {
        self.use_pcg.store(true, Ordering::Relaxed);
    }

    /// Returns whether this clan is using the matrix-free PCG backend.
    pub(crate) fn uses_pcg(&self) -> bool {
        self.use_pcg.load(Ordering::Relaxed)
    }

    /// Ensures clans fit into `free` bytes by switching the largest Cholesky factors to matrix-free
    /// Jacobi-PCG (`O(nnz)` memory) before failing only if even CSR storage exceeds `free`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if even the sparse CSR representation does not fit in `free`.
    pub(crate) fn fit_or_use_pcg(
        clans: &[Arc<Self>],
        traits: usize,
        free: u64,
    ) -> Result<(), CoreError> {
        if Self::ensure_fit(clans, traits, free).is_ok() {
            return Ok(());
        }
        let free_usize = usize::try_from(free).unwrap_or(usize::MAX);
        // Switch largest Cholesky clans to PCG until total memory fits within `free`.
        let mut order: Vec<usize> = (0..clans.len()).collect();
        order.sort_unstable_by(|&a, &b| {
            let ba = clans.get(a).map_or(0, |c| c.shared.bytes_of_factor());
            let bb = clans.get(b).map_or(0, |c| c.shared.bytes_of_factor());
            bb.cmp(&ba)
        });
        let total_bytes = |clans: &[Arc<Self>]| -> usize {
            clans.iter().fold(0_usize, |acc, c| {
                let per_clan = if c.uses_pcg() {
                    c.csr.bytes().saturating_add(
                        c.members
                            .len()
                            .saturating_mul(size_of::<f64>() * 2)
                            .saturating_mul(traits),
                    )
                } else {
                    c.shared
                        .bytes_of_factor()
                        .saturating_mul(2)
                        .saturating_mul(traits)
                };
                acc.saturating_add(per_clan)
            })
        };
        for idx in order {
            if total_bytes(clans) <= free_usize {
                break;
            }
            if let Some(clan) = clans.get(idx) {
                clan.enable_pcg();
            }
        }
        let needed = total_bytes(clans);
        if needed <= free_usize {
            return Ok(());
        }
        let largest = clans.iter().map(|c| c.members.len()).max().unwrap_or(0);
        let gigabytes = |bytes: usize| usize_to_f64(bytes) / 1e9;
        Err(CoreError::Codec(format!(
            "{largest} subjects are linked by relatives of relatives. Even sparse PCG needs \
             {:.2} GB for {traits} traits, above the {:.2} GB limit",
            gigabytes(needed),
            gigabytes(free_usize),
        )))
    }

    /// Whether the inverse covariances of so many traits fit into `free` bytes, usually half of the free
    /// memory.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if not.
    pub(crate) fn ensure_fit(
        clans: &[Arc<Self>],
        traits: usize,
        free: u64,
    ) -> Result<(), CoreError> {
        let Some(largest) = clans.iter().map(|clan| clan.members.len()).max() else {
            return Ok(());
        };
        let bytes = clans.iter().map(|clan| clan.shared.bytes_of_factor());
        let needed = bytes.fold(0_usize, usize::saturating_add);
        // `Factor::diagonal()` allocates a second factor-sized buffer while `self.values` is live.
        let needed = needed.saturating_mul(2).saturating_mul(traits);
        let free = usize::try_from(free).unwrap_or(usize::MAX);
        if needed <= free {
            return Ok(());
        }
        let gigabytes = |bytes: usize| usize_to_f64(bytes) / 1e9;
        Err(CoreError::Codec(format!(
            "{largest} subjects are linked by relatives of relatives. Their covariance needs {:.2} GB \
             of memory for {traits} traits, and at most {:.2} GB are used, half of what is free. Test \
             fewer traits at a time, or use a larger kinship as the limit for relatives",
            gigabytes(needed),
            gigabytes(free),
        )))
    }

    /// Inverts `noise + polygenic K` for the members with noise. `None` if it is no covariance.
    pub(crate) fn precision(
        self: &Arc<Self>,
        noise: &[f64],
        polygenic: f64,
    ) -> Option<ClanPrecision> {
        let noise = self.members.iter().map(|s| noise.get(*s).copied());
        let noise: Vec<f64> = noise.collect::<Option<_>>()?;
        let backend = if self.uses_pcg() {
            ClanBackend::Pcg(self.csr.precision(&noise, polygenic)?)
        } else {
            ClanBackend::Cholesky(self.shared.factor(&noise, polygenic)?)
        };
        Some(ClanPrecision {
            clan: Arc::clone(self),
            backend,
        })
    }

    /// Adds `size K x` to `out` without the diagonal of `K`, both by subject.
    pub(crate) fn add_effect(&self, size: f64, x: &[f64], out: &mut [f64]) {
        let own = |s: &usize| x.get(*s).copied().unwrap_or(0.0);
        let own: Vec<f64> = self.members.iter().map(own).collect();
        let mut effect = vec![0.0; own.len()];
        if self.uses_pcg() {
            self.csr.add_product(size, &own, &mut effect);
        } else {
            self.shared.add_product(size, &own, &mut effect);
        }
        for (s, effect) in self.members.iter().zip(effect) {
            if let Some(out) = out.get_mut(*s) {
                *out += effect;
            }
        }
    }
}

impl ClanPrecision {
    pub(crate) const fn log_determinant(&self) -> f64 {
        match &self.backend {
            ClanBackend::Cholesky(factor) => factor.log_determinant,
            ClanBackend::Pcg(pcg) => pcg.log_determinant,
        }
    }

    pub(crate) fn members(&self) -> &[usize] {
        &self.clan.members
    }

    /// Adds the product with some columns, which are given by subject, to `out`. Subjects without a
    /// value in `diagonal` are left out.
    pub(crate) fn add_product(
        &self,
        columns: &[f64],
        width: usize,
        diagonal: &[f64],
        out: &mut [f64],
    ) -> Option<()> {
        let members = &self.clan.members;
        let everyone: Vec<usize> = (0..members.len()).collect();
        for column in 0..width {
            let value = |s: &usize| {
                let takes_part = *diagonal.get(*s)? != 0.0;
                let value = *columns.get(s * width + column)?;
                Some(if takes_part { value } else { 0.0 })
            };
            let mut x: Vec<f64> = members.iter().map(value).collect::<Option<_>>()?;
            match &self.backend {
                ClanBackend::Cholesky(factor) => factor.solve(&everyone, &mut x)?,
                ClanBackend::Pcg(pcg) => pcg.solve_in_place(&mut x)?,
            }
            for (s, x) in members.iter().zip(x) {
                *out.get_mut(s * width + column)? += x;
            }
        }
        Some(())
    }

    /// Makes tests fast, and replaces the values of the members in the diagonal of the inverse, except
    /// for those that are 0.
    pub(crate) fn finish(&mut self, diagonal: &mut [f64]) -> Option<()> {
        let own = match &mut self.backend {
            ClanBackend::Cholesky(factor) => {
                factor.invert();
                factor.diagonal()?
            }
            ClanBackend::Pcg(pcg) => pcg.diagonal()?,
        };
        for (s, own) in self.clan.members.iter().zip(own) {
            let diagonal = diagonal.get_mut(*s)?;
            if *diagonal != 0.0 {
                *diagonal = own;
            }
        }
        Some(())
    }

    /// Products of different members in the variance of a dosage, given by its carriers and also by
    /// subject. Every pair counts in both orders.
    pub(crate) fn around(
        &self,
        carriers: &[(usize, f64)],
        dosages: &[f64],
        diagonal: &[f64],
    ) -> Option<f64> {
        let members = &self.clan.members;
        let of_member = |nth: usize, s: usize| Some((nth, *dosages.get(s)?));
        let takes_part = |s: usize| diagonal.get(s).is_some_and(|d| *d > 0.0);
        let own: Vec<(usize, f64)> = if carriers.len() < members.len() / 8 {
            let own = carriers.iter().filter(|(s, _)| takes_part(*s));
            own.filter_map(|(s, _)| of_member(members.binary_search(s).ok()?, *s))
                .collect()
        } else {
            let own = members.iter().enumerate().filter(|(_, s)| takes_part(**s));
            own.filter_map(|(nth, s)| of_member(nth, *s))
                .filter(|(_, x)| *x != 0.0)
                .collect()
        };
        if own.is_empty() || (own.len() < 2 && matches!(self.backend, ClanBackend::Cholesky(_))) {
            return Some(0.0);
        }
        let alone = own.iter().map(|(nth, x)| {
            let own = members.get(*nth).and_then(|s| diagonal.get(*s));
            own.map_or(0.0, |d| d * x * x)
        });
        let quad = match &self.backend {
            ClanBackend::Cholesky(factor) => factor.quadratic_form(&own)?,
            ClanBackend::Pcg(pcg) => pcg.quadratic_form(&own)?,
        };
        Some(quad - alone.sum::<f64>())
    }

    /// Same as [`Null::add_relatives`](crate::analytics_null::Null::add_relatives) for the members.
    pub(crate) fn add_products(
        &self,
        entries: &[(usize, usize, f64)],
        diagonal: &[f64],
        covariance: &mut [Vec<f64>],
    ) -> Option<()> {
        let members = &self.clan.members;
        let own = entries.iter().filter_map(|&(s, column, x)| {
            let own = diagonal.get(s).copied().filter(|d| *d > 0.0)?;
            Some((members.binary_search(&s).ok()?, column, x, own))
        });
        let mut own: Vec<(usize, usize, f64, f64)> = own.collect();
        let mut wanted: Vec<usize> = own.iter().map(|e| e.0).collect();
        wanted.dedup();
        if wanted.is_empty()
            || (wanted.len() < 2 && matches!(self.backend, ClanBackend::Cholesky(_)))
        {
            return Some(());
        }
        own.sort_by_key(|e| e.1);
        for column in own.chunk_by(|a, b| a.1 == b.1) {
            let mut x = vec![0.0; members.len()];
            for (nth, _, value, _) in column {
                *x.get_mut(*nth)? = *value;
            }
            let dosages = x.clone();
            match &self.backend {
                ClanBackend::Cholesky(factor) => factor.solve(&wanted, &mut x)?,
                ClanBackend::Pcg(pcg) => pcg.solve_in_place(&mut x)?,
            }
            let line = covariance.get_mut(column.first()?.1)?;
            for (nth, other, value, own) in &own {
                let Some(sum) = line.get_mut(*other) else {
                    break;
                };
                *sum += value * (x.get(*nth)? - own * dosages.get(*nth)?);
            }
        }
        Some(())
    }
}

#[cfg(test)]
#[path = "analytics_clans_tests.rs"]
mod tests;
