//! Linear regression of traits on allele dosage with covariates.
//!
//! For each set of traits measured in the same subjects, `[1, C]` is orthonormalised once and the
//! traits are replaced by their residuals. By the Frisch-Waugh-Lovell theorem, the genotype effect
//! then needs only the genotype's projection onto that basis, which sums over carriers. Subjects
//! without a genotype are removed from the basis by an exact low-rank downdate, or by a new fit
//! when the downdate would lose precision.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use std::collections::BTreeMap;

use warptile_core::CoreError;

use crate::analytics::usize_to_f64;
use crate::analytics_blocks::vectorised;
use crate::analytics_gwas::{GwasSite, GwasTraitResult};
use crate::analytics_linalg::{
    Collinear, Factor, cholesky, collinear_column, dot, orthogonalise, solve_lower, subtract_mean,
};
use crate::analytics_planes::{Plane, Planes, commonest, plane_of};
use crate::analytics_sites::SiteGenotypes;
use crate::analytics_stats::{Slope, slope_of};

/// Smallest share of a predictor's or trait's variation that a downdate may leave. Below it,
/// rounding of the removed part matters and the site is fitted afresh.
const MIN_REMAINING: f64 = 1e-6;

/// Numeric covariates of a GWAS, one value per live subject.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct GwasCovariates {
    /// Covariate names, used in messages.
    pub names: Vec<String>,
    /// `columns[covariate][subject]` in the order of
    /// [`WarptileEngine::live_subjects`](crate::WarptileEngine::live_subjects); `None` marks a
    /// missing value, which excludes the subject from every trait.
    pub columns: Vec<Vec<Option<f64>>>,
}

/// Result of [`WarptileEngine::gwas_linear_covariates`](crate::WarptileEngine::gwas_linear_covariates).
#[derive(Debug, Clone, PartialEq)]
pub struct AdjustedGwas {
    /// Association of every allele with every trait.
    pub sites: Vec<GwasSite>,
    /// Per trait, the covariates left out because all its subjects share one value.
    pub constant_covariates: Vec<Vec<String>>,
}

/// Phenotype and covariate values of one GWAS; `NaN` marks a missing value.
struct Table {
    n_subjects: usize,
    phenotypes: Vec<Vec<f64>>,
    covariates: Vec<Vec<f64>>,
}

/// Regressions of a GWAS with covariates, ready to be applied to sites.
pub(crate) struct AdjustedModel {
    table: Table,
    designs: Vec<Design>,
    pub(crate) constant_covariates: Vec<Vec<String>>,
}

impl AdjustedModel {
    /// Checks and fits the covariates for every distinct set of analysed subjects.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on dimension mismatches, non-finite values, or collinear
    /// covariates.
    pub(crate) fn new(
        phenotypes: &[Vec<Option<f64>>],
        covariates: &GwasCovariates,
        n_subjects: usize,
    ) -> Result<Self, CoreError> {
        if covariates.names.len() != covariates.columns.len() {
            return Err(CoreError::Codec(format!(
                "{} covariate names for {} covariate columns",
                covariates.names.len(),
                covariates.columns.len()
            )));
        }
        let table = Table {
            n_subjects,
            phenotypes: dense_columns("phenotype trait", phenotypes, n_subjects)?,
            covariates: dense_columns("covariate", &covariates.columns, n_subjects)?,
        };
        let complete: Vec<bool> = (0..n_subjects)
            .map(|s| table.covariates.iter().all(|c| !value(c, s).is_nan()))
            .collect();
        let mut groups: BTreeMap<Vec<usize>, Vec<usize>> = BTreeMap::new();
        for (trait_idx, y) in table.phenotypes.iter().enumerate() {
            let members = y.iter().zip(&complete).enumerate();
            let members = members.filter(|(_, (y, complete))| **complete && !y.is_nan());
            let members = members.map(|(s, _)| s).collect();
            groups.entry(members).or_default().push(trait_idx);
        }
        let name = |c: usize| covariates.names.get(c).map_or("?", String::as_str);
        let mut constant_covariates = vec![Vec::new(); table.phenotypes.len()];
        let mut designs = Vec::with_capacity(groups.len());
        for (members, traits) in groups {
            // As in plink2, a constant covariate repeats the intercept and is left out.
            let (constant, varying): (Vec<usize>, Vec<usize>) = (0..table.covariates.len())
                .partition(|&c| {
                    table
                        .covariates
                        .get(c)
                        .is_none_or(|c| is_constant(c, &members))
                });
            if !members.is_empty() {
                for &t in &traits {
                    if let Some(names) = constant_covariates.get_mut(t) {
                        *names = constant.iter().map(|&c| name(c).to_owned()).collect();
                    }
                }
            }
            let design =
                Design::new(&table, &members, varying, traits.clone()).map_err(|problem| {
                    let problem = match problem {
                        Collinear::Correlated(a, b, r) => format!(
                            "covariates {:?} and {:?} have a correlation of {r:.6}",
                            name(a),
                            name(b)
                        ),
                        Collinear::Inflated(c, vif) => format!(
                            "covariate {:?} is nearly a linear combination of the others (variance \
                         inflation factor {vif:.1})",
                            name(c)
                        ),
                    };
                    CoreError::Codec(format!(
                        "{problem} among the {} subjects with trait column {}: remove a redundant \
                     covariate",
                        members.len(),
                        traits.first().map_or(0, |t| t.saturating_add(1)),
                    ))
                })?;
            designs.push(design);
        }
        Ok(Self {
            table,
            designs,
            constant_covariates,
        })
    }

    pub(crate) const fn n_traits(&self) -> usize {
        self.table.phenotypes.len()
    }

    /// One result per trait, in input order.
    pub(crate) fn regress(&self, site: &SiteGenotypes) -> Vec<GwasTraitResult> {
        let mut out = vec![GwasTraitResult::default(); self.table.phenotypes.len()];
        let planes = Planes::of(site, self.table.n_subjects);
        for design in &self.designs {
            design.regress(&self.table, site, planes.as_ref(), &mut out);
        }
        out
    }
}

fn dense_columns(
    what: &str,
    columns: &[Vec<Option<f64>>],
    n_subjects: usize,
) -> Result<Vec<Vec<f64>>, CoreError> {
    let dense = |(i, column): (usize, &Vec<Option<f64>>)| {
        if column.len() != n_subjects {
            return Err(CoreError::Codec(format!(
                "{what} {i} length {} does not match live subject count {n_subjects}",
                column.len()
            )));
        }
        if let Some(bad) = column.iter().flatten().find(|v| !v.is_finite()) {
            return Err(CoreError::Codec(format!(
                "non-finite value {bad} in {what} {i}"
            )));
        }
        Ok(column.iter().map(|v| v.unwrap_or(f64::NAN)).collect())
    };
    columns.iter().enumerate().map(dense).collect()
}

fn value(column: &[f64], subject: usize) -> f64 {
    column.get(subject).copied().unwrap_or(f64::NAN)
}

fn is_constant(column: &[f64], members: &[usize]) -> bool {
    let mut values = members.iter().map(|&s| value(column, s));
    let first = values.next();
    values.all(|v| Some(v) == first)
}

/// Values of `members`, shifted to mean zero.
fn centred(column: &[f64], members: &[usize]) -> Vec<f64> {
    let mut out: Vec<f64> = members.iter().map(|&s| value(column, s)).collect();
    subtract_mean(&mut out);
    out
}

/// Values of a subject that are added to their sums at once.
type Columns = [f64; 8];

/// The analysed subjects of some traits, with an orthonormal basis of `[1, covariates]`.
struct Design {
    /// Columns of the phenotype table.
    traits: Vec<usize>,
    /// Columns of the covariate table.
    covariates: Vec<usize>,
    members: Vec<usize>,
    included: Vec<bool>,
    /// The same as `included`.
    mask: Plane,
    /// Per subject: basis values, then one residual and one raw phenotype per trait; zero for
    /// subjects that are not included, and at the end of the last [`Columns`] of a subject.
    rows: Vec<Columns>,
    per_subject: usize,
    /// Width of the basis: covariates plus intercept.
    rank: usize,
    /// `R` in `[1, C] = Q R`.
    factor: Factor,
    residual_squares: Vec<f64>,
    /// Sums of the residuals and of the raw phenotypes.
    raw_sums: Vec<f64>,
}

impl Design {
    /// Without a residual degree of freedom, covariates are not fitted, because no statistic will
    /// be computed.
    fn new(
        table: &Table,
        members: &[usize],
        covariates: Vec<usize>,
        traits: Vec<usize>,
    ) -> Result<Self, Collinear> {
        let n = usize_to_f64(members.len());
        let fitted = if degrees_of_freedom(members.len(), covariates.len()) < 1.0 {
            &[]
        } else {
            covariates.as_slice()
        };
        let mut basis: Vec<Vec<f64>> = Vec::with_capacity(fitted.len());
        let mut triangle = vec![vec![n.sqrt()]];
        for (nth, &c) in fitted.iter().enumerate() {
            let column = table.covariates.get(c).map_or(&[][..], Vec::as_slice);
            let mut z = centred(column, members);
            // Scaling to a largest value of 1 keeps the squares within range.
            let largest = z.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            for v in &mut z {
                *v /= largest;
            }
            let norm = dot(&z, &z).sqrt();
            for v in &mut z {
                *v /= norm;
            }
            let mut q = z.clone();
            orthogonalise(&mut q, &basis);
            let remaining = dot(&q, &q).sqrt();
            if remaining.is_nan() || remaining < 1e-7 {
                return Err(collinear_column(&basis, &z, fitted, nth, &triangle));
            }
            for v in &mut q {
                *v /= remaining;
            }
            basis.push(q);
            let along = basis.iter().map(|q| dot(q, &z));
            triangle.push(std::iter::once(0.0).chain(along).collect());
        }
        let factor = Factor::new(triangle).map_err(|e| e.rename(fitted))?;

        let rank = fitted.len().saturating_add(1);
        let width = rank.saturating_add(traits.len().saturating_mul(2));
        let mut included = vec![false; table.n_subjects];
        for &s in members {
            if let Some(slot) = included.get_mut(s) {
                *slot = true;
            }
        }
        let mut columns = vec![vec![1.0 / n.sqrt(); members.len()]];
        let mut raw = Vec::with_capacity(traits.len());
        let mut residual_squares = Vec::with_capacity(traits.len());
        let mut residuals = Vec::with_capacity(traits.len());
        for &t in &traits {
            let y = table.phenotypes.get(t).map_or(&[][..], Vec::as_slice);
            let mut e = centred(y, members);
            let total = dot(&e, &e);
            orthogonalise(&mut e, &basis);
            let left = dot(&e, &e);
            // A constant phenotype, or one the covariates explain fully, has nothing to test.
            residual_squares.push(if left <= 1e-12 * total { 0.0 } else { left });
            residuals.push(e);
            raw.push(members.iter().map(|&s| value(y, s)).collect::<Vec<_>>());
        }
        columns.append(&mut basis);
        columns.append(&mut residuals);
        columns.append(&mut raw);
        let sums = columns.iter().skip(rank).map(|c| c.iter().sum());
        let raw_sums = sums.collect();
        let at_once = Columns::default().len();
        let per_subject = width.div_ceil(at_once);
        let stored = per_subject.saturating_mul(at_once);
        let mut rows = vec![Columns::default(); table.n_subjects.saturating_mul(per_subject)];
        let values = rows.as_flattened_mut();
        for (c, column) in columns.iter().enumerate() {
            for (&s, v) in members.iter().zip(column) {
                if let Some(slot) = values.get_mut(s.saturating_mul(stored).saturating_add(c)) {
                    *slot = *v;
                }
            }
        }
        Ok(Self {
            traits,
            covariates,
            members: members.to_vec(),
            mask: plane_of(included.iter().copied()),
            included,
            rows,
            per_subject,
            rank,
            factor,
            residual_squares,
            raw_sums,
        })
    }

    /// Basis values, and residuals followed by raw phenotypes, of an included subject.
    fn row(&self, subject: usize) -> Option<(&[f64], &[f64])> {
        if !*self.included.get(subject)? {
            return None;
        }
        let width = self
            .rank
            .saturating_add(self.traits.len().saturating_mul(2));
        let row = self.rows.chunks_exact(self.per_subject).nth(subject)?;
        row.as_flattened().get(..width)?.split_at_checked(self.rank)
    }

    fn regress(
        &self,
        table: &Table,
        site: &SiteGenotypes,
        planes: Option<&Planes>,
        out: &mut [GwasTraitResult],
    ) {
        let row = |s: u32| self.row(usize::try_from(s).ok()?);
        let removed: Vec<(&[f64], &[f64])> = site
            .missing
            .iter()
            .chain(&site.absent)
            .filter_map(|&s| row(s))
            .collect();
        let n = self.members.len().saturating_sub(removed.len());
        let as_count = |v: usize| u64::try_from(v).unwrap_or(u64::MAX);
        let (mut common, mut ac) = (0.0, 0_u64);
        if let Some(planes) = planes {
            let [one, two] = planes.carriers(&self.mask);
            let zero = as_count(n).saturating_sub(one).saturating_sub(two);
            common = commonest(zero, one, two);
            ac = two.saturating_mul(2).saturating_add(one);
        } else {
            for &(_, dosage) in site.carriers.iter().filter(|c| row(c.0).is_some()) {
                ac = ac.saturating_add(dosage.into());
            }
        }
        let sums = vectorised(
            #[inline(always)]
            || self.site_sums(site, planes, n, common),
        );
        let slopes = self.slopes(table, site, &sums, &removed);

        let haploid = site.haploid.iter().filter(|&&s| row(s).is_some()).count();
        let n = as_count(n);
        let an = n.saturating_mul(2).saturating_sub(as_count(haploid));
        let raw = sums.by_trait.iter().zip(&self.raw_sums).enumerate();
        let raw = raw.skip(self.traits.len()).map(|(i, (difference, all))| {
            let gone: f64 = removed.iter().filter_map(|(_, y)| y.get(i)).sum();
            common.mul_add(all - gone, *difference)
        });
        for ((&t, slope), xty) in self.traits.iter().zip(slopes).zip(raw) {
            if let Some(result) = out.get_mut(t) {
                *result = GwasTraitResult {
                    n,
                    ac,
                    an,
                    xty,
                    beta: slope.map(|s| s.beta),
                    se: slope.map(|s| s.se),
                    t_stat: slope.map(|s| s.t),
                    p_value: slope.map(|s| s.p),
                };
            }
        }
    }

    /// Projections of the genotype, coded as the difference from the commonest dosage. This leaves
    /// the slope as it is, sums over as few subjects as possible, and avoids cancellation when
    /// nearly everyone carries the allele.
    #[inline(always)]
    fn site_sums(
        &self,
        site: &SiteGenotypes,
        planes: Option<&Planes>,
        n: usize,
        common: f64,
    ) -> SiteSums {
        let mut sums = SiteSums {
            n,
            onto_basis: vec![0.0; self.rank],
            by_trait: vec![0.0; self.traits.len().saturating_mul(2)],
            ..SiteSums::default()
        };
        if let Some(planes) = planes {
            let others = planes.others(&self.mask, common);
            for &(_, x) in &others {
                sums.x += x;
                sums.xx += x * x;
            }
            // The sums of a few columns fit into registers.
            let per_subject = self.per_subject;
            let values = (0..per_subject).flat_map(|nth| {
                let mut sums = Columns::default();
                for &(subject, x) in &others {
                    let at = subject.saturating_mul(per_subject).saturating_add(nth);
                    if let Some(columns) = self.rows.get(at) {
                        for (sum, v) in sums.iter_mut().zip(columns) {
                            *sum += x * v;
                        }
                    }
                }
                sums
            });
            let out = sums.onto_basis.iter_mut().chain(&mut sums.by_trait);
            for (out, value) in out.zip(values) {
                *out = value;
            }
        } else {
            for &(subject, dosage) in &site.carriers {
                let subject = usize::try_from(subject).unwrap_or(usize::MAX);
                self.add(&mut sums, subject, f64::from(dosage));
            }
        }
        sums
    }

    #[inline(always)]
    fn add(&self, sums: &mut SiteSums, subject: usize, x: f64) {
        let Some((basis, traits)) = self.row(subject) else {
            return;
        };
        for (sum, v) in sums.onto_basis.iter_mut().zip(basis) {
            *sum += x * v;
        }
        for (sum, v) in sums.by_trait.iter_mut().zip(traits) {
            *sum += x * v;
        }
        sums.x += x;
        sums.xx += x * x;
    }

    /// Genotype effect on each trait, `None` where it is undefined.
    fn slopes(
        &self,
        table: &Table,
        site: &SiteGenotypes,
        sums: &SiteSums,
        removed: &[(&[f64], &[f64])],
    ) -> Vec<Option<Slope>> {
        let undefined = vec![None; self.traits.len()];
        let df = degrees_of_freedom(sums.n, self.covariates.len());
        // Both terms are whole numbers, so a constant genotype gives exactly zero.
        let varies = usize_to_f64(sums.n) * sums.xx - sums.x * sums.x > 0.5;
        if df < 1.0 || !varies {
            return undefined;
        }
        if removed.is_empty() {
            let unchanged = self
                .residual_squares
                .iter()
                .zip(&sums.by_trait)
                .map(|(&yy, &xy)| (xy, yy))
                .collect::<Vec<_>>();
            return test_genotype(&self.factor, &sums.onto_basis, sums, &unchanged, df)
                .unwrap_or(undefined);
        }
        self.downdate(sums, removed).map_or_else(
            || self.refit(table, site, sums),
            |reduced| {
                let Ok(factor) = reduced.factor else {
                    return undefined.clone();
                };
                test_genotype(&factor, &reduced.onto_basis, sums, &reduced.traits, df)
                    .unwrap_or_else(|| undefined.clone())
            },
        )
    }

    /// Projections after dropping the `removed` subjects: with `M` their basis rows, the rest have
    /// the Gram matrix `D = I - M'M = LL'`, so `Q L^-T` is orthonormal over them. `None` when too
    /// little of a predictor or trait remains.
    fn downdate(&self, sums: &SiteSums, removed: &[(&[f64], &[f64])]) -> Option<Reduced> {
        let mut gram: Vec<Vec<f64>> = (0..self.rank)
            .map(|i| {
                let mut row = vec![0.0; i];
                row.push(1.0);
                row
            })
            .collect();
        for (basis, _) in removed {
            for (row, &a) in gram.iter_mut().zip(*basis) {
                for (sum, b) in row.iter_mut().zip(*basis) {
                    *sum -= a * b;
                }
            }
        }
        let lower = cholesky(&gram, MIN_REMAINING)?;
        let onto_basis = solve_lower(&lower, &sums.onto_basis);
        let mut traits = Vec::with_capacity(self.traits.len());
        for (t, (&yy, &xy)) in self.residual_squares.iter().zip(&sums.by_trait).enumerate() {
            // Residuals are orthogonal to the basis over all subjects, so over the rest their
            // projection is minus that of the removed ones.
            let mut along = vec![0.0; self.rank];
            let mut left = yy;
            for (basis, residuals) in removed {
                let e = residuals.get(t).copied().unwrap_or(0.0);
                left -= e * e;
                for (sum, q) in along.iter_mut().zip(*basis) {
                    *sum -= e * q;
                }
            }
            let along = solve_lower(&lower, &along);
            left -= dot(&along, &along);
            if yy > 0.0 && left < MIN_REMAINING * yy {
                return None;
            }
            traits.push((
                xy - dot(&along, &onto_basis),
                if yy > 0.0 { left } else { 0.0 },
            ));
        }
        Some(Reduced {
            factor: self.factor.times_lower(&lower),
            onto_basis,
            traits,
        })
    }

    /// Fits the subjects that have a genotype at `site` from the original values.
    fn refit(&self, table: &Table, site: &SiteGenotypes, sums: &SiteSums) -> Vec<Option<Slope>> {
        let mut present = self.included.clone();
        for &s in site.missing.iter().chain(&site.absent) {
            if let Some(slot) = usize::try_from(s).ok().and_then(|s| present.get_mut(s)) {
                *slot = false;
            }
        }
        let is_present = |s: &usize| present.get(*s).copied().unwrap_or(false);
        let members: Vec<usize> = self.members.iter().copied().filter(is_present).collect();
        let constant = |&c: &usize| {
            let column = table.covariates.get(c);
            column.is_none_or(|column| is_constant(column, &members))
        };
        let undefined = vec![None; self.traits.len()];
        // plink2 reports NA when a covariate becomes constant or collinear at a site.
        if members.len() != sums.n || self.covariates.iter().any(constant) {
            return undefined;
        }
        let Ok(fresh) = Self::new(
            table,
            &members,
            self.covariates.clone(),
            self.traits.clone(),
        ) else {
            return undefined;
        };
        let mut out = vec![GwasTraitResult::default(); table.phenotypes.len()];
        let complete = SiteGenotypes {
            carriers: site.carriers.clone(),
            ..SiteGenotypes::default()
        };
        let planes = Planes::of(&complete, table.n_subjects);
        fresh.regress(table, &complete, planes.as_ref(), &mut out);
        self.traits
            .iter()
            .map(|&t| {
                let r = out.get(t)?;
                Some(Slope {
                    beta: r.beta?,
                    se: r.se?,
                    t: r.t_stat?,
                    p: r.p_value?,
                })
            })
            .collect()
    }
}

/// Sums over the subjects with a genotype at a site, for the genotype coding `x`.
#[derive(Default)]
struct SiteSums {
    /// Subjects with a genotype, the trait and all covariates.
    n: usize,
    x: f64,
    xx: f64,
    /// `Q'x`.
    onto_basis: Vec<f64>,
    /// `x'e` per trait, then `x'y`.
    by_trait: Vec<f64>,
}

/// Projections over the subjects left after a downdate.
struct Reduced {
    factor: Result<Factor, Collinear>,
    onto_basis: Vec<f64>,
    /// Per trait `(x'e, e'e)` of the residuals.
    traits: Vec<(f64, f64)>,
}

/// Subjects less intercept, covariates and genotype.
fn degrees_of_freedom(n: usize, covariates: usize) -> f64 {
    usize_to_f64(n) - usize_to_f64(covariates) - 2.0
}

/// Effects of a genotype with projection `onto_basis`; `None` when it is collinear with the
/// covariates.
fn test_genotype(
    factor: &Factor,
    onto_basis: &[f64],
    sums: &SiteSums,
    traits: &[(f64, f64)],
    df: f64,
) -> Option<Vec<Option<Slope>>> {
    let (intercept, along) = onto_basis.split_first()?;
    let total = intercept.mul_add(-*intercept, sums.xx);
    let left = total - dot(along, along);
    if !factor.admits(along, total, left) {
        return None;
    }
    let slope = |&(xy, yy): &(f64, f64)| (yy > 0.0).then(|| slope_of(left, xy, yy, df));
    Some(traits.iter().map(slope).collect())
}
