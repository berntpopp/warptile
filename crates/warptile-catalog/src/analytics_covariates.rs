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

use rayon::prelude::*;
use warptile_core::CoreError;

use crate::analytics::{u64_to_f64, usize_to_f64};
use crate::analytics_blocks::vectorised;
use crate::analytics_columns::Rows;
use crate::analytics_dosages::DosageSummary;
use crate::analytics_gwas::{GwasSite, GwasTraitResult};
use crate::analytics_linalg::{
    Collinear, Factor, cholesky, collinear_column, dot, orthogonalise, solve_lower,
};
use crate::analytics_planes::{Plane, Planes, commonest, plane_of};
use crate::analytics_site_sums::{Reduced, SiteSums, degrees_of_freedom, test_genotype};
use crate::analytics_sites::SiteGenotypes;
use crate::analytics_spa::woodbury_downdate;
use crate::analytics_stats::{Slope, StudentT};
use crate::analytics_table::{Table, centred, dense_columns, is_constant, value};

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

/// Regressions of a GWAS with covariates, ready to be applied to sites.
pub(crate) struct AdjustedModel {
    table: Table,
    pub(crate) designs: Vec<Design>,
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

    /// Per site, one result per trait, in input order.
    pub(crate) fn regress(&self, sites: &[SiteGenotypes]) -> Vec<Vec<GwasTraitResult>> {
        let mut out =
            vec![vec![GwasTraitResult::default(); self.table.phenotypes.len()]; sites.len()];
        let planes = |site| Planes::of(site, self.table.n_subjects);
        let planes: Vec<Option<Planes<'_>>> = sites.iter().map(planes).collect();
        for design in &self.designs {
            design.regress_sites(&self.table, sites, &planes, &mut out);
        }
        out
    }
}

/// The analysed subjects of some traits, with an orthonormal basis of `[1, covariates]`.
pub(crate) struct Design {
    /// Columns of the phenotype table.
    pub(crate) traits: Vec<usize>,
    /// Columns of the covariate table.
    covariates: Vec<usize>,
    members: Vec<usize>,
    included: Vec<bool>,
    /// The same as `included`.
    mask: Plane,
    /// Per subject: basis values, then one residual and one raw phenotype per trait; zero for
    /// subjects that are not included.
    rows: Rows,
    /// Width of the basis: covariates plus intercept.
    pub(crate) rank: usize,
    /// `R` in `[1, C] = Q R`.
    factor: Factor,
    /// For a genotype without missing values.
    complete: StudentT,
    residual_squares: Vec<f64>,
    /// Sums of the residuals and of the raw phenotypes.
    raw_sums: Vec<f64>,
}

/// The analysed subjects with a genotype.
struct Counts {
    /// Those with 0, 1 and 2 copies.
    by_copies: [u64; 3],
    /// The dosage that most of them have.
    common: f64,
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
        let mut rows = Rows::new(table.n_subjects, width);
        for (c, column) in columns.iter().enumerate() {
            for (&s, v) in members.iter().zip(column) {
                rows.set(s, c, *v);
            }
        }
        let complete = StudentT::new(degrees_of_freedom(members.len(), covariates.len()));
        Ok(Self {
            traits,
            covariates,
            members: members.to_vec(),
            mask: plane_of(included.iter().copied()),
            included,
            rows,
            rank,
            complete,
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
        self.rows
            .of(subject)?
            .get(..width)?
            .split_at_checked(self.rank)
    }

    fn regress_sites(
        &self,
        table: &Table,
        sites: &[SiteGenotypes],
        planes: &[Option<Planes<'_>>],
        out: &mut [Vec<GwasTraitResult>],
    ) {
        const CHUNK: usize = 32;
        if sites.len() >= 64 {
            sites
                .par_chunks(CHUNK)
                .zip(planes.par_chunks(CHUNK))
                .zip(out.par_chunks_mut(CHUNK))
                .for_each(|((sites, planes), out)| {
                    self.regress_chunk(table, sites, planes, out);
                });
        } else {
            self.regress_chunk(table, sites, planes, out);
        }
    }

    fn regress_chunk(
        &self,
        table: &Table,
        sites: &[SiteGenotypes],
        planes: &[Option<Planes<'_>>],
        out: &mut [Vec<GwasTraitResult>],
    ) {
        let counts = planes.iter().zip(sites);
        let counts = counts.map(|(planes, site)| Some(self.count(planes.as_ref()?, site)));
        let counts: Vec<Option<Counts>> = counts.collect();
        let common = planes.iter().zip(&counts);
        let common = common.filter_map(|(p, counts)| Some((p.as_ref()?, counts.as_ref()?.common)));
        let sums = self
            .rows
            .weighted_sums(&common.collect::<Vec<_>>(), &self.mask);
        let mut sums = sums.into_iter();
        for ((site, counts), out) in sites.iter().zip(counts).zip(out) {
            let found = counts.and_then(|counts| Some((sums.next()?, counts)));
            self.regress(table, site, found, out);
        }
    }

    fn count(&self, planes: &Planes<'_>, site: &SiteGenotypes) -> Counts {
        let is_member = |s: &&u32| {
            let included = usize::try_from(**s).ok().and_then(|s| self.included.get(s));
            included.is_some_and(|included| *included)
        };
        let removed = site.missing.iter().chain(&site.absent);
        let n = self
            .members
            .len()
            .saturating_sub(removed.filter(is_member).count());
        let [one, two] = planes.carriers(&self.mask);
        let zero = u64::try_from(n).unwrap_or(u64::MAX);
        let zero = zero.saturating_sub(one).saturating_sub(two);
        Counts {
            by_copies: [zero, one, two],
            common: commonest(zero, one, two),
        }
    }

    /// `found` are the counts and sums of a site with planes.
    fn regress(
        &self,
        table: &Table,
        site: &SiteGenotypes,
        found: Option<(Vec<[f64; 8]>, Counts)>,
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
        let mut sums = if let Some((values, counts)) = found {
            let [_, one, two] = counts.by_copies;
            common = counts.common;
            ac = two.saturating_mul(2).saturating_add(one);
            self.sums_of_planes(&values, n, &counts)
        } else {
            for &(_, dosage) in site.carriers.iter().filter(|c| row(c.0).is_some()) {
                ac = ac.saturating_add(dosage.into());
            }
            self.sums_of_carriers(site, n)
        };
        for d in &site.differences {
            if let Some((basis, traits)) = row(d.subject) {
                sums.shift(d.copies - common, d.more, (basis, traits));
            }
        }
        let slopes = self.slopes(table, site, &sums, &removed);

        let haploid = site.haploid.iter().filter(|&&s| row(s).is_some()).count();
        let n = as_count(n);
        let an = n.saturating_mul(2).saturating_sub(as_count(haploid));
        let dosage = site.has_dosages.then(|| {
            let (x, xx) = sums.of_dosage(common);
            DosageSummary::new(n, an, x, xx)
        });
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
                    dosage,
                };
            }
        }
    }

    /// Projections of the genotype, coded as the difference from the commonest dosage. This leaves
    /// the slope as it is, sums over as few subjects as possible, and avoids cancellation when
    /// nearly everyone carries the allele.
    fn sums_of_planes(&self, values: &[[f64; 8]], n: usize, counts: &Counts) -> SiteSums {
        let mut values = values.as_flattened().iter().copied();
        let mut sums = SiteSums {
            n,
            onto_basis: values.by_ref().take(self.rank).collect(),
            by_trait: values.take(self.traits.len().saturating_mul(2)).collect(),
            ..SiteSums::default()
        };
        // Whole numbers, so that this is exact.
        for (count, copies) in counts.by_copies.into_iter().zip([0.0, 1.0, 2.0]) {
            let x = copies - counts.common;
            sums.x += u64_to_f64(count) * x;
            sums.xx += u64_to_f64(count) * x * x;
        }
        sums
    }

    /// Projections of the dosage of a rare allele.
    fn sums_of_carriers(&self, site: &SiteGenotypes, n: usize) -> SiteSums {
        let mut sums = SiteSums {
            n,
            onto_basis: vec![0.0; self.rank],
            by_trait: vec![0.0; self.traits.len().saturating_mul(2)],
            ..SiteSums::default()
        };
        vectorised(
            #[inline(always)]
            || {
                for &(subject, dosage) in &site.carriers {
                    let subject = usize::try_from(subject).unwrap_or(usize::MAX);
                    self.add(&mut sums, subject, f64::from(dosage));
                }
            },
        );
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
        let squares = usize_to_f64(sums.n) * sums.xx;
        // Without dosages both terms are whole numbers, so a constant genotype gives exactly zero.
        let least = if site.differences.is_empty() {
            0.5
        } else {
            1e-12 * squares
        };
        let varies = squares - sums.x * sums.x > least;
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
            return test_genotype(
                &self.factor,
                &sums.onto_basis,
                sums,
                &unchanged,
                &self.complete,
            )
            .unwrap_or(undefined);
        }
        let vif = self.factor.max_vif();
        if let Some(fast) = woodbury_downdate(
            sums,
            &self.residual_squares,
            removed,
            vif,
            MIN_REMAINING,
            df,
        ) {
            return fast;
        }
        self.downdate(sums, removed).map_or_else(
            || self.refit(table, site, sums),
            |r| {
                let Ok(factor) = r.factor else {
                    return undefined.clone();
                };
                test_genotype(&factor, &r.onto_basis, sums, &r.traits, &StudentT::new(df))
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
        let mut out = [vec![GwasTraitResult::default(); table.phenotypes.len()]];
        let complete = [SiteGenotypes {
            carriers: site.carriers.clone(),
            planes: site.planes.clone(),
            differences: site.differences.clone(),
            ..SiteGenotypes::default()
        }];
        let planes = complete
            .each_ref()
            .map(|site| Planes::of(site, table.n_subjects));
        fresh.regress_sites(table, &complete, &planes, &mut out);
        let [out] = out;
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
