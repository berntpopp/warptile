//! Batched per-subject genotype scan for matrix exports (`VCF`, `BCF`, `PGEN`, `VCZ`) and the
//! window-batched live-carrier check used to prune orphaned alleles after a deletion.
//!
//! Genotypes come from the same `StripeScan` as region summaries, so exports and counts agree.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use rayon::prelude::*;
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, LocalSubjectId, SubjectStripeId, WindowId,
};

use crate::engine::WarptileEngine;
use crate::facts::allele_linear_locus;
use crate::genotype_scanner::GenotypeScanner;
use crate::model::LocusQuery;
use crate::query_bits::Bits;
use crate::query_phase::CellPhase;
use crate::subject_facts::{live_in_window, live_stars_in_window};

const NO_COLUMN: u32 = u32::MAX;

/// Resolved genotype of one subject for one allele. The default value means "not called".
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct GenotypeCell {
    /// Called allele copies including `*` (`0` = missing or zero-ploidy).
    pub ploidy: u8,
    /// Spanning-deletion (`*`) copies.
    pub star: u8,
    /// Copies of the queried allele.
    pub dosage: u8,
    /// Genotype quality of a carrier, `None` when missing.
    pub gq: Option<u8>,
    /// `FILTER` pass flag of a carrier.
    pub pass: bool,
    /// Phase and allele order. A missing genotype can be phased, too (`.|.`).
    pub phase: CellPhase,
}

/// Output columns of the subjects of one stripe.
#[derive(Debug, Clone, Default)]
pub(crate) struct StripeColumns {
    /// Column of each local subject, or [`NO_COLUMN`].
    by_local: Vec<u32>,
    /// Stretches `(local, column, length)` in which both ascend by one.
    runs: Vec<(usize, usize, usize)>,
}

impl StripeColumns {
    fn find_runs(&mut self) {
        for (local, &column) in self.by_local.iter().enumerate() {
            let Some(column) = known_column(column) else {
                continue;
            };
            match self.runs.last_mut() {
                Some((l, c, len)) if (*l + *len, *c + *len) == (local, column) => *len += 1,
                _ => self.runs.push((local, column, 1)),
            }
        }
    }

    pub(crate) fn column_of(&self, local: LocalSubjectId) -> Option<u32> {
        let column = *self.by_local.get(usize::from(local.0))?;
        (column != NO_COLUMN).then_some(column)
    }

    /// Sets the bits of the columns of `subjects` in `out`.
    pub(crate) fn spread(&self, subjects: &Bits, out: &mut [u64]) {
        let words = subjects.as_words();
        let word = |i: usize| words.get(i).copied().unwrap_or(0);
        for &(local, column, len) in &self.runs {
            let mut done = 0;
            while done < len {
                let (from, to) = (local + done, column + done);
                let mut bits = word(from / 64) >> (from % 64);
                if !from.is_multiple_of(64) {
                    bits |= word(from / 64 + 1) << (64 - from % 64);
                }
                let taken = (64 - to % 64).min(len - done);
                if taken < 64 {
                    bits &= (1 << taken) - 1;
                }
                if let Some(slot) = out.get_mut(to / 64) {
                    *slot |= bits << (to % 64);
                }
                done += taken;
            }
        }
    }
}

fn known_column(column: u32) -> Option<usize> {
    (column != NO_COLUMN)
        .then(|| usize::try_from(column).ok())
        .flatten()
}

/// Maps subjects onto dense output columns.
#[derive(Debug, Clone, Default)]
pub struct CohortColumns {
    by_stripe: BTreeMap<SubjectStripeId, StripeColumns>,
    len: usize,
}

impl CohortColumns {
    /// Assigns column `i` to `subjects[i]`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on an unrepresentable subject or column index.
    pub fn new(subjects: &[GlobalSubjectId]) -> Result<Self, CoreError> {
        let mut by_stripe: BTreeMap<SubjectStripeId, StripeColumns> = BTreeMap::new();
        for (idx, subject) in subjects.iter().enumerate() {
            let column = u32::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
                context: "cohort column index (u32)",
            })?;
            let local = usize::from(subject.local_id().0);
            let columns = &mut by_stripe.entry(subject.stripe_id()?).or_default().by_local;
            if columns.len() <= local {
                columns.resize(local.saturating_add(1), NO_COLUMN);
            }
            if let Some(slot) = columns.get_mut(local) {
                *slot = column;
            }
        }
        by_stripe.values_mut().for_each(StripeColumns::find_runs);
        Ok(Self {
            by_stripe,
            len: subjects.len(),
        })
    }

    /// Number of output columns.
    #[must_use]
    pub const fn len(&self) -> usize {
        self.len
    }

    /// Returns `true` when no subject is mapped.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    pub(crate) fn stripe(&self, stripe: SubjectStripeId) -> Option<&StripeColumns> {
        self.by_stripe.get(&stripe)
    }
}

impl WarptileEngine {
    /// Reader of the genotypes of `columns` at ascending loci.
    #[must_use]
    pub fn genotype_scanner<'a>(&'a self, columns: &'a CohortColumns) -> GenotypeScanner<'a> {
        GenotypeScanner::new(self.query_context(), columns)
    }

    /// One call of [`GenotypeScanner::cells`].
    ///
    /// # Errors
    /// As [`GenotypeScanner::cells`].
    pub fn scan_genotypes(
        &self,
        loci: &[LocusQuery],
        columns: &CohortColumns,
    ) -> Result<Vec<Vec<GenotypeCell>>, CoreError> {
        self.query_context().ensure_hydrated()?;
        self.genotype_scanner(columns).cells(loci)
    }

    /// Returns the subset of `candidates` that still have a live germline carrier or somatic call,
    /// ignoring calls of `exclude`. Each touched tile is loaded once.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn alleles_with_live_calls(
        &self,
        candidates: &[AlleleUid],
        exclude: Option<GlobalSubjectId>,
    ) -> Result<HashSet<AlleleUid>, CoreError> {
        let ctx = self.query_context();
        ctx.ensure_hydrated()?;
        let mut by_window: BTreeMap<WindowId, HashSet<AlleleUid>> = BTreeMap::new();
        for uid in candidates {
            if let Some((contig, pos, _)) = allele_linear_locus(uid) {
                by_window
                    .entry(WindowId::from_linear_pos(contig, pos).0)
                    .or_default()
                    .insert(*uid);
            }
        }
        let work: Vec<(WindowId, HashSet<AlleleUid>)> = by_window.into_iter().collect();
        let live: Vec<HashSet<AlleleUid>> = work
            .par_iter()
            .map(|(window, uids)| live_in_window(ctx, *window, uids, exclude))
            .collect::<Result<_, _>>()?;
        Ok(live.into_iter().flatten().collect())
    }

    /// Returns those of the `sites` (contig, 0-based position) at which a live callset calls `*`
    /// explicitly.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn sites_with_live_star_calls(
        &self,
        sites: &BTreeSet<(ContigId, u32)>,
    ) -> Result<BTreeSet<(ContigId, u32)>, CoreError> {
        let ctx = self.query_context();
        ctx.ensure_hydrated()?;
        let mut by_window: BTreeMap<WindowId, BTreeSet<u32>> = BTreeMap::new();
        for &(contig, pos) in sites {
            let window = WindowId::from_linear_pos(contig, pos).0;
            by_window.entry(window).or_default().insert(pos);
        }
        let work: Vec<(WindowId, BTreeSet<u32>)> = by_window.into_iter().collect();
        let live: Vec<BTreeSet<(ContigId, u32)>> = work
            .par_iter()
            .map(|(window, positions)| live_stars_in_window(ctx, *window, positions))
            .collect::<Result<_, CoreError>>()?;
        Ok(live.into_iter().flatten().collect())
    }
}
