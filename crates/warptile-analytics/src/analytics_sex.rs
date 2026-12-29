//! What the genotypes on the sex chromosomes say about the sex of the subjects.

use crate::AnalyticsEngine;
use warptile_core::{
    ContigPloidyKind, CoreError, GlobalSubjectId, ModalitySlot, PrecedenceOrder, VariantClass,
    WINDOW_SIZE_BP, WindowId,
};

use crate::analytics_depth::DepthFilter;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_site_planes::AllelesByWindow;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use warptile_catalog::AssumeHomRef;
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::ordered::map_in_order;
use warptile_catalog::query::QueryContext;
use warptile_catalog::query_window::RegionRequest;

/// Minimum minor allele frequency for common non-PAR chrX sites used to compute unbiased `X_F`
/// (`#72.3`). Falls back to all polymorphic sites when fewer than [`MIN_COMMON_X_SITES`] qualify.
const COMMON_X_MIN_MAF: f64 = 0.05;
/// Minimum common chrX sites required before preferring the common-SNP `X_F` subset (`#72.3`).
const MIN_COMMON_X_SITES: u32 = 100;

/// Genotypes of a subject outside the pseudoautosomal regions.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SexGenotypes {
    /// Positions of chrX with a genotype.
    pub x_called: u32,
    pub x_het: u32,
    /// Without the reference allele.
    pub x_hom_alt: u32,
    /// Genotypes with one copy, which also count as homozygous.
    pub x_haploid: u32,
    /// Homozygous positions expected in a subject with two different copies.
    pub x_expected_hom: f64,
    /// Over how many parts of chrX of `PART_BP` the positions with a genotype spread: the number of
    /// parts if all have as many, and 1 if nearly all are in one.
    pub x_parts: f64,
    /// Positions of chrY with a genotype.
    pub y_called: u32,
    /// Positions of chrY carrying at least one alternate allele (robust to `0/0` padding, `#72.3`).
    pub y_alt: u32,
}

/// Length of the parts of chrX for [`SexGenotypes::x_parts`]. Few people have the same chrX from both
/// parents over several of them.
const PART_BP: u64 = 5_000_000;

impl SexGenotypes {
    /// Inbreeding coefficient of chrX: about 0 with two different copies, 1 with one.
    #[must_use]
    pub fn x_inbreeding(&self) -> Option<f64> {
        let called = f64::from(self.x_called);
        let hom = called - f64::from(self.x_het);
        let expected = called - self.x_expected_hom;
        (expected > 0.5).then(|| (hom - self.x_expected_hom) / expected)
    }
}

/// Genotypes on the sex chromosomes of all live subjects, whatever sex they were registered with.
#[derive(Debug, Clone, PartialEq)]
pub struct SexEvidence {
    /// Ascending.
    pub subjects: Vec<GlobalSubjectId>,
    /// In the order of `subjects`.
    pub genotypes: Vec<SexGenotypes>,
    /// Positions of chrX that differ between subjects.
    pub x_sites: u32,
    /// Positions of chrY with data.
    pub y_sites: u32,
}

/// Counts of a part of the positions. Those that hold for almost everyone are kept once.
struct Counts {
    genotypes: Vec<SexGenotypes>,
    x_sites: u32,
    x_expected_hom: f64,
    y_sites: u32,
    /// Subjects without a genotype at the current position.
    without: Vec<bool>,
    /// Subjects with one copy of the locus at the last position, which are usually those of the next.
    haploid: Vec<u32>,
    /// The same as one flag for each subject.
    is_haploid: Vec<bool>,
    /// Positions counted for all of `haploid` but not yet in the genotypes.
    haploid_sites: u32,
}

fn is_set(flags: &[bool], subject: u32) -> bool {
    let index = usize::try_from(subject).ok();
    index.and_then(|i| flags.get(i)) == Some(&true)
}

fn increase(count: &mut u32) {
    *count = count.saturating_add(1);
}

impl Counts {
    fn new(subjects: usize) -> Self {
        Self {
            genotypes: vec![SexGenotypes::default(); subjects],
            x_sites: 0,
            x_expected_hom: 0.0,
            y_sites: 0,
            without: vec![false; subjects],
            haploid: Vec::new(),
            is_haploid: vec![false; subjects],
            haploid_sites: 0,
        }
    }

    fn get(&mut self, subject: u32) -> Option<&mut SexGenotypes> {
        self.genotypes.get_mut(usize::try_from(subject).ok()?)
    }

    /// Subjects without a genotype, each once.
    fn missing(&mut self, site: &SiteGenotypes) -> Vec<u32> {
        let mut missing = Vec::new();
        // `*` does not tell whether both copies are the same.
        for subject in site.missing.iter().chain(&site.absent).chain(&site.star) {
            let flag = usize::try_from(*subject).ok();
            if let Some(flag) = flag.and_then(|i| self.without.get_mut(i))
                && !std::mem::replace(flag, true)
            {
                missing.push(*subject);
            }
        }
        missing
    }

    fn is_missing(&self, subject: u32) -> bool {
        is_set(&self.without, subject)
    }

    fn set_haploid(&mut self, haploid: &[u32]) {
        if self.haploid == haploid {
            return;
        }
        self.count_haploid();
        for (list, value) in [(self.haploid.as_slice(), false), (haploid, true)] {
            for subject in list {
                let flag = usize::try_from(*subject).ok();
                if let Some(flag) = flag.and_then(|i| self.is_haploid.get_mut(i)) {
                    *flag = value;
                }
            }
        }
        self.haploid.clear();
        self.haploid.extend_from_slice(haploid);
    }

    /// Counts the positions since the last call, or since the haploid subjects changed.
    fn count_haploid(&mut self) {
        let sites = std::mem::take(&mut self.haploid_sites);
        for (genotypes, haploid) in self.genotypes.iter_mut().zip(&self.is_haploid) {
            if *haploid {
                genotypes.x_haploid = genotypes.x_haploid.wrapping_add(sites);
            }
        }
    }

    fn done(&mut self, missing: &[u32]) {
        for subject in missing {
            let flag = usize::try_from(*subject).ok();
            if let Some(flag) = flag.and_then(|i| self.without.get_mut(i)) {
                *flag = false;
            }
        }
    }

    fn add_x(&mut self, site: &SiteGenotypes, min_maf: f64) {
        let missing = self.missing(site);
        let number = |n: usize| f64::from(u32::try_from(n).unwrap_or(u32::MAX));
        self.set_haploid(&site.haploid);
        let without = missing.iter().filter(|s| is_set(&self.is_haploid, **s));
        let haploid_called = self.haploid.len().saturating_sub(without.count());
        let called = self.genotypes.len().saturating_sub(missing.len());
        // Copies of the chromosome with a genotype, and those with the other allele.
        let copies = 2.0 * number(called) - number(haploid_called);
        let mut alternative = 0.0;
        for (subject, dosage) in &site.carriers {
            if !self.is_missing(*subject) {
                alternative += f64::from(*dosage);
            }
        }
        let frequency = alternative / copies;
        let maf = frequency.min(1.0 - frequency);
        let passes = copies > 1.0 && frequency > 0.0 && frequency < 1.0 && maf >= min_maf;
        if passes {
            // Without the bias from estimating the frequency in the same subjects.
            let het = 2.0 * frequency * (1.0 - frequency) * copies / (copies - 1.0);
            increase(&mut self.x_sites);
            self.x_expected_hom += 1.0 - het;
            increase(&mut self.haploid_sites);
            for subject in &missing {
                let is_haploid = is_set(&self.is_haploid, *subject);
                if let Some(genotypes) = self.get(*subject) {
                    // Turned around when all counts are summed up.
                    increase(&mut genotypes.x_called);
                    genotypes.x_expected_hom += 1.0 - het;
                    // `count_haploid` adds this position for them, too.
                    let less = genotypes.x_haploid.wrapping_sub(is_haploid.into());
                    genotypes.x_haploid = less;
                }
            }
        }
        // The ratio of heterozygous to homozygous carriers needs no frequency (when min_maf == 0),
        // or tracks the same common-SNP subset when min_maf > 0.
        if min_maf == 0.0 || passes {
            for (subject, dosage) in &site.carriers {
                if self.is_missing(*subject) {
                    continue;
                }
                let het = *dosage == 1 && !is_set(&self.is_haploid, *subject);
                if let Some(genotypes) = self.get(*subject) {
                    increase(if het {
                        &mut genotypes.x_het
                    } else {
                        &mut genotypes.x_hom_alt
                    });
                }
            }
        }
        self.done(&missing);
    }

    fn add_y(&mut self, site: &SiteGenotypes) {
        increase(&mut self.y_sites);
        let missing = self.missing(site);
        for subject in &missing {
            if let Some(genotypes) = self.get(*subject) {
                increase(&mut genotypes.y_called);
            }
        }
        for &(subject, dosage) in &site.carriers {
            if dosage > 0
                && !self.is_missing(subject)
                && let Some(genotypes) = self.get(subject)
            {
                increase(&mut genotypes.y_alt);
            }
        }
        self.done(&missing);
    }

    fn merge(&mut self, other: &Self) {
        self.x_sites = self.x_sites.saturating_add(other.x_sites);
        self.x_expected_hom += other.x_expected_hom;
        self.y_sites = self.y_sites.saturating_add(other.y_sites);
        for (sum, more) in self.genotypes.iter_mut().zip(&other.genotypes) {
            sum.x_called = sum.x_called.saturating_add(more.x_called);
            sum.x_het = sum.x_het.saturating_add(more.x_het);
            sum.x_hom_alt = sum.x_hom_alt.saturating_add(more.x_hom_alt);
            sum.x_haploid = sum.x_haploid.saturating_add(more.x_haploid);
            sum.x_expected_hom += more.x_expected_hom;
            sum.y_called = sum.y_called.saturating_add(more.y_called);
            sum.y_alt = sum.y_alt.saturating_add(more.y_alt);
        }
    }

    /// Turns the counts of missing genotypes into those of genotypes.
    fn finish(self, subjects: Vec<GlobalSubjectId>) -> SexEvidence {
        let genotypes = self.genotypes.into_iter().map(|g| SexGenotypes {
            x_called: self.x_sites.saturating_sub(g.x_called),
            x_expected_hom: self.x_expected_hom - g.x_expected_hom,
            y_called: self.y_sites.saturating_sub(g.y_called),
            ..g
        });
        SexEvidence {
            subjects,
            genotypes: genotypes.collect(),
            x_sites: self.x_sites,
            y_sites: self.y_sites,
        }
    }
}

/// Genotypes on the parts of chrX. Windows come in their order.
struct Parts {
    part: Option<u64>,
    /// Positions of the current part, and those without a genotype by subject.
    sites: u32,
    without: Vec<u32>,
    /// Sum of the squares of the genotypes of each part.
    squares: Vec<f64>,
}

impl Parts {
    fn new(subjects: usize) -> Self {
        Self {
            part: None,
            sites: 0,
            without: vec![0; subjects],
            squares: vec![0.0; subjects],
        }
    }

    fn add(&mut self, window: WindowId, counts: &Counts) {
        let part = u64::from(window.window_idx) * u64::from(WINDOW_SIZE_BP) / PART_BP;
        if self.part != Some(part) {
            self.close();
            self.part = Some(part);
        }
        self.sites = self.sites.saturating_add(counts.x_sites);
        for (sum, more) in self.without.iter_mut().zip(&counts.genotypes) {
            // The positions without a genotype, until all counts are summed up.
            *sum = sum.saturating_add(more.x_called);
        }
    }

    fn close(&mut self) {
        let sites = std::mem::take(&mut self.sites);
        for (sum, without) in self.squares.iter_mut().zip(&mut self.without) {
            let called = sites.saturating_sub(std::mem::take(without));
            *sum += f64::from(called).powi(2);
        }
    }

    fn finish(mut self, genotypes: &mut [SexGenotypes]) {
        self.close();
        for (genotypes, squares) in genotypes.iter_mut().zip(self.squares) {
            if squares > 0.0 {
                genotypes.x_parts = f64::from(genotypes.x_called).powi(2) / squares;
            }
        }
    }
}

/// Implementation of [`crate::AnalyticsEngine::sex_evidence`].
pub(crate) fn sex_evidence(
    engine: &WarptileEngine,
    modality: Option<ModalitySlot>,
    depth: Option<DepthFilter>,
    people: Option<&[GlobalSubjectId]>,
) -> Result<SexEvidence, CoreError> {
    sex_evidence_filtered(engine, modality, depth, people, None, None)
}

/// Like [`crate::AnalyticsEngine::sex_evidence`], with optional allele (`--where`) and target BED
/// (`--bed`) filters (`#72.3`). Prefers common (`MAF >= 0.05`) non-PAR chrX sites when at least
/// `100` qualify, falling back to all polymorphic sites on tiny cohorts.
///
/// # Errors
/// Returns errors of the subject registry, and `.wtl` storage or decoding errors.
pub fn sex_evidence_filtered(
    engine: &WarptileEngine,
    modality: Option<ModalitySlot>,
    depth: Option<DepthFilter>,
    people: Option<&[GlobalSubjectId]>,
    alleles: Option<&AllelesByWindow>,
    intervals: Option<&AssumeHomRef>,
) -> Result<SexEvidence, CoreError> {
    let mut index = SubjectIndex::live_among(engine, modality, people)?;
    if let Some(depth) = depth {
        index.require_depth(depth);
    }
    // A subject registered without chrY would otherwise be absent there.
    engine.with_default_karyotypes(|ctx| {
        ctx.ensure_hydrated()?;
        let kind = |w: &WindowId| ctx.manifest.contig_kind(w.contig);
        let mut windows = engine.gwas_windows(GwasRegion::default());
        windows.retain(|w| matches!(kind(w), ContigPloidyKind::ChrX | ContigPloidyKind::ChrY));
        if let Some(intervals) = intervals {
            windows.retain(|w| intervals.overlaps_window(*w));
        }
        if let Some(alleles) = alleles {
            windows.retain(|w| alleles.contains_key(w));
        }
        let n = index.subjects.len();
        let (mut all, mut common) = (Counts::new(n), Counts::new(n));
        let (mut parts_all, mut parts_common) = (Parts::new(n), Parts::new(n));
        map_in_order(
            &windows,
            |window| {
                let on_x = kind(window) == ContigPloidyKind::ChrX;
                let win_alleles = alleles.and_then(|a| a.get(window));
                engine.leaving_tile_cache(*window, || {
                    sex_counts(ctx, &index, *window, modality, on_x, win_alleles, intervals)
                        .map(|(c_all, c_com)| (on_x.then_some(*window), c_all, c_com))
                })
            },
            |(window_of_x, c_all, c_com)| {
                if let Some(window) = window_of_x {
                    parts_all.add(window, &c_all);
                    parts_common.add(window, &c_com);
                }
                all.merge(&c_all);
                common.merge(&c_com);
                Ok(())
            },
        )?;
        let (chosen, parts) = if common.x_sites >= MIN_COMMON_X_SITES {
            // Preserve chrY totals from `all` (chrY is identical in both).
            common.y_sites = all.y_sites;
            for (dst, src) in common.genotypes.iter_mut().zip(&all.genotypes) {
                dst.y_called = src.y_called;
                dst.y_alt = src.y_alt;
            }
            (common, parts_common)
        } else {
            (all, parts_all)
        };
        let mut out = chosen.finish(index.subjects);
        parts.finish(&mut out.genotypes);
        Ok(out)
    })
}

fn sex_counts(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    window: WindowId,
    modality: Option<ModalitySlot>,
    on_x: bool,
    alleles: Option<&std::collections::BTreeSet<warptile_core::AlleleUid>>,
    intervals: Option<&AssumeHomRef>,
) -> Result<(Counts, Counts), CoreError> {
    let request = RegionRequest {
        contig: window.contig,
        range: 0..u32::MAX,
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: modality,
        alleles,
    };
    let n = index.subjects.len();
    let (mut counts_all, mut counts_common) = (Counts::new(n), Counts::new(n));
    // Whether a position has one allele shows only at the next.
    let mut waiting: Option<SiteGenotypes> = None;
    let mut several: Option<u32> = None;
    let par = &ctx.manifest.par;
    let mut add = |site: Option<SiteGenotypes>| {
        if let Some(site) = site {
            if on_x {
                counts_all.add_x(&site, 0.0);
                counts_common.add_x(&site, COMMON_X_MIN_MAF);
            } else {
                counts_all.add_y(&site);
            }
        }
    };
    for_each_site(ctx, index, window, &request, |site| {
        let pos = site.pos;
        if let Some(intervals) = intervals
            && !intervals.covers(window.contig, pos)
        {
            return Ok(());
        }
        if several == Some(pos) || waiting.as_ref().is_some_and(|w| w.pos == pos) {
            several = Some(pos);
            waiting = None;
            return Ok(());
        }
        let shared = if on_x {
            par.is_x_par(pos)
        } else {
            par.is_y_par(pos)
        };
        add(waiting.take());
        waiting = (!shared).then(|| site.clone());
        Ok(())
    })?;
    add(waiting);
    counts_all.count_haploid();
    counts_common.count_haploid();
    Ok((counts_all, counts_common))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn counts_of_subjects_with_one_copy_follow_their_changes() {
        let mut counts = Counts::new(4);
        let sites: [(&[u32], &[u32]); 4] =
            [(&[1, 3], &[]), (&[1, 3], &[3, 0]), (&[1], &[]), (&[], &[1])];
        for (haploid, missing) in sites {
            counts.add_x(
                &SiteGenotypes {
                    haploid: haploid.to_vec(),
                    missing: missing.to_vec(),
                    carriers: vec![(1, 1), (2, 1)],
                    ..SiteGenotypes::default()
                },
                0.0,
            );
        }
        counts.count_haploid();
        let found = counts.finish(Vec::new()).genotypes;
        let haploid: Vec<u32> = found.iter().map(|g| g.x_haploid).collect();
        assert_eq!(haploid, [0, 3, 0, 1]);
        let called: Vec<u32> = found.iter().map(|g| g.x_called).collect();
        assert_eq!(called, [3, 3, 4, 3]);
        let het: Vec<u32> = found.iter().map(|g| g.x_het).collect();
        assert_eq!(het, [0, 0, 4, 0]);
    }
}
