//! What the genotypes on the sex chromosomes say about the sex of the subjects.

use std::collections::BTreeSet;

use warptile_core::{
    ContigPloidyKind, CoreError, GlobalSubjectId, ModalitySlot, PrecedenceOrder, VariantClass,
    WindowId,
};

use crate::analytics_depth::DepthFilter;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site, map_windows_in_order};
use crate::engine::WarptileEngine;
use crate::query::QueryContext;
use crate::query_window::RegionRequest;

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
    /// Positions of chrY with a genotype.
    pub y_called: u32,
}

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
        let index = usize::try_from(subject).ok();
        index.and_then(|i| self.without.get(i)) == Some(&true)
    }

    fn done(&mut self, missing: &[u32]) {
        for subject in missing {
            let flag = usize::try_from(*subject).ok();
            if let Some(flag) = flag.and_then(|i| self.without.get_mut(i)) {
                *flag = false;
            }
        }
    }

    fn add_x(&mut self, site: &SiteGenotypes) {
        let missing = self.missing(site);
        let number = |n: usize| f64::from(u32::try_from(n).unwrap_or(u32::MAX));
        let haploid: BTreeSet<u32> = site.haploid.iter().copied().collect();
        let haploid_called = haploid.iter().filter(|s| !self.is_missing(**s)).count();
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
        if copies > 1.0 && frequency > 0.0 && frequency < 1.0 {
            // Without the bias from estimating the frequency in the same subjects.
            let het = 2.0 * frequency * (1.0 - frequency) * copies / (copies - 1.0);
            increase(&mut self.x_sites);
            self.x_expected_hom += 1.0 - het;
            for subject in &haploid {
                if !self.is_missing(*subject)
                    && let Some(genotypes) = self.get(*subject)
                {
                    increase(&mut genotypes.x_haploid);
                }
            }
            for subject in &missing {
                if let Some(genotypes) = self.get(*subject) {
                    // Turned around when all counts are summed up.
                    increase(&mut genotypes.x_called);
                    genotypes.x_expected_hom += 1.0 - het;
                }
            }
        }
        // The ratio of heterozygous to homozygous carriers needs no frequency.
        for (subject, dosage) in &site.carriers {
            if self.is_missing(*subject) {
                continue;
            }
            let het = *dosage == 1 && !haploid.contains(subject);
            if let Some(genotypes) = self.get(*subject) {
                increase(if het {
                    &mut genotypes.x_het
                } else {
                    &mut genotypes.x_hom_alt
                });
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

impl WarptileEngine {
    /// Counts the genotypes on the sex chromosomes outside the pseudoautosomal regions, at positions
    /// with one alternative allele. The registered karyotypes have no influence.
    ///
    /// # Errors
    /// Returns errors of the subject registry, and `.wtl` storage or decoding errors.
    pub fn sex_evidence(
        &self,
        modality: Option<ModalitySlot>,
        depth: Option<DepthFilter>,
    ) -> Result<SexEvidence, CoreError> {
        let mut index = SubjectIndex::live(self, modality)?;
        if let Some(depth) = depth {
            index.require_depth(depth);
        }
        // A subject registered without chrY would otherwise be absent there.
        let mut partitions = self.partitions.clone();
        partitions.karyotypes.clear();
        let ctx = QueryContext {
            partitions: &partitions,
            ..self.query_context()
        };
        let kind = |w: &WindowId| ctx.manifest.contig_kind(w.contig);
        let mut windows = self.gwas_windows(GwasRegion::default());
        windows.retain(|w| matches!(kind(w), ContigPloidyKind::ChrX | ContigPloidyKind::ChrY));
        let mut all = Counts::new(index.subjects.len());
        map_windows_in_order(
            &windows,
            |window| {
                let on_x = kind(window) == ContigPloidyKind::ChrX;
                self.leaving_tile_cache(*window, || {
                    sex_counts(ctx, &index, *window, modality, on_x)
                })
            },
            |counts| all.merge(&counts),
        )?;
        Ok(all.finish(index.subjects))
    }
}

fn sex_counts(
    ctx: QueryContext<'_>,
    index: &SubjectIndex,
    window: WindowId,
    modality: Option<ModalitySlot>,
    on_x: bool,
) -> Result<Counts, CoreError> {
    let request = RegionRequest {
        contig: window.contig,
        range: 0..u32::MAX,
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: modality,
        alleles: None,
    };
    let mut counts = Counts::new(index.subjects.len());
    // Whether a position has one allele shows only at the next.
    let mut waiting: Option<SiteGenotypes> = None;
    let mut several: Option<u32> = None;
    let par = &ctx.manifest.par;
    let mut add = |site: Option<SiteGenotypes>| {
        if let Some(site) = site {
            if on_x {
                counts.add_x(&site);
            } else {
                counts.add_y(&site);
            }
        }
    };
    for_each_site(ctx, index, window, &request, |site| {
        let pos = site.pos;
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
    Ok(counts)
}
