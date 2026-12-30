//! Common alleles as bits: which subjects have one copy, two copies and no genotype.
//!
//! Kinship, linkage disequilibrium and principal components read the store through
//! [`common_sites`], so that they agree on the sites and the genotypes.

use crate::AnalyticsEngine;
use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{
    AlleleUid, ContigId, ContigPloidyKind, CoreError, GlobalSubjectId, ModalitySlot,
    PrecedenceOrder, VariantClass, WindowId,
};

use crate::analytics::usize_to_f64;
use crate::analytics_depth::DepthFilter;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_loco_memory::as_u64;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use warptile_catalog::AssumeHomRef;
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::facts::allele_linear_locus;
use warptile_catalog::query_window::RegionRequest;

/// Alleles by the window that has their genotypes.
pub type AllelesByWindow = BTreeMap<WindowId, BTreeSet<AlleleUid>>;

/// The window of an allele with a position on a chromosome.
#[must_use]
pub fn allele_window(uid: &AlleleUid) -> Option<WindowId> {
    let (contig, pos, _) = allele_linear_locus(uid)?;
    Some(WindowId::from_linear_pos(contig, pos).0)
}

/// Which sites are common enough, and have enough genotypes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SiteLimits {
    /// Smallest frequency of the rarer allele.
    pub min_maf: f64,
    /// Smallest part of the subjects with a genotype.
    pub min_call_rate: f64,
}

/// Genotypes of an allele, one bit per subject in each plane.
pub(crate) struct SitePlanes {
    words: usize,
    /// One copy, then two copies, then no genotype.
    pub(crate) planes: Vec<u64>,
    /// Subjects in each plane.
    pub(crate) counts: [u32; 3],
    /// Subjects with a genotype.
    pub(crate) called: u32,
    /// Of the alternative allele. Not a number without genotypes.
    pub(crate) frequency: f64,
}

impl SitePlanes {
    /// `None` if the site is outside of the limits, or if everybody has the same allele.
    pub(crate) fn within(
        limits: SiteLimits,
        site: &SiteGenotypes,
        subjects: usize,
    ) -> Option<Self> {
        // Most alleles are too rare, which their carriers alone show.
        let without = site.missing.len().saturating_add(site.absent.len());
        let called = usize_to_f64(subjects.saturating_sub(without));
        let is_listed = site.planes.iter().all(Vec::is_empty);
        if is_listed && usize_to_f64(site.carriers.len()) < limits.min_maf * called * 0.99 {
            return None;
        }
        let planes = Self::new(site, subjects);
        let rarer = planes.frequency.min(1.0 - planes.frequency);
        let usable = f64::from(planes.called) >= limits.min_call_rate * usize_to_f64(subjects)
            && rarer >= limits.min_maf
            && rarer > 0.0;
        usable.then_some(planes)
    }

    pub(crate) fn new(site: &SiteGenotypes, subjects: usize) -> Self {
        let words = subjects.div_ceil(64);
        let mut planes = vec![0_u64; words.saturating_mul(3)];
        let (het, others) = planes.split_at_mut(words);
        let (hom, missing) = others.split_at_mut(words);
        let mark = |plane: &mut [u64], subject: u32| {
            let word = usize::try_from(subject >> 6).ok();
            if let Some(word) = word.and_then(|i| plane.get_mut(i)) {
                *word |= 1 << (subject & 63);
            }
        };
        for &(subject, dosage) in &site.carriers {
            mark(if dosage == 1 { &mut *het } else { &mut *hom }, subject);
        }
        for (plane, more) in [&mut *het, &mut *hom].into_iter().zip(&site.planes) {
            for (word, more) in plane.iter_mut().zip(more) {
                *word |= more;
            }
        }
        // Half of a genotype and `*` say too little about a pair.
        for list in [&site.missing, &site.absent, &site.haploid, &site.star] {
            for subject in list {
                mark(missing, *subject);
            }
        }
        let mut counts = [0_u32; 3];
        for ((het, hom), missing) in het.iter_mut().zip(hom).zip(missing) {
            (*het, *hom) = (*het & !*missing, *hom & !*missing);
            for (count, word) in counts.iter_mut().zip([*het, *hom, *missing]) {
                *count = count.saturating_add(word.count_ones());
            }
        }
        let [het, hom, missing] = counts;
        let called = u32::try_from(subjects).unwrap_or(u32::MAX);
        let called = called.saturating_sub(missing);
        Self {
            words,
            planes,
            counts,
            called,
            frequency: (0.5 * f64::from(het) + f64::from(hom)) / f64::from(called),
        }
    }

    /// One copy, two copies, no genotype.
    pub(crate) fn split(&self) -> [&[u64]; 3] {
        let (het, others) = self.planes.split_at_checked(self.words).unwrap_or_default();
        let (hom, missing) = others.split_at_checked(self.words).unwrap_or_default();
        [het, hom, missing]
    }
}

/// People and alleles of an analysis of common alleles.
pub struct SitePlan {
    pub(crate) index: SubjectIndex,
    pub(crate) modality: Option<ModalitySlot>,
    region: GwasRegion,
    /// All if `None`.
    pub(crate) alleles: Option<AllelesByWindow>,
    /// Optional whitelist of contigs (e.g. canonical human autosomes `1..=22`, `#72.1`).
    allowed_contigs: Option<BTreeSet<ContigId>>,
    /// Optional 0-based BED intervals restricting which loci are visited (`#72.1`).
    intervals: Option<AssumeHomRef>,
    /// Windows that can hold alleles overlapping `intervals`, to be used in place of the
    /// start-based window check when the caller knows the longest allele of each window.
    allowed_windows: Option<BTreeSet<WindowId>>,
    /// Whether positions with several of the alleles are used.
    shared_positions: bool,
}

impl SitePlan {
    /// For the genotypes of `people`, of the `modality` or else of the best that a person has.
    ///
    /// # Errors
    /// Returns [`CoreError`] for subjects beyond the last stripe.
    pub fn new(
        people: Vec<GlobalSubjectId>,
        modality: Option<ModalitySlot>,
    ) -> Result<Self, CoreError> {
        let mut index = SubjectIndex::new(people)?;
        index.accept_planes();
        Ok(Self {
            index,
            modality,
            region: GwasRegion::default(),
            alleles: None,
            allowed_contigs: None,
            intervals: None,
            allowed_windows: None,
            shared_positions: false,
        })
    }

    /// Treats genotypes without enough reads as missing.
    pub fn require_depth(&mut self, filter: DepthFilter) {
        self.index.require_depth(filter);
    }

    /// Reads only positions of `region`, and only `alleles` if they are given.
    pub fn restrict(&mut self, region: GwasRegion, alleles: Option<AllelesByWindow>) {
        self.region = region;
        self.alleles = alleles;
    }

    /// Reads only these of the alleles in its region.
    pub fn keep_alleles(&mut self, alleles: AllelesByWindow) {
        self.alleles = Some(alleles);
    }

    /// Restricts scanning to contigs contained in `contigs` (e.g. canonical autosomes `1..=22`).
    pub fn restrict_contigs(&mut self, contigs: BTreeSet<ContigId>) {
        self.allowed_contigs = Some(contigs);
    }

    /// Restricts scanning to loci covered by `intervals` (parsed from a `--bed` / `--regions` file).
    pub fn restrict_intervals(&mut self, intervals: AssumeHomRef) {
        self.intervals = Some(intervals);
    }

    /// Reads only these windows of `intervals`, which include those before an interval that have
    /// a longer allele reaching into it.
    pub fn restrict_windows(&mut self, windows: BTreeSet<WindowId>) {
        self.allowed_windows = Some(windows);
    }

    /// Whether explicit genomic target intervals are configured on this plan.
    pub(crate) const fn has_intervals(&self) -> bool {
        self.intervals.is_some()
    }

    /// Also uses positions with several of the alleles.
    pub const fn share_positions(&mut self) {
        self.shared_positions = true;
    }

    /// The genomic region filter configured on this plan.
    pub(crate) const fn region(&self) -> GwasRegion {
        self.region
    }

    /// Whether positions with multiple alternative alleles are retained.
    pub(crate) const fn shared_positions(&self) -> bool {
        self.shared_positions
    }

    /// The people in the order of the results.
    #[must_use]
    pub fn subjects(&self) -> &[GlobalSubjectId] {
        &self.index.subjects
    }

    /// Number of the alleles, if they are listed.
    pub(crate) fn count_alleles(&self) -> usize {
        let windows = self.alleles.iter().flat_map(|all| all.values());
        windows.map(BTreeSet::len).sum()
    }

    /// How many windows may be read ahead if their genotypes should take at most `memory` bytes, with
    /// up to `sites` sites in each.
    pub(crate) fn windows_ahead(&self, memory: u64, sites: usize) -> usize {
        let of_window = self.bytes_per_site().saturating_mul(as_u64(sites));
        usize::try_from(memory / of_window.max(1)).unwrap_or(usize::MAX)
    }

    /// Bytes of the planes of a site.
    pub(crate) fn bytes_per_site(&self) -> u64 {
        as_u64(self.index.subjects.len().div_ceil(64)).saturating_mul(24)
    }
}

/// Windows on autosomes with alleles of `plan`.
pub(crate) fn common_windows(
    engine: &WarptileEngine,
    plan: &SitePlan,
) -> Result<Vec<WindowId>, CoreError> {
    let ctx = engine.query_context();
    ctx.ensure_hydrated()?;
    let mut windows = engine.gwas_windows(plan.region);
    windows.retain(|w| ctx.manifest.contig_kind(w.contig) == ContigPloidyKind::Autosome);
    if let Some(allowed) = &plan.allowed_contigs {
        windows.retain(|w| allowed.contains(&w.contig));
    }
    if let Some(allowed) = &plan.allowed_windows {
        windows.retain(|w| allowed.contains(w));
    } else if let Some(intervals) = &plan.intervals {
        windows.retain(|w| intervals.overlaps_window(*w));
    }
    if let Some(alleles) = &plan.alleles {
        windows.retain(|w| alleles.contains_key(w));
    }
    Ok(windows)
}

/// Number of the alleles of `plan` that it reads.
pub(crate) fn alleles_read(engine: &WarptileEngine, plan: &SitePlan) -> Result<usize, CoreError> {
    let range = plan.region.range();
    let is_read =
        |uid: &&AlleleUid| allele_linear_locus(uid).is_some_and(|(_, pos, _)| range.contains(&pos));
    let windows = common_windows(engine, plan)?.into_iter();
    let alleles = windows.filter_map(|window| plan.alleles.as_ref()?.get(&window));
    Ok(alleles
        .map(|here| here.iter().filter(is_read).count())
        .sum())
}

/// What `make` finds at the positions of `window` that have one alternative allele, ascending.
pub(crate) fn common_sites<T>(
    engine: &WarptileEngine,
    plan: &SitePlan,
    window: WindowId,
    make: impl Fn(&SiteGenotypes) -> Option<T>,
) -> Result<Vec<T>, CoreError> {
    let alleles = plan.alleles.as_ref().and_then(|all| all.get(&window));
    let request = RegionRequest {
        contig: window.contig,
        range: plan.region.range(),
        order: PrecedenceOrder::default_for_class(VariantClass::Snv),
        only: plan.modality,
        alleles,
    };
    let mut out: Vec<T> = Vec::new();
    // The position before, and whether its only allele is the last of `out`.
    let mut before: Option<(u32, bool)> = None;
    engine.leaving_tile_cache(window, || {
        for_each_site(
            engine.query_context(),
            &plan.index,
            window,
            &request,
            |site| {
                if let Some(intervals) = &plan.intervals {
                    let span = site
                        .uid
                        .as_ref()
                        .and_then(allele_linear_locus)
                        .map_or(1, |(_, _, len)| len.max(1));
                    if !intervals.covers_span(window.contig, site.pos, span) {
                        return Ok(());
                    }
                }
                if !plan.shared_positions
                    && let Some((pos, kept)) = &mut before
                    && *pos == site.pos
                {
                    if std::mem::take(kept) {
                        out.pop();
                    }
                    return Ok(());
                }
                let found = make(site);
                before = Some((site.pos, found.is_some()));
                out.extend(found);
                Ok(())
            },
        )
    })?;
    Ok(out)
}

/// Swaps the rows and columns of 64 x 64 bits.
pub(crate) fn transpose(square: &mut [u64; 64]) {
    let (mut width, mut mask) = (32_usize, 0xFFFF_FFFF_u64);
    while width > 0 {
        for rows in square.chunks_exact_mut(2 * width) {
            let (upper, lower) = rows.split_at_mut(width);
            for (a, b) in upper.iter_mut().zip(lower) {
                let swapped = (*a >> width ^ *b) & mask;
                *a ^= swapped << width;
                *b ^= swapped;
            }
        }
        width /= 2;
        mask ^= mask << width;
    }
}
