//! Counts how many subjects of each group have a genotype of some kind, for chosen alleles.
//!
//! Groups are bit masks per stripe. They are intersected with the planes of [`WindowScan`], so the
//! counts agree with every other read path. Single subjects are visited only for conditions on the
//! genotype quality of carriers, and to list those that a condition leaves open.

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, ModalitySlot, PrecedenceOrder, SubjectStripeId,
    SubthresholdWitness, VariantClass, WindowId,
};
use warptile_stripe::SitePlane;

use crate::analytics_depth_levels::{
    DepthCursor, DepthLevelChange, DepthLevels, DepthStates, IndexedLevels,
};
use crate::analytics_group_condition::{ConditionRow, GenotypeCondition, GroupVerdict};
use crate::analytics_group_members::{AlleleTally, ClassCounts, Members, insert, is_in};
use crate::analytics_group_reads::{
    KnownReads, KnownReadsByAllele, OpenLists, OpenSubjects, ReadsPart, add_others,
};
use crate::engine::WarptileEngine;
use crate::facts::allele_scan_locus;
use crate::query_eval::ExpectedPloidy;
use crate::query_stripe::StripeScan;
use crate::query_window::{RegionRequest, Visit, WindowScan};

/// Counts the subjects of a group for whom a condition holds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GroupTest {
    /// Index into the groups of the [`GroupPlan`].
    pub group: usize,
    /// Only callsets of this technology count, and subjects without one have no genotype. `None`
    /// combines all by their order of precedence.
    pub technology: Option<ModalitySlot>,
    /// Which subjects count.
    pub condition: GenotypeCondition,
    /// Also gives [`GroupCount::alleles`].
    pub alleles: bool,
}

/// Result of a [`GroupTest`] for one allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct GroupCount {
    /// Subjects of the group that meet the condition.
    pub count: u32,
    /// Subjects of the group with a copy of the locus.
    pub with_copy: u32,
    /// Alleles of the subjects with a genotype whose coverage meets the condition, if asked for.
    pub alleles: AlleleTally,
}

/// A genotype for which [`GroupVerdict::Open`] leaves a test undecided.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OpenGenotype {
    /// Index of the test.
    pub test: usize,
    /// The subject.
    pub subject: GlobalSubjectId,
    /// Technology of the callset with the genotype.
    pub modality: ModalitySlot,
    /// Number that the condition gave.
    pub case: u16,
    /// Reads of the allele, for a subject without it. `None` for carriers.
    pub witness: Option<SubthresholdWitness>,
}

/// Results of all tests for one allele.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlleleGroupCounts {
    /// Zero-based position.
    pub pos_0based: u32,
    /// Identifier.
    pub allele_uid: AlleleUid,
    /// One entry per test. Subjects of `open` and `open_others` are not counted.
    pub counts: Vec<GroupCount>,
    /// Carriers, and others with a witness, whose tests are not decided.
    pub open: Vec<OpenGenotype>,
    /// Subjects without the allele and without a witness whose tests are not decided.
    pub open_others: Vec<OpenSubjects>,
}

struct StripeGroups {
    /// All live subjects of the stripe.
    live: Vec<u64>,
    /// By group, if it has subjects here.
    groups: Vec<Option<Members>>,
}

/// Groups of subjects for [`WarptileEngine::group_genotypes`]. It describes the store as it was when
/// the plan was made, so that changes of the store need a new plan.
pub struct GroupPlan {
    sizes: Vec<u32>,
    stripes: BTreeMap<SubjectStripeId, StripeGroups>,
    depth: Option<IndexedLevels>,
}

impl GroupPlan {
    /// Prepares `groups`, which may overlap. Subjects that are not live are left out.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if a subject cannot map to a stripe.
    pub fn new<G>(engine: &WarptileEngine, groups: &[G]) -> Result<Self, CoreError>
    where
        for<'g> &'g G: IntoIterator<Item = &'g GlobalSubjectId>,
    {
        let mut live: BTreeMap<SubjectStripeId, Vec<u64>> = BTreeMap::new();
        for subject in engine.live_subjects(None)? {
            let words = live.entry(subject.stripe_id()?).or_default();
            insert(words, subject.local_id());
        }
        let stripes = live.into_iter().map(|(id, live)| {
            let groups = groups.iter().map(|_| None).collect();
            (id, StripeGroups { live, groups })
        });
        let mut stripes: BTreeMap<SubjectStripeId, StripeGroups> = stripes.collect();
        let mut sizes = Vec::new();
        for (nth, group) in groups.iter().enumerate() {
            let mut masks: BTreeMap<SubjectStripeId, Vec<u64>> = BTreeMap::new();
            for subject in group {
                let (id, local) = (subject.stripe_id()?, subject.local_id());
                if stripes.get(&id).is_some_and(|s| is_in(&s.live, local)) {
                    insert(masks.entry(id).or_default(), local);
                }
            }
            let mut size = 0_u32;
            for (id, mask) in masks {
                let members = Members::new(&mask);
                size = size.saturating_add(members.size);
                let stripe = stripes.get_mut(&id);
                if let Some(slot) = stripe.and_then(|s| s.groups.get_mut(nth)) {
                    *slot = Some(members);
                }
            }
            sizes.push(size);
        }
        stripes.retain(|_, s| s.groups.iter().any(Option::is_some));
        Ok(Self {
            sizes,
            stripes,
            depth: None,
        })
    }

    /// Gives the coverage that conditions on it need.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if a subject cannot map to a stripe.
    pub fn set_depth(&mut self, levels: DepthLevels) -> Result<(), CoreError> {
        let is_live = |subject: GlobalSubjectId| {
            let stripe = subject.stripe_id().ok();
            let stripe = stripe.and_then(|id| self.stripes.get(&id));
            stripe.is_some_and(|s| is_in(&s.live, subject.local_id()))
        };
        self.depth = Some(IndexedLevels::new(levels, is_live)?);
        Ok(())
    }

    /// Number of live subjects of each group.
    #[must_use]
    pub fn sizes(&self) -> &[u32] {
        &self.sizes
    }
}

/// Tests of one technology.
struct ScanTests<'t> {
    technology: Option<ModalitySlot>,
    /// Index and group of each test.
    tests: Vec<(usize, usize)>,
    parts: Vec<Part<'t>>,
    /// Sets of coverage states that the parts use.
    depths: Vec<DepthStates>,
    by_filter: bool,
    by_quality: bool,
    has_open: bool,
}

/// What a test asks of the subjects in some states of coverage.
struct Part<'t> {
    test: usize,
    group: usize,
    row: &'t ConditionRow,
    /// Index into [`ScanTests::depths`], or `None` if the coverage does not matter.
    depth: Option<usize>,
    /// Whether to count alleles, too.
    alleles: bool,
}

impl<'t> ScanTests<'t> {
    fn new(technology: Option<ModalitySlot>, all: &'t [GroupTest]) -> Self {
        let mut out = Self {
            technology,
            tests: Vec::new(),
            parts: Vec::new(),
            depths: Vec::new(),
            by_filter: false,
            by_quality: false,
            has_open: false,
        };
        for (test, of) in all.iter().enumerate() {
            if of.technology != technology {
                continue;
            }
            out.tests.push((test, of.group));
            out.by_filter |= of.condition.needs_filter();
            out.by_quality |= of.condition.needs_gq();
            out.has_open |= of.condition.has_open();
            for (states, row) in of.condition.rows() {
                if row.is_never() {
                    continue;
                }
                let depth = of.condition.needs_depth().then(|| {
                    let known = out.depths.iter().position(|d| d == states);
                    known.unwrap_or_else(|| {
                        out.depths.push(*states);
                        out.depths.len().saturating_sub(1)
                    })
                });
                out.parts.push(Part {
                    test,
                    group: of.group,
                    row,
                    depth,
                    alleles: of.alleles && row.noncarrier() == GroupVerdict::Holds,
                });
            }
        }
        // Parts that need the same counts follow each other.
        out.parts.sort_by_key(|p| (p.group, p.depth));
        out.tests.sort_by_key(|&(test, group)| (group, test));
        out
    }

    /// Whether the reads of calls without the allele matter.
    fn by_other_reads(&self) -> bool {
        self.parts.iter().any(|part| part.row.needs_other_reads())
    }

    /// Whether [`Visit::Called`] tells enough.
    fn needs_planes_only(&self) -> bool {
        let needs_scan = self.by_quality || self.has_open || self.by_other_reads();
        self.technology.is_none() && !needs_scan && self.depths.is_empty()
    }
}

/// Data of one stripe at one allele.
#[derive(Clone, Copy)]
enum Source<'v, 'a> {
    Nothing,
    /// The carriers, and the subjects whose genotype is missing.
    Called(Option<&'v SitePlane>, &'v [u16]),
    Scan(&'v StripeScan<'a>, AlleleUid),
}

/// One stripe at one allele, with everything needed to count there.
struct Cell<'v, 'a> {
    groups: &'v [Option<Members>],
    source: Source<'v, 'a>,
    /// Subjects whose karyotype has no copy of the locus.
    no_copy: &'v [u64],
    /// Subjects by coverage, one mask for each of [`ScanTests::depths`].
    depth: &'v [Vec<u64>],
    /// What is known about the reads of the allele.
    reads: Option<&'v Vec<KnownReads>>,
}

impl Cell<'_, '_> {
    fn members(&self, group: usize) -> Option<&Members> {
        self.groups.get(group)?.as_ref()
    }

    /// Subjects without a copy of the locus.
    fn absent(&self, members: &Members) -> u32 {
        let is_possible = match self.source {
            Source::Called(..) => false,
            Source::Nothing => !self.no_copy.is_empty(),
            Source::Scan(scan, _) => !self.no_copy.is_empty() || scan.state.zero_ploidy > 0,
        };
        if is_possible {
            self.count(members, None, false).no_copy
        } else {
            0
        }
    }

    fn count(&self, members: &Members, among: Option<&[u64]>, by_filter: bool) -> ClassCounts {
        match self.source {
            Source::Nothing => members.in_nothing(self.no_copy, among),
            Source::Called(plane, rejected) => members.in_called(plane, rejected, by_filter),
            Source::Scan(scan, _) => members.in_scan(scan, self.no_copy, among, by_filter),
        }
    }

    /// Alleles of `members`, of whom `counts` are the genotypes.
    fn alleles(
        &self,
        members: &Members,
        among: Option<&[u64]>,
        counts: &ClassCounts,
    ) -> AlleleTally {
        match self.source {
            Source::Nothing => AlleleTally::default(),
            Source::Called(..) => AlleleTally::of_called(counts),
            Source::Scan(scan, _) => members.alleles_in_scan(scan, among),
        }
    }

    /// Adds the subjects of this stripe to `totals`, where `with_copy` counts those without a copy
    /// until all stripes are done.
    fn add(&self, tests: &ScanTests<'_>, totals: &mut [GroupCount], open: &mut OpenLists<'_>) {
        let mut last = None;
        for &(test, group) in &tests.tests {
            if let (Some(members), Some(total)) = (self.members(group), totals.get_mut(test)) {
                let absent = match last {
                    Some((of, absent)) if of == group => absent,
                    _ => self.absent(members),
                };
                last = Some((group, absent));
                total.with_copy = total.with_copy.saturating_add(absent);
            }
        }
        let mut last = None;
        let mut listed = Vec::new();
        let mut by_reads = Vec::new();
        for part in &tests.parts {
            let Some(members) = self.members(part.group) else {
                continue;
            };
            let among = part.depth.map(|set| self.depth.get(set));
            let among = among.map(|mask| mask.map_or(&[][..], Vec::as_slice));
            let key = (part.group, part.depth);
            let counts = match last {
                Some((of, counts)) if of == key => counts,
                _ => self.count(members, among, tests.by_filter),
            };
            last = Some((key, counts));
            let mut met = part.row.others(&counts);
            if part.row.needs_other_reads() && counts.noncarrier > 0 {
                by_reads.push(ReadsPart {
                    test: part.test,
                    row: part.row,
                    members,
                    among,
                });
            }
            // Uncompacted calls are listed for `FILTER`, too, as repeated ones can disagree.
            let is_hot = matches!(self.source, Source::Scan(scan, _) if scan.hot.is_some());
            if part.row.needs_gq() || part.row.has_open() || (is_hot && part.row.needs_filter()) {
                if counts.carriers() > 0 {
                    listed.push((part, members, among));
                }
            } else {
                met = met.saturating_add(part.row.carriers(&counts));
            }
            if let Some(total) = totals.get_mut(part.test) {
                total.count = total.count.saturating_add(met);
                if part.alleles {
                    total.alleles.add(self.alleles(members, among, &counts));
                }
            }
        }
        if let Source::Scan(scan, uid) = self.source
            && !by_reads.is_empty()
        {
            add_others(scan, uid, self.reads, &by_reads, open, |test, met| {
                if let Some(total) = totals.get_mut(test) {
                    total.count = total.count.saturating_add(met);
                }
            });
        }
        if let Source::Scan(scan, uid) = self.source
            && !listed.is_empty()
        {
            let calls = scan.stripe_locus(Some(uid));
            calls.for_each_call(&scan.state, |modality, local, gq, pass| {
                let dosage = scan.dose.dosage_of(local.0);
                if dosage == 0 {
                    return;
                }
                let is_het = dosage == 1 && scan.state.dip.contains(local.0);
                for (part, members, among) in &listed {
                    let verdict = part.row.carrier(is_het, pass, gq);
                    if verdict == GroupVerdict::Fails
                        || !members.contains(local)
                        || !among.is_none_or(|m| is_in(m, local))
                    {
                        continue;
                    }
                    if let GroupVerdict::Open(case) = verdict {
                        open.genotypes.push(OpenGenotype {
                            test: part.test,
                            subject: GlobalSubjectId::from_stripe_and_local(scan.stripe, local),
                            modality,
                            case,
                            witness: None,
                        });
                    } else if let Some(total) = totals.get_mut(part.test) {
                        total.count = total.count.saturating_add(1);
                    }
                }
            });
        }
    }
}

/// Subjects by stripe whose karyotype has no copy of a contig, outside and inside the
/// pseudoautosomal regions.
type WithoutCopy = BTreeMap<SubjectStripeId, [Vec<u64>; 2]>;

impl WarptileEngine {
    /// Counts for each test the subjects of its group that meet its condition, for those of
    /// `alleles` that lie in `window`, ascending by position and allele. Alleles that nobody
    /// carries, or that the store does not know, are counted as well. Carriers that a condition leaves
    /// open are listed.
    ///
    /// Genotypes are those of [`Self::scan_genotypes`] with the modality precedence of `class`. The
    /// window is read once per technology of the tests. Conditions on the genotype quality and those
    /// that leave carriers open take longest, and coverage is read only for conditions that need it.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if a test names a group that `plan` does not have or needs
    /// coverage without [`GroupPlan::set_depth`], or errors of reading the coverage and `.wtl` tiles.
    pub fn group_genotypes(
        &self,
        plan: &GroupPlan,
        window: WindowId,
        alleles: &BTreeSet<AlleleUid>,
        tests: &[GroupTest],
        class: VariantClass,
    ) -> Result<Vec<AlleleGroupCounts>, CoreError> {
        let known = KnownReadsByAllele::default();
        self.group_genotypes_with_reads(plan, window, alleles, tests, class, &known)
    }

    /// Like [`Self::group_genotypes`], for conditions that depend on the reads of calls without the
    /// allele. `known` tells which of them are known to have few reads if they have no witness.
    ///
    /// # Errors
    /// Same as [`Self::group_genotypes`].
    pub fn group_genotypes_with_reads(
        &self,
        plan: &GroupPlan,
        window: WindowId,
        alleles: &BTreeSet<AlleleUid>,
        tests: &[GroupTest],
        class: VariantClass,
        known: &KnownReadsByAllele,
    ) -> Result<Vec<AlleleGroupCounts>, CoreError> {
        if let Some(test) = tests.iter().find(|t| t.group >= plan.sizes.len()) {
            return Err(CoreError::NotFound(format!("sample group {}", test.group)));
        }
        let needs_depth = tests.iter().any(|t| t.condition.needs_depth());
        if needs_depth && plan.depth.is_none() {
            return Err(CoreError::NotFound("coverage of the samples".to_owned()));
        }
        let sites: BTreeSet<(u32, AlleleUid)> = alleles
            .iter()
            .filter_map(|&uid| {
                let (contig, pos) = allele_scan_locus(&uid)?;
                (WindowId::from_linear_pos(contig, pos).0 == window).then_some((pos, uid))
            })
            .collect();
        let (Some(first), Some(last)) = (sites.first(), sites.last()) else {
            return Ok(Vec::new());
        };
        let mut request = RegionRequest {
            contig: window.contig,
            range: first.0..last.0.saturating_add(1),
            order: PrecedenceOrder::default_for_class(class),
            only: None,
            alleles: Some(alleles),
        };
        let empty = |(pos_0based, allele_uid)| AlleleGroupCounts {
            pos_0based,
            allele_uid,
            counts: vec![GroupCount::default(); tests.len()],
            open: Vec::new(),
            open_others: Vec::new(),
        };
        let mut out: Vec<AlleleGroupCounts> = sites.into_iter().map(empty).collect();
        let depth = plan.depth.as_ref().filter(|_| needs_depth);
        let changes = depth.map(|d| d.changes(window)).transpose()?;
        let changes = changes.unwrap_or_default();
        let without_copy = self.without_copy(plan, window)?;
        let technologies: BTreeSet<_> = tests.iter().map(|t| t.technology).collect();
        self.leaving_tile_cache(window, || {
            technologies.into_iter().try_for_each(|technology| {
                request.only = technology;
                let tests = ScanTests::new(technology, tests);
                let work = GroupScan {
                    plan,
                    window,
                    tests: &tests,
                    changes: &changes,
                    without_copy: &without_copy,
                    known,
                };
                self.count_groups(&work, &request, &mut out)
            })
        })?;
        for site in &mut out {
            for (count, test) in site.counts.iter_mut().zip(tests) {
                let size = plan.sizes.get(test.group).copied().unwrap_or(0);
                count.with_copy = size.saturating_sub(count.with_copy);
            }
        }
        Ok(out)
    }

    fn without_copy(&self, plan: &GroupPlan, window: WindowId) -> Result<WithoutCopy, CoreError> {
        let ctx = self.query_context();
        let stripes = plan.stripes.iter().map(|(&id, stripe)| {
            let expected = ExpectedPloidy::new(ctx, window.contig, id, stripe.live.len())?;
            Ok((id, [false, true].map(|par| expected.without_copy(par))))
        });
        stripes.collect()
    }

    /// Reads the window for the tests of one technology.
    fn count_groups(
        &self,
        work: &GroupScan<'_>,
        request: &RegionRequest<'_>,
        out: &mut [AlleleGroupCounts],
    ) -> Result<(), CoreError> {
        let ctx = self.query_context();
        let (tests, stripes) = (work.tests, &work.plan.stripes);
        let is_member = |stripe| stripes.contains_key(&stripe);
        let mut scan = WindowScan::load_stripes(ctx, work.window, request, is_member)?;
        if tests.by_quality {
            scan.load_exact_quality()?;
        }
        if tests.by_other_reads() {
            scan.load_witnesses()?;
        }
        if tests.needs_planes_only() {
            scan.expect_called(|stripe| stripes.get(&stripe).map(|s| s.live.as_slice()));
        }
        let levels = work.plan.depth.as_ref();
        let levels = levels.filter(|_| !tests.depths.is_empty());
        let mut depth = levels.map(|levels| {
            let live = stripes.iter().map(|(id, s)| (*id, s.live.as_slice()));
            DepthCursor::new(levels, work.changes, &tests.depths, live)
        });
        let scanned = scan.stripe_ids();
        let mut add =
            |site: &mut AlleleGroupCounts, id: SubjectStripeId, source: Source<'_, '_>| {
                let Some(stripe) = stripes.get(&id) else {
                    return;
                };
                if let Some(depth) = &mut depth {
                    depth.seek(site.pos_0based);
                }
                let in_par = ctx.in_par(work.window.contig, site.pos_0based);
                let no_copy = work.without_copy.get(&id);
                let no_copy = no_copy.map_or(
                    &[][..],
                    |[outside, inside]| {
                        if in_par { inside } else { outside }
                    },
                );
                let cell = Cell {
                    groups: &stripe.groups,
                    source,
                    no_copy,
                    depth: depth.as_ref().map_or(&[], |d| d.masks(id)),
                    reads: work.known.get(&site.allele_uid),
                };
                let mut open = OpenLists {
                    genotypes: &mut site.open,
                    subjects: &mut site.open_others,
                };
                cell.add(tests, &mut site.counts, &mut open);
            };
        scan.visit(|event| {
            match event {
                Visit::Stripe { site, scan, .. } => {
                    if let Some(site) = out.get_mut(site) {
                        let source = Source::Scan(scan, site.allele_uid);
                        add(site, scan.stripe, source);
                    }
                }
                Visit::Called {
                    site,
                    stripe,
                    plane,
                    rejected,
                    ..
                } => {
                    if let Some(site) = out.get_mut(site) {
                        add(site, stripe, Source::Called(plane, rejected));
                    }
                }
                Visit::PositionDone(sites) => {
                    for site in out.get_mut(sites).into_iter().flatten() {
                        for &id in stripes.keys().filter(|id| !scanned.contains(id)) {
                            add(site, id, Source::Nothing);
                        }
                    }
                }
            }
            Ok(())
        })
    }
}

/// What [`WarptileEngine::count_groups`] needs besides the request.
struct GroupScan<'a> {
    plan: &'a GroupPlan,
    window: WindowId,
    tests: &'a ScanTests<'a>,
    changes: &'a [DepthLevelChange],
    without_copy: &'a WithoutCopy,
    known: &'a KnownReadsByAllele,
}
