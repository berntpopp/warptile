//! Groups of samples that an expression names.

use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;

use serde_json::json;
use warptile_analytics::{GroupPlan, GroupTest};
use warptile_catalog::{AlleleGenotype, GenotypeCondition, GroupVerdict, WarptileEngine};
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};

use super::people::Tested;
use crate::args::technology_name;
use crate::coverage_layer::{Coverage, SubjectCoverage};
use crate::filter::{
    self, AttributeTest, DepthLevels, Genotype, Group, GroupFacts, Outcomes, SampleFilter,
    SampleNames, SampleTest, Verdict, parse_definition,
};
use crate::run_record;
use crate::sample_columns::Sample;
use crate::sample_lookup::SampleLookup;
use crate::saved_groups::SavedGroup;
use crate::store_meta::StoreMeta;
use crate::subject_table::is_missing;
use crate::tags::column_of;
use crate::traits::case_status;

/// Attribute that tells cases from controls.
const STATUS: &str = "status";

/// Subjects in ascending order.
pub type Members = Vec<GlobalSubjectId>;

/// Where a group with a name comes from, and who is in it.
enum Origin {
    /// The persons with a value in this column of the sample table.
    Tag(String),
    /// Given with `--group`.
    Option(SampleFilter),
    /// Saved with the store, with the condition as written. It can have become useless, which matters
    /// only to those who use it.
    Saved(String, Result<SampleFilter, String>),
}

struct NamedGroup {
    origin: Origin,
    members: OnceCell<Result<Members, String>>,
}

/// The samples of a store.
pub struct Groups<'a> {
    pub(super) meta: &'a StoreMeta,
    pub(super) live: &'a [GlobalSubjectId],
    /// Samples with a callset, by technology.
    technologies: BTreeMap<ModalitySlot, Members>,
    pub(super) lookup: SampleLookup<'a>,
    names: Vec<String>,
    named: BTreeMap<String, NamedGroup>,
    /// Whether each live sample is a case, if known.
    status: OnceCell<Result<Vec<Option<bool>>, String>>,
    coverage: OnceCell<Result<Coverage, String>>,
    pub(super) attributes: Vec<String>,
    tested: Option<&'a Tested>,
}

impl SampleNames for Groups<'_> {
    fn has(&self, name: &str) -> bool {
        self.sample(name).is_ok()
    }

    /// The names of the live samples, and `id:NUMBER` for those that no name of their own finds.
    fn all(&self) -> Vec<String> {
        let names = self.live.iter().map(|subject| {
            let name = self.meta.samples.get(subject.0).map(Sample::name);
            let name = name.filter(|n| self.lookup.resolve(n) == Ok(Some(*subject)));
            name.map_or_else(|| format!("id:{}", subject.0), str::to_owned)
        });
        names.collect()
    }
}

impl<'a> Groups<'a> {
    /// `live` are the subjects to choose from, ascending, and `named` has groups as `NAME=EXPR`, where
    /// the expression is about `attributes`, stored groups and those before it. `tested` are the people of an association test.
    pub fn new(
        engine: &WarptileEngine,
        meta: &'a StoreMeta,
        live: &'a [GlobalSubjectId],
        attributes: &[String],
        named: &[String],
        tested: Option<&'a Tested>,
    ) -> Result<Self, CoreError> {
        let mut out =
            Self::with_saved(engine, meta, live, attributes, &meta.saved_groups().read()?)?;
        out.tested = tested;
        for text in named {
            out.add_given(text)?;
        }
        Ok(out)
    }

    /// Same as [`Self::new`] with the groups `saved` instead of those of the store, and no others.
    ///
    /// # Errors
    /// Returns [`CoreError`] if the persons cannot be read.
    pub fn with_saved(
        engine: &WarptileEngine,
        meta: &'a StoreMeta,
        live: &'a [GlobalSubjectId],
        attributes: &[String],
        saved: &[SavedGroup],
    ) -> Result<Self, CoreError> {
        let mut technologies = BTreeMap::new();
        for slot in ModalitySlot::ALL {
            let members = engine.live_subjects(Some(slot))?;
            if !members.is_empty() {
                technologies.insert(slot, members);
            }
        }
        let mut out = Self {
            meta,
            lookup: SampleLookup::new(meta, live),
            live,
            technologies,
            names: Vec::new(),
            named: BTreeMap::new(),
            status: OnceCell::new(),
            coverage: OnceCell::new(),
            attributes: attributes.to_vec(),
            tested: None,
        };
        for tag in meta.samples.tag_names() {
            out.insert(tag.to_owned(), Origin::Tag(column_of(tag)));
        }
        for SavedGroup { name, condition } in saved {
            let filter = SampleFilter::of_group(name, condition, attributes, &out.names, &no_list);
            let filter = filter.map_err(|e| e.to_string());
            out.insert(name.clone(), Origin::Saved(condition.clone(), filter));
        }
        Ok(out)
    }

    /// Adds a group of `--group`.
    fn add_given(&mut self, text: &str) -> Result<(), CoreError> {
        let (name, condition) = parse_definition(text)?;
        let known = self.named.get(&name).map(|group| match group.origin {
            Origin::Option(_) => "is given twice",
            Origin::Tag(_) => "has the name of a tag of this store",
            Origin::Saved(..) => "has the name of a group that is saved with this store",
        });
        if let Some(problem) = known {
            return Err(CoreError::Codec(format!("--group {name} {problem}")));
        }
        let (attributes, names) = (&self.attributes, &self.names);
        let filter = SampleFilter::of_group(&name, &condition, attributes, names, &read_list)?;
        self.check(&filter)?;
        self.insert(name, Origin::Option(filter));
        Ok(())
    }

    fn insert(&mut self, name: String, origin: Origin) {
        let members = OnceCell::new();
        self.names.push(name.clone());
        self.named.insert(name, NamedGroup { origin, members });
    }

    /// Reads a condition of `option` on the attributes and groups.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] with the place of a mistake.
    pub fn filter(&self, option: &str, condition: &str) -> Result<SampleFilter, CoreError> {
        let (attributes, groups) = (&self.attributes, &self.names);
        let filter = SampleFilter::compile(option, condition, attributes, groups, &read_list)?;
        self.check(&filter)?;
        if run_record::is_wanted() {
            for group in filter.names().1 {
                self.members(group).map_err(CoreError::Codec)?;
            }
        }
        Ok(filter)
    }

    /// Finds out whether the samples have what [`Self::truth`] needs.
    fn check(&self, filter: &SampleFilter) -> Result<(), CoreError> {
        let (_, groups) = filter.names();
        if groups
            .iter()
            .any(|g| matches!(g, Group::Cases | Group::Controls))
        {
            self.status().map_err(CoreError::Codec)?;
        }
        for group in groups {
            if let Group::Named(name) = group
                && let Some(filter) = self.condition_of(name).map_err(CoreError::Codec)?
            {
                self.check(filter)?;
            }
        }
        Ok(())
    }

    /// The condition of a group, which tags do not have.
    fn condition_of(&self, name: &str) -> Result<Option<&SampleFilter>, String> {
        match self.named.get(name).map(|group| &group.origin) {
            Some(Origin::Option(filter) | Origin::Saved(_, Ok(filter))) => Ok(Some(filter)),
            Some(Origin::Saved(_, Err(problem))) => Err(format!(
                "the saved group {name} cannot be used any more: {problem}"
            )),
            Some(Origin::Tag(_)) | None => Ok(None),
        }
    }

    /// Why each saved group cannot be used, if so.
    pub fn saved(&self) -> BTreeMap<String, Option<String>> {
        let saved = self.named.iter();
        let saved = saved.filter(|(_, group)| matches!(group.origin, Origin::Saved(..)));
        let saved = saved.map(|(name, _)| {
            let problem = self.members(&Group::Named(name.clone())).err();
            (name.clone(), problem)
        });
        saved.collect()
    }

    /// Truth of a condition for a sample. The membership of a group is unknown if its own condition
    /// is.
    pub fn truth(&self, filter: &SampleFilter, subject: GlobalSubjectId) -> Outcomes {
        let is_case = |wanted: bool| {
            let status = self
                .status()
                .ok()
                .zip(self.live.binary_search(&subject).ok());
            let status = status.and_then(|(status, i)| status.get(i).copied().flatten());
            status.map_or(Outcomes::UNKNOWN, |is_case| Outcomes::of(is_case == wanted))
        };
        let is_in = |group: &Group| match group {
            Group::Everyone => Outcomes::TRUE,
            Group::Cases => is_case(true),
            Group::Controls => is_case(false),
            Group::Named(name) => match self.named.get(name).map(|group| &group.origin) {
                Some(Origin::Tag(column)) => {
                    let sample = self.meta.samples.get(subject.0);
                    Outcomes::of(sample.is_some_and(|s| s.attribute(column).is_some()))
                }
                Some(Origin::Option(filter) | Origin::Saved(_, Ok(filter))) => {
                    self.truth(filter, subject)
                }
                Some(Origin::Saved(_, Err(_))) | None => Outcomes::UNKNOWN,
            },
            _ => Outcomes::UNKNOWN,
        };
        filter.outcome(&|name| self.attribute(subject, name), &is_in)
    }

    /// Adds the attributes that a condition compares, but that the sample does not have.
    pub fn missing<'f>(
        &'f self,
        filter: &'f SampleFilter,
        subject: GlobalSubjectId,
        out: &mut BTreeSet<&'f str>,
    ) {
        let (attributes, groups) = filter.names();
        let status = groups
            .iter()
            .any(|g| matches!(g, Group::Cases | Group::Controls));
        let attributes = attributes.into_iter().chain(status.then_some(STATUS));
        out.extend(attributes.filter(|name| self.attribute(subject, name).is_none()));
        for group in groups {
            if let Group::Named(name) = group
                && let Ok(Some(filter)) = self.condition_of(name)
            {
                self.missing(filter, subject, out);
            }
        }
    }

    /// Names of the tags, the saved groups and those of `--group`.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    pub fn technologies(&self) -> impl Iterator<Item = ModalitySlot> {
        self.technologies.keys().copied()
    }

    fn attribute(&self, subject: GlobalSubjectId, name: &str) -> Option<&'a str> {
        let sample = self.meta.samples.get(subject.0)?;
        sample.attribute(name).filter(|v| !is_missing(v))
    }

    fn by_attribute(&self, test: &AttributeTest) -> Members {
        let live = self.live.iter().copied();
        live.filter(|s| test.admits(self.attribute(*s, &test.attribute)))
            .collect()
    }

    fn status(&self) -> Result<&Vec<Option<bool>>, String> {
        let read = || {
            let values = self.live.iter().map(|s| self.attribute(*s, STATUS));
            case_status(STATUS, values.collect()).map_err(|e| message(&e))
        };
        self.status.get_or_init(read).as_ref().map_err(Clone::clone)
    }

    fn with_status(&self, wanted: bool) -> Result<Members, String> {
        let status = self.live.iter().zip(self.status()?);
        let status = status.filter(|(_, is_case)| **is_case == Some(wanted));
        Ok(status.map(|(subject, _)| *subject).collect())
    }

    fn tested(&self) -> Result<&'a Tested, String> {
        let message = "only gwas and gene-test have the group tested, of the people they test";
        self.tested.ok_or_else(|| message.to_owned())
    }

    fn tested_with(&self, status: usize) -> Result<Members, String> {
        let members = self.tested()?.by_status.as_ref();
        let members = members.and_then(|both| both.get(status)).cloned();
        let message = "tested_cases and tested_controls need --case-control and only one trait";
        members.ok_or_else(|| message.to_owned())
    }

    /// Members of the group with this name, or the sample.
    pub fn named(&self, name: &str) -> Result<Members, String> {
        let given = || {
            if self.names.iter().any(|n| n == name) {
                Group::Named(name.to_owned())
            } else {
                Group::Sample(name.to_owned())
            }
        };
        self.members(&Group::fixed(name).unwrap_or_else(given))
    }

    /// Whether the store has a tag or saved group of this name.
    pub(super) fn is_stored(&self, name: &str) -> bool {
        let group = self.named.get(name).map(|group| &group.origin);
        matches!(group, Some(Origin::Tag(_) | Origin::Saved(..)))
    }

    /// Whether the command line gives a group this name.
    pub(super) fn is_given(&self, name: &str) -> bool {
        let group = self.named.get(name).map(|group| &group.origin);
        matches!(group, Some(Origin::Option(_)))
    }

    /// The live sample with this name or `id:NUMBER`.
    pub(super) fn sample(&self, name: &str) -> Result<GlobalSubjectId, String> {
        let subject = self.lookup.resolve(name)?;
        let subject = subject.filter(|s| self.live.binary_search(s).is_ok());
        subject.ok_or_else(|| format!("there is no sample {name:?}"))
    }

    /// The members of a group with a name, which the run record notes.
    fn find(&self, name: &str, group: &NamedGroup) -> Result<Members, String> {
        if let Some(filter) = self.condition_of(name)? {
            self.check(filter).map_err(|e| message(&e))?;
        }
        let named = Group::Named(name.to_owned());
        let filter = SampleFilter::of_members(named);
        let live = self.live.iter().copied();
        let members: Members = live.filter(|s| self.truth(&filter, *s).is_true()).collect();
        let how = match &group.origin {
            Origin::Tag(_) => json!({ "tag": name, "samples": members.len() }),
            Origin::Saved(condition, _) => {
                json!({ "saved_group": condition, "samples": members.len() })
            }
            Origin::Option(_) => json!({ "samples": members.len() }),
        };
        run_record::note("groups", name, how);
        Ok(members)
    }

    fn members(&self, group: &Group) -> Result<Members, String> {
        match group {
            Group::Everyone => Ok(self.live.to_vec()),
            Group::Cases => self.with_status(true),
            Group::Controls => self.with_status(false),
            Group::Tested => Ok(self.tested()?.everyone.clone()),
            Group::TestedControls => self.tested_with(0),
            Group::TestedCases => self.tested_with(1),
            Group::Named(name) => {
                let group = self.named.get(name);
                let group = group.ok_or_else(|| format!("there is no group {name}"))?;
                group.members.get_or_init(|| self.find(name, group)).clone()
            }
            Group::Sample(name) => Ok(vec![self.sample(name)?]),
            Group::Attribute(test) => Ok(self.by_attribute(test)),
        }
    }

    fn coverage(&self) -> Result<BTreeMap<GlobalSubjectId, SubjectCoverage<'_>>, String> {
        let open = || Coverage::open(&self.meta.coverage_dir()).map_err(|e| e.to_string());
        let coverage = self.coverage.get_or_init(open);
        coverage
            .as_ref()
            .map(Coverage::subjects)
            .map_err(Clone::clone)
    }

    /// What [`Sources`](filter::Sources) tells of a group.
    pub fn describe(&self, group: &Group, technology: Option<&str>) -> Result<GroupFacts, String> {
        let mut members = self.members(group)?;
        if let Some(name) = technology {
            let slot = self.slot(name)?;
            let with = self.technologies.get(&slot);
            members.retain(|s| with.is_some_and(|with| with.binary_search(s).is_ok()));
        }
        let coverage = self.coverage()?;
        let known: Vec<_> = members.iter().filter_map(|s| coverage.get(s)).collect();
        let mut measured = known.iter().filter(|c| !c.track.targets);
        let depth = if known.is_empty() {
            DepthLevels::NoData
        } else if let Some(first) = measured.next() {
            let mut levels = first.levels.to_vec();
            for other in measured {
                levels.retain(|l| other.levels.contains(l));
            }
            DepthLevels::Stored(levels)
        } else {
            DepthLevels::Every
        };
        Ok(GroupFacts {
            samples: members.len(),
            depth,
        })
    }

    fn slot(&self, name: &str) -> Result<ModalitySlot, String> {
        let slot = self.technologies().find(|s| technology_name(*s) == name);
        slot.ok_or_else(|| format!("no sample has {name}"))
    }

    /// What the engine needs to count the samples of `tests`.
    pub fn plan(
        &self,
        engine: &WarptileEngine,
        tests: &[SampleTest],
    ) -> Result<Option<(GroupPlan, Vec<GroupTest>)>, CoreError> {
        if tests.is_empty() {
            return Ok(None);
        }
        let min_depth = |group: &Group| self.tested.filter(|_| group.is_tested())?.min_depth;
        let levels = tests.iter().flat_map(|t| t.condition.levels()).copied();
        let levels = levels.chain(tests.iter().filter_map(|t| min_depth(&t.group)));
        let levels: BTreeSet<u32> = levels.collect();
        let levels: Vec<u32> = levels.into_iter().collect();
        let mut groups: Vec<&Group> = Vec::new();
        let mut out = Vec::new();
        for test in tests {
            let group = groups.iter().position(|g| **g == test.group);
            let group = group.unwrap_or_else(|| {
                groups.push(&test.group);
                groups.len().saturating_sub(1)
            });
            let technology = test.technology.as_deref().map(|name| self.slot(name));
            let technology = technology.transpose().map_err(CoreError::Codec)?;
            let of_test = self.tested.filter(|_| test.group.is_tested());
            out.push(GroupTest {
                group,
                technology: technology.or(of_test.and_then(|tested| tested.technology)),
                condition: condition(&test.condition, &levels, min_depth(&test.group)),
                alleles: test.alleles,
            });
        }
        let members = groups.into_iter().map(|g| self.members(g));
        let members: Vec<Members> = members
            .collect::<Result<_, _>>()
            .map_err(CoreError::Codec)?;
        let mut plan = GroupPlan::new(engine, &members)?;
        if out.iter().any(|test| test.condition.needs_depth()) {
            let coverage = Coverage::open(&self.meta.coverage_dir())?;
            plan.set_depth(coverage.into_levels(&levels)?)?;
        }
        Ok(Some((plan, out)))
    }

    /// For each of `tests` the number of samples outside of its group, if the counts of all samples
    /// and of its group are about the same genotypes.
    pub fn excluded(&self, tests: &[SampleTest]) -> Result<Vec<Option<u64>>, CoreError> {
        let excluded = tests.iter().map(|test| {
            let of_test = self.tested.filter(|_| test.group.is_tested());
            let other_genotypes =
                of_test.is_some_and(|t| t.technology.is_some() || t.min_depth.is_some());
            if !test.alleles || test.technology.is_some() || other_genotypes {
                return Ok(None);
            }
            let members = self.members(&test.group).map_err(CoreError::Codec)?;
            Ok(u64::try_from(self.live.len().saturating_sub(members.len())).ok())
        });
        excluded.collect()
    }

    /// Counts of the samples with one of two copies of an allele, and of those with only this allele.
    pub fn zygosity(
        &self,
        engine: &WarptileEngine,
    ) -> Result<(GroupPlan, Vec<GroupTest>), CoreError> {
        let is_het = |genotype| matches!(genotype, AlleleGenotype::Het { .. });
        let is_hom = |genotype| matches!(genotype, AlleleGenotype::Hom { .. });
        let conditions = [
            GenotypeCondition::new(|genotype, _| is_het(genotype)),
            GenotypeCondition::new(|genotype, _| is_hom(genotype)),
        ];
        let tests = conditions.map(|condition| GroupTest {
            group: 0,
            technology: None,
            condition,
            alleles: false,
        });
        Ok((GroupPlan::new(engine, &[self.live.to_vec()])?, tests.into()))
    }

    /// Number of samples without coverage in the groups whose conditions ask for the depth, `None`
    /// if there are no such conditions.
    pub fn without_coverage(&self, tests: &[SampleTest]) -> Result<Option<usize>, CoreError> {
        let mut asked = BTreeSet::new();
        let mut any = false;
        for test in tests.iter().filter(|t| t.condition.uses_depth()) {
            any = true;
            asked.extend(self.members(&test.group).map_err(CoreError::Codec)?);
        }
        if !any {
            return Ok(None);
        }
        let known = self.coverage().map_err(CoreError::Storage)?;
        Ok(Some(
            asked.iter().filter(|s| !known.contains_key(s)).count(),
        ))
    }
}

/// The text of an error without its kind.
fn message(error: &CoreError) -> String {
    match error {
        CoreError::Codec(text) => text.clone(),
        other => other.to_string(),
    }
}

pub fn read_list(path: &str) -> Result<String, String> {
    fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))
}

/// Saved groups are for all machines, which do not have the same files.
fn no_list(_path: &str) -> Result<String, String> {
    Err("a saved group cannot use a file; save its values in the sample table".to_owned())
}

/// The table of a condition for the engine, for which the coverage is the number of `levels`
/// reached instead of those that the condition tells apart. Genotypes with a coverage below
/// `min_depth` are missing.
pub(super) fn condition(
    condition: &filter::GenotypeCondition,
    levels: &[u32],
    min_depth: Option<u32>,
) -> GenotypeCondition {
    let least = min_depth.map_or(0, |min| levels.partition_point(|level| *level < min) + 1);
    GenotypeCondition::with_open(|genotype, reached| {
        let is_covered = reached.map_or(0, usize::from) >= least;
        let genotype = match genotype {
            AlleleGenotype::NoCopy => Genotype::NoCopy,
            _ if !is_covered => Genotype::NoCall,
            AlleleGenotype::Het { gq, pass } => Genotype::Het { gq, pass },
            AlleleGenotype::Hom { gq, pass } => Genotype::Hom { gq, pass },
            AlleleGenotype::NonCarrier => Genotype::NonCarrier,
            AlleleGenotype::FewReads { share } => Genotype::FewReads { share },
            AlleleGenotype::NoCall => Genotype::NoCall,
        };
        let depth = reached.map(|reached| {
            let depth = usize::from(reached).checked_sub(1);
            let depth = depth.and_then(|i| levels.get(i).or(levels.last()));
            let own = condition.levels().iter();
            depth.map_or(0, |depth| own.take_while(|l| *l <= depth).count())
        });
        match condition.verdict(genotype, depth) {
            Verdict::Fails => GroupVerdict::Fails,
            Verdict::Holds => GroupVerdict::Holds,
            Verdict::Open(case) => GroupVerdict::Open(case),
        }
    })
}
