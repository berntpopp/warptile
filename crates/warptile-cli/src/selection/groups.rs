//! Groups of samples that an expression names.

use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;

use warptile_catalog::{
    AlleleGenotype, GenotypeCondition, GroupPlan, GroupTest, GroupVerdict, WarptileEngine,
};
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};

use super::people::Tested;
use crate::args::technology_name;
use crate::coverage_layer::{Coverage, SubjectCoverage};
use crate::filter::{
    self, AttributeTest, DepthLevels, Genotype, Group, GroupFacts, Outcomes, SampleFilter,
    SampleNames, SampleTest, Verdict, parse_definition,
};
use crate::sample_columns::Sample;
use crate::sample_lookup::SampleLookup;
use crate::store_meta::StoreMeta;
use crate::subject_table::is_missing;
use crate::traits::case_status;

/// Attribute that tells cases from controls.
const STATUS: &str = "status";

/// Subjects in ascending order.
pub type Members = Vec<GlobalSubjectId>;

/// A group of `--group`.
struct NamedGroup {
    members: Members,
    filter: SampleFilter,
}

/// The samples of a store.
pub struct Groups<'a> {
    meta: &'a StoreMeta,
    live: &'a [GlobalSubjectId],
    /// Samples with a callset, by technology.
    technologies: BTreeMap<ModalitySlot, Members>,
    lookup: SampleLookup<'a>,
    names: Vec<String>,
    named: BTreeMap<String, NamedGroup>,
    /// Whether each live sample is a case, if known.
    status: OnceCell<Result<Vec<Option<bool>>, String>>,
    coverage: OnceCell<Result<Coverage, String>>,
    attributes: Vec<String>,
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
    /// `live` are the live subjects, and `named` has groups as `NAME=EXPR`, where the expression is
    /// about `attributes` and groups before it. `tested` are the people of an association test.
    pub fn new(
        engine: &WarptileEngine,
        meta: &'a StoreMeta,
        live: &'a [GlobalSubjectId],
        attributes: &[String],
        named: &[String],
        tested: Option<&'a Tested>,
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
            tested,
        };
        for text in named {
            let (name, condition) = parse_definition(text)?;
            let filter =
                SampleFilter::of_group(&name, &condition, attributes, &out.names, &read_list)?;
            out.check(&filter)?;
            let live = out.live.iter().copied();
            let members = live.filter(|s| out.truth(&filter, *s).is_true());
            let members = members.collect();
            let group = NamedGroup { members, filter };
            if out.named.insert(name.clone(), group).is_some() {
                return Err(CoreError::Codec(format!("--group {name} is given twice")));
            }
            out.names.push(name);
        }
        Ok(out)
    }

    /// Reads a condition of `option` on the attributes and groups.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] with the place of a mistake.
    pub fn filter(&self, option: &str, condition: &str) -> Result<SampleFilter, CoreError> {
        let (attributes, groups) = (&self.attributes, &self.names);
        let filter = SampleFilter::compile(option, condition, attributes, groups, &read_list)?;
        self.check(&filter)?;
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
        Ok(())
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
            Group::Named(name) => {
                let group = self.named.get(name);
                group.map_or(Outcomes::UNKNOWN, |g| self.truth(&g.filter, subject))
            }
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
                && let Some(group) = self.named.get(name)
            {
                self.missing(&group.filter, subject, out);
            }
        }
    }

    /// Names of the groups of `--group`.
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

    /// The live sample with this name or `id:NUMBER`.
    fn sample(&self, name: &str) -> Result<GlobalSubjectId, String> {
        let subject = self.lookup.resolve(name)?;
        let subject = subject.filter(|s| self.live.binary_search(s).is_ok());
        subject.ok_or_else(|| format!("there is no sample {name:?}"))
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
                let members = self.named.get(name).map(|group| group.members.clone());
                members.ok_or_else(|| format!("there is no group {name}"))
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

fn read_list(path: &str) -> Result<String, String> {
    fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))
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
