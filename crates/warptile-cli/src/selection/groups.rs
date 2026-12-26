//! Groups of samples that an expression names.

use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;

use warptile_catalog::{
    AlleleGenotype, GenotypeCondition, GroupPlan, GroupTest, GroupVerdict, WarptileEngine,
};
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};

use crate::args::technology_name;
use crate::coverage_layer::{Coverage, SubjectCoverage};
use crate::filter::{
    self, AttributeTest, DepthLevels, Genotype, Group, GroupFacts, SampleFilter, SampleTest,
    Verdict, parse_definition,
};
use crate::store_meta::StoreMeta;
use crate::subject_table::{SampleLookup, is_missing};
use crate::traits::case_status;

/// Attribute that tells cases from controls.
const STATUS: &str = "status";

type Members = BTreeSet<GlobalSubjectId>;

/// The samples of a store.
pub struct Groups<'a> {
    meta: &'a StoreMeta,
    live: Vec<GlobalSubjectId>,
    /// Samples with a callset, by technology.
    technologies: BTreeMap<ModalitySlot, Members>,
    lookup: SampleLookup<'a>,
    names: Vec<String>,
    named: BTreeMap<String, Members>,
    coverage: OnceCell<Result<Coverage, String>>,
}

impl<'a> Groups<'a> {
    /// `named` has groups as `NAME=EXPR`, where the expression is about `attributes`.
    pub fn new(
        engine: &WarptileEngine,
        meta: &'a StoreMeta,
        attributes: &[String],
        named: &[String],
    ) -> Result<Self, CoreError> {
        let live = engine.live_subjects(None)?;
        let mut technologies = BTreeMap::new();
        for slot in ModalitySlot::ALL {
            let members: Members = engine.live_subjects(Some(slot))?.into_iter().collect();
            if !members.is_empty() {
                technologies.insert(slot, members);
            }
        }
        let mut out = Self {
            meta,
            lookup: SampleLookup::new(meta, &live),
            live,
            technologies,
            names: Vec::new(),
            named: BTreeMap::new(),
            coverage: OnceCell::new(),
        };
        for text in named {
            let (name, condition) = parse_definition(text)?;
            let filter = SampleFilter::compile(&name, &condition, attributes, &|path| {
                fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))
            })?;
            let live = out.live.iter().copied();
            let members = live.filter(|s| filter.admits(|name| out.attribute(*s, name)));
            let members = members.collect();
            if out.named.insert(name.clone(), members).is_some() {
                return Err(CoreError::Codec(format!("--group {name} is given twice")));
            }
            out.names.push(name);
        }
        Ok(out)
    }

    /// Names of the groups of `--group`.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    pub fn technologies(&self) -> impl Iterator<Item = ModalitySlot> {
        self.technologies.keys().copied()
    }

    /// The names of the live samples, and `id:NUMBER` for those that no name of their own finds.
    pub fn sample_names(&self) -> Vec<String> {
        let names = self.live.iter().map(|subject| {
            let name = self.meta.samples.get(&subject.0).map(|s| &s.sample_name);
            let name = name.filter(|n| self.lookup.resolve(n) == Ok(Some(*subject)));
            name.map_or_else(|| format!("id:{}", subject.0), Clone::clone)
        });
        names.collect()
    }

    fn attribute(&self, subject: GlobalSubjectId, name: &str) -> Option<&'a str> {
        let sample = self.meta.samples.get(&subject.0)?;
        sample.attribute(name).filter(|v| !is_missing(v))
    }

    fn by_attribute(&self, test: &AttributeTest) -> Members {
        let live = self.live.iter().copied();
        live.filter(|s| test.admits(self.attribute(*s, &test.attribute)))
            .collect()
    }

    fn with_status(&self, wanted: bool) -> Result<Members, String> {
        let values = self.live.iter().map(|s| self.attribute(*s, STATUS));
        let status = case_status(STATUS, values.collect()).map_err(|e| message(&e))?;
        let status = self.live.iter().zip(status);
        Ok(status
            .filter(|(_, is_case)| *is_case == Some(wanted))
            .map(|(subject, _)| *subject)
            .collect())
    }

    /// Members of the group with this name, or the sample.
    pub fn named(&self, name: &str) -> Result<Members, String> {
        let group = match name {
            "everyone" => Group::Everyone,
            "cases" => Group::Cases,
            "controls" => Group::Controls,
            _ if self.names.iter().any(|n| n == name) => Group::Named(name.to_owned()),
            _ => Group::Sample(name.to_owned()),
        };
        self.members(&group)
    }

    fn members(&self, group: &Group) -> Result<Members, String> {
        match group {
            Group::Everyone => Ok(self.live.iter().copied().collect()),
            Group::Cases => self.with_status(true),
            Group::Controls => self.with_status(false),
            Group::Named(name) => {
                let members = self.named.get(name).cloned();
                members.ok_or_else(|| format!("there is no group {name}"))
            }
            Group::Sample(name) => {
                let subject = self.lookup.resolve(name)?;
                let subject = subject.filter(|s| self.live.contains(s));
                let subject = subject.ok_or_else(|| format!("there is no sample {name:?}"))?;
                Ok([subject].into())
            }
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
            members.retain(|s| with.is_some_and(|with| with.contains(s)));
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
        let levels = tests.iter().flat_map(|t| t.condition.levels());
        let levels: BTreeSet<u32> = levels.copied().collect();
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
            out.push(GroupTest {
                group,
                technology: technology.transpose().map_err(CoreError::Codec)?,
                condition: condition(&test.condition, &levels),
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
        });
        let everyone = self.live.iter().copied().collect();
        Ok((GroupPlan::new(engine, &[everyone])?, tests.into()))
    }

    /// Number of samples without coverage in the groups whose conditions ask for the depth, `None`
    /// if there are no such conditions.
    pub fn without_coverage(&self, tests: &[SampleTest]) -> Result<Option<usize>, CoreError> {
        let mut asked = Members::new();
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

/// The table of a condition for the engine, for which the coverage is the number of `levels`
/// reached instead of those that the condition tells apart.
fn condition(condition: &filter::GenotypeCondition, levels: &[u32]) -> GenotypeCondition {
    GenotypeCondition::with_open(|genotype, reached| {
        let genotype = match genotype {
            AlleleGenotype::Het { gq, pass } => Genotype::Het { gq, pass },
            AlleleGenotype::Hom { gq, pass } => Genotype::Hom { gq, pass },
            AlleleGenotype::NonCarrier => Genotype::NonCarrier,
            AlleleGenotype::FewReads { share } => Genotype::FewReads { share },
            AlleleGenotype::NoCall => Genotype::NoCall,
            AlleleGenotype::NoCopy => Genotype::NoCopy,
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
