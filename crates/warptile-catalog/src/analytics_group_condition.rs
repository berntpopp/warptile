//! Conditions on the genotype and the coverage of a subject, kept as tables.

use crate::analytics_depth_levels::DepthStates;
use crate::analytics_group_members::ClassCounts;

/// Genotype of one subject for one allele, as [`GenotypeCondition::new`] sees it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlleleGenotype {
    /// One of two copies, whatever the other one is.
    Het {
        /// Genotype quality, `None` if it is missing.
        gq: Option<u8>,
        /// Whether the call passes `FILTER`.
        pass: bool,
    },
    /// All called copies, also if there is only one.
    Hom {
        /// Genotype quality, `None` if it is missing.
        gq: Option<u8>,
        /// Whether the call passes `FILTER`.
        pass: bool,
    },
    /// A genotype without the allele.
    NonCarrier,
    /// No genotype.
    NoCall,
    /// No copy of the locus, such as Y in females.
    NoCopy,
}

/// The genotype qualities at which a condition holds.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Qualities {
    All,
    None,
    /// Whether it holds by quality, and last for a missing one.
    Some(Vec<bool>),
}

impl Qualities {
    fn new(holds: impl Fn(Option<u8>) -> bool) -> Self {
        let every = (0..=u8::MAX).map(Some).chain([None]);
        let table: Vec<bool> = every.map(holds).collect();
        if table.iter().all(|&h| h) {
            Self::All
        } else if table.contains(&true) {
            Self::Some(table)
        } else {
            Self::None
        }
    }

    fn contains(&self, gq: Option<u8>) -> bool {
        match self {
            Self::All => true,
            Self::None => false,
            Self::Some(table) => gq
                .map_or_else(|| table.last(), |gq| table.get(usize::from(gq)))
                .is_some_and(|&holds| holds),
        }
    }
}

/// A condition on the genotype alone.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ConditionRow {
    /// For calls that fail and pass `FILTER`.
    het: [Qualities; 2],
    hom: [Qualities; 2],
    noncarrier: bool,
    nocall: bool,
    no_copy: bool,
}

impl ConditionRow {
    fn new(holds: impl Fn(AlleleGenotype) -> bool) -> Self {
        let het = |pass| Qualities::new(|gq| holds(AlleleGenotype::Het { gq, pass }));
        let hom = |pass| Qualities::new(|gq| holds(AlleleGenotype::Hom { gq, pass }));
        Self {
            het: [false, true].map(het),
            hom: [false, true].map(hom),
            noncarrier: holds(AlleleGenotype::NonCarrier),
            nocall: holds(AlleleGenotype::NoCall),
            no_copy: holds(AlleleGenotype::NoCopy),
        }
    }

    fn qualities(&self) -> impl Iterator<Item = &Qualities> {
        self.het.iter().chain(&self.hom)
    }

    /// Whether nobody meets the condition.
    pub(crate) fn is_never(&self) -> bool {
        !(self.noncarrier || self.nocall || self.no_copy)
            && self.qualities().all(|q| *q == Qualities::None)
    }

    pub(crate) fn needs_gq(&self) -> bool {
        self.qualities().any(|q| matches!(q, Qualities::Some(_)))
    }

    pub(crate) fn needs_filter(&self) -> bool {
        [&self.het, &self.hom]
            .iter()
            .any(|[fail, pass]| fail != pass)
    }

    pub(crate) fn accepts_carrier(&self, is_het: bool, pass: bool, gq: Option<u8>) -> bool {
        let [failing, passing] = if is_het { &self.het } else { &self.hom };
        if pass { passing } else { failing }.contains(gq)
    }

    /// Carriers among `counts` that meet the condition, if it does not depend on the quality.
    pub(crate) fn carriers(&self, counts: &ClassCounts) -> u32 {
        let counts = counts.het.iter().chain(&counts.hom);
        let met = self.qualities().zip(counts);
        met.filter(|(q, _)| **q == Qualities::All)
            .map(|(_, n)| n)
            .sum()
    }

    /// Subjects without the allele among `counts` that meet the condition.
    pub(crate) fn others(&self, counts: &ClassCounts) -> u32 {
        let classes = [
            (self.noncarrier, counts.noncarrier),
            (self.nocall, counts.nocall),
            (self.no_copy, counts.no_copy),
        ];
        classes.iter().filter(|(met, _)| *met).map(|(_, n)| n).sum()
    }
}

/// A condition on the genotype and the coverage of a subject.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GenotypeCondition {
    /// The states of coverage with the same condition on the genotype, for each such condition.
    rows: Vec<(DepthStates, ConditionRow)>,
}

impl GenotypeCondition {
    /// Tabulates `holds`, which is called here for each possible genotype and coverage, and never
    /// again. The coverage is the number of [levels](crate::DepthLevels) reached, `None` without
    /// data. Quality, `FILTER` and coverage are read later only if the result depends on them.
    pub fn new(holds: impl Fn(AlleleGenotype, Option<u8>) -> bool) -> Self {
        let mut rows: Vec<(DepthStates, ConditionRow)> = Vec::new();
        for reached in DepthStates::each() {
            let row = ConditionRow::new(|genotype| holds(genotype, reached));
            if let Some((states, _)) = rows.iter_mut().find(|(_, other)| *other == row) {
                *states = states.with(reached);
            } else {
                rows.push((DepthStates::NONE.with(reached), row));
            }
        }
        Self { rows }
    }

    pub(crate) fn rows(&self) -> &[(DepthStates, ConditionRow)] {
        &self.rows
    }

    /// Whether the condition depends on the coverage.
    #[must_use]
    pub fn needs_depth(&self) -> bool {
        self.rows.len() > 1
    }

    /// Whether the condition depends on the quality of a call.
    #[must_use]
    pub fn needs_gq(&self) -> bool {
        self.rows.iter().any(|(_, row)| row.needs_gq())
    }

    /// Whether the condition depends on the `FILTER` of a call.
    #[must_use]
    pub fn needs_filter(&self) -> bool {
        self.rows.iter().any(|(_, row)| row.needs_filter())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conditions_know_what_they_need() {
        let needs = |c: &GenotypeCondition| (c.needs_gq(), c.needs_filter(), c.needs_depth());
        let is_carrier = |g| matches!(g, AlleleGenotype::Het { .. } | AlleleGenotype::Hom { .. });
        let carrier = GenotypeCondition::new(|g, _| is_carrier(g));
        assert_eq!(needs(&carrier), (false, false, false));
        let good =
            GenotypeCondition::new(|g, _| matches!(g, AlleleGenotype::Het { gq: Some(20..), .. }));
        assert_eq!(needs(&good), (true, false, false));
        let passing =
            GenotypeCondition::new(|g, _| matches!(g, AlleleGenotype::Hom { pass: true, .. }));
        assert_eq!(needs(&passing), (false, true, false));
        let covered = GenotypeCondition::new(|g, d| {
            g == AlleleGenotype::NonCarrier && d.is_some_and(|reached| reached >= 2)
        });
        assert_eq!(needs(&covered), (false, false, true));
        assert_eq!(covered.rows().len(), 2);
    }
}
