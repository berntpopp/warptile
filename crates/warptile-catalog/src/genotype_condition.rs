//! Conditions on the genotype and the coverage of a subject, kept as tables.

/// Most levels of coverage.
pub const MAX_DEPTH_LEVELS: u8 = 15;

/// A set of coverage states: bit `n` for `n` levels reached, and the one after the last level for
/// no data.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct DepthStates(u32);

impl DepthStates {
    /// Empty set of coverage states.
    pub const NONE: Self = Self(0);

    /// Every state, as the number of levels reached.
    pub fn each() -> impl Iterator<Item = Option<u8>> {
        (0..=MAX_DEPTH_LEVELS).map(Some).chain([None])
    }

    /// Returns a copy with `reached` added.
    #[must_use]
    pub fn with(self, reached: Option<u8>) -> Self {
        let bit = reached.map_or(MAX_DEPTH_LEVELS + 1, |r| r.min(MAX_DEPTH_LEVELS));
        Self(self.0 | 1 << bit)
    }

    /// Whether `reached` is in this set.
    #[must_use]
    pub fn contains(self, reached: Option<u8>) -> bool {
        self.with(reached) == self
    }
}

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
    /// A genotype without the allele. Nothing is known about its reads.
    NonCarrier,
    /// The same, with fewer than 2 reads of the allele. This is asked only if the verdict for
    /// [`Self::NonCarrier`] is open.
    FewReads {
        /// They are also known to be less than 3 % of a `DP` above 0.
        share: bool,
    },
    /// No genotype.
    NoCall,
    /// No copy of the locus, such as Y in females.
    NoCopy,
}

/// Whether a subject meets a [`GenotypeCondition`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GroupVerdict {
    /// It does not count.
    Fails,
    /// It counts.
    Holds,
    /// The tiles do not have what decides, such as the reads of a call. The subject is listed with
    /// this number instead of counted. Only with a genotype.
    Open(u16),
}

impl From<bool> for GroupVerdict {
    fn from(holds: bool) -> Self {
        if holds { Self::Holds } else { Self::Fails }
    }
}

/// Verdicts by genotype quality.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Qualities {
    Every(GroupVerdict),
    /// By quality, and last for a missing one.
    Each(Vec<GroupVerdict>),
}

impl Qualities {
    fn new(verdict: impl Fn(Option<u8>) -> GroupVerdict) -> Self {
        let every = (0..=u8::MAX).map(Some).chain([None]);
        let table: Vec<GroupVerdict> = every.map(verdict).collect();
        match table.first() {
            Some(first) if table.iter().all(|v| v == first) => Self::Every(*first),
            _ => Self::Each(table),
        }
    }

    fn get(&self, gq: Option<u8>) -> GroupVerdict {
        match self {
            Self::Every(verdict) => *verdict,
            Self::Each(table) => gq
                .map_or_else(|| table.last(), |gq| table.get(usize::from(gq)))
                .copied()
                .unwrap_or(GroupVerdict::Fails),
        }
    }

    fn has_open(&self) -> bool {
        let is_open = |verdict: &GroupVerdict| matches!(verdict, GroupVerdict::Open(_));
        match self {
            Self::Every(verdict) => is_open(verdict),
            Self::Each(table) => table.iter().any(is_open),
        }
    }
}

/// A condition on the genotype alone.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConditionRow {
    /// For calls that fail and pass `FILTER`.
    het: [Qualities; 2],
    hom: [Qualities; 2],
    noncarrier: GroupVerdict,
    /// Without and with a known share.
    few_reads: [GroupVerdict; 2],
    nocall: bool,
    no_copy: bool,
}

impl ConditionRow {
    fn new(verdict: impl Fn(AlleleGenotype) -> GroupVerdict) -> Self {
        let het = |pass| Qualities::new(|gq| verdict(AlleleGenotype::Het { gq, pass }));
        let hom = |pass| Qualities::new(|gq| verdict(AlleleGenotype::Hom { gq, pass }));
        let holds = |genotype| verdict(genotype) == GroupVerdict::Holds;
        Self {
            het: [false, true].map(het),
            hom: [false, true].map(hom),
            noncarrier: verdict(AlleleGenotype::NonCarrier),
            few_reads: [false, true].map(|share| verdict(AlleleGenotype::FewReads { share })),
            nocall: holds(AlleleGenotype::NoCall),
            no_copy: holds(AlleleGenotype::NoCopy),
        }
    }

    fn qualities(&self) -> impl Iterator<Item = &Qualities> {
        self.het.iter().chain(&self.hom)
    }

    /// Whether nobody meets the condition.
    #[must_use]
    pub fn is_never(&self) -> bool {
        self.noncarrier == GroupVerdict::Fails
            && !(self.nocall || self.no_copy)
            && self
                .qualities()
                .all(|q| *q == Qualities::Every(GroupVerdict::Fails))
    }

    /// Whether the condition depends on the quality of a call.
    #[must_use]
    pub fn needs_gq(&self) -> bool {
        self.qualities().any(|q| matches!(q, Qualities::Each(_)))
    }

    /// Whether some carriers have to be listed.
    #[must_use]
    pub fn has_open(&self) -> bool {
        self.qualities().any(Qualities::has_open)
    }

    /// Verdict for a non-carrier call with unknown read counts.
    #[must_use]
    pub const fn noncarrier(&self) -> GroupVerdict {
        self.noncarrier
    }

    /// Whether the reads of calls without the allele matter.
    #[must_use]
    pub const fn needs_other_reads(&self) -> bool {
        matches!(self.noncarrier, GroupVerdict::Open(_))
    }

    /// Verdicts for a call without the allele and without a witness: if nothing is known, if the
    /// number of its reads is, and if their share is, too.
    #[must_use]
    pub const fn without_witness(&self) -> [GroupVerdict; 3] {
        let [few, share] = self.few_reads;
        [self.noncarrier, few, share]
    }

    /// Whether the condition depends on the `FILTER` of a call.
    #[must_use]
    pub fn needs_filter(&self) -> bool {
        [&self.het, &self.hom]
            .iter()
            .any(|[fail, pass]| fail != pass)
    }

    /// Verdict for a carrier call.
    #[must_use]
    pub fn carrier(&self, is_het: bool, pass: bool, gq: Option<u8>) -> GroupVerdict {
        let [failing, passing] = if is_het { &self.het } else { &self.hom };
        if pass { passing } else { failing }.get(gq)
    }

    /// Carriers among `[het, hom]` that meet the condition, if it does not depend on the quality.
    #[must_use]
    pub fn carriers(&self, het: [u32; 2], hom: [u32; 2]) -> u32 {
        let counts = het.iter().chain(&hom);
        let met = self.qualities().zip(counts);
        met.filter(|(q, _)| **q == Qualities::Every(GroupVerdict::Holds))
            .map(|(_, n)| n)
            .sum()
    }

    /// Subjects without the allele among `(noncarrier, nocall, no_copy)` that meet the condition.
    #[must_use]
    pub fn others(&self, noncarrier: u32, nocall: u32, no_copy: u32) -> u32 {
        let classes = [
            (self.noncarrier == GroupVerdict::Holds, noncarrier),
            (self.nocall, nocall),
            (self.no_copy, no_copy),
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
    /// again. The coverage is the number of coverage levels reached, `None` without data. Quality,
    /// `FILTER` and coverage are read later only if the result depends on them.
    pub fn new(holds: impl Fn(AlleleGenotype, Option<u8>) -> bool) -> Self {
        Self::with_open(|genotype, reached| holds(genotype, reached).into())
    }

    /// Like [`Self::new`], but the condition can leave genotypes [open](GroupVerdict::Open).
    pub fn with_open(verdict: impl Fn(AlleleGenotype, Option<u8>) -> GroupVerdict) -> Self {
        let mut rows: Vec<(DepthStates, ConditionRow)> = Vec::new();
        for reached in DepthStates::each() {
            let row = ConditionRow::new(|genotype| verdict(genotype, reached));
            if let Some((states, _)) = rows.iter_mut().find(|(_, other)| *other == row) {
                *states = states.with(reached);
            } else {
                rows.push((DepthStates::NONE.with(reached), row));
            }
        }
        Self { rows }
    }

    /// Condition rows grouped by coverage states.
    #[must_use]
    pub fn rows(&self) -> &[(DepthStates, ConditionRow)] {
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

    /// Whether the condition depends on the reads of calls without the allele.
    #[must_use]
    pub fn needs_other_reads(&self) -> bool {
        self.rows.iter().any(|(_, row)| row.needs_other_reads())
    }

    /// Whether the condition leaves some carriers open.
    #[must_use]
    pub fn has_open(&self) -> bool {
        self.rows.iter().any(|(_, row)| row.has_open())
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
