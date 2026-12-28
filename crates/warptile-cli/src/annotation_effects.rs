//! Effects of an allele on a gene: severity, confidence of a loss of function, and terms.

use std::collections::BTreeSet;

/// Severity classes shared by VEP and `SnpEff`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub enum Impact {
    /// Not stated.
    #[default]
    Unknown,
    Modifier,
    Low,
    Moderate,
    High,
}

impl Impact {
    pub const ALL: [Self; 5] = [
        Self::Unknown,
        Self::Modifier,
        Self::Low,
        Self::Moderate,
        Self::High,
    ];

    /// Spelling of VEP and `SnpEff`; empty if unknown.
    pub const fn name(self) -> &'static str {
        match self {
            Self::Unknown => "",
            Self::Modifier => "MODIFIER",
            Self::Low => "LOW",
            Self::Moderate => "MODERATE",
            Self::High => "HIGH",
        }
    }

    /// Reads the spelling of VEP and `SnpEff`; an empty text is unknown.
    pub fn parse(text: &str) -> Option<Self> {
        match text {
            "" | "." | "-" => Some(Self::Unknown),
            "MODIFIER" => Some(Self::Modifier),
            "LOW" => Some(Self::Low),
            "MODERATE" => Some(Self::Moderate),
            "HIGH" => Some(Self::High),
            _ => None,
        }
    }
}

/// Confidence of a loss-of-function call, as LOFTEE states it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub enum LofConfidence {
    /// No loss of function, or not stated.
    #[default]
    None,
    Low,
    High,
}

impl LofConfidence {
    pub const ALL: [Self; 3] = [Self::None, Self::Low, Self::High];

    /// Spelling of LOFTEE; empty for none.
    pub const fn name(self) -> &'static str {
        match self {
            Self::None => "",
            Self::Low => "LC",
            Self::High => "HC",
        }
    }
}

/// Effect of an allele on one gene, over all transcripts that were read.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub struct Effect {
    /// Most severe impact.
    pub impact: Impact,
    /// Highest confidence.
    pub lof: LofConfidence,
    /// Sequence Ontology terms, sorted and separated by `&`.
    pub terms: String,
}

impl Effect {
    /// Adds what another transcript or record says about the same gene.
    pub fn unite(&mut self, other: &Self) {
        self.impact = self.impact.max(other.impact);
        self.lof = self.lof.max(other.lof);
        let terms = self.terms.split('&').chain(other.terms.split('&'));
        let terms: BTreeSet<&str> = terms.filter(|t| !t.is_empty()).collect();
        self.terms = terms.into_iter().collect::<Vec<_>>().join("&");
    }
}
