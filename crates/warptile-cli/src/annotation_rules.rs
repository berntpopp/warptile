//! Which of several numbers of a gene counts: transcripts and records can disagree.

use warptile_core::CoreError;

/// Picks the number that counts for a gene or allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum NumberRule {
    /// For scores that rise with the damage, such as `CADD`, and for frequencies.
    #[default]
    Largest,
    /// For scores that fall with it, such as `SIFT`, and for upper limits of `LOEUF`.
    Smallest,
    /// For distances, which can have a sign.
    NearestToZero,
}

/// Parts of names of scores that fall with the damage. `oe` stands for the ratios of gnomAD.
const FALLING: [&str; 7] = [
    "sift", "sift4g", "provean", "fathmm", "esm1b", "loeuf", "oe",
];
/// Parts of names of scores that rise, whatever else the name has: converted ranks of dbNSFP, and the
/// successors of FATHMM.
const RISING: [&str; 4] = ["rankscore", "converted", "mkl", "xf"];

impl NumberRule {
    const ALL: [(&'static str, Self); 3] = [
        ("max", Self::Largest),
        ("min", Self::Smallest),
        ("abs", Self::NearestToZero),
    ];

    /// What counts for a field whose rule is not given.
    pub fn of_name(name: &str) -> Self {
        let name = name.to_ascii_lowercase();
        let has = |known: &[&str]| {
            let mut parts = name.split(|c: char| !c.is_ascii_alphanumeric());
            parts.any(|part| known.contains(&part))
        };
        if has(&RISING) {
            Self::Largest
        } else if has(&FALLING) {
            Self::Smallest
        } else if has(&["distance"]) {
            Self::NearestToZero
        } else {
            Self::Largest
        }
    }

    /// Divides `SIFT:min` into the name and the rule. Without a rule, that of the name holds.
    pub fn split(field: &str) -> (&str, Self) {
        let given = field.rsplit_once(':').and_then(|(name, rule)| {
            let known = Self::ALL.iter().find(|(text, _)| *text == rule)?;
            (!name.is_empty()).then_some((name, known.1))
        });
        given.unwrap_or_else(|| (field, Self::of_name(field)))
    }

    /// The spelling that [`Self::split`] reads.
    pub const fn name(self) -> &'static str {
        match self {
            Self::Largest => "max",
            Self::Smallest => "min",
            Self::NearestToZero => "abs",
        }
    }

    /// The code in a file.
    pub const fn code(self) -> u8 {
        match self {
            Self::Largest => 0,
            Self::Smallest => 1,
            Self::NearestToZero => 2,
        }
    }

    /// Reads a code of a file.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an unknown one.
    pub fn from_code(code: u8) -> Result<Self, CoreError> {
        let known = Self::ALL.iter().find(|(_, rule)| rule.code() == code);
        let unknown = || CoreError::Codec("annotation layer: unknown rule of a field".to_owned());
        known.map(|(_, rule)| *rule).ok_or_else(unknown)
    }

    /// The number that counts of two, in either order. `NaN` stands for no number.
    pub fn pick(self, a: f32, b: f32) -> f32 {
        match self {
            Self::Largest => a.max(b),
            Self::Smallest => a.min(b),
            Self::NearestToZero if a.is_nan() || b.is_nan() => a.max(b),
            Self::NearestToZero => match a.abs().total_cmp(&b.abs()) {
                std::cmp::Ordering::Less => a,
                std::cmp::Ordering::Equal => a.max(b),
                std::cmp::Ordering::Greater => b,
            },
        }
    }

    /// The number that counts of those in `text`, which annotators separate by `&`, `,`, or `;`.
    /// A score can follow a word, as in `tolerated(0.2)`. Missing markers such as `.` and empty
    /// tokens are ignored. Returns `NaN` if no numeric value is present.
    pub fn read(self, text: &str) -> f32 {
        let number = |term: &str| {
            let term = term.trim();
            let inner = || term.strip_suffix(')')?.rsplit_once('(')?.1.parse().ok();
            term.parse::<f32>().ok().or_else(inner)
        };
        let numbers = text.split(['&', ',', ';']).filter_map(number);
        numbers.fold(f32::NAN, |a, b| self.pick(a, b))
    }
}

#[cfg(test)]
#[allow(clippy::float_cmp, clippy::unwrap_used)]
mod tests {
    use super::NumberRule::{self, Largest, NearestToZero, Smallest};

    #[test]
    fn names_have_the_rule_of_their_score() {
        for (name, rule) in [
            ("SIFT", Smallest),
            ("dbNSFP_SIFT4G_score", Smallest),
            ("oe_lof_upper", Smallest),
            ("LOEUF", Smallest),
            ("FATHMM_score", Smallest),
            ("fathmm-MKL_coding_score", Largest),
            ("SIFT_converted_rankscore", Largest),
            ("CADD_PHRED", Largest),
            ("SpliceAI_DS_AG", Largest),
            ("gnomADe_AF", Largest),
            ("pRec", Largest),
            ("DISTANCE", NearestToZero),
        ] {
            assert_eq!(NumberRule::split(name), (name, rule), "{name}");
        }
        assert_eq!(NumberRule::split("SIFT:max"), ("SIFT", Largest));
        assert_eq!(NumberRule::split("X:min"), ("X", Smallest));
        assert_eq!(NumberRule::split("a:b"), ("a:b", Largest));
        assert_eq!(NumberRule::split(":min"), (":min", Largest));
    }

    #[test]
    fn the_order_of_numbers_does_not_matter() {
        for (rule, text, expected) in [
            (Smallest, "0.85&.&0.01", 0.01),
            (Largest, "0.85&.&0.01", 0.85),
            (NearestToZero, "-30&&200", -30.0),
            (NearestToZero, "-30&30", 30.0),
            (Smallest, "tolerated(0.2)&deleterious(0.03)", 0.03),
        ] {
            let mut terms: Vec<&str> = text.split('&').collect();
            assert_eq!(rule.read(text), expected, "{text}");
            terms.reverse();
            assert_eq!(rule.read(&terms.join("&")), expected, "{text}");
        }
        assert!(Smallest.read("").is_nan());
        assert!(Smallest.read("tolerated").is_nan());
        // Comma- and semicolon-separated multi-transcript scores (SnpSift dbNSFP, VEP plugins).
        assert_eq!(Largest.read(".,0.027"), 0.027);
        assert_eq!(Largest.read("0.1;0.9;."), 0.9);
        assert_eq!(Smallest.read(".,0.85,0.01;0.4"), 0.01);
        assert_eq!(NearestToZero.read(".;-12,45;."), -12.0);
        assert!(Largest.read(".,.,.").is_nan());
        assert!(Largest.read(".;.").is_nan());
    }

    #[test]
    fn codes_are_read_again() {
        for rule in [Largest, Smallest, NearestToZero] {
            assert_eq!(NumberRule::from_code(rule.code()).unwrap(), rule);
            let text = format!("X:{}", rule.name());
            assert_eq!(NumberRule::split(&text), ("X", rule));
        }
        assert!(NumberRule::from_code(3).is_err());
    }
}
