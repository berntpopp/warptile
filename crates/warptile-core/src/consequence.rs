//! Canonical functional consequence classes shared across stripe, catalog, IO, and CLI crates.

use serde::{Deserialize, Serialize};

use crate::error::CoreError;

/// Number of [`ConsequenceClass`] variants.
pub const CONSEQUENCE_CLASS_COUNT: usize = 9;

/// Functional consequence class of an allele (single source of truth across all crates).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum ConsequenceClass {
    /// Missense substitution.
    Missense = 0,
    /// Predicted loss of function (stop-gain, frameshift, canonical splice).
    LossOfFunction = 1,
    /// Synonymous substitution.
    Synonymous = 2,
    /// Splice-region variant.
    Splice = 3,
    /// Intronic variant.
    Intronic = 4,
    /// Intergenic variant.
    Intergenic = 5,
    /// Regulatory-region variant.
    Regulatory = 6,
    /// Structural variant consequence.
    Structural = 7,
    /// Tandem-repeat expansion.
    RepeatExpansion = 8,
}

impl ConsequenceClass {
    /// All classes in discriminant order.
    pub const ALL: [Self; CONSEQUENCE_CLASS_COUNT] = [
        Self::Missense,
        Self::LossOfFunction,
        Self::Synonymous,
        Self::Splice,
        Self::Intronic,
        Self::Intergenic,
        Self::Regulatory,
        Self::Structural,
        Self::RepeatExpansion,
    ];

    /// Discriminant as `u8`.
    #[must_use]
    pub const fn as_u8(self) -> u8 {
        self as u8
    }

    /// Zero-based index into a [`CONSEQUENCE_CLASS_COUNT`]-element array.
    #[must_use]
    pub const fn index(self) -> usize {
        self as usize
    }

    /// Single-bit mask inside a [`ConsequenceSet`].
    #[must_use]
    pub const fn bit(self) -> u16 {
        1_u16 << (self as u8)
    }

    /// Canonical lowercase name used in CLI, Arrow, and JSON exports.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Missense => "missense",
            Self::LossOfFunction => "loss_of_function",
            Self::Synonymous => "synonymous",
            Self::Splice => "splice",
            Self::Intronic => "intronic",
            Self::Intergenic => "intergenic",
            Self::Regulatory => "regulatory",
            Self::Structural => "structural",
            Self::RepeatExpansion => "repeat_expansion",
        }
    }
}

/// Compact `u16` bitset of [`ConsequenceClass`] values.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct ConsequenceSet(u16);

impl ConsequenceSet {
    /// Mask of all defined consequence class bits.
    pub const VALID_MASK: u16 = (1 << CONSEQUENCE_CLASS_COUNT) - 1;

    /// Empty consequence set.
    pub const EMPTY: Self = Self(0);

    /// Builds a set from consequence classes.
    #[must_use]
    pub fn of(classes: &[ConsequenceClass]) -> Self {
        Self(classes.iter().fold(0, |acc, c| acc | c.bit()))
    }

    /// Parses raw bits, rejecting undefined high bits.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if undefined bits are set.
    pub fn from_bits(bits: u16) -> Result<Self, CoreError> {
        if bits & !Self::VALID_MASK != 0 {
            return Err(CoreError::Codec(format!(
                "invalid consequence bits {bits:#06x}"
            )));
        }
        Ok(Self(bits))
    }

    /// Constructs a set masking out any undefined high bits.
    #[must_use]
    pub const fn from_bits_truncate(bits: u16) -> Self {
        Self(bits & Self::VALID_MASK)
    }

    /// Raw bitmask.
    #[must_use]
    pub const fn bits(self) -> u16 {
        self.0
    }

    /// Returns `true` if no classes are set.
    #[must_use]
    pub const fn is_empty(self) -> bool {
        self.0 == 0
    }

    /// Returns `true` if `class` is present.
    #[must_use]
    pub const fn contains(self, class: ConsequenceClass) -> bool {
        self.0 & class.bit() != 0
    }

    /// Returns the union of two consequence sets.
    #[must_use]
    pub const fn union(self, other: Self) -> Self {
        Self(self.0 | other.0)
    }

    /// Iterates member classes in discriminant order.
    pub fn iter(self) -> impl Iterator<Item = ConsequenceClass> {
        ConsequenceClass::ALL
            .into_iter()
            .filter(move |c| self.contains(*c))
    }
}
