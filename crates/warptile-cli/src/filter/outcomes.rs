//! Truth values of which some are not known yet.

/// The truth values that a condition can still have: true, false and unknown, or several of them as
/// long as genotypes are not read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Outcomes(u8);

impl Outcomes {
    pub const TRUE: Self = Self(1);
    pub const FALSE: Self = Self(2);
    pub const UNKNOWN: Self = Self(4);
    /// True or false, but not unknown.
    pub const TRUE_OR_FALSE: Self = Self(3);
    pub const ANY: Self = Self(7);

    pub const fn of(holds: bool) -> Self {
        if holds { Self::TRUE } else { Self::FALSE }
    }

    /// Whether only one truth value is left.
    pub const fn is_decided(self) -> bool {
        self.0.is_power_of_two()
    }

    /// Whether the condition is known to be true, which selects an allele.
    pub const fn is_true(self) -> bool {
        self.0 == Self::TRUE.0
    }

    /// Whether the condition can be true. If not, genotypes need not be read to select alleles, but
    /// only to tell false from unknown.
    pub const fn can_be_true(self) -> bool {
        self.0 & Self::TRUE.0 != 0
    }

    #[cfg(test)]
    /// Whether all truth values of `other` are among these.
    pub const fn contains(self, other: Self) -> bool {
        self.0 & other.0 == other.0
    }

    pub const fn not(self) -> Self {
        Self((self.0 & 4) | ((self.0 & 1) << 1) | ((self.0 & 2) >> 1))
    }

    /// Every result that Kleene's `and` has for one truth value of each side.
    pub const fn and(self, other: Self) -> Self {
        let (a, b) = (self.0, other.0);
        let mut result = (a & b & 1) | ((a | b) & 2);
        if (a & 4 != 0 && b & 5 != 0) || (b & 4 != 0 && a & 5 != 0) {
            result |= 4;
        }
        Self(result)
    }

    #[cfg(test)]
    pub const fn or(self, other: Self) -> Self {
        self.not().and(other.not()).not()
    }

    /// `and` over all parts, which stops as soon as the rest cannot change the result.
    pub fn all(parts: impl IntoIterator<Item = Self>) -> Self {
        let mut result = Self::TRUE;
        for part in parts {
            result = result.and(part);
            if result == Self::FALSE {
                break;
            }
        }
        result
    }

    /// `or` over all parts, which stops as soon as the rest cannot change the result.
    pub fn any(parts: impl IntoIterator<Item = Self>) -> Self {
        Self::all(parts.into_iter().map(Self::not)).not()
    }
}
