//! Errors that show the place in the expression.

use std::fmt;

use warptile_core::CoreError;

/// Characters of a long line to show on each side of the place.
const CONTEXT: usize = 60;

/// What is wrong at a byte position of a text that the finder does not know.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Problem {
    pub at: usize,
    pub message: String,
    pub help: Option<String>,
}

impl Problem {
    pub fn new(at: usize, message: impl Into<String>) -> Self {
        Self {
            at,
            message: message.into(),
            help: None,
        }
    }

    pub fn help(mut self, help: impl Into<String>) -> Self {
        self.help = Some(help.into());
        self
    }

    /// Adds the nearest of the known names, if one is near.
    pub fn nearest<'a>(self, name: &str, known: impl IntoIterator<Item = &'a str>) -> Self {
        match nearest(name, known) {
            Some(near) => self.help(format!("did you mean {near:?}?")),
            None => self,
        }
    }

    pub fn within(self, origin: &str, text: &str) -> FilterError {
        FilterError {
            problem: self,
            origin: origin.to_owned(),
            text: text.to_owned(),
        }
    }
}

/// An expression that cannot be used, and why.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FilterError {
    problem: Problem,
    /// What the text is, such as a definition.
    origin: String,
    text: String,
}

impl FilterError {
    /// Byte position in the expression or definition.
    pub const fn position(&self) -> usize {
        self.problem.at
    }
}

impl fmt::Display for FilterError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let at = self.problem.at.min(self.text.len());
        let (before, after) = self.text.split_at_checked(at).unwrap_or((&self.text, ""));
        let before = before.rsplit('\n').next().unwrap_or_default();
        let after = after.split('\n').next().unwrap_or_default();
        let plain = |c: char| if c.is_control() { ' ' } else { c };
        let hidden = before.chars().count().saturating_sub(CONTEXT);
        let mut shown = String::new();
        if hidden > 0 {
            shown.push_str("...");
        }
        shown.extend(before.chars().skip(hidden).map(plain));
        let column = shown.chars().count();
        shown.extend(after.chars().take(CONTEXT).map(plain));
        if after.chars().nth(CONTEXT).is_some() {
            shown.push_str("...");
        }
        writeln!(f, "{}: {}", self.origin, self.problem.message)?;
        writeln!(f, "  {}", shown.trim_end())?;
        write!(f, "  {:column$}^", "")?;
        match &self.problem.help {
            Some(help) => write!(f, "\n  {help}"),
            None => Ok(()),
        }
    }
}

impl std::error::Error for FilterError {}

impl From<FilterError> for CoreError {
    fn from(error: FilterError) -> Self {
        Self::Codec(error.to_string())
    }
}

/// The known name that needs the fewest edits, if that are few for its length.
pub(super) fn nearest<'a>(name: &str, known: impl IntoIterator<Item = &'a str>) -> Option<&'a str> {
    let name = name.to_lowercase();
    let length = name.chars().count();
    let limit = (length / 3).clamp(1, 3);
    let near = known.into_iter().filter_map(|candidate| {
        let lower = candidate.to_lowercase();
        let far = lower.chars().count().abs_diff(length) > limit;
        let edits = if far {
            return None;
        } else {
            distance(&name, &lower)
        };
        (edits <= limit).then_some((edits, candidate))
    });
    near.min().map(|(_, candidate)| candidate)
}

/// Insertions, removals, replacements and swaps of neighbours that make one text the other.
fn distance(a: &str, b: &str) -> usize {
    let b: Vec<char> = b.chars().collect();
    let mut above: Vec<usize> = (0..=b.len()).collect();
    // For swaps, the row and the letter before.
    let mut earlier: Option<(Vec<usize>, char)> = None;
    for (row, x) in a.chars().enumerate() {
        let mut left = row + 1;
        let mut current = vec![left];
        let mut previous = None;
        for (column, (&y, steps)) in b.iter().zip(above.windows(2)).enumerate() {
            let &[diagonal, up] = steps else {
                continue;
            };
            left = (diagonal + usize::from(x != y)).min(up.min(left) + 1);
            if let Some((counts, w)) = &earlier
                && (previous, Some(*w)) == (Some(x), Some(y))
                && let Some(before) = column.checked_sub(1).and_then(|c| counts.get(c))
            {
                left = left.min(before + 1);
            }
            current.push(left);
            previous = Some(y);
        }
        earlier = Some((std::mem::replace(&mut above, current), x));
    }
    above.last().copied().unwrap_or_default()
}
