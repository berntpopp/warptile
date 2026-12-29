//! Subjects of a stripe in the form that is at hand.

use std::sync::OnceLock;

use crate::RoaringBitmap as Bitmap;
use warptile_core::bits::{count_bits, has_bit};

use crate::bitmap_from_words;

/// A set of subjects of a stripe. One that was decoded has a bit per subject, and becomes a bitmap when
/// that is asked for.
#[derive(Debug, Clone)]
pub struct SubjectSet {
    words: Option<Box<[u64]>>,
    bitmap: OnceLock<Bitmap>,
    count: u64,
}

impl SubjectSet {
    /// One bit per subject, if the set was decoded. Subjects behind the last word are not members.
    #[must_use]
    pub fn words(&self) -> Option<&[u64]> {
        self.words.as_deref()
    }

    /// The set as a bitmap.
    #[must_use]
    pub fn bitmap(&self) -> &Bitmap {
        let words = || self.words.as_deref().unwrap_or_default();
        self.bitmap.get_or_init(|| bitmap_from_words(words()))
    }

    /// [`Self::bitmap`] without a copy.
    #[must_use]
    pub fn into_bitmap(self) -> Bitmap {
        let words = self.words.unwrap_or_default();
        let bitmap = self.bitmap.into_inner();
        bitmap.unwrap_or_else(|| bitmap_from_words(&words))
    }

    /// Whether a subject is a member.
    #[must_use]
    pub fn contains(&self, local: u32) -> bool {
        let words = self.words.as_deref();
        words.map_or_else(
            || self.bitmap().contains(local),
            |words| has_bit(words, local),
        )
    }

    /// Number of subjects.
    #[must_use]
    pub const fn count(&self) -> u64 {
        self.count
    }
}

impl PartialEq for SubjectSet {
    fn eq(&self, other: &Self) -> bool {
        self.count == other.count && self.bitmap() == other.bitmap()
    }
}

impl Eq for SubjectSet {}

impl From<Bitmap> for SubjectSet {
    fn from(bitmap: Bitmap) -> Self {
        Self {
            words: None,
            count: bitmap.cardinality(),
            bitmap: bitmap.into(),
        }
    }
}

impl From<Box<[u64]>> for SubjectSet {
    fn from(words: Box<[u64]>) -> Self {
        Self {
            count: u64::try_from(count_bits(&words)).unwrap_or(u64::MAX),
            words: Some(words),
            bitmap: OnceLock::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_forms_are_the_same_set() {
        let bitmap = Bitmap::of(&[0, 63, 64, 150]);
        let words: Box<[u64]> = [1 | 1 << 63, 1, 1 << 22, 0].into();
        let sets = [
            SubjectSet::from(words.clone()),
            SubjectSet::from(bitmap.clone()),
        ];
        assert_eq!(sets[0], sets[1]);
        assert_eq!(sets.each_ref().map(SubjectSet::count), [4, 4]);
        for (subject, is_member) in [(0, true), (1, false), (150, true), (999, false)] {
            assert!(sets.iter().all(|s| s.contains(subject) == is_member));
        }
        assert_eq!(sets[0].words(), Some(&*words));
        assert_eq!(sets[1].words(), None);
        assert_eq!(sets.map(SubjectSet::into_bitmap), [bitmap.clone(), bitmap]);
    }
}
