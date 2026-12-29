//! Carriers of one allele in one stripe: a list if they are few, else bit planes.

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_codec::{bitmap_from_u16s, bitmap_from_words};
use warptile_core::LocalSubjectId;
use warptile_core::bits::{count_bits, set_bit};

/// One germline carrier of an allele: its stripe-local id and genotype flags in one word, so
/// carriers sort by id.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Carrier(u32);

impl Carrier {
    const PHASED: u32 = 1;
    const TWO_COPIES: u32 = 2;
    const HOM: u32 = 4;
    const WRITTEN_FIRST: u32 = 8;
    const FLAG_BITS: u32 = 8;

    /// Carrier `local` with one or two copies (`two_copies`); `hom` when every allele of the
    /// genotype is this one, which also holds for a haploid call.
    #[must_use]
    pub fn new(local: LocalSubjectId, two_copies: bool, hom: bool, phased: bool) -> Self {
        let flag = |set: bool, bit: u32| if set { bit } else { 0 };
        Self(
            (u32::from(local.0) << Self::FLAG_BITS)
                | flag(phased, Self::PHASED)
                | flag(two_copies, Self::TWO_COPIES)
                | flag(hom, Self::HOM),
        )
    }

    /// Marks the single copy as the first allele of the genotype: `1|0`.
    #[must_use]
    pub const fn with_written_first(mut self, first: bool) -> Self {
        if first {
            self.0 |= Self::WRITTEN_FIRST;
        }
        self
    }

    /// Stripe-local subject.
    #[must_use]
    pub fn local(self) -> LocalSubjectId {
        LocalSubjectId(u16::try_from(self.0 >> Self::FLAG_BITS).unwrap_or(u16::MAX))
    }

    /// `true` for two copies of the allele.
    #[must_use]
    pub const fn two_copies(self) -> bool {
        self.0 & Self::TWO_COPIES != 0
    }

    /// `true` when every allele of the genotype is this one.
    #[must_use]
    pub const fn is_hom(self) -> bool {
        self.0 & Self::HOM != 0
    }

    /// `true` when the single copy is the first allele of the genotype.
    #[must_use]
    pub const fn is_written_first(self) -> bool {
        self.0 & Self::WRITTEN_FIRST != 0
    }

    /// `true` for a phased genotype.
    #[must_use]
    pub const fn is_phased(self) -> bool {
        self.0 & Self::PHASED != 0
    }
}

/// Diploid carriers as sets of stripe-local ids. All sets have as many words.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CarrierPlanes {
    /// The first allele of the genotype is this one.
    pub first: Vec<u64>,
    /// The second one is.
    pub second: Vec<u64>,
    /// Phased genotypes among the carriers.
    pub phased: Vec<u64>,
}

impl CarrierPlanes {
    /// Subjects whose `first` or `second` allele is this one, all phased or none.
    #[must_use]
    pub fn new(first: Vec<u64>, second: Vec<u64>, is_phased: bool) -> Self {
        let mut planes = Self {
            phased: vec![0; first.len()],
            first,
            second,
        };
        if is_phased {
            planes.phased = planes.carriers();
        }
        planes
    }

    fn combine(&self, both: impl Fn(u64, u64) -> u64) -> Vec<u64> {
        let words = self.first.iter().zip(&self.second);
        words.map(|(first, second)| both(*first, *second)).collect()
    }

    fn carriers(&self) -> Vec<u64> {
        self.combine(|first, second| first | second)
    }

    /// Adds the carrier `local`, who is not in it, with a diploid genotype.
    pub fn add(&mut self, local: LocalSubjectId, first: bool, second: bool, phased: bool) {
        let sets = [
            (&mut self.first, first),
            (&mut self.second, second),
            (&mut self.phased, phased),
        ];
        for (set, _) in sets.into_iter().filter(|(_, is_in)| *is_in) {
            set_bit(set, local.0.into());
        }
    }

    fn iter(&self) -> impl Iterator<Item = Carrier> {
        let words = self.first.iter().zip(&self.second).zip(&self.phased);
        let words = (0..=u16::MAX).step_by(64).zip(words);
        words.flat_map(|(base, ((first, second), phased))| {
            let carriers = first | second;
            let ids = (0..64_u16).filter(move |bit| (carriers >> bit) & 1 == 1);
            ids.map(move |bit| {
                let [first, second, phased] =
                    [first, second, phased].map(|word| (word >> bit) & 1 == 1);
                let two = first && second;
                Carrier::new(LocalSubjectId(base | bit), two, two, phased)
                    .with_written_first(first && !second)
            })
        })
    }
}

/// Everybody in a stripe who carries an allele.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Carriers {
    /// In strictly ascending order of their local id.
    List(Vec<Carrier>),
    /// All of them with a diploid genotype.
    Planes(CarrierPlanes),
}

impl Default for Carriers {
    fn default() -> Self {
        Self::List(Vec::new())
    }
}

/// [`Carriers`] as the sets a tile stores.
pub(crate) struct CarrierSets {
    pub(crate) carriers: Bitmap,
    pub(crate) two_copies: Bitmap,
    pub(crate) phased: Bitmap,
    pub(crate) written_first: Bitmap,
}

impl Carriers {
    /// All carriers by their id.
    pub fn iter(&self) -> impl Iterator<Item = Carrier> {
        let (list, planes) = match self {
            Self::List(list) => (Some(list), None),
            Self::Planes(planes) => (None, Some(planes)),
        };
        let list = list.into_iter().flatten().copied();
        list.chain(planes.into_iter().flat_map(CarrierPlanes::iter))
    }

    /// Number of carriers.
    #[must_use]
    pub fn len(&self) -> usize {
        match self {
            Self::List(list) => list.len(),
            Self::Planes(planes) => count_bits(&planes.carriers()),
        }
    }

    /// `true` if there are none.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        match self {
            Self::List(list) => list.is_empty(),
            Self::Planes(planes) => planes.carriers().iter().all(|word| *word == 0),
        }
    }

    /// Adds a carrier of any ploidy. Call [`Self::sort`] in the end.
    pub fn push(&mut self, carrier: Carrier) {
        match self {
            Self::List(list) => list.push(carrier),
            Self::Planes(planes) => {
                let list = planes.iter().chain([carrier]);
                *self = Self::List(list.collect());
            }
        }
    }

    /// Brings a list into its order.
    pub fn sort(&mut self) {
        if let Self::List(list) = self {
            list.sort_unstable();
        }
    }

    pub(crate) fn is_ascending(&self) -> bool {
        match self {
            Self::List(list) => list.is_sorted_by(|a, b| a.local() < b.local()),
            Self::Planes(_) => true,
        }
    }

    pub(crate) fn bytes(&self) -> usize {
        match self {
            Self::List(list) => list.capacity().saturating_mul(size_of::<Carrier>()),
            Self::Planes(planes) => {
                let sets = [&planes.first, &planes.second, &planes.phased];
                let words = sets.iter().map(|set| set.capacity()).sum::<usize>();
                words.saturating_mul(size_of::<u64>())
            }
        }
    }

    pub(crate) fn add_to(&self, set: &mut LocalSet) {
        match self {
            Self::List(list) => list.iter().for_each(|c| set.add(c.local().0)),
            Self::Planes(planes) => set.add_words(&planes.carriers()),
        }
    }

    /// The carriers with one copy and those with two.
    #[must_use]
    pub fn by_copies(&self) -> [Bitmap; 2] {
        match self {
            Self::Planes(planes) => [
                bitmap_from_words(&planes.combine(|first, second| first ^ second)),
                bitmap_from_words(&planes.combine(|first, second| first & second)),
            ],
            Self::List(list) => [false, true].map(|two| {
                let of = list.iter().filter(|c| c.two_copies() == two);
                bitmap_from_u16s(&of.map(|c| c.local().0).collect::<Vec<_>>())
            }),
        }
    }

    pub(crate) fn sets(&self) -> CarrierSets {
        let list = match self {
            Self::List(list) => list,
            Self::Planes(planes) => {
                return CarrierSets {
                    carriers: bitmap_from_words(&planes.carriers()),
                    two_copies: bitmap_from_words(&planes.combine(|first, second| first & second)),
                    phased: bitmap_from_words(&planes.phased),
                    written_first: bitmap_from_words(
                        &planes.combine(|first, second| first & !second),
                    ),
                };
            }
        };
        let of = |has: fn(Carrier) -> bool| {
            let ids = list.iter().filter(|c| has(**c)).map(|c| c.local().0);
            bitmap_from_u16s(&ids.collect::<Vec<_>>())
        };
        CarrierSets {
            carriers: of(|_| true),
            two_copies: of(Carrier::two_copies),
            phased: of(Carrier::is_phased),
            written_first: of(Carrier::is_written_first),
        }
    }
}

/// Set of stripe-local ids that takes them in any order without a search.
#[derive(Debug, Default)]
pub(crate) struct LocalSet(Vec<u64>);

impl LocalSet {
    pub(crate) fn add(&mut self, local: u16) {
        self.add_words(&[]);
        set_bit(&mut self.0, local.into());
    }

    pub(crate) fn add_words(&mut self, words: &[u64]) {
        if self.0.is_empty() {
            self.0.resize(1024, 0);
        }
        for (all, more) in self.0.iter_mut().zip(words) {
            *all |= more;
        }
    }

    /// Adds the ids of a stripe.
    pub(crate) fn add_all(&mut self, locals: &Bitmap) {
        let mut words = [0; 1024];
        locals.word_range_to_bitset(0, &mut words);
        self.add_words(&words);
    }

    pub(crate) const fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub(crate) fn to_bitmap(&self) -> Bitmap {
        bitmap_from_words(&self.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn planes_and_lists_are_the_same_carriers() {
        let mut planes = CarrierPlanes::new(vec![0b110, 1 << 63], vec![0b011, 0], true);
        planes.add(LocalSubjectId(70), false, true, false);
        let planes = Carriers::Planes(planes);
        let list: Vec<Carrier> = planes.iter().collect();
        let flags = list.iter().map(|c| {
            let flags = [c.two_copies(), c.is_written_first(), c.is_phased()];
            assert_eq!(c.is_hom(), c.two_copies());
            (c.local().0, flags)
        });
        let expected = [
            (0, [false, false, true]),
            (1, [true, false, true]),
            (2, [false, true, true]),
            (70, [false, false, false]),
            (127, [false, true, true]),
        ];
        assert_eq!(flags.collect::<Vec<_>>(), expected);
        let list = Carriers::List(list);
        assert!(planes.is_ascending() && list.is_ascending());
        assert_eq!((planes.len(), list.len()), (5, 5));
        let sets = [&planes, &list].map(|carriers| {
            let mut all = LocalSet::default();
            carriers.add_to(&mut all);
            let sets = carriers.sets();
            assert_eq!(all.to_bitmap(), sets.carriers);
            let one = sets.carriers.andnot(&sets.two_copies);
            assert_eq!(carriers.by_copies(), [one, sets.two_copies.clone()]);
            all.add_all(&Bitmap::of(&[3, 65_535]));
            assert_eq!(all.to_bitmap(), sets.carriers.or(&Bitmap::of(&[3, 65_535])));
            [
                sets.carriers,
                sets.two_copies,
                sets.phased,
                sets.written_first,
            ]
        });
        assert_eq!(sets.first(), sets.last());

        let haploid = Carrier::new(LocalSubjectId(5), false, true, false);
        let mut both = [planes, list];
        for carriers in &mut both {
            carriers.push(haploid);
            assert!(!carriers.is_ascending());
            carriers.sort();
            assert!(carriers.is_ascending());
        }
        assert_eq!(both.first(), both.last());
    }
}
