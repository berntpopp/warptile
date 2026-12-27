//! Sets of small numbers as words with one bit for each.

/// Adds `number`, if there is a word for it.
#[inline]
pub fn set_bit(words: &mut [u64], number: u32) {
    let word = usize::try_from(number / 64).unwrap_or(usize::MAX);
    if let Some(word) = words.get_mut(word) {
        *word |= 1 << (number % 64);
    }
}

/// Whether `number` is in the set.
#[inline]
#[must_use]
pub fn has_bit(words: &[u64], number: u32) -> bool {
    let word = usize::try_from(number / 64).unwrap_or(usize::MAX);
    words
        .get(word)
        .is_some_and(|word| (word >> (number % 64)) & 1 == 1)
}

/// Size of the set.
#[must_use]
pub fn count_bits(words: &[u64]) -> usize {
    let ones = words.iter().map(|word| u64::from(word.count_ones()));
    usize::try_from(ones.sum::<u64>()).unwrap_or(usize::MAX)
}

/// The numbers of the set, ascending.
pub fn numbers(words: &[u64]) -> impl Iterator<Item = u32> + Clone {
    (0_u32..).step_by(64).zip(words).flat_map(|(base, &word)| {
        let rest = std::iter::successors(Some(word), |left| Some(left & left.wrapping_sub(1)));
        rest.take_while(|left| *left != 0)
            .map(move |left| base + left.trailing_zeros())
    })
}

/// Adds the numbers from `start` on, `len` at most, to `to`, where `start` becomes `at`.
pub fn copy_bits(from: &[u64], start: usize, to: &mut [u64], at: usize, len: usize) {
    let (mut start, mut at, mut left) = (start, at, len);
    while left > 0 {
        let place = at % 64;
        let len = left.min(64_usize.saturating_sub(place));
        let shift = start % 64;
        let word = |nth: usize| from.get(nth).copied().unwrap_or(0);
        let mut bits = word(start / 64) >> shift;
        if shift > 0 {
            bits |= word((start / 64).saturating_add(1)) << (64 - shift);
        }
        if len < 64 {
            bits &= (1 << len) - 1;
        }
        if let Some(word) = to.get_mut(at / 64) {
            *word |= bits << place;
        }
        start = start.saturating_add(len);
        at = at.saturating_add(len);
        left = left.saturating_sub(len);
    }
}

#[cfg(test)]
#[allow(clippy::cast_possible_truncation)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_copied_to_their_new_place() {
        let is_member = |n: usize| (n * n) % 7 < 3;
        let mut from = [0_u64; 8];
        (0..512_u32)
            .filter(|n| is_member(*n as usize))
            .for_each(|n| set_bit(&mut from, n));
        assert_eq!(numbers(&from).count(), count_bits(&from));
        for (start, at, len) in [
            (0, 0, 512),
            (1, 0, 63),
            (70, 3, 200),
            (5, 130, 64),
            (9, 9, 0),
        ] {
            let mut to = [0_u64; 8];
            copy_bits(&from, start, &mut to, at, len);
            let copied = (0..len).filter(|n| is_member(start + n));
            let expected: Vec<u32> = copied.map(|n| (at + n) as u32).collect();
            assert_eq!(numbers(&to).collect::<Vec<_>>(), expected);
            assert!((0..512).all(|n| has_bit(&to, n) == expected.contains(&n)));
        }
    }
}
