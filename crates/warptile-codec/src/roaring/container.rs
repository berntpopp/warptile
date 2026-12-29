//! 16-bit Roaring container representations (`Array`, `Bitmap`, and `Run`).

use super::container_runs::insert_run;

/// Maximum cardinality stored in an `Array` container; larger sets use `Bitmap` (or `Run`).
pub(crate) const MAX_ARRAY_CARD: usize = 4_096;
/// Number of `u64` words in a dense 8-KiB `Bitmap` container (`1024 * 64 = 65,536` bits).
pub(crate) const BITMAP_WORDS: usize = 1_024;
/// Byte length of a `Bitmap` container.
pub(crate) const BITMAP_BYTES: usize = 8_192;

/// One non-empty 16-bit Roaring container (`0..=65,535`).
#[derive(Clone, Debug)]
pub(crate) enum Container {
    /// Strictly ascending unique `u16` values (`1..=4096`).
    Array(Vec<u16>),
    /// Dense 8-KiB bitset (`4097..=65536` bits set).
    Bitmap {
        words: Box<[u64; BITMAP_WORDS]>,
        cardinality: u32,
    },
    /// Strictly sorted, disjoint, non-adjacent `(start, len_minus_1)` runs (`>= 1` run).
    Run(Vec<(u16, u16)>),
}

impl PartialEq for Container {
    fn eq(&self, other: &Self) -> bool {
        if self.cardinality() != other.cardinality() {
            return false;
        }
        match (self, other) {
            (Self::Array(a), Self::Array(b)) => a == b,
            (Self::Bitmap { words: a, .. }, Self::Bitmap { words: b, .. }) => a == b,
            (Self::Run(a), Self::Run(b)) => a == b,
            _ => {
                let mut ia = self.iter();
                let mut ib = other.iter();
                loop {
                    match (ia.next(), ib.next()) {
                        (Some(x), Some(y)) if x == y => {}
                        (None, None) => return true,
                        _ => return false,
                    }
                }
            }
        }
    }
}

impl Eq for Container {}

#[inline]
pub(crate) fn set_word_range(words: &mut [u64; BITMAP_WORDS], start: u16, end: u16) {
    let w_start = usize::from(start >> 6);
    let w_end = usize::from(end >> 6);
    let lo_mask = u64::MAX << (start & 63);
    let hi_mask = u64::MAX >> (63 - (end & 63));
    if w_start == w_end {
        if let Some(w) = words.get_mut(w_start) {
            *w |= lo_mask & hi_mask;
        }
        return;
    }
    if let Some(w) = words.get_mut(w_start) {
        *w |= lo_mask;
    }
    if let Some(mid) = words.get_mut(w_start.saturating_add(1)..w_end) {
        mid.fill(u64::MAX);
    }
    if let Some(w) = words.get_mut(w_end) {
        *w |= hi_mask;
    }
}

#[inline]
pub(crate) fn xor_word_range(words: &mut [u64; BITMAP_WORDS], start: u16, end: u16) {
    let w_start = usize::from(start >> 6);
    let w_end = usize::from(end >> 6);
    let lo_mask = u64::MAX << (start & 63);
    let hi_mask = u64::MAX >> (63 - (end & 63));
    if w_start == w_end {
        if let Some(w) = words.get_mut(w_start) {
            *w ^= lo_mask & hi_mask;
        }
        return;
    }
    if let Some(w) = words.get_mut(w_start) {
        *w ^= lo_mask;
    }
    if let Some(mid) = words.get_mut(w_start.saturating_add(1)..w_end) {
        for w in mid {
            *w = !*w;
        }
    }
    if let Some(w) = words.get_mut(w_end) {
        *w ^= hi_mask;
    }
}

#[inline]
pub(crate) fn words_popcnt(words: &[u64; BITMAP_WORDS]) -> u32 {
    words.iter().map(|w| w.count_ones()).sum()
}

/// Normalizes a dense word array into `None`, `Array`, or `Bitmap`.
pub(crate) fn container_from_boxed_words(words: Box<[u64; BITMAP_WORDS]>) -> Option<Container> {
    let card = words_popcnt(&words);
    if card == 0 {
        return None;
    }
    if usize::try_from(card).unwrap_or(usize::MAX) <= MAX_ARRAY_CARD {
        let mut arr = Vec::with_capacity(usize::try_from(card).unwrap_or(0));
        for (w_idx, &word) in words.iter().enumerate() {
            let mut w = word;
            let base = u16::try_from(w_idx.saturating_mul(64)).unwrap_or(0);
            while w != 0 {
                let tz = u16::try_from(w.trailing_zeros()).unwrap_or(0);
                arr.push(base.saturating_add(tz));
                w &= w.wrapping_sub(1);
            }
        }
        Some(Container::Array(arr))
    } else {
        Some(Container::Bitmap {
            words,
            cardinality: card,
        })
    }
}

impl Container {
    #[must_use]
    pub(crate) fn singleton(low: u16) -> Self {
        Self::Array(vec![low])
    }

    #[must_use]
    pub(crate) fn from_range(start: u16, end: u16) -> Self {
        let len = usize::from(end) - usize::from(start) + 1;
        if len <= MAX_ARRAY_CARD {
            let mut v = Vec::with_capacity(len);
            for x in start..=end {
                v.push(x);
            }
            Self::Array(v)
        } else {
            let mut words = Box::new([0_u64; BITMAP_WORDS]);
            set_word_range(&mut words, start, end);
            Self::Bitmap {
                words,
                cardinality: u32::try_from(len).unwrap_or(65_536),
            }
        }
    }

    #[must_use]
    pub(crate) fn from_sorted_u16s(values: &[u16]) -> Self {
        if values.len() <= MAX_ARRAY_CARD {
            Self::Array(values.to_vec())
        } else {
            let mut words = Box::new([0_u64; BITMAP_WORDS]);
            for &v in values {
                if let Some(w) = words.get_mut(usize::from(v >> 6)) {
                    *w |= 1_u64 << (v & 63);
                }
            }
            Self::Bitmap {
                words,
                cardinality: u32::try_from(values.len()).unwrap_or(65_536),
            }
        }
    }

    #[must_use]
    pub(crate) fn from_sorted_u32_lows(values: &[u32]) -> Self {
        if values.len() <= MAX_ARRAY_CARD {
            let mut arr = Vec::with_capacity(values.len());
            for &v in values {
                #[allow(
                    clippy::cast_possible_truncation,
                    reason = "extracting low 16 bits of u32"
                )]
                arr.push(v as u16);
            }
            Self::Array(arr)
        } else {
            let mut words = Box::new([0_u64; BITMAP_WORDS]);
            for &v in values {
                #[allow(
                    clippy::cast_possible_truncation,
                    reason = "extracting low 16 bits of u32"
                )]
                let low = v as u16;
                if let Some(w) = words.get_mut(usize::from(low >> 6)) {
                    *w |= 1_u64 << (low & 63);
                }
            }
            Self::Bitmap {
                words,
                cardinality: u32::try_from(values.len()).unwrap_or(65_536),
            }
        }
    }

    #[must_use]
    pub(crate) fn from_words(src: &[u64]) -> Option<Self> {
        let mut words = Box::new([0_u64; BITMAP_WORDS]);
        let n = src.len().min(BITMAP_WORDS);
        if let (Some(dst), Some(s)) = (words.get_mut(..n), src.get(..n)) {
            dst.copy_from_slice(s);
        }
        container_from_boxed_words(words)
    }

    #[must_use]
    pub(crate) fn is_empty(&self) -> bool {
        self.cardinality() == 0
    }

    #[must_use]
    pub(crate) fn cardinality(&self) -> u32 {
        match self {
            Self::Array(v) => u32::try_from(v.len()).unwrap_or(u32::MAX),
            Self::Bitmap { cardinality, .. } => *cardinality,
            Self::Run(runs) => runs.iter().map(|&(_, lm1)| u32::from(lm1) + 1).sum(),
        }
    }

    #[must_use]
    pub(crate) fn contains(&self, low: u16) -> bool {
        match self {
            Self::Array(v) => v.binary_search(&low).is_ok(),
            Self::Bitmap { words, .. } => words
                .get(usize::from(low >> 6))
                .is_some_and(|&w| (w >> (low & 63)) & 1 != 0),
            Self::Run(runs) => {
                let idx = runs.partition_point(|&(s, lm1)| s.saturating_add(lm1) < low);
                runs.get(idx)
                    .is_some_and(|&(s, lm1)| low >= s && low <= s.saturating_add(lm1))
            }
        }
    }

    #[must_use]
    pub(crate) fn minimum(&self) -> Option<u16> {
        match self {
            Self::Array(v) => v.first().copied(),
            Self::Run(runs) => runs.first().map(|&(s, _)| s),
            Self::Bitmap { words, .. } => {
                for (w_idx, &w) in words.iter().enumerate() {
                    if w != 0 {
                        let bit = u32::try_from(w_idx)
                            .ok()?
                            .saturating_mul(64)
                            .saturating_add(w.trailing_zeros());
                        return u16::try_from(bit).ok();
                    }
                }
                None
            }
        }
    }

    #[must_use]
    pub(crate) fn maximum(&self) -> Option<u16> {
        match self {
            Self::Array(v) => v.last().copied(),
            Self::Run(runs) => runs.last().map(|&(s, lm1)| s.saturating_add(lm1)),
            Self::Bitmap { words, .. } => {
                for (w_idx, &w) in words.iter().enumerate().rev() {
                    if w != 0 {
                        let bit = u32::try_from(w_idx)
                            .ok()?
                            .saturating_mul(64)
                            .saturating_add(63_u32.saturating_sub(w.leading_zeros()));
                        return u16::try_from(bit).ok();
                    }
                }
                None
            }
        }
    }

    #[must_use]
    pub(crate) fn rank(&self, low: u16) -> u32 {
        match self {
            Self::Array(v) => u32::try_from(v.partition_point(|&x| x <= low)).unwrap_or(u32::MAX),
            Self::Run(runs) => {
                let mut total = 0_u32;
                for &(s, lm1) in runs {
                    if s > low {
                        break;
                    }
                    let e = s.saturating_add(lm1);
                    if e <= low {
                        total += u32::from(lm1) + 1;
                    } else {
                        total += u32::from(low - s) + 1;
                        break;
                    }
                }
                total
            }
            Self::Bitmap { words, .. } => {
                let w_idx = usize::from(low >> 6);
                let mut total = 0_u32;
                for &w in words.get(..w_idx).unwrap_or_default() {
                    total += w.count_ones();
                }
                if let Some(&w) = words.get(w_idx) {
                    let mask = u64::MAX >> (63 - (low & 63));
                    total += (w & mask).count_ones();
                }
                total
            }
        }
    }

    #[must_use]
    pub(crate) fn select(&self, rank: u32) -> Option<u16> {
        match self {
            Self::Array(v) => v.get(usize::try_from(rank).ok()?).copied(),
            Self::Run(runs) => {
                let mut rem = rank;
                for &(s, lm1) in runs {
                    let len = u32::from(lm1) + 1;
                    if rem < len {
                        return u16::try_from(u32::from(s) + rem).ok();
                    }
                    rem -= len;
                }
                None
            }
            Self::Bitmap { words, .. } => {
                let mut rem = rank;
                for (w_idx, &word) in words.iter().enumerate() {
                    let ones = word.count_ones();
                    if rem < ones {
                        let mut w = word;
                        for _ in 0..rem {
                            w &= w.wrapping_sub(1);
                        }
                        let bit = u32::try_from(w_idx)
                            .ok()?
                            .saturating_mul(64)
                            .saturating_add(w.trailing_zeros());
                        return u16::try_from(bit).ok();
                    }
                    rem -= ones;
                }
                None
            }
        }
    }

    #[must_use]
    pub(crate) fn to_boxed_words(&self) -> Box<[u64; BITMAP_WORDS]> {
        let mut words = Box::new([0_u64; BITMAP_WORDS]);
        self.or_into_words(&mut words);
        words
    }

    pub(crate) fn or_into_words(&self, dst: &mut [u64; BITMAP_WORDS]) {
        match self {
            Self::Array(v) => {
                for &x in v {
                    if let Some(w) = dst.get_mut(usize::from(x >> 6)) {
                        *w |= 1_u64 << (x & 63);
                    }
                }
            }
            Self::Bitmap { words, .. } => {
                for (d, &s) in dst.iter_mut().zip(words.iter()) {
                    *d |= s;
                }
            }
            Self::Run(runs) => {
                for &(s, lm1) in runs {
                    set_word_range(dst, s, s.saturating_add(lm1));
                }
            }
        }
    }

    pub(crate) fn copy_words_range(&self, start_word: usize, dst: &mut [u64]) {
        let end_word = start_word.saturating_add(dst.len()).min(BITMAP_WORDS);
        if start_word >= end_word {
            return;
        }
        match self {
            Self::Bitmap { words, .. } => {
                let len = end_word - start_word;
                if let (Some(d), Some(s)) = (dst.get_mut(..len), words.get(start_word..end_word)) {
                    d.copy_from_slice(s);
                }
            }
            Self::Array(v) => {
                let lo_val = u16::try_from(start_word.saturating_mul(64)).unwrap_or(u16::MAX);
                let idx = v.partition_point(|&x| x < lo_val);
                for &x in v.get(idx..).unwrap_or_default() {
                    let w_idx = usize::from(x >> 6);
                    if w_idx >= end_word {
                        break;
                    }
                    if let Some(slot) = dst.get_mut(w_idx - start_word) {
                        *slot |= 1_u64 << (x & 63);
                    }
                }
            }
            Self::Run(runs) => {
                let lo_bit = u32::try_from(start_word.saturating_mul(64)).unwrap_or(u32::MAX);
                let hi_bit = u32::try_from(end_word.saturating_mul(64))
                    .unwrap_or(65_536)
                    .saturating_sub(1);
                for &(s, lm1) in runs {
                    let rs = u32::from(s);
                    let re = rs + u32::from(lm1);
                    if re < lo_bit {
                        continue;
                    }
                    if rs > hi_bit {
                        break;
                    }
                    let cs = u16::try_from(rs.max(lo_bit)).unwrap_or(0);
                    let ce = u16::try_from(re.min(hi_bit)).unwrap_or(u16::MAX);
                    let ws = usize::from(cs >> 6);
                    let we = usize::from(ce >> 6);
                    let lo_mask = u64::MAX << (cs & 63);
                    let hi_mask = u64::MAX >> (63 - (ce & 63));
                    if ws == we {
                        if let Some(slot) = dst.get_mut(ws - start_word) {
                            *slot |= lo_mask & hi_mask;
                        }
                    } else {
                        if let Some(slot) = dst.get_mut(ws - start_word) {
                            *slot |= lo_mask;
                        }
                        if let Some(mid) =
                            dst.get_mut(ws.saturating_add(1) - start_word..we - start_word)
                        {
                            mid.fill(u64::MAX);
                        }
                        if let Some(slot) = dst.get_mut(we - start_word) {
                            *slot |= hi_mask;
                        }
                    }
                }
            }
        }
    }

    pub(crate) fn add(&mut self, low: u16) -> bool {
        match self {
            Self::Array(v) => {
                if let Err(pos) = v.binary_search(&low) {
                    if v.len() < MAX_ARRAY_CARD {
                        v.insert(pos, low);
                    } else {
                        let mut words = self.to_boxed_words();
                        if let Some(w) = words.get_mut(usize::from(low >> 6)) {
                            *w |= 1_u64 << (low & 63);
                        }
                        *self = Self::Bitmap {
                            words,
                            cardinality: u32::try_from(MAX_ARRAY_CARD + 1).unwrap_or(4_097),
                        };
                    }
                    true
                } else {
                    false
                }
            }
            Self::Bitmap { words, cardinality } => {
                if let Some(w) = words.get_mut(usize::from(low >> 6)) {
                    let mask = 1_u64 << (low & 63);
                    if *w & mask == 0 {
                        *w |= mask;
                        *cardinality += 1;
                        return true;
                    }
                }
                false
            }
            Self::Run(runs) => {
                let idx = runs.partition_point(|&(s, lm1)| s.saturating_add(lm1) < low);
                if runs
                    .get(idx)
                    .is_some_and(|&(s, lm1)| low >= s && low <= s.saturating_add(lm1))
                {
                    return false;
                }
                insert_run(runs, low, low);
                true
            }
        }
    }

    pub(crate) fn add_range(&mut self, start: u16, end: u16) {
        match self {
            Self::Run(runs) => insert_run(runs, start, end),
            Self::Bitmap { words, cardinality } => {
                set_word_range(words, start, end);
                *cardinality = words_popcnt(words);
            }
            Self::Array(_) => {
                let mut words = self.to_boxed_words();
                set_word_range(&mut words, start, end);
                if let Some(c) = container_from_boxed_words(words) {
                    *self = c;
                }
            }
        }
    }

    pub(crate) fn remove(&mut self, low: u16) {
        match self {
            Self::Array(v) => {
                if let Ok(pos) = v.binary_search(&low) {
                    v.remove(pos);
                }
            }
            Self::Bitmap { words, cardinality } => {
                if let Some(w) = words.get_mut(usize::from(low >> 6)) {
                    let mask = 1_u64 << (low & 63);
                    if *w & mask != 0 {
                        *w &= !mask;
                        *cardinality = cardinality.saturating_sub(1);
                        if usize::try_from(*cardinality).unwrap_or(usize::MAX) <= MAX_ARRAY_CARD {
                            let taken = std::mem::replace(words, Box::new([0_u64; BITMAP_WORDS]));
                            if let Some(c) = container_from_boxed_words(taken) {
                                *self = c;
                            } else {
                                *self = Self::Array(Vec::new());
                            }
                        }
                    }
                }
            }
            Self::Run(runs) => {
                let idx = runs.partition_point(|&(s, lm1)| s.saturating_add(lm1) < low);
                let Some(&(s, lm1)) = runs.get(idx) else {
                    return;
                };
                let e = s.saturating_add(lm1);
                if low < s || low > e {
                    return;
                }
                if s == e {
                    runs.remove(idx);
                } else if low == s {
                    if let Some(slot) = runs.get_mut(idx) {
                        *slot = (s + 1, lm1 - 1);
                    }
                } else if low == e {
                    if let Some(slot) = runs.get_mut(idx) {
                        *slot = (s, lm1 - 1);
                    }
                } else {
                    if let Some(slot) = runs.get_mut(idx) {
                        *slot = (s, low - 1 - s);
                    }
                    runs.insert(idx + 1, (low + 1, e - (low + 1)));
                }
            }
        }
    }
}
