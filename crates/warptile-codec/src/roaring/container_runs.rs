//! Run-optimization, run insertion, and container iterators for [`super::container::Container`].

use super::container::{BITMAP_BYTES, Container, MAX_ARRAY_CARD};

impl Container {
    /// Optimizes container representation matching `CRoaring`'s exact Portable size cost model.
    pub(crate) fn run_optimize(&mut self) -> bool {
        let card = self.cardinality();
        let num_runs = self.count_runs();
        let run_bytes = 2_u32.saturating_add(num_runs.saturating_mul(4));
        let other_bytes = if usize::try_from(card).unwrap_or(usize::MAX) <= MAX_ARRAY_CARD {
            card.saturating_mul(2)
        } else {
            u32::try_from(BITMAP_BYTES).unwrap_or(8_192)
        };
        let prefer_run = if matches!(self, Self::Run(_)) {
            run_bytes <= other_bytes
        } else {
            run_bytes < other_bytes
        };
        if prefer_run {
            if !matches!(self, Self::Run(_)) {
                *self = Self::Run(self.extract_runs(num_runs));
            }
            true
        } else {
            if matches!(self, Self::Run(_)) {
                *self = self.run_to_array_or_bitmap(card);
            }
            false
        }
    }

    fn count_runs(&self) -> u32 {
        match self {
            Self::Run(runs) => u32::try_from(runs.len()).unwrap_or(u32::MAX),
            Self::Array(v) => {
                if v.is_empty() {
                    return 0;
                }
                let mut runs = 1_u32;
                for w in v.windows(2) {
                    if let [a, b] = *w
                        && b != a.saturating_add(1)
                    {
                        runs += 1;
                    }
                }
                runs
            }
            Self::Bitmap { words, .. } => {
                let mut runs = 0_u32;
                let mut prev_msb = 0_u64;
                for &w in words.as_ref() {
                    let starts = w & !((w << 1) | prev_msb);
                    runs += starts.count_ones();
                    prev_msb = w >> 63;
                }
                runs
            }
        }
    }

    fn extract_runs(&self, expected_runs: u32) -> Vec<(u16, u16)> {
        let mut runs = Vec::with_capacity(usize::try_from(expected_runs).unwrap_or(0));
        match self {
            Self::Run(r) => return r.clone(),
            Self::Array(v) => {
                let mut iter = v.iter().copied();
                if let Some(first) = iter.next() {
                    let (mut start, mut prev) = (first, first);
                    for x in iter {
                        if x == prev.saturating_add(1) {
                            prev = x;
                        } else {
                            runs.push((start, prev - start));
                            start = x;
                            prev = x;
                        }
                    }
                    runs.push((start, prev - start));
                }
            }
            Self::Bitmap { words, .. } => {
                let mut cur_start: Option<u16> = None;
                let mut cur_end: u16 = 0;
                for (w_idx, &word) in words.iter().enumerate() {
                    if word == 0 {
                        if let Some(s) = cur_start.take() {
                            runs.push((s, cur_end - s));
                        }
                        continue;
                    }
                    let base = u16::try_from(w_idx.saturating_mul(64)).unwrap_or(0);
                    if word == u64::MAX {
                        if let Some(s) = cur_start {
                            if cur_end.saturating_add(1) != base {
                                runs.push((s, cur_end - s));
                                cur_start = Some(base);
                            }
                        } else {
                            cur_start = Some(base);
                        }
                        cur_end = base.saturating_add(63);
                        continue;
                    }
                    let mut w = word;
                    while w != 0 {
                        let tz = u16::try_from(w.trailing_zeros()).unwrap_or(0);
                        let seg_s = base.saturating_add(tz);
                        let shifted = w >> tz;
                        let ones = u16::try_from(shifted.trailing_ones()).unwrap_or(1);
                        let seg_e = seg_s.saturating_add(ones - 1);
                        if let Some(s) = cur_start {
                            if seg_s == cur_end.saturating_add(1) {
                                cur_end = seg_e;
                            } else {
                                runs.push((s, cur_end - s));
                                cur_start = Some(seg_s);
                                cur_end = seg_e;
                            }
                        } else {
                            cur_start = Some(seg_s);
                            cur_end = seg_e;
                        }
                        let advance = u32::from(tz) + u32::from(ones);
                        if advance >= 64 {
                            break;
                        }
                        w &= u64::MAX << advance;
                    }
                }
                if let Some(s) = cur_start {
                    runs.push((s, cur_end - s));
                }
            }
        }
        runs
    }

    fn run_to_array_or_bitmap(&self, card: u32) -> Self {
        if usize::try_from(card).unwrap_or(usize::MAX) <= MAX_ARRAY_CARD {
            let mut arr = Vec::with_capacity(usize::try_from(card).unwrap_or(0));
            if let Self::Run(runs) = self {
                for &(s, lm1) in runs {
                    for x in s..=s.saturating_add(lm1) {
                        arr.push(x);
                    }
                }
            }
            Self::Array(arr)
        } else {
            Self::Bitmap {
                words: self.to_boxed_words(),
                cardinality: card,
            }
        }
    }

    pub(crate) fn iter_from(&self, low: u16) -> ContainerIter<'_> {
        match self {
            Self::Array(v) => ContainerIter::Array {
                slice: v,
                idx: v.partition_point(|&x| x < low),
            },
            Self::Bitmap { words, .. } => {
                let w_idx = usize::from(low >> 6);
                let mask = u64::MAX << (low & 63);
                let cur_word = words.get(w_idx).copied().unwrap_or(0) & mask;
                ContainerIter::Bitmap {
                    words: words.as_slice(),
                    w_idx,
                    cur_word,
                }
            }
            Self::Run(runs) => {
                let r_idx = runs.partition_point(|&(s, lm1)| s.saturating_add(lm1) < low);
                let (cur, end) = runs.get(r_idx).map_or((1, 0), |&(s, lm1)| {
                    (u32::from(s.max(low)), u32::from(s) + u32::from(lm1))
                });
                ContainerIter::Run {
                    runs,
                    r_idx,
                    cur,
                    end,
                }
            }
        }
    }

    pub(crate) fn iter(&self) -> ContainerIter<'_> {
        match self {
            Self::Array(v) => ContainerIter::Array { slice: v, idx: 0 },
            Self::Bitmap { words, .. } => ContainerIter::Bitmap {
                words: words.as_slice(),
                w_idx: 0,
                cur_word: words.first().copied().unwrap_or(0),
            },
            Self::Run(runs) => {
                let (cur, end) = runs.first().map_or((1, 0), |&(s, lm1)| {
                    (u32::from(s), u32::from(s) + u32::from(lm1))
                });
                ContainerIter::Run {
                    runs,
                    r_idx: 0,
                    cur,
                    end,
                }
            }
        }
    }
}

/// Inserts `[start, end]` (inclusive) into a normalized run list, merging overlapping or adjacent runs.
pub(crate) fn insert_run(runs: &mut Vec<(u16, u16)>, start: u16, end: u16) {
    let mut new_s = u32::from(start);
    let mut new_e = u32::from(end);
    let mut pos = runs.partition_point(|&(s, lm1)| u32::from(s) + u32::from(lm1) + 1 < new_s);
    let first_overlap = pos;
    while let Some(&(s, lm1)) = runs.get(pos) {
        let rs = u32::from(s);
        let re = rs + u32::from(lm1);
        if rs > new_e + 1 {
            break;
        }
        new_s = new_s.min(rs);
        new_e = new_e.max(re);
        pos += 1;
    }
    let merged = (
        u16::try_from(new_s).unwrap_or(0),
        u16::try_from(new_e - new_s).unwrap_or(u16::MAX),
    );
    runs.splice(first_overlap..pos, std::iter::once(merged));
}

pub(crate) enum ContainerIter<'a> {
    Array {
        slice: &'a [u16],
        idx: usize,
    },
    Bitmap {
        words: &'a [u64],
        w_idx: usize,
        cur_word: u64,
    },
    Run {
        runs: &'a [(u16, u16)],
        r_idx: usize,
        cur: u32,
        end: u32,
    },
}

impl Iterator for ContainerIter<'_> {
    type Item = u16;

    fn next(&mut self) -> Option<u16> {
        self.next_low()
    }
}

impl ContainerIter<'_> {
    pub(crate) fn next_low(&mut self) -> Option<u16> {
        match self {
            Self::Array { slice, idx } => {
                let v = *slice.get(*idx)?;
                *idx += 1;
                Some(v)
            }
            Self::Bitmap {
                words,
                w_idx,
                cur_word,
            } => {
                while *cur_word == 0 {
                    *w_idx += 1;
                    *cur_word = *words.get(*w_idx)?;
                }
                let tz = cur_word.trailing_zeros();
                *cur_word &= cur_word.wrapping_sub(1);
                let bit = u32::try_from(*w_idx)
                    .ok()?
                    .saturating_mul(64)
                    .saturating_add(tz);
                u16::try_from(bit).ok()
            }
            Self::Run {
                runs,
                r_idx,
                cur,
                end,
            } => {
                if *cur <= *end {
                    let v = u16::try_from(*cur).ok()?;
                    *cur += 1;
                    return Some(v);
                }
                *r_idx += 1;
                let &(s, lm1) = runs.get(*r_idx)?;
                *cur = u32::from(s) + 1;
                *end = u32::from(s) + u32::from(lm1);
                Some(s)
            }
        }
    }

    pub(crate) fn next_many(&mut self, high: u32, dst: &mut [u32]) -> usize {
        match self {
            Self::Array { slice, idx } => {
                let avail = slice.get(*idx..).unwrap_or_default();
                let n = avail.len().min(dst.len());
                if let (Some(out), Some(src)) = (dst.get_mut(..n), avail.get(..n)) {
                    for (d, &v) in out.iter_mut().zip(src) {
                        *d = high | u32::from(v);
                    }
                }
                *idx += n;
                n
            }
            Self::Bitmap { .. } | Self::Run { .. } => {
                let mut written = 0_usize;
                for slot in dst.iter_mut() {
                    let Some(low) = self.next() else {
                        break;
                    };
                    *slot = high | u32::from(low);
                    written += 1;
                }
                written
            }
        }
    }
}
