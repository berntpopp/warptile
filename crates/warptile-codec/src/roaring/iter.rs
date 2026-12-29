//! Ascending iterator (with bulk `next_many`) and seekable cursor over [`RoaringBitmap`].

use super::container::Container;
use super::container_runs::ContainerIter;
use super::{join_u32, split_u32};

/// Ascending iterator over a [`super::RoaringBitmap`], supporting bulk extraction via
/// [`Self::next_many`].
pub struct RoaringIter<'a> {
    containers: &'a [(u16, Container)],
    c_idx: usize,
    high: u32,
    inner: Option<ContainerIter<'a>>,
}

impl<'a> RoaringIter<'a> {
    pub(crate) fn new(containers: &'a [(u16, Container)]) -> Self {
        let (high, inner) = containers
            .first()
            .map_or((0, None), |(k, c)| (u32::from(*k) << 16, Some(c.iter())));
        Self {
            containers,
            c_idx: 0,
            high,
            inner,
        }
    }

    fn advance_container(&mut self) -> bool {
        self.c_idx = self.c_idx.saturating_add(1);
        if let Some((k, c)) = self.containers.get(self.c_idx) {
            self.high = u32::from(*k) << 16;
            self.inner = Some(c.iter());
            true
        } else {
            self.inner = None;
            false
        }
    }

    /// Reads up to `dst.len()` values into `dst`, returning the number of elements written.
    pub fn next_many(&mut self, dst: &mut [u32]) -> usize {
        let mut written = 0_usize;
        while written < dst.len() {
            let Some(ref mut inner) = self.inner else {
                break;
            };
            let slice = dst.get_mut(written..).unwrap_or_default();
            let n = inner.next_many(self.high, slice);
            written += n;
            if written < dst.len() && !self.advance_container() {
                break;
            }
        }
        written
    }
}

impl Iterator for RoaringIter<'_> {
    type Item = u32;

    fn next(&mut self) -> Option<u32> {
        loop {
            let inner = self.inner.as_mut()?;
            if let Some(low) = inner.next() {
                return Some(self.high | u32::from(low));
            }
            if !self.advance_container() {
                return None;
            }
        }
    }
}

/// Seekable cursor over a [`super::RoaringBitmap`] supporting `O(log C)` `reset_at_or_after`.
pub struct RoaringCursor<'a> {
    containers: &'a [(u16, Container)],
    c_idx: usize,
    inner: Option<ContainerIter<'a>>,
    current: Option<u32>,
}

impl<'a> RoaringCursor<'a> {
    pub(crate) fn new(containers: &'a [(u16, Container)]) -> Self {
        let mut cur = Self {
            containers,
            c_idx: 0,
            inner: None,
            current: None,
        };
        cur.reset_at_or_after(0);
        cur
    }

    /// Positions the cursor at the smallest element `>= value` (or past the end if none).
    pub fn reset_at_or_after(&mut self, value: u32) {
        let (high, low) = split_u32(value);
        let idx = self.containers.partition_point(|&(k, _)| k < high);
        self.c_idx = idx;
        let Some(&(k, ref c)) = self.containers.get(idx) else {
            self.inner = None;
            self.current = None;
            return;
        };
        if k == high {
            let mut it = c.iter_from(low);
            if let Some(first_low) = it.next() {
                self.inner = Some(it);
                self.current = Some(join_u32(k, first_low));
                return;
            }
            self.c_idx = idx.saturating_add(1);
        }
        if let Some(&(next_k, ref next_c)) = self.containers.get(self.c_idx) {
            let mut it = next_c.iter();
            self.current = it.next().map(|l| join_u32(next_k, l));
            self.inner = Some(it);
        } else {
            self.inner = None;
            self.current = None;
        }
    }

    /// Returns the current element under the cursor, if any.
    #[must_use]
    pub const fn current(&self) -> Option<u32> {
        self.current
    }

    /// Advances the cursor to the next element in ascending order.
    pub fn move_next(&mut self) {
        let Some(ref mut inner) = self.inner else {
            self.current = None;
            return;
        };
        if let Some(low) = inner.next() {
            let high = self.containers.get(self.c_idx).map_or(0, |&(k, _)| k);
            self.current = Some(join_u32(high, low));
            return;
        }
        self.c_idx = self.c_idx.saturating_add(1);
        if let Some(&(k, ref c)) = self.containers.get(self.c_idx) {
            let mut it = c.iter();
            self.current = it.next().map(|l| join_u32(k, l));
            self.inner = Some(it);
        } else {
            self.inner = None;
            self.current = None;
        }
    }
}
