//! True in-place set operations (`and_inplace`, `or_inplace`, `andnot_inplace`, `xor_inplace`)
//! over [`RoaringBitmap`] and its 16-bit [`Container`]s.
//!
//! Container representation invariants match [`super::ops`] exactly (including `Bitmap -> Array`
//! demotion at `<= 4096` and empty-container removal), and `Run` containers delegate to the
//! allocating path to preserve wire-tie determinism across `run_optimize`.

use std::cmp::Ordering;
use std::mem;

use super::RoaringBitmap;
use super::container::{BITMAP_WORDS, Container, MAX_ARRAY_CARD};
use super::ops;

pub(crate) fn and_inplace(lhs: &mut RoaringBitmap, rhs: &RoaringBitmap) {
    if lhs.containers.is_empty() {
        return;
    }
    if rhs.containers.is_empty() {
        lhs.containers.clear();
        return;
    }
    let mut write = 0_usize;
    let mut j = 0_usize;
    let len = lhs.containers.len();
    for read in 0..len {
        let Some(&(ka, _)) = lhs.containers.get(read) else {
            break;
        };
        while rhs.containers.get(j).is_some_and(|&(kb, _)| kb < ka) {
            j += 1;
        }
        let Some(&(kb, ref cb)) = rhs.containers.get(j) else {
            break;
        };
        if kb == ka {
            j += 1;
            let Some(ca) = lhs
                .containers
                .get_mut(read)
                .map(|(_, c)| mem::replace(c, Container::Array(Vec::new())))
            else {
                break;
            };
            if let Some(merged) = container_and_inplace(ca, cb) {
                if let Some(slot) = lhs.containers.get_mut(write) {
                    *slot = (ka, merged);
                }
                write += 1;
            }
        }
    }
    lhs.containers.truncate(write);
}

pub(crate) fn or_inplace(lhs: &mut RoaringBitmap, rhs: &RoaringBitmap) {
    if rhs.containers.is_empty() {
        return;
    }
    if lhs.containers.is_empty() {
        lhs.containers.clone_from(&rhs.containers);
        return;
    }
    if let ([(ka, ca)], [(kb, cb)]) = (lhs.containers.as_mut_slice(), rhs.containers.as_slice())
        && *ka == *kb
    {
        let taken = mem::replace(ca, Container::Array(Vec::new()));
        *ca = container_or_inplace(taken, cb);
        return;
    }
    let old_lhs = mem::take(&mut lhs.containers);
    let mut out = Vec::with_capacity(old_lhs.len().max(rhs.containers.len()));
    let mut lhs_it = old_lhs.into_iter().peekable();
    let mut rhs_it = rhs.containers.iter().peekable();
    while let (Some(&(ka, _)), Some(&(kb, _))) = (lhs_it.peek(), rhs_it.peek()) {
        match ka.cmp(kb) {
            Ordering::Less => {
                if let Some(pair) = lhs_it.next() {
                    out.push(pair);
                }
            }
            Ordering::Greater => {
                if let Some((k, c)) = rhs_it.next() {
                    out.push((*k, c.clone()));
                }
            }
            Ordering::Equal => {
                if let (Some((k, ca)), Some((_, cb))) = (lhs_it.next(), rhs_it.next()) {
                    out.push((k, container_or_inplace(ca, cb)));
                }
            }
        }
    }
    out.extend(lhs_it);
    out.extend(rhs_it.cloned());
    lhs.containers = out;
}

pub(crate) fn andnot_inplace(lhs: &mut RoaringBitmap, rhs: &RoaringBitmap) {
    if lhs.containers.is_empty() || rhs.containers.is_empty() {
        return;
    }
    let mut write = 0_usize;
    let mut j = 0_usize;
    let len = lhs.containers.len();
    for read in 0..len {
        let Some(&(ka, _)) = lhs.containers.get(read) else {
            break;
        };
        while rhs.containers.get(j).is_some_and(|&(kb, _)| kb < ka) {
            j += 1;
        }
        let Some(&(kb, ref cb)) = rhs.containers.get(j) else {
            if write == read {
                return;
            }
            lhs.containers.swap(write, read);
            write += 1;
            continue;
        };
        if kb == ka {
            j += 1;
            let Some(ca) = lhs
                .containers
                .get_mut(read)
                .map(|(_, c)| mem::replace(c, Container::Array(Vec::new())))
            else {
                break;
            };
            if let Some(merged) = container_andnot_inplace(ca, cb) {
                if let Some(slot) = lhs.containers.get_mut(write) {
                    *slot = (ka, merged);
                }
                write += 1;
            }
        } else {
            if write != read {
                lhs.containers.swap(write, read);
            }
            write += 1;
        }
    }
    lhs.containers.truncate(write);
}

pub(crate) fn xor_inplace(lhs: &mut RoaringBitmap, rhs: &RoaringBitmap) {
    if rhs.containers.is_empty() {
        return;
    }
    if lhs.containers.is_empty() {
        lhs.containers.clone_from(&rhs.containers);
        return;
    }
    if let ([(ka, ca)], [(kb, cb)]) = (lhs.containers.as_mut_slice(), rhs.containers.as_slice())
        && *ka == *kb
    {
        let taken = mem::replace(ca, Container::Array(Vec::new()));
        match container_xor_inplace(taken, cb) {
            Some(merged) => *ca = merged,
            None => lhs.containers.clear(),
        }
        return;
    }
    let old_lhs = mem::take(&mut lhs.containers);
    let mut out = Vec::with_capacity(old_lhs.len().max(rhs.containers.len()));
    let mut lhs_it = old_lhs.into_iter().peekable();
    let mut rhs_it = rhs.containers.iter().peekable();
    while let (Some(&(ka, _)), Some(&(kb, _))) = (lhs_it.peek(), rhs_it.peek()) {
        match ka.cmp(kb) {
            Ordering::Less => {
                if let Some(pair) = lhs_it.next() {
                    out.push(pair);
                }
            }
            Ordering::Greater => {
                if let Some((k, c)) = rhs_it.next() {
                    out.push((*k, c.clone()));
                }
            }
            Ordering::Equal => {
                if let (Some((k, ca)), Some((_, cb))) = (lhs_it.next(), rhs_it.next())
                    && let Some(merged) = container_xor_inplace(ca, cb)
                {
                    out.push((k, merged));
                }
            }
        }
    }
    out.extend(lhs_it);
    out.extend(rhs_it.cloned());
    lhs.containers = out;
}

/// Normalizes a dense word buffer whose exact `cardinality` is already known: drops if `0`,
/// demotes `Bitmap -> Array` if `<= 4096`, otherwise keeps the `Bitmap` in O(1).
fn finalize_bitmap(words: Box<[u64; BITMAP_WORDS]>, cardinality: u32) -> Option<Container> {
    if cardinality == 0 {
        return None;
    }
    if usize::try_from(cardinality).unwrap_or(usize::MAX) <= MAX_ARRAY_CARD {
        let mut arr = Vec::with_capacity(usize::try_from(cardinality).unwrap_or(0));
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
        Some(Container::Bitmap { words, cardinality })
    }
}

fn container_and_inplace(lhs: Container, rhs: &Container) -> Option<Container> {
    match (lhs, rhs) {
        (lhs @ Container::Run(_), _) | (lhs, Container::Run(_)) => ops::container_and(&lhs, rhs),
        (Container::Array(mut va), Container::Array(vb)) => {
            let (mut write, mut i, mut j) = (0_usize, 0_usize, 0_usize);
            while let (Some(&x), Some(&y)) = (va.get(i), vb.get(j)) {
                match x.cmp(&y) {
                    Ordering::Less => i += 1,
                    Ordering::Greater => j += 1,
                    Ordering::Equal => {
                        if let Some(slot) = va.get_mut(write) {
                            *slot = x;
                        }
                        write += 1;
                        i += 1;
                        j += 1;
                    }
                }
            }
            va.truncate(write);
            (!va.is_empty()).then_some(Container::Array(va))
        }
        (Container::Array(mut va), Container::Bitmap { words, .. }) => {
            va.retain(|&x| {
                words
                    .get(usize::from(x >> 6))
                    .is_some_and(|&w| (w >> (x & 63)) & 1 != 0)
            });
            (!va.is_empty()).then_some(Container::Array(va))
        }
        (Container::Bitmap { words, .. }, Container::Array(vb)) => {
            let mut out = Vec::with_capacity(vb.len());
            for &x in vb {
                if words
                    .get(usize::from(x >> 6))
                    .is_some_and(|&w| (w >> (x & 63)) & 1 != 0)
                {
                    out.push(x);
                }
            }
            (!out.is_empty()).then_some(Container::Array(out))
        }
        (Container::Bitmap { mut words, .. }, Container::Bitmap { words: wb, .. }) => {
            let mut card = 0_u32;
            for (d, &y) in words.iter_mut().zip(wb.iter()) {
                *d &= y;
                card += d.count_ones();
            }
            finalize_bitmap(words, card)
        }
    }
}

fn container_or_inplace(lhs: Container, rhs: &Container) -> Container {
    match (lhs, rhs) {
        (lhs @ Container::Run(_), _) | (lhs, Container::Run(_)) => ops::container_or(&lhs, rhs),
        (
            Container::Bitmap {
                mut words,
                mut cardinality,
            },
            Container::Array(vb),
        ) => {
            for &x in vb {
                if let Some(w) = words.get_mut(usize::from(x >> 6)) {
                    let mask = 1_u64 << (x & 63);
                    if *w & mask == 0 {
                        *w |= mask;
                        cardinality += 1;
                    }
                }
            }
            Container::Bitmap { words, cardinality }
        }
        (Container::Bitmap { mut words, .. }, Container::Bitmap { words: wb, .. }) => {
            let mut cardinality = 0_u32;
            for (d, &y) in words.iter_mut().zip(wb.iter()) {
                *d |= y;
                cardinality += d.count_ones();
            }
            Container::Bitmap { words, cardinality }
        }
        (
            Container::Array(va),
            Container::Bitmap {
                words: wb,
                cardinality: cb,
            },
        ) => {
            let mut words = wb.clone();
            let mut cardinality = *cb;
            for &x in &va {
                if let Some(w) = words.get_mut(usize::from(x >> 6)) {
                    let mask = 1_u64 << (x & 63);
                    if *w & mask == 0 {
                        *w |= mask;
                        cardinality += 1;
                    }
                }
            }
            Container::Bitmap { words, cardinality }
        }
        (Container::Array(mut va), Container::Array(vb)) => {
            if let (Some(&last_a), Some(&first_b)) = (va.last(), vb.first())
                && last_a < first_b
                && va.len().saturating_add(vb.len()) <= MAX_ARRAY_CARD
            {
                va.extend_from_slice(vb);
                return Container::Array(va);
            }
            let mut out = Vec::with_capacity(va.len().saturating_add(vb.len()));
            let (mut i, mut j) = (0_usize, 0_usize);
            while let (Some(&x), Some(&y)) = (va.get(i), vb.get(j)) {
                match x.cmp(&y) {
                    Ordering::Less => {
                        out.push(x);
                        i += 1;
                    }
                    Ordering::Greater => {
                        out.push(y);
                        j += 1;
                    }
                    Ordering::Equal => {
                        out.push(x);
                        i += 1;
                        j += 1;
                    }
                }
            }
            if let Some(rest) = va.get(i..) {
                out.extend_from_slice(rest);
            }
            if let Some(rest) = vb.get(j..) {
                out.extend_from_slice(rest);
            }
            if out.len() <= MAX_ARRAY_CARD {
                Container::Array(out)
            } else {
                Container::from_sorted_u16s(&out)
            }
        }
    }
}

fn container_andnot_inplace(lhs: Container, rhs: &Container) -> Option<Container> {
    match (lhs, rhs) {
        (lhs @ Container::Run(_), _) | (lhs, Container::Run(_)) => ops::container_andnot(&lhs, rhs),
        (Container::Array(mut va), Container::Array(vb)) => {
            let (mut write, mut i, mut j) = (0_usize, 0_usize, 0_usize);
            while let Some(&x) = va.get(i) {
                let Some(&y) = vb.get(j) else {
                    if write == i {
                        write = va.len();
                    } else {
                        while let Some(&tail) = va.get(i) {
                            if let Some(slot) = va.get_mut(write) {
                                *slot = tail;
                            }
                            write += 1;
                            i += 1;
                        }
                    }
                    break;
                };
                match x.cmp(&y) {
                    Ordering::Less => {
                        if write != i
                            && let Some(slot) = va.get_mut(write)
                        {
                            *slot = x;
                        }
                        write += 1;
                        i += 1;
                    }
                    Ordering::Greater => j += 1,
                    Ordering::Equal => {
                        i += 1;
                        j += 1;
                    }
                }
            }
            va.truncate(write);
            (!va.is_empty()).then_some(Container::Array(va))
        }
        (Container::Array(mut va), Container::Bitmap { words, .. }) => {
            va.retain(|&x| {
                words
                    .get(usize::from(x >> 6))
                    .is_none_or(|&w| (w >> (x & 63)) & 1 == 0)
            });
            (!va.is_empty()).then_some(Container::Array(va))
        }
        (
            Container::Bitmap {
                mut words,
                mut cardinality,
            },
            Container::Array(vb),
        ) => {
            for &x in vb {
                if let Some(w) = words.get_mut(usize::from(x >> 6)) {
                    let mask = 1_u64 << (x & 63);
                    if *w & mask != 0 {
                        *w &= !mask;
                        cardinality = cardinality.saturating_sub(1);
                    }
                }
            }
            finalize_bitmap(words, cardinality)
        }
        (Container::Bitmap { mut words, .. }, Container::Bitmap { words: wb, .. }) => {
            let mut card = 0_u32;
            for (d, &y) in words.iter_mut().zip(wb.iter()) {
                *d &= !y;
                card += d.count_ones();
            }
            finalize_bitmap(words, card)
        }
    }
}

fn container_xor_inplace(lhs: Container, rhs: &Container) -> Option<Container> {
    match (lhs, rhs) {
        (lhs @ Container::Run(_), _) | (lhs, Container::Run(_)) => ops::container_xor(&lhs, rhs),
        (
            Container::Bitmap {
                mut words,
                mut cardinality,
            },
            Container::Array(vb),
        ) => {
            for &x in vb {
                if let Some(w) = words.get_mut(usize::from(x >> 6)) {
                    let mask = 1_u64 << (x & 63);
                    let was_set = *w & mask != 0;
                    *w ^= mask;
                    if was_set {
                        cardinality = cardinality.saturating_sub(1);
                    } else {
                        cardinality += 1;
                    }
                }
            }
            finalize_bitmap(words, cardinality)
        }
        (Container::Bitmap { mut words, .. }, Container::Bitmap { words: wb, .. }) => {
            let mut card = 0_u32;
            for (d, &y) in words.iter_mut().zip(wb.iter()) {
                *d ^= y;
                card += d.count_ones();
            }
            finalize_bitmap(words, card)
        }
        (
            Container::Array(va),
            Container::Bitmap {
                words: wb,
                cardinality: cb,
            },
        ) => {
            let mut words = wb.clone();
            let mut cardinality = *cb;
            for &x in &va {
                if let Some(w) = words.get_mut(usize::from(x >> 6)) {
                    let mask = 1_u64 << (x & 63);
                    let was_set = *w & mask != 0;
                    *w ^= mask;
                    if was_set {
                        cardinality = cardinality.saturating_sub(1);
                    } else {
                        cardinality += 1;
                    }
                }
            }
            finalize_bitmap(words, cardinality)
        }
        (Container::Array(va), Container::Array(vb)) => {
            let mut out = Vec::with_capacity(va.len().saturating_add(vb.len()));
            let (mut i, mut j) = (0_usize, 0_usize);
            while let (Some(&lv), Some(&rv)) = (va.get(i), vb.get(j)) {
                match lv.cmp(&rv) {
                    Ordering::Less => {
                        out.push(lv);
                        i += 1;
                    }
                    Ordering::Greater => {
                        out.push(rv);
                        j += 1;
                    }
                    Ordering::Equal => {
                        i += 1;
                        j += 1;
                    }
                }
            }
            if let Some(rest) = va.get(i..) {
                out.extend_from_slice(rest);
            }
            if let Some(rest) = vb.get(j..) {
                out.extend_from_slice(rest);
            }
            if out.is_empty() {
                None
            } else if out.len() <= MAX_ARRAY_CARD {
                Some(Container::Array(out))
            } else {
                Some(Container::from_sorted_u16s(&out))
            }
        }
    }
}
