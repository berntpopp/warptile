//! Set operations (`and`, `or`, `andnot`, `xor`, `flip`, `is_subset`, `intersect`, `fast_or`)
//! over [`RoaringBitmap`] and its 16-bit [`Container`]s.

use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::ops::RangeBounds;

use super::container::{
    BITMAP_WORDS, Container, container_from_boxed_words, set_word_range, words_popcnt,
    xor_word_range,
};
use super::{RoaringBitmap, resolve_range, split_u32};

pub(crate) fn and(lhs: &RoaringBitmap, rhs: &RoaringBitmap) -> RoaringBitmap {
    let mut containers = Vec::with_capacity(lhs.containers.len().min(rhs.containers.len()));
    let (mut i, mut j) = (0_usize, 0_usize);
    while let (Some((ka, ca)), Some((kb, cb))) = (lhs.containers.get(i), rhs.containers.get(j)) {
        match ka.cmp(kb) {
            Ordering::Less => i += 1,
            Ordering::Greater => j += 1,
            Ordering::Equal => {
                if let Some(c) = container_and(ca, cb) {
                    containers.push((*ka, c));
                }
                i += 1;
                j += 1;
            }
        }
    }
    RoaringBitmap { containers }
}

pub(crate) fn and_cardinality(lhs: &RoaringBitmap, rhs: &RoaringBitmap) -> u64 {
    let mut total = 0_u64;
    let (mut i, mut j) = (0_usize, 0_usize);
    while let (Some((ka, ca)), Some((kb, cb))) = (lhs.containers.get(i), rhs.containers.get(j)) {
        match ka.cmp(kb) {
            Ordering::Less => i += 1,
            Ordering::Greater => j += 1,
            Ordering::Equal => {
                total += u64::from(container_and_card(ca, cb));
                i += 1;
                j += 1;
            }
        }
    }
    total
}

pub(crate) fn intersect(lhs: &RoaringBitmap, rhs: &RoaringBitmap) -> bool {
    let (mut i, mut j) = (0_usize, 0_usize);
    while let (Some((ka, ca)), Some((kb, cb))) = (lhs.containers.get(i), rhs.containers.get(j)) {
        match ka.cmp(kb) {
            Ordering::Less => i += 1,
            Ordering::Greater => j += 1,
            Ordering::Equal => {
                if container_intersects(ca, cb) {
                    return true;
                }
                i += 1;
                j += 1;
            }
        }
    }
    false
}

pub(crate) fn or(lhs: &RoaringBitmap, rhs: &RoaringBitmap) -> RoaringBitmap {
    let mut containers = Vec::with_capacity(lhs.containers.len().max(rhs.containers.len()));
    let (mut i, mut j) = (0_usize, 0_usize);
    while let (Some((ka, ca)), Some((kb, cb))) = (lhs.containers.get(i), rhs.containers.get(j)) {
        match ka.cmp(kb) {
            Ordering::Less => {
                containers.push((*ka, ca.clone()));
                i += 1;
            }
            Ordering::Greater => {
                containers.push((*kb, cb.clone()));
                j += 1;
            }
            Ordering::Equal => {
                containers.push((*ka, container_or(ca, cb)));
                i += 1;
                j += 1;
            }
        }
    }
    if let Some(rest) = lhs.containers.get(i..) {
        containers.extend(rest.iter().cloned());
    }
    if let Some(rest) = rhs.containers.get(j..) {
        containers.extend(rest.iter().cloned());
    }
    RoaringBitmap { containers }
}

pub(crate) fn or_inplace(lhs: &mut RoaringBitmap, rhs: &RoaringBitmap) {
    if rhs.containers.is_empty() {
        return;
    }
    if lhs.containers.is_empty() {
        lhs.containers.clone_from(&rhs.containers);
        return;
    }
    *lhs = or(lhs, rhs);
}

pub(crate) fn fast_or(bitmaps: &[&RoaringBitmap]) -> RoaringBitmap {
    if bitmaps.is_empty() {
        return RoaringBitmap::new();
    }
    if let [only] = bitmaps {
        return (*only).clone();
    }
    let mut by_key: BTreeMap<u16, Vec<&Container>> = BTreeMap::new();
    for bm in bitmaps {
        for (k, c) in &bm.containers {
            by_key.entry(*k).or_default().push(c);
        }
    }
    let mut containers = Vec::with_capacity(by_key.len());
    for (k, list) in by_key {
        if let [only] = list.as_slice() {
            containers.push((k, (*only).clone()));
            continue;
        }
        let mut words = Box::new([0_u64; BITMAP_WORDS]);
        for c in list {
            c.or_into_words(&mut words);
        }
        if let Some(c) = container_from_boxed_words(words) {
            containers.push((k, c));
        }
    }
    RoaringBitmap { containers }
}

pub(crate) fn andnot(lhs: &RoaringBitmap, rhs: &RoaringBitmap) -> RoaringBitmap {
    let mut containers = Vec::with_capacity(lhs.containers.len());
    let (mut i, mut j) = (0_usize, 0_usize);
    while let Some((ka, ca)) = lhs.containers.get(i) {
        let Some((kb, cb)) = rhs.containers.get(j) else {
            if let Some(rest) = lhs.containers.get(i..) {
                containers.extend(rest.iter().cloned());
            }
            break;
        };
        match ka.cmp(kb) {
            Ordering::Less => {
                containers.push((*ka, ca.clone()));
                i += 1;
            }
            Ordering::Greater => j += 1,
            Ordering::Equal => {
                if let Some(c) = container_andnot(ca, cb) {
                    containers.push((*ka, c));
                }
                i += 1;
                j += 1;
            }
        }
    }
    RoaringBitmap { containers }
}

pub(crate) fn andnot_inplace(lhs: &mut RoaringBitmap, rhs: &RoaringBitmap) {
    if lhs.containers.is_empty() || rhs.containers.is_empty() {
        return;
    }
    *lhs = andnot(lhs, rhs);
}

pub(crate) fn andnot_cardinality(lhs: &RoaringBitmap, rhs: &RoaringBitmap) -> u64 {
    lhs.cardinality().saturating_sub(and_cardinality(lhs, rhs))
}

pub(crate) fn xor(lhs: &RoaringBitmap, rhs: &RoaringBitmap) -> RoaringBitmap {
    let mut containers = Vec::with_capacity(lhs.containers.len().max(rhs.containers.len()));
    let (mut i, mut j) = (0_usize, 0_usize);
    while let (Some((ka, ca)), Some((kb, cb))) = (lhs.containers.get(i), rhs.containers.get(j)) {
        match ka.cmp(kb) {
            Ordering::Less => {
                containers.push((*ka, ca.clone()));
                i += 1;
            }
            Ordering::Greater => {
                containers.push((*kb, cb.clone()));
                j += 1;
            }
            Ordering::Equal => {
                if let Some(c) = container_xor(ca, cb) {
                    containers.push((*ka, c));
                }
                i += 1;
                j += 1;
            }
        }
    }
    if let Some(rest) = lhs.containers.get(i..) {
        containers.extend(rest.iter().cloned());
    }
    if let Some(rest) = rhs.containers.get(j..) {
        containers.extend(rest.iter().cloned());
    }
    RoaringBitmap { containers }
}

pub(crate) fn xor_cardinality(lhs: &RoaringBitmap, rhs: &RoaringBitmap) -> u64 {
    let inter = and_cardinality(lhs, rhs);
    lhs.cardinality()
        .saturating_add(rhs.cardinality())
        .saturating_sub(inter.saturating_mul(2))
}

pub(crate) fn is_subset(lhs: &RoaringBitmap, rhs: &RoaringBitmap) -> bool {
    if lhs.containers.len() > rhs.containers.len() {
        return false;
    }
    let mut j = 0_usize;
    for (ka, ca) in &lhs.containers {
        while rhs.containers.get(j).is_some_and(|&(kb, _)| kb < *ka) {
            j += 1;
        }
        let Some((kb, cb)) = rhs.containers.get(j) else {
            return false;
        };
        if kb != ka || container_and_card(ca, cb) != ca.cardinality() {
            return false;
        }
        j += 1;
    }
    true
}

pub(crate) fn flip<R: RangeBounds<u32>>(src: &RoaringBitmap, range: R) -> RoaringBitmap {
    let Some((start, end)) = resolve_range(range) else {
        return src.clone();
    };
    let (hi_start, lo_start) = split_u32(start);
    let (hi_end, lo_end) = split_u32(end);
    let mut out = Vec::with_capacity(src.containers.len() + 1);
    let mut idx = 0_usize;
    while let Some((k, c)) = src.containers.get(idx) {
        if *k >= hi_start {
            break;
        }
        out.push((*k, c.clone()));
        idx += 1;
    }
    for high in hi_start..=hi_end {
        let lo = if high == hi_start { lo_start } else { 0 };
        let hi = if high == hi_end { lo_end } else { u16::MAX };
        let existing = if src.containers.get(idx).is_some_and(|&(k, _)| k == high) {
            let c = src.containers.get(idx).map(|(_, c)| c);
            idx += 1;
            c
        } else {
            None
        };
        if let Some(c) = existing {
            let mut words = c.to_boxed_words();
            xor_word_range(&mut words, lo, hi);
            if let Some(flipped) = container_from_boxed_words(words) {
                out.push((high, flipped));
            }
        } else {
            out.push((high, Container::from_range(lo, hi)));
        }
    }
    if let Some(rest) = src.containers.get(idx..) {
        out.extend(rest.iter().cloned());
    }
    RoaringBitmap { containers: out }
}

fn container_and(a: &Container, b: &Container) -> Option<Container> {
    match (a, b) {
        (Container::Array(va), Container::Array(vb)) => {
            let mut out = Vec::with_capacity(va.len().min(vb.len()));
            let (mut i, mut j) = (0_usize, 0_usize);
            while let (Some(&x), Some(&y)) = (va.get(i), vb.get(j)) {
                match x.cmp(&y) {
                    Ordering::Less => i += 1,
                    Ordering::Greater => j += 1,
                    Ordering::Equal => {
                        out.push(x);
                        i += 1;
                        j += 1;
                    }
                }
            }
            (!out.is_empty()).then_some(Container::Array(out))
        }
        (Container::Array(v), other) | (other, Container::Array(v)) => {
            let mut out = Vec::with_capacity(v.len());
            for &x in v {
                if other.contains(x) {
                    out.push(x);
                }
            }
            (!out.is_empty()).then_some(Container::Array(out))
        }
        (Container::Bitmap { words: wa, .. }, Container::Bitmap { words: wb, .. }) => {
            let mut words = Box::new([0_u64; BITMAP_WORDS]);
            for ((d, &x), &y) in words.iter_mut().zip(wa.iter()).zip(wb.iter()) {
                *d = x & y;
            }
            container_from_boxed_words(words)
        }
        _ => {
            let mut wa = a.to_boxed_words();
            let wb = b.to_boxed_words();
            for (d, &y) in wa.iter_mut().zip(wb.iter()) {
                *d &= y;
            }
            container_from_boxed_words(wa)
        }
    }
}

fn container_and_card(a: &Container, b: &Container) -> u32 {
    match (a, b) {
        (Container::Array(va), Container::Array(vb)) => {
            let (mut count, mut i, mut j) = (0_u32, 0_usize, 0_usize);
            while let (Some(&x), Some(&y)) = (va.get(i), vb.get(j)) {
                match x.cmp(&y) {
                    Ordering::Less => i += 1,
                    Ordering::Greater => j += 1,
                    Ordering::Equal => {
                        count += 1;
                        i += 1;
                        j += 1;
                    }
                }
            }
            count
        }
        (Container::Array(v), other) | (other, Container::Array(v)) => v
            .iter()
            .filter(|&&x| other.contains(x))
            .count()
            .try_into()
            .unwrap_or(u32::MAX),
        (Container::Bitmap { words: wa, .. }, Container::Bitmap { words: wb, .. }) => wa
            .iter()
            .zip(wb.iter())
            .map(|(&x, &y)| (x & y).count_ones())
            .sum(),
        (Container::Run(runs), Container::Bitmap { words, .. })
        | (Container::Bitmap { words, .. }, Container::Run(runs)) => {
            let mut total = 0_u32;
            for &(s, lm1) in runs {
                total += run_and_words_popcnt(words, s, s.saturating_add(lm1));
            }
            total
        }
        (Container::Run(ra), Container::Run(rb)) => {
            let (mut total, mut i, mut j) = (0_u32, 0_usize, 0_usize);
            while let (Some(&(sa, la)), Some(&(sb, lb))) = (ra.get(i), rb.get(j)) {
                let (ea, eb) = (u32::from(sa) + u32::from(la), u32::from(sb) + u32::from(lb));
                let lo = u32::from(sa).max(u32::from(sb));
                let hi = ea.min(eb);
                if lo <= hi {
                    total += hi - lo + 1;
                }
                if ea < eb {
                    i += 1;
                } else {
                    j += 1;
                }
            }
            total
        }
    }
}

fn container_intersects(a: &Container, b: &Container) -> bool {
    match (a, b) {
        (Container::Array(va), Container::Array(vb)) => {
            let (mut i, mut j) = (0_usize, 0_usize);
            while let (Some(&x), Some(&y)) = (va.get(i), vb.get(j)) {
                match x.cmp(&y) {
                    Ordering::Less => i += 1,
                    Ordering::Greater => j += 1,
                    Ordering::Equal => return true,
                }
            }
            false
        }
        (Container::Array(v), other) | (other, Container::Array(v)) => {
            v.iter().any(|&x| other.contains(x))
        }
        (Container::Bitmap { words: wa, .. }, Container::Bitmap { words: wb, .. }) => {
            wa.iter().zip(wb.iter()).any(|(&x, &y)| x & y != 0)
        }
        _ => container_and_card(a, b) > 0,
    }
}

fn container_or(a: &Container, b: &Container) -> Container {
    match (a, b) {
        (Container::Array(va), Container::Array(vb)) => {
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
            Container::from_sorted_u16s(&out)
        }
        (Container::Bitmap { words: wa, .. }, other)
        | (other, Container::Bitmap { words: wa, .. }) => {
            let mut words = wa.clone();
            other.or_into_words(&mut words);
            let cardinality = words_popcnt(&words);
            Container::Bitmap { words, cardinality }
        }
        _ => {
            let mut words = a.to_boxed_words();
            b.or_into_words(&mut words);
            container_from_boxed_words(words).unwrap_or_else(|| Container::Array(Vec::new()))
        }
    }
}

fn container_andnot(lhs: &Container, rhs: &Container) -> Option<Container> {
    match (lhs, rhs) {
        (Container::Array(va), Container::Array(vb)) => {
            let mut out = Vec::with_capacity(va.len());
            let (mut i, mut j) = (0_usize, 0_usize);
            while let Some(&lv) = va.get(i) {
                let Some(&rv) = vb.get(j) else {
                    if let Some(rest) = va.get(i..) {
                        out.extend_from_slice(rest);
                    }
                    break;
                };
                match lv.cmp(&rv) {
                    Ordering::Less => {
                        out.push(lv);
                        i += 1;
                    }
                    Ordering::Greater => j += 1,
                    Ordering::Equal => {
                        i += 1;
                        j += 1;
                    }
                }
            }
            (!out.is_empty()).then_some(Container::Array(out))
        }
        (Container::Array(v), other) => {
            let mut out = Vec::with_capacity(v.len());
            for &val in v {
                if !other.contains(val) {
                    out.push(val);
                }
            }
            (!out.is_empty()).then_some(Container::Array(out))
        }
        _ => {
            let mut wa = lhs.to_boxed_words();
            match rhs {
                Container::Array(v) => {
                    for &val in v {
                        if let Some(w) = wa.get_mut(usize::from(val >> 6)) {
                            *w &= !(1_u64 << (val & 63));
                        }
                    }
                }
                Container::Bitmap { words: wb, .. } => {
                    for (d, &y) in wa.iter_mut().zip(wb.iter()) {
                        *d &= !y;
                    }
                }
                Container::Run(runs) => {
                    let mut wb = Box::new([0_u64; BITMAP_WORDS]);
                    for &(s, lm1) in runs {
                        set_word_range(&mut wb, s, s.saturating_add(lm1));
                    }
                    for (d, &y) in wa.iter_mut().zip(wb.iter()) {
                        *d &= !y;
                    }
                }
            }
            container_from_boxed_words(wa)
        }
    }
}

fn container_xor(lhs: &Container, rhs: &Container) -> Option<Container> {
    if let (Container::Array(va), Container::Array(vb)) = (lhs, rhs) {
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
        (!out.is_empty()).then(|| Container::from_sorted_u16s(&out))
    } else {
        let mut wa = lhs.to_boxed_words();
        let wb = rhs.to_boxed_words();
        for (d, &y) in wa.iter_mut().zip(wb.iter()) {
            *d ^= y;
        }
        container_from_boxed_words(wa)
    }
}

fn run_and_words_popcnt(words: &[u64; BITMAP_WORDS], start: u16, end: u16) -> u32 {
    let w_start = usize::from(start >> 6);
    let w_end = usize::from(end >> 6);
    let lo_mask = u64::MAX << (start & 63);
    let hi_mask = u64::MAX >> (63 - (end & 63));
    if w_start == w_end {
        return words
            .get(w_start)
            .map_or(0, |&w| (w & lo_mask & hi_mask).count_ones());
    }
    let mut total = words
        .get(w_start)
        .map_or(0, |&w| (w & lo_mask).count_ones());
    if let Some(mid) = words.get(w_start.saturating_add(1)..w_end) {
        for &w in mid {
            total += w.count_ones();
        }
    }
    if let Some(&w) = words.get(w_end) {
        total += (w & hi_mask).count_ones();
    }
    total
}
