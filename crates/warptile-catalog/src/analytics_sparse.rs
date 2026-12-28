//! The inverse covariance of a large group of relatives, as a sparse factor.
//!
//! `V = L L'` is factored panel by panel: each finished panel is subtracted from all later ones that
//! have its rows. The last block, in which most products end, is dense. It is inverted in the end, so
//! that an allele with few carriers needs few of its rows.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use std::ops::Range;
use std::sync::Arc;

use rayon::prelude::*;

use crate::analytics_blocks::{vectorised, with_vectors};
use crate::analytics_dense::{BEFORE, ROWS, dot, products};
use crate::analytics_elimination::{PANEL, Panel, Structure};

/// Columns whose products are calculated at once.
const STRIP: usize = 8;
/// Fewer multiplications are not worth another thread.
const MIN_WORK: usize = 1 << 18;
/// Smallest pivot of a covariance, whose diagonal is about 1.
const MIN_PIVOT: f64 = 1e-9;

/// An entry below the diagonal.
#[derive(Debug, Clone, Copy)]
struct Entry {
    row: usize,
    column: usize,
    value: f64,
    /// Where it is in the values of its panel.
    slot: usize,
}

/// A symmetric matrix with a diagonal of 1 and few other entries.
#[derive(Debug)]
pub(crate) struct SparseMatrix {
    pub(crate) structure: Structure,
    entries: Vec<Entry>,
}

/// Cholesky factor of a sum of a diagonal matrix and a multiple of a [`SparseMatrix`].
#[derive(Debug, Clone)]
pub(crate) struct Factor {
    of: Arc<SparseMatrix>,
    /// By panel, the values of each row. In the last block, those of the inverse once it is known.
    values: Vec<Vec<f64>>,
    is_inverted: bool,
    pub(crate) log_determinant: f64,
}

impl SparseMatrix {
    /// `entries` are two different numbers below `size` and a value, once per pair.
    pub(crate) fn new(size: usize, entries: &[(usize, usize, f64)]) -> Self {
        let mut links = vec![Vec::new(); size];
        for &(a, b, _) in entries {
            for (from, to) in [(a, b), (b, a)] {
                links.get_mut(from).into_iter().for_each(|l| l.push(to));
            }
        }
        let structure = Structure::new(&links);
        let entry = |&(a, b, value): &(usize, usize, f64)| {
            let (a, b) = (*structure.place.get(a)?, *structure.place.get(b)?);
            let (row, column) = (a.max(b), a.min(b));
            let panel = structure.panels.get(*structure.panel_of.get(column)?)?;
            let nth = structure.rows(panel).binary_search(&row).ok()?;
            Some(Entry {
                row,
                column,
                value,
                slot: nth * panel.width + column - panel.first,
            })
        };
        let entries = entries.iter().filter_map(entry).collect();
        Self { structure, entries }
    }

    /// Memory of a [`Factor`].
    pub(crate) fn bytes_of_factor(&self) -> usize {
        self.structure.len().saturating_mul(size_of::<f64>())
    }

    /// Adds the product of the entries outside of the diagonal with `x` to `out`, both by number.
    pub(crate) fn add_product(&self, scale: f64, x: &[f64], out: &mut [f64]) {
        let number = |row: usize| self.structure.order.get(row).copied();
        for entry in &self.entries {
            let pair = number(entry.row).zip(number(entry.column));
            for (to, from) in pair.into_iter().flat_map(|(a, b)| [(a, b), (b, a)]) {
                if let (Some(to), Some(from)) = (out.get_mut(to), x.get(from)) {
                    *to += scale * entry.value * from;
                }
            }
        }
    }

    /// Factors `noise + scale * self`. Rows without noise are left out: they become those of the
    /// identity. `None` if the matrix is not positive definite.
    pub(crate) fn factor(self: &Arc<Self>, noise: &[f64], scale: f64) -> Option<Factor> {
        let structure = &self.structure;
        let noise = structure.order.iter().map(|number| noise.get(*number));
        let noise: Vec<f64> = noise.map(|v| v.copied().unwrap_or(0.0)).collect();
        let takes_part = |row: usize| noise.get(row).is_some_and(|v| *v > 0.0);
        let panels = structure.panels.iter();
        let mut values: Vec<Vec<f64>> = panels.map(|p| vec![0.0; p.len()]).collect();
        for (values, panel) in values.iter_mut().zip(&structure.panels) {
            let diagonal = values.iter_mut().step_by(panel.width + 1);
            for (value, noise) in diagonal.zip(noise.get(panel.first..panel.end())?) {
                *value = if *noise > 0.0 { noise + scale } else { 1.0 };
            }
        }
        for entry in &self.entries {
            if takes_part(entry.row) && takes_part(entry.column) {
                let panel = *structure.panel_of.get(entry.column)?;
                *values.get_mut(panel)?.get_mut(entry.slot)? += scale * entry.value;
            }
        }
        let mut log_determinant = 0.0;
        for (nth, panel) in structure.panels.iter().enumerate() {
            let mut own = std::mem::take(values.get_mut(nth)?);
            log_determinant += factor_panel(&mut own, panel.width)?;
            structure.subtract(panel, &own, &mut values)?;
            *values.get_mut(nth)? = own;
        }
        Some(Factor {
            of: Arc::clone(self),
            values,
            is_inverted: false,
            log_determinant,
        })
    }
}

/// Factors the first rows of a panel and solves for the others. Returns the logarithm of the
/// determinant.
fn factor_panel(values: &mut [f64], width: usize) -> Option<f64> {
    let (top, below) = values.split_at_mut_checked(width * width)?;
    let mut log_determinant = 0.0;
    for nth in 0..width {
        let (before, rest) = top.split_at_mut_checked(nth * width)?;
        let row = rest.get_mut(..width)?;
        solve_row(before, width, row.get_mut(..nth)?);
        let (known, pivot) = row.split_at_mut_checked(nth)?;
        let pivot = pivot.first_mut()?;
        let left = *pivot - dot(known, known);
        if left.is_nan() || left < MIN_PIVOT {
            return None;
        }
        *pivot = left.sqrt();
        log_determinant += left.ln();
    }
    let rows = MIN_WORK.div_ceil(width * width);
    below.par_chunks_mut(rows * width).for_each(|rows| {
        vectorised(
            #[inline(always)]
            || {
                for row in rows.chunks_exact_mut(width) {
                    solve_row(top, width, row);
                }
            },
        );
    });
    Some(log_determinant)
}

/// Solves `L x = x` for the rows of a panel, as many as `x` has values.
#[inline(always)]
fn solve_row(lower: &[f64], width: usize, x: &mut [f64]) {
    for (nth, row) in lower.chunks_exact(width).take(x.len()).enumerate() {
        let (known, rest) = x.split_at_mut_checked(nth).unwrap_or_default();
        let (before, pivot) = row.split_at_checked(nth).unwrap_or_default();
        if let (Some(x), Some(pivot)) = (rest.first_mut(), pivot.first()) {
            *x = (*x - dot(known, before)) / pivot;
        }
    }
}

/// Solves `L' x = x`.
#[inline(always)]
fn solve_row_transposed(lower: &[f64], width: usize, x: &mut [f64]) {
    for (nth, row) in lower.chunks_exact(width).take(x.len()).enumerate().rev() {
        let (others, rest) = x.split_at_mut_checked(nth).unwrap_or_default();
        if let (Some(x), Some(pivot)) = (rest.first_mut(), row.get(nth)) {
            *x /= pivot;
            for (other, v) in others.iter_mut().zip(row) {
                *other -= *x * v;
            }
        }
    }
}

/// `out -= a * b`, all by row. `b` has rows of `width` values, and `a` one value for each of them.
fn subtract_product(out: &mut [f64], width: usize, a: &[f64], b: &[f64]) {
    let depth = b.len() / width;
    with_vectors!(simd => {
        let mut strips: Vec<[f64; STRIP]> = Vec::new();
        for (before, b) in (0..depth).step_by(BEFORE).zip(b.chunks(BEFORE * width)) {
            strips.clear();
            for start in (0..width).step_by(STRIP) {
                strips.extend(b.chunks_exact(width).map(|row| {
                    let mut strip = [0.0; STRIP];
                    let row = row.get(start..).unwrap_or_default();
                    strip.iter_mut().zip(row).for_each(|(to, x)| *to = *x);
                    strip
                }));
            }
            let height = b.len() / width;
            for (out, a) in out.chunks_mut(ROWS * width).zip(a.chunks(ROWS * depth)) {
                let mut rows = a.chunks_exact(depth);
                let factors: [&[f64]; ROWS] = std::array::from_fn(|_| {
                    let row = rows.next().and_then(|row| row.get(before..before + height));
                    row.unwrap_or_default()
                });
                for (strip, start) in strips.chunks_exact(height).zip((0..width).step_by(STRIP)) {
                    let sums = products(simd, factors, strip);
                    for (row, sums) in out.chunks_exact_mut(width).zip(sums) {
                        let row = row.get_mut(start..).unwrap_or_default();
                        row.iter_mut().zip(sums).for_each(|(x, sum)| *x -= sum);
                    }
                }
            }
        }
    });
}

fn transposed(values: &[f64], width: usize) -> Vec<f64> {
    let column = |nth: usize| values.iter().skip(nth).step_by(width);
    (0..width).flat_map(column).copied().collect()
}

impl Structure {
    /// The panels that have columns with the numbers of `rows`, and which of these.
    fn split(&self, rows: &[usize]) -> Option<Vec<(usize, Range<usize>)>> {
        let mut out = Vec::new();
        let mut start = 0;
        while let Some(row) = rows.get(start) {
            let nth = *self.panel_of.get(*row)?;
            let end = self.panels.get(nth)?.end();
            let count = rows.get(start..)?.partition_point(|row| *row < end);
            out.push((nth, start..start + count));
            start += count;
        }
        Some(out)
    }

    /// Where `rows` are among those of a panel.
    fn places(&self, panel: &Panel, rows: &[usize]) -> Option<Vec<usize>> {
        let all = self.rows(panel);
        let mut next = 0;
        let place = |row: &usize| {
            // Rows often follow each other in both.
            if all.get(next) != Some(row) {
                next += all.get(next..)?.binary_search(row).ok()?;
            }
            next += 1;
            Some(next - 1)
        };
        rows.iter().map(place).collect()
    }

    /// Subtracts the products of a finished panel from all later ones.
    fn subtract(&self, panel: &Panel, own: &[f64], values: &mut [Vec<f64>]) -> Option<()> {
        let width = panel.width;
        let rows = self.rows(panel).get(width..)?;
        let own = own.get(width * width..)?;
        let mut later = Vec::new();
        for (nth, columns) in self.split(rows)? {
            later.push((nth, columns, std::mem::take(values.get_mut(nth)?)));
        }
        let subtract = |(nth, columns, values): &mut (usize, Range<usize>, Vec<f64>)| {
            let (to, count) = (self.panels.get(*nth)?, columns.len());
            let left = own.get(columns.start * width..)?;
            let right = transposed(left.get(..count * width)?, width);
            let rows = rows.get(columns.start..)?;
            let mut change = vec![0.0; rows.len() * count];
            subtract_product(&mut change, count, left, &right);
            let places = self.places(to, rows)?;
            for (place, change) in places.iter().zip(change.chunks_exact(count)) {
                let into = values.get_mut(place * to.width..(place + 1) * to.width)?;
                for (column, change) in rows.iter().zip(change) {
                    *into.get_mut(column - to.first)? += change;
                }
            }
            Some(())
        };
        let work = rows.len().saturating_mul(rows.len()).saturating_mul(width);
        let done: Option<()> = if work < MIN_WORK {
            later.iter_mut().map(subtract).collect()
        } else {
            later.par_iter_mut().map(subtract).collect()
        };
        for (nth, _, changed) in later {
            *values.get_mut(nth)? = changed;
        }
        done
    }
}

impl Factor {
    fn panels(
        &self,
    ) -> impl DoubleEndedIterator<Item = (&Panel, &[f64])> + ExactSizeIterator + Clone {
        let panels = self.of.structure.panels.iter();
        panels.zip(self.values.iter().map(Vec::as_slice))
    }

    /// The panels to solve with a factor, before a last block that is inverted.
    fn factored(&self) -> usize {
        let all = self.values.len();
        if self.is_inverted {
            self.of.structure.root
        } else {
            all
        }
    }

    /// Inverts the last block.
    pub(crate) fn invert(&mut self) {
        if self.is_inverted {
            return;
        }
        let (root, panels) = (self.of.structure.root, &self.of.structure.panels);
        // A panel of the inverse needs this and later panels of the factor, and replaces its own.
        let step = rayon::current_num_threads().max(1);
        for start in (root..panels.len()).step_by(step) {
            let numbers = start..panels.len().min(start + step);
            let inverse = |nth| self.inverse_panel(nth).unwrap_or_default();
            let new: Vec<Vec<f64>> = numbers.into_par_iter().map(inverse).collect();
            for (value, new) in self.values.iter_mut().skip(start).zip(new) {
                *value = new;
            }
        }
        self.is_inverted = true;
    }

    /// The columns of the inverse for a panel of the last block, from its first row on.
    fn inverse_panel(&self, nth: usize) -> Option<Vec<f64>> {
        let own = self.of.structure.panels.get(nth)?;
        let count = own.width;
        let mut x = vec![0.0; own.len()];
        x.iter_mut()
            .step_by(count + 1)
            .take(count)
            .for_each(|x| *x = 1.0);
        let later = self.panels().skip(nth);
        for (panel, values) in later.clone() {
            let (width, start) = (panel.width, (panel.first - own.first) * count);
            let (top, below) = x.get_mut(start..)?.split_at_mut_checked(width * count)?;
            let (lower, values) = values.split_at_checked(width * width)?;
            let mut columns = transposed(top, count);
            for column in columns.chunks_exact_mut(width) {
                solve_row(lower, width, column);
            }
            top.copy_from_slice(&transposed(&columns, width));
            subtract_product(below, count, values, top);
        }
        for (panel, values) in later.rev() {
            let (width, start) = (panel.width, (panel.first - own.first) * count);
            let (top, below) = x.get_mut(start..)?.split_at_mut_checked(width * count)?;
            let (lower, values) = values.split_at_checked(width * width)?;
            if !below.is_empty() {
                subtract_product(top, count, &transposed(values, width), below);
            }
            let mut columns = transposed(top, count);
            for column in columns.chunks_exact_mut(width) {
                solve_row_transposed(lower, width, column);
            }
            top.copy_from_slice(&transposed(&columns, width));
        }
        Some(x)
    }

    /// The diagonal of the inverse matrix, by number, once the last block is inverted. The other panels
    /// follow from the last to the first, each from the entries of the inverse in its own rows
    /// (Takahashi, Fagan and Chen 1973).
    pub(crate) fn diagonal(&self) -> Option<Vec<f64>> {
        let structure = &self.of.structure;
        let mut inverse: Vec<Vec<f64>> = vec![Vec::new(); structure.root];
        let mut out = vec![0.0; structure.order.len()];
        for (nth, (panel, factor)) in self.panels().enumerate().rev() {
            if nth < structure.root {
                let new = self.inverse_in_rows(panel, factor, &inverse)?;
                *inverse.get_mut(nth)? = new;
            }
            let own = inverse.get(nth).or_else(|| self.values.get(nth))?;
            let numbers = structure.order.get(panel.first..panel.end())?;
            for (number, value) in numbers.iter().zip(own.iter().step_by(panel.width + 1)) {
                *out.get_mut(*number)? = *value;
            }
        }
        Some(out)
    }

    /// The entries of the inverse in the rows and columns of a panel, given those of later panels.
    fn inverse_in_rows(
        &self,
        panel: &Panel,
        factor: &[f64],
        later: &[Vec<f64>],
    ) -> Option<Vec<f64>> {
        let (structure, width) = (&self.of.structure, panel.width);
        let rows = structure.rows(panel).get(width..)?;
        let (lower, below) = factor.split_at_checked(width * width)?;
        let mut solved = below.to_vec();
        for row in solved.chunks_exact_mut(width) {
            solve_row_transposed(lower, width, row);
        }
        let mut out = vec![0.0; factor.len()];
        let (top, rest) = out.split_at_mut_checked(width * width)?;
        for (nth, columns) in structure.split(rows)? {
            let from = structure.panels.get(nth)?;
            let known = later.get(nth).or_else(|| self.values.get(nth))?;
            let (rows, count) = (rows.get(columns.start..)?, columns.len());
            let mut part = Vec::with_capacity(rows.len() * count);
            for place in structure.places(from, rows)? {
                let known = known.get(place * from.width..(place + 1) * from.width)?;
                let known = rows
                    .iter()
                    .take(count)
                    .map(|row| known.get(row - from.first));
                part.extend(known.flatten());
            }
            // Each entry below these columns stands for both orders.
            let solved = solved.get(columns.start * width..)?;
            let (own, others) = solved.split_at_checked(count * width)?;
            let to = rest.get_mut(columns.start * width..)?;
            subtract_product(to, width, &part, own);
            if !others.is_empty() {
                let part = transposed(part.get(count * count..)?, count);
                subtract_product(to.get_mut(..count * width)?, width, &part, others);
            }
        }
        for (nth, row) in top.chunks_exact_mut(width).enumerate() {
            *row.get_mut(nth)? = 1.0;
            solve_row(lower, width, row);
            solve_row_transposed(lower, width, row);
        }
        if !rest.is_empty() {
            subtract_product(top, width, &transposed(&solved, width), rest);
        }
        Some(out)
    }

    /// Which panels take part in the solution for values in some rows.
    fn reached(&self, rows: impl Iterator<Item = usize>) -> Vec<bool> {
        let structure = &self.of.structure;
        let mut out = vec![false; structure.panels.len()];
        for row in rows {
            let mut next = structure.panel_of.get(row).copied();
            while let Some(nth) = next
                && let Some(reached) = out.get_mut(nth).filter(|reached| !**reached)
            {
                *reached = true;
                next = structure.panels.get(nth).and_then(|p| structure.parent(p));
            }
        }
        out
    }

    /// Solves `L x = x` in the panels of `reached`.
    #[inline(always)]
    fn solve_lower(&self, reached: &[bool], x: &mut [f64]) -> Option<()> {
        let panels = self.panels().zip(reached).take(self.factored());
        for ((panel, values), _) in panels.filter(|(_, reached)| **reached) {
            let width = panel.width;
            let (lower, values) = values.split_at_checked(width * width)?;
            let (own, below) = x.get_mut(panel.first..)?.split_at_mut_checked(width)?;
            solve_row(lower, width, own);
            let rows = self.of.structure.rows(panel).iter().skip(width);
            for (row, values) in rows.zip(values.chunks_exact(width)) {
                *below.get_mut(row - panel.end())? -= dot(values, own);
            }
        }
        Some(())
    }

    /// Solves `L' x = x`.
    #[inline(always)]
    fn solve_upper(&self, reached: &[bool], x: &mut [f64]) -> Option<()> {
        let panels = 0..self.factored();
        for nth in panels.rev().filter(|nth| reached.get(*nth) == Some(&true)) {
            let panel = self.of.structure.panels.get(nth)?;
            let width = panel.width;
            let (lower, values) = self.values.get(nth)?.split_at_checked(width * width)?;
            let (own, below) = x.get_mut(panel.first..)?.split_at_mut_checked(width)?;
            let rows = self.of.structure.rows(panel).iter().skip(width);
            for (row, values) in rows.zip(values.chunks_exact(width)) {
                let solved = *below.get(row - panel.end())?;
                own.iter_mut()
                    .zip(values)
                    .for_each(|(x, v)| *x -= solved * v);
            }
            solve_row_transposed(lower, width, own);
        }
        Some(())
    }

    /// The product of the inverted block with its part of `x`, 0 elsewhere. If the block is not
    /// inverted, that is nowhere.
    #[inline(always)]
    fn last_product(&self, x: &[f64]) -> Option<Vec<f64>> {
        let mut out = vec![0.0; x.len()];
        for (panel, values) in self.panels().skip(self.factored()) {
            let width = panel.width;
            let own = x.get(panel.first..panel.end())?;
            let mut sums = [0.0; PANEL];
            let sums = sums.get_mut(..width)?;
            let pairs = x
                .get(panel.first..)?
                .iter()
                .zip(out.get_mut(panel.first..)?);
            for (nth, ((x, out), values)) in pairs.zip(values.chunks_exact(width)).enumerate() {
                if nth >= width {
                    *out += dot(values, own);
                }
                if *x != 0.0 {
                    sums.iter_mut()
                        .zip(values)
                        .for_each(|(sum, v)| *sum += x * v);
                }
            }
            let to = out.get_mut(panel.first..)?;
            to.iter_mut().zip(sums).for_each(|(to, sum)| *to += *sum);
        }
        Some(out)
    }

    /// The product of the inverse matrix with `x`, both by number. Only the values for `wanted` are
    /// calculated, which has all numbers with a value in `x`.
    pub(crate) fn solve(&self, wanted: &[usize], x: &mut [f64]) -> Option<()> {
        let structure = &self.of.structure;
        let place = |number: &usize| structure.place.get(*number).copied();
        let reached = self.reached(wanted.iter().filter_map(place));
        let mut by_row = vec![0.0; x.len()];
        for number in wanted {
            *by_row.get_mut(place(number)?)? = *x.get(*number)?;
        }
        vectorised(
            #[inline(always)]
            || {
                self.solve_lower(&reached, &mut by_row)?;
                if self.is_inverted {
                    let last = self.last_product(&by_row)?;
                    let start = structure.panels.get(structure.root)?.first;
                    by_row.get_mut(start..)?.copy_from_slice(last.get(start..)?);
                }
                self.solve_upper(&reached, &mut by_row)
            },
        )?;
        for number in wanted {
            *x.get_mut(*number)? = *by_row.get(place(number)?)?;
        }
        Some(())
    }

    /// `x' V^-1 x` for the numbers and values of `x`.
    pub(crate) fn quadratic_form(&self, x: &[(usize, f64)]) -> Option<f64> {
        let structure = &self.of.structure;
        let place = |number: usize| structure.place.get(number).copied();
        let reached = self.reached(x.iter().filter_map(|(number, _)| place(*number)));
        let mut by_row = vec![0.0; structure.order.len()];
        for &(number, value) in x {
            *by_row.get_mut(place(number)?)? = value;
        }
        vectorised(
            #[inline(always)]
            || {
                self.solve_lower(&reached, &mut by_row)?;
                let start = self
                    .panels()
                    .nth(self.factored())
                    .map(|(panel, _)| panel.first);
                let start = start.unwrap_or(by_row.len());
                let solved = by_row.get(..start)?;
                let mut out = dot(solved, solved);
                for (panel, values) in self.panels().skip(self.factored()) {
                    out += last_form(panel.width, values, by_row.get(panel.first..)?)?;
                }
                Some(out)
            },
        )
    }
}

/// The part of a panel of the inverse in a quadratic form. `x` starts with its first column.
#[inline(always)]
fn last_form(width: usize, values: &[f64], x: &[f64]) -> Option<f64> {
    let own = x.get(..width)?;
    if own.iter().all(|x| *x == 0.0) {
        return Some(0.0);
    }
    let mut sums = [0.0; PANEL];
    let sums = sums.get_mut(..width)?;
    for (nth, (x, values)) in x.iter().zip(values.chunks_exact(width)).enumerate() {
        if *x != 0.0 {
            // An entry below the panel stands for both orders.
            let x = if nth < width { *x } else { 2.0 * x };
            sums.iter_mut()
                .zip(values)
                .for_each(|(sum, v)| *sum += x * v);
        }
    }
    Some(dot(sums, own))
}

#[cfg(test)]
#[path = "analytics_sparse_tests.rs"]
mod tests;
