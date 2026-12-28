//! The order in which the equations of a large group of relatives are solved.
//!
//! Solving for a person links all those to whom they are linked. Taking those with the fewest links
//! first keeps the matrix sparse. This is the minimum degree order on a quotient graph, with the bound
//! of the degree by Amestoy, Davis and Duff (1996): who was solved for is only kept as a clique of
//! those who were linked. People with the same links are solved for together, as one dense block.

use std::collections::BTreeSet;
use std::ops::Range;

/// Most columns of a panel. Wider blocks are cut.
pub(crate) const PANEL: usize = 64;

/// The shape of the factor of a sparse symmetric matrix. Rows and columns are in the order of
/// elimination.
#[derive(Debug, Default)]
pub(crate) struct Structure {
    /// The number of each row in the matrix, and the row of each number.
    pub(crate) order: Vec<usize>,
    pub(crate) place: Vec<usize>,
    pub(crate) panels: Vec<Panel>,
    /// The panel of each column.
    pub(crate) panel_of: Vec<usize>,
    /// The first panel of the last block, which is dense.
    pub(crate) root: usize,
    rows: Vec<usize>,
}

/// Neighbouring columns with the same rows.
#[derive(Debug)]
pub(crate) struct Panel {
    pub(crate) first: usize,
    pub(crate) width: usize,
    /// Its rows in `Structure::rows`, ascending. The first are its own columns.
    rows: Range<usize>,
}

fn take(lists: &mut [Vec<usize>], nth: usize) -> Vec<usize> {
    lists.get_mut(nth).map(std::mem::take).unwrap_or_default()
}

fn at(values: &[usize], nth: usize) -> usize {
    values.get(nth).copied().unwrap_or_default()
}

fn set(values: &mut [usize], nth: usize, value: usize) {
    if let Some(v) = values.get_mut(nth) {
        *v = value;
    }
}

impl Structure {
    /// `links` are the numbers of the others with an entry in the row of each number.
    pub(crate) fn new(links: &[Vec<usize>]) -> Self {
        let blocks = Elimination::new(links.to_vec()).run();
        let mut out = Self {
            order: blocks.concat(),
            place: vec![0; links.len()],
            ..Self::default()
        };
        for (row, &number) in out.order.iter().enumerate() {
            set(&mut out.place, number, row);
        }
        // The rows that a block passes on to the next one that has any of them.
        let mut passed: Vec<Vec<Range<usize>>> = vec![Vec::new(); links.len()];
        let mut end = 0;
        for block in &blocks {
            let first = end;
            end += block.len();
            let linked = block
                .iter()
                .filter_map(|number| links.get(*number))
                .flatten();
            let linked = linked.map(|number| at(&out.place, *number));
            let mut below: Vec<usize> = linked.collect();
            for from in passed
                .get_mut(first..end)
                .into_iter()
                .flatten()
                .flat_map(std::mem::take)
            {
                below.extend(out.rows.get(from).unwrap_or_default());
            }
            below.retain(|row| *row >= end);
            below.sort_unstable();
            below.dedup();
            let start = out.rows.len();
            out.rows.extend(first..end);
            out.rows.extend(&below);
            if let Some(next) = below.first().and_then(|next| passed.get_mut(*next)) {
                next.push(start + block.len()..out.rows.len());
            }
            out.root = out.panels.len();
            for before in (0..block.len()).step_by(PANEL) {
                let width = PANEL.min(block.len() - before);
                out.panel_of
                    .extend(std::iter::repeat_n(out.panels.len(), width));
                out.panels.push(Panel {
                    first: first + before,
                    width,
                    rows: start + before..out.rows.len(),
                });
            }
        }
        out
    }

    pub(crate) fn rows(&self, panel: &Panel) -> &[usize] {
        self.rows.get(panel.rows.clone()).unwrap_or_default()
    }

    /// The next panel that a panel changes.
    pub(crate) fn parent(&self, panel: &Panel) -> Option<usize> {
        let row = self.rows(panel).get(panel.width)?;
        self.panel_of.get(*row).copied()
    }

    /// Numbers in the factor.
    pub(crate) fn len(&self) -> usize {
        self.panels.iter().map(Panel::len).sum()
    }
}

impl Panel {
    pub(crate) fn len(&self) -> usize {
        self.width.saturating_mul(self.rows.len())
    }

    pub(crate) const fn end(&self) -> usize {
        self.first.saturating_add(self.width)
    }
}

/// What is left to solve for. A number stands for all that have the same links.
struct Elimination {
    /// Links that are in no clique.
    links: Vec<Vec<usize>>,
    /// The cliques of each number, and their members. A clique has the name of who was solved for.
    cliques: Vec<Vec<usize>>,
    members: Vec<Vec<usize>>,
    /// How many a clique has, 0 if it is a part of another.
    size: Vec<usize>,
    /// For how many a number stands, 0 if another stands for it or if it is solved for.
    weight: Vec<usize>,
    stands_for: Vec<Vec<usize>>,
    /// At least the number of links.
    degree: Vec<usize>,
    queue: BTreeSet<(usize, usize)>,
    left: usize,
}

impl Elimination {
    fn new(links: Vec<Vec<usize>>) -> Self {
        let n = links.len();
        let degree: Vec<usize> = links.iter().map(Vec::len).collect();
        Self {
            links,
            cliques: vec![Vec::new(); n],
            members: vec![Vec::new(); n],
            size: vec![0; n],
            weight: vec![1; n],
            stands_for: (0..n).map(|i| vec![i]).collect(),
            queue: degree.iter().copied().zip(0..).collect(),
            degree,
            left: n,
        }
    }

    /// The blocks in the order of elimination.
    fn run(mut self) -> Vec<Vec<usize>> {
        let mut out = Vec::new();
        // The last step in which a number was a member of the new clique.
        let mut seen = vec![0; self.links.len()];
        // Members of a clique outside of the new one, and the step in which they were counted.
        let mut outside = vec![(0, 0); self.links.len()];
        let mut step = 0;
        while let Some((_, pivot)) = self.queue.pop_first() {
            step += 1;
            let members = self.join(pivot, step, &mut seen);
            let weight_of_members: usize = members.iter().map(|i| at(&self.weight, *i)).sum();
            for &i in &members {
                let weight = at(&self.weight, i);
                for &clique in self.cliques.get(i).into_iter().flatten() {
                    if let Some(outside) = outside.get_mut(clique) {
                        if outside.1 != step {
                            *outside = (at(&self.size, clique), step);
                        }
                        outside.0 = outside.0.saturating_sub(weight);
                    }
                }
            }
            let mut block = take(&mut self.stands_for, pivot);
            let mut size = weight_of_members;
            let mut alike: Vec<(usize, usize)> = Vec::with_capacity(members.len());
            for &i in &members {
                let (weight, before) = (at(&self.weight, i), at(&self.degree, i));
                self.queue.remove(&(before, i));
                // Cliques without anybody outside are a part of the new one.
                let is_outside = |clique: &usize| {
                    at(&self.size, *clique) > 0 && outside.get(*clique).is_some_and(|o| o.0 > 0)
                };
                let mut cliques = take(&mut self.cliques, i);
                cliques.retain(is_outside);
                let mut links = take(&mut self.links, i);
                links.retain(|j| at(&self.weight, *j) > 0 && at(&seen, *j) != step);
                let others = cliques.iter().filter_map(|c| outside.get(*c)).map(|o| o.0);
                let others = others.chain(links.iter().map(|j| at(&self.weight, *j)));
                let others: usize = others.sum();
                if others == 0 {
                    // Linked to nobody but the members: solved for at the same time.
                    block.append(&mut take(&mut self.stands_for, i));
                    set(&mut self.weight, i, 0);
                    size -= weight;
                    self.left -= weight;
                    continue;
                }
                cliques.push(pivot);
                let here = weight_of_members - weight;
                let bound = (others + here).min(before + here).min(self.left - weight);
                set(&mut self.degree, i, bound);
                let sum = cliques
                    .iter()
                    .chain(&links)
                    .fold(0_usize, |sum, x| sum.wrapping_add(*x));
                alike.push((sum, i));
                cliques.sort_unstable();
                links.sort_unstable();
                if let (Some(a), Some(b)) = (self.cliques.get_mut(i), self.links.get_mut(i)) {
                    (*a, *b) = (cliques, links);
                }
            }
            alike.sort_unstable();
            for alike in alike.chunk_by(|a, b| a.0 == b.0) {
                self.merge(alike);
            }
            let mut members = members;
            members.retain(|i| at(&self.weight, *i) > 0);
            let queued = members.iter().map(|i| (at(&self.degree, *i), *i));
            self.queue.extend(queued);
            set(&mut self.size, pivot, size);
            if let Some(own) = self.members.get_mut(pivot) {
                *own = members;
            }
            out.push(block);
        }
        out
    }

    /// Solves for `pivot`: all those linked to it, who become members of a new clique.
    fn join(&mut self, pivot: usize, step: usize, seen: &mut [usize]) -> Vec<usize> {
        self.left -= at(&self.weight, pivot);
        set(&mut self.weight, pivot, 0);
        let mut linked = take(&mut self.links, pivot);
        for clique in take(&mut self.cliques, pivot) {
            linked.append(&mut take(&mut self.members, clique));
            set(&mut self.size, clique, 0);
        }
        linked.retain(|&i| {
            let is_new = at(&self.weight, i) > 0 && at(seen, i) != step;
            set(seen, i, step);
            is_new
        });
        linked
    }

    /// Lets one number stand for all others with the same links.
    fn merge(&mut self, alike: &[(usize, usize)]) {
        for (nth, &(_, i)) in alike.iter().enumerate() {
            for &(_, j) in alike.iter().skip(nth + 1) {
                let more = at(&self.weight, j);
                let is_same = at(&self.weight, i) > 0
                    && more > 0
                    && self.cliques.get(i) == self.cliques.get(j)
                    && self.links.get(i) == self.links.get(j);
                if !is_same {
                    continue;
                }
                let weight = at(&self.weight, i) + more;
                set(&mut self.weight, i, weight);
                set(&mut self.weight, j, 0);
                let degree = at(&self.degree, i).saturating_sub(more);
                set(&mut self.degree, i, degree);
                let mut others = take(&mut self.stands_for, j);
                if let Some(own) = self.stands_for.get_mut(i) {
                    own.append(&mut others);
                }
                take(&mut self.cliques, j);
                take(&mut self.links, j);
            }
        }
    }
}
