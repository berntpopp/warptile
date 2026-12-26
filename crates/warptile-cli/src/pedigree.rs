//! Relationships stated in a pedigree file, and groups of related samples.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use warptile_core::CoreError;

/// Kinship below which a pair is not regarded as stated.
const DISTANT: f64 = 0.03;

/// Parents by person, as positions in the list of persons.
type Parents = Vec<[Option<usize>; 2]>;

/// Persons of a `PED` or `FAM` file.
pub struct Pedigree<'a> {
    names: Vec<&'a str>,
    parents: Parents,
    /// Every person after their parents.
    order: Vec<usize>,
}

impl<'a> Pedigree<'a> {
    /// Reads family, person, father and mother of each line.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on short lines, repeated persons, and persons who are their own
    /// ancestors.
    pub fn read(text: &'a str) -> Result<Self, CoreError> {
        let bad = |what: String| CoreError::Codec(format!("pedigree: {what}"));
        let mut position: HashMap<&str, usize> = HashMap::new();
        let mut names: Vec<&str> = Vec::new();
        let mut parents: Parents = Vec::new();
        let mut stated: BTreeSet<usize> = BTreeSet::new();
        for (line, number) in text.lines().zip(1_u32..) {
            if line.trim().is_empty() || line.starts_with('#') {
                continue;
            }
            let mut fields = line.split_ascii_whitespace().skip(1);
            let (Some(person), Some(father), Some(mother)) =
                (fields.next(), fields.next(), fields.next())
            else {
                return Err(bad(format!(
                    "line {number} needs family, sample, father and mother"
                )));
            };
            let mut enter = |name| {
                *position.entry(name).or_insert_with(|| {
                    names.push(name);
                    parents.push([None; 2]);
                    names.len().saturating_sub(1)
                })
            };
            let child = enter(person);
            let both =
                [father, mother].map(|name| (name != "0" && name != ".").then(|| enter(name)));
            if !stated.insert(child) {
                return Err(bad(format!("line {number}: {person} occurs twice")));
            }
            if let Some(slot) = parents.get_mut(child) {
                *slot = both;
            }
        }
        let order = ancestors_first(&parents)
            .ok_or_else(|| bad("a person is an ancestor of themselves".to_owned()))?;
        Ok(Self {
            names,
            parents,
            order,
        })
    }

    /// Persons with a parent, and father and mother.
    pub fn children(&self) -> impl Iterator<Item = (&'a str, [Option<&'a str>; 2])> {
        let name = |person: usize| self.names.get(person).copied();
        let persons = self.names.iter().zip(&self.parents);
        let persons = persons.map(move |(child, parents)| (*child, parents.map(|p| name(p?))));
        persons.filter(|(_, parents)| parents.iter().any(Option::is_some))
    }
}

/// Reads a `PED` or `FAM` file and returns the kinship of related pairs of `samples`, as indices with
/// the smaller first. Persons without a sample connect others.
///
/// # Errors
/// Returns [`CoreError::Codec`] on short lines, repeated persons, and persons who are their own
/// ancestors.
pub fn stated_kinship(
    text: &str,
    samples: &HashMap<&str, u32>,
) -> Result<BTreeMap<(u32, u32), f64>, CoreError> {
    let Pedigree {
        names,
        parents,
        order,
    } = Pedigree::read(text)?;
    let families = families(names.len(), &parents);
    let mut out = BTreeMap::new();
    for family in families.into_iter().filter(|f| f.len() > 1) {
        let mut members: Vec<usize> = order
            .iter()
            .copied()
            .filter(|p| family.contains(p))
            .collect();
        members.dedup();
        let kinship = kinship_within(&members, &parents);
        for (&(a, b), &k) in &kinship {
            let sample = |p: usize| samples.get(names.get(p)?).copied();
            if let (Some(a), Some(b)) = (sample(a), sample(b))
                && a != b
                && k >= DISTANT
            {
                out.insert((a.min(b), a.max(b)), k);
            }
        }
    }
    Ok(out)
}

/// Every person after their parents. `None` if that is impossible.
fn ancestors_first(parents: &Parents) -> Option<Vec<usize>> {
    let mut generation = vec![0_usize; parents.len()];
    // Without a cycle, no line of descent is longer than the number of persons.
    for round in 0..=parents.len() {
        let mut changed = false;
        for (child, parents) in parents.iter().enumerate() {
            let above = parents.iter().flatten().filter_map(|p| generation.get(*p));
            let least = above.map(|g| g.saturating_add(1)).max().unwrap_or(0);
            if let Some(own) = generation.get_mut(child).filter(|own| **own < least) {
                *own = least;
                changed = true;
            }
        }
        if !changed {
            let mut order: Vec<usize> = (0..parents.len()).collect();
            order.sort_by_key(|p| generation.get(*p).copied());
            return Some(order);
        }
        if round == parents.len() {
            break;
        }
    }
    None
}

fn families(persons: usize, parents: &Parents) -> Vec<BTreeSet<usize>> {
    let links = parents.iter().enumerate();
    let links = links.flat_map(|(c, p)| p.iter().flatten().map(move |p| (c, *p)));
    groups(persons, links)
}

/// Kinship by the recursion over parents, for `members` in an order with parents first.
fn kinship_within(members: &[usize], parents: &Parents) -> BTreeMap<(usize, usize), f64> {
    let mut out: BTreeMap<(usize, usize), f64> = BTreeMap::new();
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    for (nth, &person) in members.iter().enumerate() {
        let [father, mother] = parents.get(person).copied().unwrap_or_default();
        let found = |out: &BTreeMap<_, _>, a: Option<usize>, b: usize| -> f64 {
            a.and_then(|a| out.get(&key(a, b)).copied()).unwrap_or(0.0)
        };
        for &other in members.iter().take(nth) {
            let k = f64::midpoint(found(&out, father, other), found(&out, mother, other));
            out.insert(key(person, other), k);
        }
        let inbred = mother.map_or(0.0, |m| found(&out, father, m));
        out.insert((person, person), f64::midpoint(1.0, inbred));
    }
    out
}

/// Connected groups of `count` items.
pub fn groups(count: usize, links: impl Iterator<Item = (usize, usize)>) -> Vec<BTreeSet<usize>> {
    let mut neighbours: Vec<Vec<usize>> = vec![Vec::new(); count];
    for (a, b) in links {
        for (from, to) in [(a, b), (b, a)] {
            if let Some(list) = neighbours.get_mut(from) {
                list.push(to);
            }
        }
    }
    let mut seen = vec![false; count];
    let mut out = Vec::new();
    for start in 0..count {
        let mut group = BTreeSet::new();
        let mut open = vec![start];
        while let Some(item) = open.pop() {
            let Some(seen) = seen.get_mut(item).filter(|seen| !**seen) else {
                continue;
            };
            *seen = true;
            group.insert(item);
            open.extend(neighbours.get(item).into_iter().flatten());
        }
        if !group.is_empty() {
            out.push(group);
        }
    }
    out
}

/// Items of which no two are linked, taking first those with the fewest links left. No further item
/// could be added.
pub fn unlinked(count: usize, links: impl Iterator<Item = (usize, usize)>) -> Vec<usize> {
    let mut neighbours: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); count];
    for (a, b) in links.filter(|(a, b)| a != b) {
        for (from, to) in [(a, b), (b, a)] {
            if let Some(set) = neighbours.get_mut(from) {
                set.insert(to);
            }
        }
    }
    let mut open: BTreeSet<(usize, usize)> = neighbours
        .iter()
        .enumerate()
        .map(|(item, links)| (links.len(), item))
        .collect();
    let mut out = Vec::new();
    while let Some((_, item)) = open.pop_first() {
        out.push(item);
        let removed = neighbours.get_mut(item).map(std::mem::take);
        for gone in removed.unwrap_or_default() {
            let links = neighbours.get_mut(gone).map(std::mem::take);
            let links = links.unwrap_or_default();
            // The link to `item` is still in the set of `gone`.
            open.remove(&(links.len(), gone));
            for other in links {
                let Some(set) = neighbours.get_mut(other) else {
                    continue;
                };
                let before = set.len();
                if set.remove(&gone) && open.remove(&(before, other)) {
                    open.insert((set.len(), other));
                }
            }
        }
    }
    out.sort_unstable();
    out
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::float_cmp)]
mod tests {
    use super::*;

    #[test]
    fn kinship_follows_the_pedigree() {
        // Two siblings, the child of one with an unrelated person, and a half sibling. The parents of
        // the siblings have no sample.
        let text = "f a pa ma 1 1\nf b pa ma\nf c b x\nf d pa 0\nother e 0 0\n";
        let samples = ["a", "b", "c", "d", "e", "x"];
        let samples: HashMap<&str, u32> = samples.into_iter().zip(0..).collect();
        let found = stated_kinship(text, &samples).unwrap();
        let expected = BTreeMap::from([
            ((0, 1), 0.25),
            ((0, 2), 0.125),
            ((0, 3), 0.125),
            ((1, 2), 0.25),
            ((1, 3), 0.125),
            ((2, 3), 0.0625),
            ((2, 5), 0.25),
        ]);
        assert_eq!(found, expected);
        assert!(stated_kinship("f a b 0\nf b a 0\n", &samples).is_err());
        assert!(stated_kinship("f a 0 0\nf a 0 0\n", &samples).is_err());
        assert!(stated_kinship("a 0 0\n", &samples).is_err());
    }

    #[test]
    fn most_unrelated_people_are_kept() {
        // Parents 0 and 1 with children 2 to 4; the pair 5 and 6; 7 alone.
        let links = [
            (0, 2),
            (0, 3),
            (0, 4),
            (1, 2),
            (1, 3),
            (1, 4),
            (2, 3),
            (2, 4),
            (3, 4),
        ];
        let links = || links.into_iter().chain([(6, 5)]);
        assert_eq!(unlinked(8, links()), [0, 1, 5, 7]);
        let sizes: Vec<usize> = groups(8, links()).iter().map(BTreeSet::len).collect();
        assert_eq!(sizes, [5, 2, 1]);
    }
}
