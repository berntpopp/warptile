//! Codes the order bits of many sites in parallel, with the same bytes as one site after another.
//!
//! The order of the haplotypes at a site is that of the first site, sorted by the alleles at all
//! sites between. When writing, these are known. Every segment of the sites is therefore sorted on
//! its own first, which gives its haplotypes with equal alleles as classes in ascending order. One
//! pass over the segments sorts the haplotypes by these classes, so each segment then starts with
//! its true order and finds the contexts of its bits. Only the range coder goes through all bits.

use rayon::prelude::*;
use warptile_core::CoreError;

use super::{Coder, HaplotypeOrder, MIN_ORDERING_CARRIERS, SCORES, SiteCalls, for_each_bit, index};
use crate::phase_plane::range_coder::Encoder;

/// A site and the subjects whose first haplotype carries the allele.
pub(in crate::phase_plane) type KnownSite<'a> = (SiteCalls<'a>, Vec<u16>);

/// Carriers in one segment at least. Sorting twice pays off only for large sections.
const MIN_SEGMENT: u64 = 1 << 18;
/// Segments at most, which bounds the memory.
const MAX_SEGMENTS: usize = 8;

/// The order bits of `sites`, whose carriers are among the first `subjects`.
pub(in crate::phase_plane) fn encode_order(
    sites: Vec<KnownSite<'_>>,
    subjects: u32,
) -> Result<Vec<u8>, CoreError> {
    let threads = if rayon::current_thread_index().is_none() {
        rayon::current_num_threads()
    } else {
        1
    };
    let carriers: u64 = sites.iter().map(|(s, _)| s.carriers.cardinality()).sum();
    let count = usize::try_from(carriers / MIN_SEGMENT).unwrap_or(MAX_SEGMENTS);
    let count = count.min(MAX_SEGMENTS).min(threads);
    // The first segments save nothing, because every segment but the last is sorted twice.
    if count < 4 {
        let mut order = HaplotypeOrder::new(subjects)?;
        let mut coder = Coder::Write(Encoder::new());
        for (site, mut first) in sites {
            order.code_site(&site, &mut first, &mut coder);
        }
        return Ok(match coder {
            Coder::Write(encoder) => encoder.finish(),
            _ => Vec::new(),
        });
    }
    encode_segments(&split(sites, carriers, count), subjects)
}

/// Divides `sites` into `count` segments of about the same number of carriers.
fn split(sites: Vec<KnownSite<'_>>, carriers: u64, count: usize) -> Vec<Vec<KnownSite<'_>>> {
    let share = carriers / u64::try_from(count.max(1)).unwrap_or(1) + 1;
    let mut segments = vec![Vec::new()];
    let mut size = 0;
    for site in sites {
        if size >= share {
            segments.push(Vec::new());
            size = 0;
        }
        size += site.0.carriers.cardinality();
        if let Some(segment) = segments.last_mut() {
            segment.push(site);
        }
    }
    segments
}

fn encode_segments(segments: &[Vec<KnownSite<'_>>], subjects: u32) -> Result<Vec<u8>, CoreError> {
    let (_, before_last) = segments.split_last().unwrap_or((&NO_SITES, &[]));
    let in_pool = rayon::current_thread_index().is_some();
    let classes: Vec<Vec<u32>> = if in_pool {
        before_last
            .iter()
            .map(|s| classes(s, subjects))
            .collect::<Result<_, _>>()?
    } else {
        before_last
            .par_iter()
            .map(|s| classes(s, subjects))
            .collect::<Result<_, _>>()?
    };
    let mut sorted: Vec<u32> = (0..2 * subjects).collect();
    let mut starts = vec![sorted.clone()];
    for classes in classes {
        sorted = sort_by_class(&sorted, &classes);
        starts.push(sorted.clone());
    }
    let note_seg = |(sites, start): (&Vec<KnownSite<'_>>, Vec<u32>)| {
        let mut order = HaplotypeOrder::new(subjects)?;
        order.start_with(start);
        let mut coder = Coder::Note(Vec::new());
        for (site, first) in sites {
            order.code_site(site, &mut first.clone(), &mut coder);
        }
        Ok(match coder {
            Coder::Note(notes) => notes,
            _ => Vec::new(),
        })
    };
    let notes: Vec<Vec<u8>> = if in_pool {
        segments
            .iter()
            .zip(starts)
            .map(note_seg)
            .collect::<Result<_, _>>()?
    } else {
        segments
            .par_iter()
            .zip(starts)
            .map(note_seg)
            .collect::<Result<_, _>>()?
    };
    let mut contexts = HaplotypeOrder::new(0)?.contexts;
    let mut encoder = Encoder::new();
    for note in notes.iter().flatten() {
        let context = usize::from(note >> 1);
        let slot = contexts.get_mut(context / SCORES);
        if let Some(prob) = slot.and_then(|c| c.get_mut(context % SCORES)) {
            encoder.encode(prob, note & 1 == 1);
        }
    }
    Ok(encoder.finish())
}

const NO_SITES: Vec<KnownSite<'static>> = Vec::new();

/// Class of every haplotype. `sites` alone sort the haplotypes by class.
fn classes(sites: &[KnownSite<'_>], subjects: u32) -> Result<Vec<u32>, CoreError> {
    let mut order = HaplotypeOrder::new(subjects)?;
    let mut class = vec![0_u32; order.sorted.len()];
    let mut members = vec![2 * subjects];
    // Per class, how many of it carry the allele, and the class they get if others do not.
    let mut moved = vec![(0_u32, 0_u32)];
    for (site, first) in sites {
        if site.carriers.cardinality() < MIN_ORDERING_CARRIERS {
            continue;
        }
        let is_dense = order.is_dense(site.carriers.cardinality());
        if !is_dense {
            order.load(site);
        }
        order.set_alleles(site, first);
        let of = |class: &[u32], hap: u32| class.get(index(hap)).copied().unwrap_or(0);
        for_each_bit(&order.alleles, |hap| {
            if let Some((count, _)) = moved.get_mut(index(of(&class, hap))) {
                *count += 1;
            }
        });
        for_each_bit(&order.alleles, |hap| {
            let old = of(&class, hap);
            let next = u32::try_from(members.len()).unwrap_or(u32::MAX);
            let Some((count, new)) = moved.get_mut(index(old)) else {
                return;
            };
            if *count > 0 {
                // The first of its class.
                let left = members.get_mut(index(old));
                if let Some(left) = left.filter(|left| **left > *count) {
                    *left -= *count;
                    *new = next;
                    members.push(*count);
                } else {
                    *new = old;
                }
                *count = 0;
            }
            let new = *new;
            if new == next {
                moved.push((0, 0));
            }
            if let Some(slot) = class.get_mut(index(hap)) {
                *slot = new;
            }
        });
        if is_dense {
            order.move_all();
        } else {
            order.advance(&mut []);
        }
    }
    // Numbers the classes in their order.
    let mut rank = vec![u32::MAX; members.len()];
    let mut next = 0_u32;
    for hap in &order.sorted {
        let class = class.get(index(*hap)).copied().unwrap_or(0);
        if let Some(rank) = rank.get_mut(index(class)).filter(|r| **r == u32::MAX) {
            *rank = next;
            next += 1;
        }
    }
    let ranks = class.iter().map(|c| rank.get(index(*c)).copied());
    Ok(ranks.map(Option::unwrap_or_default).collect())
}

/// `sorted` in the order of the classes, and else as before.
fn sort_by_class(sorted: &[u32], classes: &[u32]) -> Vec<u32> {
    let count = classes.iter().max().map_or(0, |last| index(*last) + 1);
    let mut places = vec![0_usize; count + 1];
    for class in classes {
        if let Some(place) = places.get_mut(index(*class) + 1) {
            *place += 1;
        }
    }
    let mut before = 0;
    for place in &mut places {
        before += *place;
        *place = before;
    }
    let mut out = vec![0; sorted.len()];
    for hap in sorted {
        let class = classes.get(index(*hap)).copied().unwrap_or(0);
        if let Some(place) = places.get_mut(index(class)) {
            if let Some(slot) = out.get_mut(*place) {
                *slot = *hap;
            }
            *place += 1;
        }
    }
    out
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use crate::RoaringBitmap as Bitmap;

    use super::*;

    /// Carriers, carriers of two copies, phased heterozygotes, and which of those are `1|0`.
    type Planes = (Bitmap, Bitmap, Bitmap, Vec<u16>);

    fn random_site(rng: &mut fastrand::Rng, subjects: u32, groups: u32) -> Planes {
        let (mut carriers, mut hom, mut het) = (Bitmap::new(), Bitmap::new(), Bitmap::new());
        let mut first = Vec::new();
        // Subjects of a group mostly share haplotypes, so neighbours predict each other.
        let shared: Vec<u8> = (0..groups).map(|_| rng.u8(0..16)).collect();
        for subject in 0..subjects {
            let own = shared[usize::try_from(subject % groups).unwrap()];
            let state = if rng.u8(0..20) == 0 {
                rng.u8(0..5)
            } else {
                own
            };
            if state < 5 {
                carriers.add(subject);
            }
            match state {
                0 => hom.add(subject),
                1 | 2 => het.add(subject),
                _ => {}
            }
            if state == 1 {
                first.push(u16::try_from(subject).unwrap());
            }
        }
        (carriers, hom, het, first)
    }

    #[test]
    fn segments_give_the_same_bytes() {
        let mut rng = fastrand::Rng::with_seed(7);
        for subjects in [1, 9, 40, 333, 1500] {
            let planes: Vec<Planes> = (0..160)
                .map(|_| {
                    let groups = rng.u32(1..=20);
                    let bound = if rng.u8(0..4) == 0 { 12 } else { subjects };
                    random_site(&mut rng, subjects.min(bound), groups)
                })
                .collect();
            let sites = || -> Vec<KnownSite<'_>> {
                let sites = planes.iter().map(|(carriers, hom_alt, phased_het, first)| {
                    let calls = SiteCalls {
                        carriers,
                        hom_alt,
                        phased_het,
                        known_first: None,
                    };
                    (calls, first.clone())
                });
                sites.collect()
            };
            let expected = encode_order(sites(), subjects).unwrap();
            let carriers = planes.iter().map(|p| p.0.cardinality()).sum();
            for count in [1, 2, 3, 7, 160] {
                let segments = split(sites(), carriers, count);
                assert!(count < 7 || segments.len() > 2);
                assert_eq!(encode_segments(&segments, subjects).unwrap(), expected);
            }
        }
        assert_eq!(encode_segments(&[], 0).unwrap(), [] as [u8; 0]);
    }
}
