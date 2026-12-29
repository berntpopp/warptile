//! Phase of the genotypes of one tile section (`WPHS`).
//!
//! The genotype planes say how many copies of an allele a subject has and whether the call is
//! phased. A [`PhasePlane`] adds what is needed to write the genotype as it was read:
//!
//! * `first`: carriers of one copy that is written first (`1|0`, `1/2` for allele 1). All other
//!   single copies are written last (`0|1`, `0/1`), and two copies need no order.
//! * `star_first`: the same for explicit `*` calls, by position.
//! * `runs`: where the calls of subjects that do not carry an allele are phased (`0|0`).
//!
//! Order bits of phased heterozygotes are predicted from neighbouring haplotypes and
//! entropy-coded; everything else is rare and stored as lists. A plane is stored only for sections
//! with phase or order to keep, so its absence costs nothing and means "unphased, `0/1`".

mod order;
mod range_coder;
mod scrub;
mod unite;

use std::collections::BTreeMap;

use crate::RoaringBitmap as Bitmap;
use rayon::prelude::*;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, STRIPE_WIDTH};

use self::order::{Coder, HaplotypeOrder, SiteCalls, encode_order};
use self::range_coder::Decoder;
pub use self::scrub::StoredPhase;
use crate::is_subset_plane;
use crate::wire_ext::{
    bitmap_to_u16s, codec_err, ensure_subject_bound, expect_tag, read_count, read_subject_bitmap,
    read_u16_gaps, read_varint_u32, read_varint_usize, u16s_to_bitmap, write_bitmap, write_len,
    write_tag, write_u16_gaps,
};
use crate::zstd_block::{compress_flagged_zstd, decompress_flagged_zstd};

const PHASE_TAG: [u8; 4] = *b"WPHS";
const PHASE_VERSION: u8 = 1;
/// Upper bound on the decompressed size of the run and exception lists.
const MAX_LISTS_RAW_BYTES: usize = 256 * 1024 * 1024;

/// What a [`PhaseRun`] says about calls without a stored allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum PhaseRunKind {
    /// Called genotypes are phased: `0|0`.
    Phased = 1,
    /// Uncalled genotypes are phased: `.|.`.
    PhasedNoCall = 2,
    /// The called copy of a half-call is written first: `0/.`.
    CalledFirst = 3,
    /// Genotypes with one called copy are haploid, `1`, except where [`Self::Half`] applies.
    Haploid = 4,
    /// Genotypes with one called copy are half-calls: `./1`.
    Half = 5,
}

impl PhaseRunKind {
    /// Parses a wire discriminant.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for unknown discriminants.
    pub fn from_u8(value: u8) -> Result<Self, CoreError> {
        match value {
            1 => Ok(Self::Phased),
            2 => Ok(Self::PhasedNoCall),
            3 => Ok(Self::CalledFirst),
            4 => Ok(Self::Haploid),
            5 => Ok(Self::Half),
            other => Err(codec_err(format!("unknown phase run kind {other}"))),
        }
    }

    /// Returns the wire discriminant.
    #[must_use]
    pub const fn as_u8(self) -> u8 {
        self as u8
    }
}

/// Subjects to which a statement applies at the window offsets `start..end`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PhaseRun {
    /// Statement.
    pub kind: PhaseRunKind,
    /// First window offset.
    pub start: u32,
    /// Window offset after the last one.
    pub end: u32,
    /// Subjects, never empty.
    pub subjects: Bitmap,
}

/// Genotype planes of one site, which are needed to encode and decode its order bits.
#[derive(Debug, Clone, Copy)]
pub struct PhaseSiteRef<'a> {
    /// Allele index; sites are passed in ascending order.
    pub site_key: u32,
    /// Carriers.
    pub carriers: &'a Bitmap,
    /// Carriers of two copies.
    pub hom_alt: &'a Bitmap,
    /// Carriers with a phased genotype.
    pub phased: &'a Bitmap,
    /// Carriers of one copy who have it on the first haplotype, if they are stored with the genotypes.
    /// The plane then leaves the site out.
    pub first: Option<&'a Bitmap>,
}

impl PhaseSiteRef<'_> {
    /// Heterozygotes whose order bits the plane has.
    fn coded(&self) -> Bitmap {
        if self.first.is_some() {
            Bitmap::new()
        } else {
            self.phased.andnot(self.hom_alt)
        }
    }
}

/// Phase and allele order of one section; see the module documentation.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PhasePlane {
    /// Non-empty sets of single-copy carriers written first, by allele index.
    pub first: BTreeMap<u32, Bitmap>,
    /// Non-empty sets of single explicit `*` copies written first, by window offset.
    pub star_first: BTreeMap<u32, Bitmap>,
    /// Runs in ascending order of `(kind, start, end)`.
    pub runs: Vec<PhaseRun>,
}

impl PhasePlane {
    /// `true` if the plane states nothing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.first.is_empty() && self.star_first.is_empty() && self.runs.is_empty()
    }

    /// Removes `subjects`.
    pub fn scrub_subjects(&mut self, subjects: &Bitmap) {
        scrub_sets(&mut self.first, subjects);
        scrub_sets(&mut self.star_first, subjects);
        scrub_runs(&mut self.runs, subjects);
    }

    /// Encodes the plane next to the genotypes of `sites`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if a set names subjects that are not single-copy carriers of
    /// their site, if a run is empty, or if `sites` are not in ascending order.
    pub fn encode_wire(&self, sites: &[PhaseSiteRef<'_>]) -> Result<Vec<u8>, CoreError> {
        let subjects = subject_bound(sites)?;
        // Order of calls that are not phased, so nothing predicts it.
        let mut unphased: BTreeMap<u32, Bitmap> = BTreeMap::new();
        let known = sites
            .iter()
            .filter(|s| self.first.contains_key(&s.site_key));
        if known.count() != self.first.len() {
            return Err(codec_err("haplotype order of an unknown allele"));
        }
        let map_known = |(site, phased_het): (&PhaseSiteRef<'_>, &Bitmap)| {
            let Some(set) = self.first.get(&site.site_key) else {
                return Ok((Vec::new(), None));
            };
            if site.first.is_some() {
                let is_same = site.first == Some(set);
                let differ = || codec_err("haplotypes differ from those of the genotypes");
                return is_same.then(|| (Vec::new(), None)).ok_or_else(differ);
            }
            if !is_subset_plane(set, &site.carriers.andnot(site.hom_alt)) {
                return Err(codec_err(format!(
                    "haplotype order of allele {} covers other subjects than its carriers",
                    site.site_key
                )));
            }
            let rest = set.andnot(phased_het);
            let first = bitmap_to_u16s(&set.and(phased_het))?;
            Ok((first, Some(rest).filter(|rest| !rest.is_empty())))
        };
        let (phased_hets, known) = if rayon::current_thread_index().is_none() {
            let phased_hets: Vec<Bitmap> = sites.par_iter().map(PhaseSiteRef::coded).collect();
            let known: Vec<_> = sites
                .par_iter()
                .zip(&phased_hets)
                .map(map_known)
                .collect::<Result<_, _>>()?;
            (phased_hets, known)
        } else {
            let phased_hets: Vec<Bitmap> = sites.iter().map(PhaseSiteRef::coded).collect();
            let known: Vec<_> = sites
                .iter()
                .zip(&phased_hets)
                .map(map_known)
                .collect::<Result<_, _>>()?;
            (phased_hets, known)
        };
        // Sites behind the last order bits need not sort the haplotypes.
        let coded = phased_hets.iter().rposition(|set| !set.is_empty());
        let coded = coded.map_or(0, |last| last + 1);
        let mut ordered = Vec::with_capacity(coded);
        for ((site, phased_het), (first, rest)) in sites.iter().zip(&phased_hets).zip(known) {
            unphased.extend(rest.map(|rest| (site.site_key, rest)));
            if ordered.len() < coded {
                ordered.push((site_calls(site, phased_het), first));
            }
        }
        let order_bits = encode_order(ordered, subjects)?;
        encode_block(&self.runs, &unphased, &self.star_first, &order_bits)
    }

    /// Decodes a plane written by [`Self::encode_wire`] for the same genotypes.
    ///
    /// # Errors
    /// Returns wire errors, or [`CoreError::Codec`] for an unknown version or invalid content.
    pub fn decode_wire(bytes: &[u8], sites: &[PhaseSiteRef<'_>]) -> Result<Self, CoreError> {
        Self::decode_until(bytes, sites, u32::MAX)
    }

    /// Same as [`Self::decode_wire`], but `first` ends with the allele `last`, which saves the time
    /// for those behind it. `sites` must still be all.
    ///
    /// # Errors
    /// Same as [`Self::decode_wire`].
    pub fn decode_until(
        bytes: &[u8],
        sites: &[PhaseSiteRef<'_>],
        last: u32,
    ) -> Result<Self, CoreError> {
        let (stored, order_bits) = parse_block(bytes)?;
        let StoredPhase {
            runs,
            mut unphased,
            star_first,
            ..
        } = stored;
        let mut order = HaplotypeOrder::new(subject_bound(sites)?)?;
        let mut coder = Coder::Read(Decoder::new(order_bits));
        let mut first = BTreeMap::new();
        let wanted = sites.partition_point(|site| site.site_key <= last);
        let hets: Vec<Bitmap> = sites.iter().take(wanted).map(PhaseSiteRef::coded).collect();
        let last_coded = hets.iter().rposition(|set| !set.is_empty());
        for (nth, (site, phased_het)) in sites.iter().zip(&hets).enumerate() {
            let mut ids = Vec::new();
            if last_coded.is_some_and(|last| nth <= last) {
                order.code_site(&site_calls(site, phased_het), &mut ids, &mut coder);
            }
            if let Some(known) = site.first {
                if !known.is_empty() {
                    first.insert(site.site_key, known.clone());
                }
                continue;
            }
            let mut set = u16s_to_bitmap(&ids);
            if let Some(rest) = unphased.remove(&site.site_key) {
                let unphased_het = site.carriers.andnot(site.hom_alt).andnot(site.phased);
                if !rest.is_subset(&unphased_het) {
                    return Err(codec_err("order of a call that is not heterozygous"));
                }
                set.or_inplace(&rest);
            }
            if !set.is_empty() {
                first.insert(site.site_key, set);
            }
        }
        if wanted < sites.len() {
            return Ok(Self {
                first,
                star_first,
                runs,
            });
        }
        if !unphased.is_empty() {
            return Err(codec_err("haplotype order of an unknown allele"));
        }
        if let Coder::Read(decoder) = coder {
            decoder.finish()?;
        }
        Ok(Self {
            first,
            star_first,
            runs,
        })
    }
}

impl PhasePlane {
    /// Decodes what does not depend on the genotypes of other sites, and tells whether that is all: no
    /// phased heterozygote whose order the plane has may have its allele written first.
    ///
    /// # Errors
    /// Returns wire errors, or [`CoreError::Codec`] for an unknown version or invalid content.
    pub fn decode_wire_alone(bytes: &[u8]) -> Result<(Self, bool), CoreError> {
        let (stored, order_bits) = parse_block(bytes)?;
        let plane = Self {
            first: stored.unphased,
            star_first: stored.star_first,
            runs: stored.runs,
        };
        // Zeros at the end are left out, and code zero decodes to unset bits only.
        Ok((plane, order_bits.is_empty()))
    }
}

fn scrub_set(set: &mut Bitmap, subjects: &Bitmap) -> bool {
    set.andnot_inplace(subjects);
    !set.is_empty()
}

fn scrub_sets(sets: &mut BTreeMap<u32, Bitmap>, subjects: &Bitmap) {
    sets.retain(|_, set| scrub_set(set, subjects));
}

fn scrub_runs(runs: &mut Vec<PhaseRun>, subjects: &Bitmap) {
    runs.retain_mut(|run| scrub_set(&mut run.subjects, subjects));
}

fn encode_block(
    runs: &[PhaseRun],
    unphased: &BTreeMap<u32, Bitmap>,
    star_first: &BTreeMap<u32, Bitmap>,
    order_bits: &[u8],
) -> Result<Vec<u8>, CoreError> {
    let mut lists = WireWriter::new();
    write_len(&mut lists, runs.len(), "phase run count")?;
    for run in runs {
        if run.start >= run.end || run.subjects.is_empty() {
            return Err(codec_err("empty phase run"));
        }
        lists.write_u8(run.kind.as_u8());
        lists.write_varint_u64(u64::from(run.start));
        lists.write_varint_u64(u64::from(run.end - run.start));
        write_bitmap(&mut lists, &run.subjects)?;
    }
    write_sets(&mut lists, unphased)?;
    write_sets(&mut lists, star_first)?;

    let mut w = WireWriter::new();
    write_tag(&mut w, PHASE_TAG);
    w.write_u8(PHASE_VERSION);
    let lists = compress_flagged_zstd(lists.as_slice())?;
    write_len(&mut w, lists.len(), "phase list length")?;
    w.write_raw(&lists);
    w.write_raw(order_bits);
    Ok(w.into_bytes())
}

/// Splits a block into its lists and its encoded order bits.
fn parse_block(bytes: &[u8]) -> Result<(StoredPhase, &[u8]), CoreError> {
    let mut cur = WireCursor::new(bytes);
    expect_tag(&mut cur, PHASE_TAG)?;
    let version = cur.read_u8()?;
    if version != PHASE_VERSION {
        return Err(codec_err(format!(
            "unsupported phase plane version {version}"
        )));
    }
    let len = read_varint_usize(&mut cur, "phase list length")?;
    let lists = decompress_flagged_zstd(cur.read_slice(len)?, MAX_LISTS_RAW_BYTES)?;
    let order_bits = cur.read_slice(cur.remaining())?;

    let mut cur = WireCursor::new(&lists);
    let run_count = read_count(&mut cur, 4, "phase run count")?;
    let mut runs = Vec::with_capacity(run_count);
    for _ in 0..run_count {
        let kind = PhaseRunKind::from_u8(cur.read_u8()?)?;
        let start = read_varint_u32(&mut cur, "phase run start")?;
        let len = read_varint_u32(&mut cur, "phase run length")?;
        let end = start.checked_add(len).ok_or(CoreError::IntegerOverflow {
            context: "phase run end",
        })?;
        let subjects = read_subject_bitmap(&mut cur, STRIPE_WIDTH)?;
        if len == 0 || subjects.is_empty() {
            return Err(codec_err("empty phase run"));
        }
        runs.push(PhaseRun {
            kind,
            start,
            end,
            subjects,
        });
    }
    let unphased = read_sets(&mut cur)?;
    let star_first = read_sets(&mut cur)?;
    if !cur.is_eof() {
        return Err(codec_err("trailing bytes after phase lists"));
    }
    let stored = StoredPhase {
        runs,
        unphased,
        star_first,
        order_bits: Vec::new(),
    };
    Ok((stored, order_bits))
}

const fn site_calls<'a>(site: &PhaseSiteRef<'a>, phased_het: &'a Bitmap) -> SiteCalls<'a> {
    SiteCalls {
        carriers: site.carriers,
        hom_alt: site.hom_alt,
        phased_het,
        known_first: site.first,
    }
}

/// Number of subject slots up to the last carrier. Also checks the order of the sites.
fn subject_bound(sites: &[PhaseSiteRef<'_>]) -> Result<u32, CoreError> {
    if !sites.is_sorted_by(|a, b| a.site_key < b.site_key) {
        return Err(codec_err("phase sites must be in ascending order"));
    }
    let last = sites.iter().filter_map(|s| s.carriers.maximum()).max();
    let bound = last.map_or(0, |s| s.saturating_add(1));
    if bound > STRIPE_WIDTH {
        return Err(codec_err("carrier outside the stripe"));
    }
    Ok(bound)
}

fn write_sets(w: &mut WireWriter, sets: &BTreeMap<u32, Bitmap>) -> Result<(), CoreError> {
    write_len(w, sets.len(), "haplotype order set count")?;
    let mut next = 0_u32;
    for (&key, set) in sets {
        w.write_varint_u64(u64::from(key.saturating_sub(next)));
        next = key.saturating_add(1);
        write_u16_gaps(w, &bitmap_to_u16s(set)?)?;
    }
    Ok(())
}

fn read_sets(cur: &mut WireCursor<'_>) -> Result<BTreeMap<u32, Bitmap>, CoreError> {
    let count = read_count(cur, 3, "haplotype order set count")?;
    let mut sets = BTreeMap::new();
    let mut next = 0_u32;
    for _ in 0..count {
        let gap = read_varint_u32(cur, "haplotype order key")?;
        let key = next.checked_add(gap).ok_or(CoreError::IntegerOverflow {
            context: "haplotype order key",
        })?;
        next = key.saturating_add(1);
        let set = u16s_to_bitmap(&read_u16_gaps(cur)?);
        ensure_subject_bound(&set, STRIPE_WIDTH)?;
        if set.is_empty() || sets.insert(key, set).is_some() {
            return Err(codec_err("empty or repeated haplotype order set"));
        }
    }
    Ok(sets)
}

#[cfg(test)]
#[path = "phase_plane/tests.rs"]
mod tests;
