//! Wire form of the ploidy list in a section tail.
//!
//! The list holds three kinds of entry. A plain one overrides the ploidy of everything a subject has
//! in an interval. One marked with [`INFERRED_STAR`] says how many alleles were called in the
//! genotype of an upstream deletion, and counts only where that deletion makes the subject an
//! inferred `*`: a haploid deletion does not make other calls inside it haploid. One marked with
//! [`OWN_RECORD`] lists the subjects with a less complete call on the record of one allele, see
//! [`OwnCalls`].

use croaring::Bitmap;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, LocalSubjectId, PloidyException};

use crate::own_calls::OwnCalls;
use crate::section::PloidyExceptionEntry;
use crate::wirefmt::{check_local_bitmap, read_bitmap, read_count, write_bitmap, write_count};

/// Bit of the copies byte that limits an entry to inferred `*`. Only tiles with
/// [`crate::FLAG_STAR_PLOIDY`] have it.
const INFERRED_STAR: u8 = 0x10;
/// Bit of the copies byte of an entry for one allele. Only tiles with [`crate::FLAG_OWN_CALLS`] have
/// it.
const OWN_RECORD: u8 = 0x20;
/// Least number of bytes of one entry.
const ENTRY_LEN: usize = 11;

/// One entry of the ploidy list.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PloidyItem {
    /// Ploidy of everything a subject has in an interval.
    All(PloidyExceptionEntry),
    /// Ploidy of the inferred `*` of a subject in an interval.
    InferredStar(PloidyExceptionEntry),
    /// Subjects called on no copy (`single == false`) or one copy on the record of an allele.
    OwnRecord {
        /// Super-Tile allele directory index.
        allele_idx: u32,
        /// One called copy instead of none.
        single: bool,
        /// Stripe-local subjects.
        subjects: Bitmap,
    },
}

/// Writes the plain entries `all`, the entries `stars` of inferred `*`, and the calls `own`.
pub(crate) fn write_ploidy(
    w: &mut WireWriter,
    all: &[PloidyExceptionEntry],
    stars: &[PloidyExceptionEntry],
    own: &[OwnCalls],
) -> Result<(), CoreError> {
    let own = own.iter().flat_map(|o| {
        let sets = [(&o.missing, 0_u8), (&o.single, 1)].into_iter();
        let sets = sets.filter(|(set, _)| !set.is_empty());
        sets.map(|(set, copies)| (o.allele_idx, set, copies))
    });
    let count = all
        .len()
        .saturating_add(stars.len())
        .saturating_add(own.clone().count());
    write_count(w, count, "ploidy exception count")?;
    let marked = stars.iter().map(|p| (p, INFERRED_STAR));
    for (p, mark) in all.iter().map(|p| (p, 0)).chain(marked) {
        w.write_u16(p.local.0);
        w.write_u32(p.start_0based);
        w.write_u32(p.end_0based_excl);
        w.write_u8(p.exception.copy_count() | mark);
    }
    for (allele_idx, subjects, copies) in own {
        w.write_u16(0);
        w.write_u32(allele_idx);
        w.write_u32(0);
        w.write_u8(copies | OWN_RECORD);
        write_bitmap(w, subjects)?;
    }
    Ok(())
}

/// Reads the ploidy list at `cur` and hands every entry to `visit`.
///
/// # Errors
/// Returns wire errors, and [`CoreError::Codec`] for an unknown kind of entry.
pub fn read_ploidy(
    cur: &mut WireCursor<'_>,
    mut visit: impl FnMut(PloidyItem),
) -> Result<(), CoreError> {
    for _ in 0..read_count(cur, ENTRY_LEN, "ploidy exception count")? {
        let local = LocalSubjectId(cur.read_u16()?);
        let start_0based = cur.read_u32()?;
        let end_0based_excl = cur.read_u32()?;
        let copies = cur.read_u8()?;
        let exception = match copies & !(INFERRED_STAR | OWN_RECORD) {
            0 => PloidyException::ZeroCopy,
            1 => PloidyException::Haploid,
            2 => PloidyException::Diploid,
            _ => return Err(invalid(copies)),
        };
        let entry = PloidyExceptionEntry {
            local,
            start_0based,
            end_0based_excl,
            exception,
        };
        visit(match copies & (INFERRED_STAR | OWN_RECORD) {
            0 => PloidyItem::All(entry),
            INFERRED_STAR => PloidyItem::InferredStar(entry),
            OWN_RECORD if exception != PloidyException::Diploid => {
                let subjects = read_bitmap(cur)?;
                check_local_bitmap(&subjects, "own-record calls")?;
                PloidyItem::OwnRecord {
                    allele_idx: start_0based,
                    single: exception == PloidyException::Haploid,
                    subjects,
                }
            }
            _ => return Err(invalid(copies)),
        });
    }
    Ok(())
}

fn invalid(copies: u8) -> CoreError {
    CoreError::Codec(format!("invalid ploidy exception {copies}"))
}

/// Adds the subjects of one [`PloidyItem::OwnRecord`] to `list`, whose entries ascend by allele.
pub fn add_own_record(list: &mut Vec<OwnCalls>, allele_idx: u32, single: bool, subjects: &Bitmap) {
    let at = list.binary_search_by_key(&allele_idx, |o| o.allele_idx);
    let at = at.unwrap_or_else(|at| {
        list.insert(
            at,
            OwnCalls {
                allele_idx,
                missing: Bitmap::new(),
                single: Bitmap::new(),
            },
        );
        at
    });
    if let Some(own) = list.get_mut(at) {
        let set = if single {
            &mut own.single
        } else {
            &mut own.missing
        };
        set.or_inplace(subjects);
    }
}
