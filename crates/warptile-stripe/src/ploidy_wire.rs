//! Wire form of the ploidy list in a section tail.
//!
//! The list holds two kinds of entry. A plain one overrides the ploidy of everything a subject has
//! in an interval. One marked with [`INFERRED_STAR`] says how many alleles were called in the
//! genotype of an upstream deletion, and counts only where that deletion makes the subject an
//! inferred `*`: a haploid deletion does not make other calls inside it haploid.

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, LocalSubjectId, PloidyException};

use crate::section::PloidyExceptionEntry;
use crate::wirefmt::{read_count, write_count};

/// Bit of the copies byte that limits an entry to inferred `*`. Only tiles with
/// [`crate::FLAG_STAR_PLOIDY`] have it.
const INFERRED_STAR: u8 = 0x10;
/// Bytes of one entry.
const ENTRY_LEN: usize = 11;

/// Writes the plain entries `all` and then the entries `stars` of inferred `*`.
pub(crate) fn write_ploidy(
    w: &mut WireWriter,
    all: &[PloidyExceptionEntry],
    stars: &[PloidyExceptionEntry],
) -> Result<(), CoreError> {
    let count = all.len().saturating_add(stars.len());
    write_count(w, count, "ploidy exception count")?;
    let marked = stars.iter().map(|p| (p, INFERRED_STAR));
    for (p, mark) in all.iter().map(|p| (p, 0)).chain(marked) {
        w.write_u16(p.local.0);
        w.write_u32(p.start_0based);
        w.write_u32(p.end_0based_excl);
        w.write_u8(p.exception.copy_count() | mark);
    }
    Ok(())
}

/// Reads the ploidy list at `cur` and hands every entry to `visit`, which is also told whether the
/// entry is about inferred `*` only.
///
/// # Errors
/// Returns wire errors, and [`CoreError::Codec`] for an unknown kind of entry.
pub fn read_ploidy(
    cur: &mut WireCursor<'_>,
    mut visit: impl FnMut(PloidyExceptionEntry, bool),
) -> Result<(), CoreError> {
    for _ in 0..read_count(cur, ENTRY_LEN, "ploidy exception count")? {
        let local = LocalSubjectId(cur.read_u16()?);
        let start_0based = cur.read_u32()?;
        let end_0based_excl = cur.read_u32()?;
        let copies = cur.read_u8()?;
        let exception = match copies & !INFERRED_STAR {
            0 => PloidyException::ZeroCopy,
            1 => PloidyException::Haploid,
            2 => PloidyException::Diploid,
            _ => {
                return Err(CoreError::Codec(format!(
                    "invalid ploidy exception {copies}"
                )));
            }
        };
        let entry = PloidyExceptionEntry {
            local,
            start_0based,
            end_0based_excl,
            exception,
        };
        visit(entry, copies & INFERRED_STAR != 0);
    }
    Ok(())
}
