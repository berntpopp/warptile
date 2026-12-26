//! The facts of one callset as a compact blob, for profiles whose tiles are all that is stored of the
//! current callset.
//!
//! A callset that is not current has no facts in the tiles. Its capsule then holds the facts
//! themselves: writing them back gives exactly the genotypes that the tiles had, whatever rules an
//! ingest has by then.
//!
//! Layout, integers little-endian: `format(u8) | columns(u8)`, then per column `raw_len(u32) |
//! packed_len(u32) | packed`, each a Zstd frame unless `packed_len` is `0`. The columns are listed at
//! [`Column`]. Facts are in ascending order; numbers are varints, signed ones in zigzag form.

use std::collections::BTreeSet;

use bytes::Bytes;
use rayon::prelude::*;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, CallabilityBand, ContigId, CoreError, GlobalSubjectId,
    LogHeteroplasmy, LogMicroVaf, ModalitySlot, StorageProfile, WindowId,
};
use warptile_stripe::SuperTileView;

use crate::facts::{
    BandFact, CallFact, Fact, OwnFact, PhaseFact, PhaseKind, PloidyFact, SlotKind, StarFact,
    WindowFact, WitnessFact, explicit_star_origin, is_explicit_star,
};
use crate::frame::{len_u32, len_u64, to_usize};
use crate::tile_codec::{
    TileBuildOptions, build_wtl_supertile_with_options, extract_facts_from_tile_view,
};

const FORMAT: u8 = 1;
const ZSTD_LEVEL: i32 = 9;
const MAX_COLUMN_BYTES: usize = 1 << 30;

const HOM: u8 = 0x01;
const PHASED: u8 = 0x02;
const WRITTEN_FIRST: u8 = 0x04;
const PASS: u8 = 0x08;
const ZERO_GQ: u8 = 0x10;
const SOMATIC: u8 = 0x20;
const HAS_VAF: u8 = 0x40;
const HAS_HETEROPLASMY: u8 = 0x80;
/// Flags of a star besides [`HOM`] and [`WRITTEN_FIRST`].
const EXPLICIT: u8 = 0x02;
const HAS_PLOIDY: u8 = 0x08;

/// Columns in the order of the file.
#[derive(Debug, Clone, Copy)]
#[repr(usize)]
enum Column {
    /// Per window: difference of the contig, that of the window number (from `0` on a new contig),
    /// and the numbers of its calls, bands, stars, witnesses, ploidy, phase and own-call facts.
    Windows,
    /// Difference to the allele of the fact before, for each fact that names one.
    Alleles,
    /// Flags of calls: `0x01` homozygous, `0x02` phased, `0x04` written first, `0x08` `PASS`, `0x10`
    /// quality zero is given, `0x20` somatic, `0x40` has a fraction, `0x80` has a heteroplasmy.
    Calls,
    /// Copies of the allele.
    Dosage,
    /// Genotype quality.
    Quality,
    /// Fractions and heteroplasmies.
    Fractions,
    /// Start of an interval, relative to the end of the one before in the window.
    Starts,
    /// Length of an interval.
    Lengths,
    /// Callability of a band.
    Bands,
    /// Flags of stars: `0x01` homozygous, `0x02` written in the file, `0x04` written first, `0x08`
    /// with a ploidy, which follows.
    Stars,
    /// Position, allele depth, depth and fraction of a witness.
    Witnesses,
    /// Copies of ploidy facts, kinds of phase facts, and copies of own-call facts.
    Kinds,
}

const COLUMNS: usize = 12;

fn codec(what: &str) -> CoreError {
    CoreError::Codec(format!("stored facts: {what}"))
}

/// Alleles that facts refer to by number.
#[derive(Debug, Default)]
pub struct AlleleNumbers {
    numbers: AlleleUidHashMap<u32>,
    alleles: Vec<AlleleUid>,
}

impl AlleleNumbers {
    /// Numbers `alleles` in their order, which should be that of their positions.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] for more than `u32::MAX` alleles.
    pub fn new(alleles: impl IntoIterator<Item = AlleleUid>) -> Result<Self, CoreError> {
        let mut out = Self::default();
        for uid in alleles {
            out.number(uid)?;
        }
        Ok(out)
    }

    /// All alleles by number. Those that only facts name come last.
    #[must_use]
    pub fn alleles(&self) -> &[AlleleUid] {
        &self.alleles
    }

    fn number(&mut self, uid: AlleleUid) -> Result<u32, CoreError> {
        if let Some(number) = self.numbers.get(&uid) {
            return Ok(*number);
        }
        let number = len_u32(self.alleles.len(), "number of stored alleles")?;
        self.numbers.insert(uid, number);
        self.alleles.push(uid);
        Ok(number)
    }
}

#[derive(Default)]
struct Encoder {
    columns: [WireWriter; COLUMNS],
    allele: i64,
    /// End of the interval before.
    at: i64,
}

impl Encoder {
    fn column(&mut self, column: Column) -> Result<&mut WireWriter, CoreError> {
        self.columns
            .get_mut(column as usize)
            .ok_or_else(|| codec("unknown column"))
    }

    fn signed(&mut self, column: Column, value: i64) -> Result<(), CoreError> {
        let zigzag = value.wrapping_shl(1) ^ (value >> 63);
        self.column(column)?
            .write_varint_u64(u64::from_ne_bytes(zigzag.to_ne_bytes()));
        Ok(())
    }

    fn unsigned(&mut self, column: Column, value: impl Into<u64>) -> Result<(), CoreError> {
        self.column(column)?.write_varint_u64(value.into());
        Ok(())
    }

    fn byte(&mut self, column: Column, value: u8) -> Result<(), CoreError> {
        self.column(column)?.write_u8(value);
        Ok(())
    }

    fn allele(&mut self, numbers: &mut AlleleNumbers, uid: AlleleUid) -> Result<(), CoreError> {
        let number = i64::from(numbers.number(uid)?);
        let step = number.saturating_sub(self.allele);
        self.allele = number;
        self.signed(Column::Alleles, step)
    }

    fn interval(&mut self, start: u32, end: u32) -> Result<(), CoreError> {
        let length = end.checked_sub(start).filter(|len| *len > 0);
        let length = length.ok_or(CoreError::InvalidInterval { start, end })?;
        let start = i64::from(start);
        self.signed(Column::Starts, start.saturating_sub(self.at))?;
        self.at = i64::from(end);
        self.unsigned(Column::Lengths, length)
    }

    fn call(&mut self, numbers: &mut AlleleNumbers, call: &CallFact) -> Result<(), CoreError> {
        self.allele(numbers, call.allele_uid)?;
        let flags = [
            (HOM, call.hom),
            (PHASED, call.phased),
            (WRITTEN_FIRST, call.written_first),
            (PASS, call.pass),
            (ZERO_GQ, call.zero_gq),
            (SOMATIC, call.somatic),
            (HAS_VAF, call.somatic_vaf.is_some()),
            (HAS_HETEROPLASMY, call.heteroplasmy.is_some()),
        ];
        self.byte(Column::Calls, set_flags(&flags))?;
        self.byte(Column::Dosage, call.dosage)?;
        self.byte(Column::Quality, call.gq)?;
        let fractions = [
            call.somatic_vaf.map(|f| f.0),
            call.heteroplasmy.map(|f| f.0),
        ];
        for fraction in fractions.into_iter().flatten() {
            self.byte(Column::Fractions, fraction)?;
        }
        Ok(())
    }

    fn star(
        &mut self,
        numbers: &mut AlleleNumbers,
        contig: ContigId,
        star: &StarFact,
    ) -> Result<(), CoreError> {
        self.interval(star.start_0based, star.end_0based_excl)?;
        // The origin of a written star follows from its position.
        let explicit = is_explicit_star(star);
        if explicit && star.origin_allele != explicit_star_origin(contig, star.start_0based) {
            return Err(codec("a `*` with the origin of another position"));
        }
        if !explicit {
            self.allele(numbers, star.origin_allele)?;
        }
        let flags = [
            (HOM, star.is_hom),
            (EXPLICIT, explicit),
            (WRITTEN_FIRST, star.written_first),
            (HAS_PLOIDY, star.called_ploidy.is_some()),
        ];
        self.byte(Column::Stars, set_flags(&flags))?;
        star.called_ploidy
            .map_or(Ok(()), |copies| self.byte(Column::Stars, copies))
    }

    fn fact(
        &mut self,
        numbers: &mut AlleleNumbers,
        window: WindowId,
        fact: &Fact,
    ) -> Result<(), CoreError> {
        match fact {
            Fact::Call(call) => self.call(numbers, call),
            Fact::Band(band) => {
                self.interval(band.start_0based, band.end_0based_excl)?;
                self.byte(Column::Bands, band.band as u8)
            }
            Fact::Star(star) => self.star(numbers, window.contig, star),
            Fact::Witness(w) => {
                if w.contig != window.contig {
                    return Err(codec("a witness outside its window"));
                }
                self.allele(numbers, w.allele_uid)?;
                self.unsigned(Column::Witnesses, w.pos_0based)?;
                for value in [w.ad_alt, w.dp, w.vaf_bps] {
                    self.unsigned(Column::Witnesses, value)?;
                }
                Ok(())
            }
            Fact::Ploidy(p) => {
                self.interval(p.start_0based, p.end_0based_excl)?;
                self.byte(Column::Kinds, p.copies)
            }
            Fact::Phase(p) => {
                self.interval(p.start_0based, p.end_0based_excl)?;
                self.byte(Column::Kinds, kind_to_byte(p.kind)?)
            }
            Fact::Own(own) => {
                self.allele(numbers, own.allele_uid)?;
                self.byte(Column::Kinds, own.copies)
            }
            Fact::Run(_) | Fact::Cover(_) => Err(codec("only exact callability can be stored")),
        }
    }
}

fn set_flags(flags: &[(u8, bool)]) -> u8 {
    let set = flags.iter().filter(|(_, is_set)| *is_set);
    set.fold(0, |all, (flag, _)| all | flag)
}

const PHASE_KINDS: [PhaseKind; 5] = [
    PhaseKind::Phased,
    PhaseKind::PhasedNoCall,
    PhaseKind::CalledFirst,
    PhaseKind::Haploid,
    PhaseKind::Half,
];

fn kind_to_byte(kind: PhaseKind) -> Result<u8, CoreError> {
    let place = PHASE_KINDS.iter().position(|k| *k == kind);
    let place = place.ok_or_else(|| codec("phase that was not settled"))?;
    u8::try_from(place).map_err(|_| codec("unknown phase"))
}

/// Order of the kinds of facts in a window, which is that of [`Fact`].
const fn kind_of(fact: &Fact) -> Option<usize> {
    match fact {
        Fact::Call(_) => Some(0),
        Fact::Band(_) => Some(1),
        Fact::Star(_) => Some(2),
        Fact::Witness(_) => Some(3),
        Fact::Ploidy(_) => Some(4),
        Fact::Phase(_) => Some(5),
        Fact::Own(_) => Some(6),
        Fact::Run(_) | Fact::Cover(_) => None,
    }
}

const FACT_KINDS: usize = 7;

/// Encodes the facts of one callset. Alleles without a number get the next ones.
///
/// # Errors
/// Returns [`CoreError::Codec`] for facts of several callsets and for facts that exist in memory only,
/// and [`CoreError::InvalidInterval`] for an empty interval.
pub fn encode_stored_facts(
    facts: &BTreeSet<WindowFact>,
    numbers: &mut AlleleNumbers,
) -> Result<Vec<u8>, CoreError> {
    let mut out = Encoder::default();
    let owner = |fact: &Fact| (fact.subject(), fact.modality(), fact.slot());
    let first = facts.first().map(|(_, fact)| owner(fact));
    let sorted: Vec<&WindowFact> = facts.iter().collect();
    let mut before = WindowId {
        contig: ContigId(0),
        window_idx: 0,
    };
    for group in sorted.chunk_by(|a, b| a.0 == b.0) {
        let Some((window, _)) = group.first() else {
            continue;
        };
        let mut counts = [0_u64; FACT_KINDS];
        for (_, fact) in group {
            if Some(owner(fact)) != first {
                return Err(codec("facts of several callsets"));
            }
            let count = kind_of(fact).and_then(|kind| counts.get_mut(kind));
            let count = count.ok_or_else(|| codec("only exact callability can be stored"))?;
            *count = count.saturating_add(1);
        }
        let contigs = window.contig.0.saturating_sub(before.contig.0);
        if contigs > 0 {
            before.window_idx = 0;
        }
        out.unsigned(Column::Windows, contigs)?;
        let step = window.window_idx.saturating_sub(before.window_idx);
        out.unsigned(Column::Windows, step)?;
        for count in counts {
            out.unsigned(Column::Windows, count)?;
        }
        before = *window;
        let start = i64::try_from(window.start_pos_0based()).unwrap_or(i64::MAX);
        let mut kind = None;
        for (_, fact) in group {
            // Every kind of interval starts anew.
            if kind_of(fact) != kind {
                kind = kind_of(fact);
                out.at = start;
            }
            out.fact(numbers, *window, fact)?;
        }
    }
    let mut file = WireWriter::new();
    file.write_u8(FORMAT);
    file.write_u8(u8::try_from(COLUMNS).map_err(|_| codec("too many columns"))?);
    for column in &out.columns {
        let raw = column.as_slice();
        let packed = if raw.is_empty() {
            Vec::new()
        } else {
            zstd::bulk::compress(raw, ZSTD_LEVEL).map_err(|e| codec(&e.to_string()))?
        };
        file.write_u32(len_u32(raw.len(), "stored fact column")?);
        file.write_u32(len_u32(packed.len(), "stored fact column")?);
        file.write_raw(&packed);
    }
    Ok(file.into_bytes())
}

/// Whose facts they are.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FactOwner {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Callset slot.
    pub slot: SlotKind,
}

struct Decoder<'a> {
    owner: FactOwner,
    alleles: &'a [AlleleUid],
    columns: Vec<WireCursor<'a>>,
    allele: i64,
    at: i64,
}

impl Decoder<'_> {
    fn unsigned(&mut self, column: Column) -> Result<u64, CoreError> {
        self.column(column)?.read_varint_u64()
    }

    fn signed(&mut self, column: Column) -> Result<i64, CoreError> {
        let raw = self.unsigned(column)?;
        let half = i64::from_ne_bytes((raw >> 1).to_ne_bytes());
        Ok(if raw & 1 == 0 { half } else { !half })
    }

    fn number<T: TryFrom<u64>>(&mut self, column: Column) -> Result<T, CoreError> {
        T::try_from(self.unsigned(column)?).map_err(|_| codec("a number is too large"))
    }

    fn byte(&mut self, column: Column) -> Result<u8, CoreError> {
        self.column(column)?.read_u8()
    }

    fn allele(&mut self) -> Result<AlleleUid, CoreError> {
        let step = self.signed(Column::Alleles)?;
        self.allele = self.allele.saturating_add(step);
        let place = usize::try_from(self.allele).ok();
        let uid = place.and_then(|place| self.alleles.get(place));
        uid.copied().ok_or_else(|| codec("unknown allele"))
    }

    fn interval(&mut self) -> Result<(u32, u32), CoreError> {
        let start = self.at.saturating_add(self.signed(Column::Starts)?);
        let start = u32::try_from(start).map_err(|_| codec("invalid position"))?;
        let length: u32 = self.number(Column::Lengths)?;
        let end = start.checked_add(length).filter(|end| *end > start);
        let end = end.ok_or_else(|| codec("invalid interval"))?;
        self.at = i64::from(end);
        Ok((start, end))
    }

    fn call(&mut self) -> Result<CallFact, CoreError> {
        let allele_uid = self.allele()?;
        let flags = self.byte(Column::Calls)?;
        let has = |flag: u8| flags & flag != 0;
        let dosage = self.byte(Column::Dosage)?;
        let gq = self.byte(Column::Quality)?;
        let mut fraction = |flag: u8| {
            let read = has(flag).then(|| self.byte(Column::Fractions));
            read.transpose()
        };
        let somatic_vaf = fraction(HAS_VAF)?.map(LogMicroVaf);
        let heteroplasmy = fraction(HAS_HETEROPLASMY)?.map(LogHeteroplasmy);
        Ok(CallFact {
            allele_uid,
            subject: self.owner.subject,
            modality: self.owner.modality,
            slot: self.owner.slot,
            dosage,
            hom: has(HOM),
            phased: has(PHASED),
            written_first: has(WRITTEN_FIRST),
            pass: has(PASS),
            gq,
            zero_gq: has(ZERO_GQ),
            somatic: has(SOMATIC),
            somatic_vaf,
            heteroplasmy,
        })
    }

    fn star(&mut self, contig: ContigId) -> Result<StarFact, CoreError> {
        let (start_0based, end_0based_excl) = self.interval()?;
        let flags = self.byte(Column::Stars)?;
        let has = |flag: u8| flags & flag != 0;
        let called_ploidy = has(HAS_PLOIDY).then(|| self.byte(Column::Stars));
        Ok(StarFact {
            subject: self.owner.subject,
            modality: self.owner.modality,
            start_0based,
            end_0based_excl,
            is_hom: has(HOM),
            origin_allele: if has(EXPLICIT) {
                explicit_star_origin(contig, start_0based)
            } else {
                self.allele()?
            },
            written_first: has(WRITTEN_FIRST),
            called_ploidy: called_ploidy.transpose()?,
        })
    }

    fn fact(&mut self, kind: usize, window: WindowId) -> Result<Fact, CoreError> {
        let FactOwner {
            subject, modality, ..
        } = self.owner;
        Ok(match kind {
            0 => Fact::Call(self.call()?),
            1 => {
                let (start_0based, end_0based_excl) = self.interval()?;
                Fact::Band(BandFact {
                    subject,
                    modality,
                    start_0based,
                    end_0based_excl,
                    band: CallabilityBand::from_bits(self.byte(Column::Bands)?),
                })
            }
            2 => Fact::Star(self.star(window.contig)?),
            3 => Fact::Witness(WitnessFact {
                subject,
                modality,
                allele_uid: self.allele()?,
                contig: window.contig,
                pos_0based: self.number(Column::Witnesses)?,
                ad_alt: self.number(Column::Witnesses)?,
                dp: self.number(Column::Witnesses)?,
                vaf_bps: self.number(Column::Witnesses)?,
            }),
            4 => {
                let (start_0based, end_0based_excl) = self.interval()?;
                Fact::Ploidy(PloidyFact {
                    subject,
                    modality,
                    start_0based,
                    end_0based_excl,
                    copies: self.byte(Column::Kinds)?,
                })
            }
            5 => {
                let (start_0based, end_0based_excl) = self.interval()?;
                let kind = PHASE_KINDS.get(usize::from(self.byte(Column::Kinds)?));
                Fact::Phase(PhaseFact {
                    subject,
                    modality,
                    start_0based,
                    end_0based_excl,
                    kind: *kind.ok_or_else(|| codec("unknown phase"))?,
                })
            }
            _ => Fact::Own(OwnFact {
                subject,
                modality,
                allele_uid: self.allele()?,
                copies: self.byte(Column::Kinds)?,
            }),
        })
    }
}

impl<'a> Decoder<'a> {
    fn column(&mut self, column: Column) -> Result<&mut WireCursor<'a>, CoreError> {
        self.columns
            .get_mut(column as usize)
            .ok_or_else(|| codec("a column is missing"))
    }
}

/// Decodes what [`encode_stored_facts`] wrote for the callset of `owner`. `alleles` are those of the
/// [`AlleleNumbers`] by number.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::WireEof`] for damaged data.
pub fn decode_stored_facts(
    bytes: &[u8],
    owner: FactOwner,
    alleles: &[AlleleUid],
) -> Result<BTreeSet<WindowFact>, CoreError> {
    let mut file = WireCursor::new(bytes);
    if (file.read_u8()?, usize::from(file.read_u8()?)) != (FORMAT, COLUMNS) {
        return Err(codec("written by a later release"));
    }
    let mut raw: Vec<Vec<u8>> = Vec::with_capacity(COLUMNS);
    for _ in 0..COLUMNS {
        let raw_len = to_usize(u64::from(file.read_u32()?), "stored fact column")?;
        let packed_len = to_usize(u64::from(file.read_u32()?), "stored fact column")?;
        let packed = file.read_slice(packed_len)?;
        if raw_len > MAX_COLUMN_BYTES {
            return Err(codec("a column is too large"));
        }
        raw.push(if packed.is_empty() {
            Vec::new()
        } else {
            warptile_codec::zstd_decompress_exact(
                packed,
                raw_len,
                MAX_COLUMN_BYTES,
                "stored facts",
            )?
        });
    }
    let mut from = Decoder {
        owner,
        alleles,
        columns: raw.iter().map(|c| WireCursor::new(c)).collect(),
        allele: 0,
        at: 0,
    };
    let mut out = Vec::new();
    let mut window = WindowId {
        contig: ContigId(0),
        window_idx: 0,
    };
    while !from.column(Column::Windows)?.is_eof() {
        let contigs: u16 = from.number(Column::Windows)?;
        if contigs > 0 {
            window.window_idx = 0;
        }
        let step: u32 = from.number(Column::Windows)?;
        let next = window.contig.0.checked_add(contigs);
        let index = window.window_idx.checked_add(step);
        let (Some(contig), Some(window_idx)) = (next, index) else {
            return Err(codec("invalid window"));
        };
        window = WindowId {
            contig: ContigId(contig),
            window_idx,
        };
        let mut counts = [0_u64; FACT_KINDS];
        for count in &mut counts {
            *count = from.unsigned(Column::Windows)?;
        }
        for (kind, count) in counts.into_iter().enumerate() {
            from.at = i64::try_from(window.start_pos_0based()).unwrap_or(i64::MAX);
            // Every fact takes at least one byte, so a wrong number ends at the end of a column.
            for _ in 0..count {
                out.push((window, from.fact(kind, window)?));
            }
        }
    }
    if from.columns.iter().any(|column| !column.is_eof()) {
        return Err(codec("more data than facts"));
    }
    let facts: BTreeSet<WindowFact> = out.iter().copied().collect();
    if len_u64(facts.len(), "facts")? != len_u64(out.len(), "facts")? {
        return Err(codec("a fact is stored twice"));
    }
    Ok(facts)
}

/// What the tiles of a store with `profile` keep of `facts`, so that a callset loses what the profile
/// does not store no later than when it is set aside.
///
/// # Errors
/// Returns tile encoding and decoding errors.
pub fn facts_kept_by(
    profile: StorageProfile,
    facts: BTreeSet<WindowFact>,
) -> Result<BTreeSet<WindowFact>, CoreError> {
    if !profile.is_gt_only() {
        return Ok(facts);
    }
    let sorted: Vec<WindowFact> = facts.into_iter().collect();
    let windows: Vec<&[WindowFact]> = sorted.chunk_by(|a, b| a.0 == b.0).collect();
    let options = TileBuildOptions {
        compute_planes: false,
        skip_aux: true,
    };
    let kept: Vec<Vec<WindowFact>> = windows
        .par_iter()
        .map(|group| {
            let Some((window, first)) = group.first() else {
                return Ok(Vec::new());
            };
            let stripe = first.subject().stripe_id()?;
            let live: Vec<Fact> = group.iter().map(|(_, fact)| *fact).collect();
            let tile = build_wtl_supertile_with_options(*window, stripe, 0, &live, options)?;
            let view = SuperTileView::open(Bytes::from(tile.wtl_bytes))?;
            let facts = extract_facts_from_tile_view(stripe, &view, tile.aux_data.as_ref())?;
            Ok(facts.into_keys().map(|fact| (*window, fact)).collect())
        })
        .collect::<Result<_, CoreError>>()?;
    Ok(kept.into_iter().flatten().collect())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]
#[path = "stored_facts_tests.rs"]
mod tests;
