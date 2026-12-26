//! Allele directory of a `.wtl` Super-Tile: the fixed-stride `SoA` columns, or the packed form.
//!
//! The packed form (`TOC_PACKED_ALLELES`) leaves out what a reader can derive. An SNV or a
//! one-base insertion or deletion on the linear reference is stored as its position and bases;
//! its sort key and digest are computed when they are asked for. The writer finds the bases by
//! computing the digest of each candidate, so a stored label always gives the exact identifier.
//!
//! `coord_system[24] | rice: u8 | bit stream`, and per allele, in ascending position:
//! `position - previous (Golomb-Rice) | label: 4 bits | extra`, see [`Label`].

use std::cell::RefCell;
use std::cmp::Ordering;
use std::ops::Range;
use std::sync::Arc;

use warptile_codec::bit_io::{BitReader, BitWriter, rice_parameter};
use warptile_core::{
    AlleleUid, ContigId, CoordSystemDigest, CoreError, LocusAnchor, WINDOW_SIZE_BP, WindowId,
};

use crate::supertile::TileAllele;
use crate::supertile_toc::{SoaOffsets, read_chunk, read_le_u32};

const COORD_LEN: usize = 24;
const LABEL_BITS: u32 = 4;
const BASES: [u8; 4] = *b"ACGT";
const LABEL_ONE_BASE_INDEL: u32 = 12;
const LABEL_DIGEST: u32 = 13;
const LABEL_FULL: u32 = 14;

fn codec_err(message: &str) -> CoreError {
    CoreError::Codec(message.to_owned())
}

/// How the identifier of a packed allele is obtained.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Label {
    /// Labels `0..12`: `ref * 3 + n`, with the `n`-th other base as `ALT`.
    Snv(u8),
    /// Label `12`, then `deletion: 1 bit | anchor base: 2 bits | base: 2 bits`.
    OneBaseIndel(u8),
    /// Label `13`, then the `REF` length (Exp-Golomb) and the digest: other linear alleles.
    Digest { ref_len: u32, digest: u32 },
    /// Label `14`, then sort key and digest: everything else.
    Full { sort_key: u32, digest: u32 },
}

/// Bases of the `REF` and `ALT` of a label, or `None` if they are not stored.
fn bases(label: Label) -> Option<([u8; 2], usize, [u8; 2], usize)> {
    let base = |i: u8| BASES.get(usize::from(i)).copied();
    match label {
        Label::Snv(code) => {
            let (r, n) = (code / 3, code % 3);
            let alt = if n < r { n } else { n + 1 };
            Some(([base(r)?, 0], 1, [base(alt)?, 0], 1))
        }
        Label::OneBaseIndel(code) => {
            let anchor = base((code >> 2) & 3)?;
            let long = [anchor, base(code & 3)?];
            Some(if code & 16 != 0 {
                (long, 2, [anchor, 0], 1)
            } else {
                ([anchor, 0], 1, long, 2)
            })
        }
        Label::Digest { .. } | Label::Full { .. } => None,
    }
}

/// Decoded packed directory.
#[derive(Debug)]
pub(crate) struct PackedAlleles {
    coord: CoordSystemDigest,
    contig: ContigId,
    positions: Vec<u32>,
    labels: Vec<Label>,
    digests: Vec<[u8; 24]>,
    sort_keys: Vec<[u8; 16]>,
}

impl PackedAlleles {
    pub(crate) fn decode(bytes: &[u8], window: WindowId, count: usize) -> Result<Self, CoreError> {
        let coord = read_chunk::<COORD_LEN>(bytes, 0).ok_or_else(|| codec_err("no coordinates"))?;
        let rice = bytes.get(COORD_LEN).copied().map_or(32, u32::from);
        let stream = bytes.get(COORD_LEN + 1..).unwrap_or_default();
        // Every allele takes more than a byte's worth of label and position bits.
        if rice > 15 || count == 0 || count > stream.len().saturating_mul(2) {
            return Err(codec_err("malformed packed allele directory"));
        }
        let start = u32::try_from(window.start_pos_0based())
            .map_err(|_| codec_err("allele directory outside the contig"))?;
        let mut out = Self {
            coord: CoordSystemDigest(*coord),
            contig: window.contig,
            positions: Vec::with_capacity(count),
            labels: Vec::with_capacity(count),
            digests: Vec::new(),
            sort_keys: Vec::new(),
        };
        let mut bits = BitReader::new(stream);
        let mut offset = 0_u32;
        for _ in 0..count {
            offset += bits.rice(rice, WINDOW_SIZE_BP - offset)?;
            out.positions.push(start.saturating_add(offset));
            let label = out.read_label(&mut bits)?;
            out.labels.push(label);
        }
        bits.finish()?;
        Ok(out)
    }

    fn read_label(&mut self, bits: &mut BitReader<'_>) -> Result<Label, CoreError> {
        let next = |len: usize| u32::try_from(len).map_err(|_| codec_err("too many alleles"));
        let label = bits.bits(LABEL_BITS)?;
        Ok(match label {
            0..LABEL_ONE_BASE_INDEL => Label::Snv(label.to_le_bytes()[0]),
            LABEL_ONE_BASE_INDEL => Label::OneBaseIndel(bits.bits(5)?.to_le_bytes()[0]),
            LABEL_DIGEST => {
                let ref_len = bits.exp_golomb()?;
                let digest = next(self.digests.len())?;
                self.digests.push(read_bytes(bits)?);
                Label::Digest { ref_len, digest }
            }
            LABEL_FULL => {
                let sort_key = next(self.sort_keys.len())?;
                self.sort_keys.push(read_bytes(bits)?);
                let digest = next(self.digests.len())?;
                self.digests.push(read_bytes(bits)?);
                Label::Full { sort_key, digest }
            }
            _ => return Err(codec_err("unknown allele label")),
        })
    }

    fn allele(&self, idx: usize) -> Option<TileAllele> {
        let pos_0based = *self.positions.get(idx)?;
        let label = *self.labels.get(idx)?;
        let digest = |at: u32| self.digests.get(usize::try_from(at).ok()?).copied();
        let uid = match label {
            Label::Digest { ref_len, digest: d } => AlleleUid {
                coord_system: self.coord,
                anchor_sort_key: linear_key(self.contig, pos_0based, ref_len),
                vrs_digest: digest(d)?,
            },
            Label::Full {
                sort_key,
                digest: d,
            } => AlleleUid {
                coord_system: self.coord,
                anchor_sort_key: *self.sort_keys.get(usize::try_from(sort_key).ok()?)?,
                vrs_digest: digest(d)?,
            },
            Label::Snv(_) | Label::OneBaseIndel(_) => {
                let uid = compute(self.coord, self.contig, pos_0based, label)?;
                note_label(&uid, label);
                uid
            }
        };
        Some(TileAllele { uid, pos_0based })
    }

    /// Ranks of the alleles at positions `start..=end`.
    fn ranks(&self, start: u32, end: u32) -> Range<usize> {
        let lo = self.positions.partition_point(|&p| p < start);
        lo..self.positions.partition_point(|&p| p <= end).max(lo)
    }

    fn index_of(&self, uid: &AlleleUid) -> Option<usize> {
        if uid.coord_system != self.coord {
            return None;
        }
        // A linear key holds the position; only a full entry can have another one.
        let pos = linear_key_pos(&uid.anchor_sort_key);
        let same = |&i: &usize| self.allele(i).is_some_and(|a| a.uid == *uid);
        if let Some(found) = pos.and_then(|p| self.ranks(p, p).find(same)) {
            return Some(found);
        }
        if self.sort_keys.is_empty() {
            return None;
        }
        let full = self.labels.iter().enumerate();
        full.filter(|(_, l)| matches!(l, Label::Full { .. }))
            .map(|(i, _)| i)
            .find(same)
    }
}

fn read_bytes<const N: usize>(bits: &mut BitReader<'_>) -> Result<[u8; N], CoreError> {
    let mut out = [0_u8; N];
    for byte in &mut out {
        [*byte, ..] = bits.bits(8)?.to_le_bytes();
    }
    Ok(out)
}

fn linear_key(contig: ContigId, pos_0based: u32, ref_len: u32) -> [u8; 16] {
    LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len,
    }
    .sort_key()
}

fn linear_key_pos(key: &[u8; 16]) -> Option<u32> {
    let [1, _, _, _, a, b, c, d, ..] = *key else {
        return None;
    };
    Some(u32::from_be_bytes([a, b, c, d]))
}

fn compute(
    coord: CoordSystemDigest,
    contig: ContigId,
    pos_0based: u32,
    label: Label,
) -> Option<AlleleUid> {
    let (r, r_len, a, a_len) = bases(label)?;
    let (r, a) = (r.get(..r_len)?, a.get(..a_len)?);
    Some(AlleleUid::compute_linear(coord, contig, pos_0based, r, a))
}

/// The labels the writer tries for a one-base `REF`: transitions first, as they are the most
/// frequent, then transversions and one-base insertions.
fn one_base_ref_labels() -> impl Iterator<Item = Label> {
    // A>G, C>T, G>A and T>C.
    const TRANSITIONS: [u8; 4] = [1, 5, 6, 10];
    let transversions = (0..12).filter(|code| !TRANSITIONS.contains(code));
    let snvs = TRANSITIONS.into_iter().chain(transversions);
    snvs.map(Label::Snv).chain((0..16).map(Label::OneBaseIndel))
}

/// Labels that this thread computed or found last. A rewritten tile holds mostly alleles that were
/// decoded just before, and finding a label takes up to 28 digests.
const KNOWN_LABELS: usize = 8_192;

thread_local! {
    static KNOWN: RefCell<Vec<Option<(AlleleUid, Label)>>> = const { RefCell::new(Vec::new()) };
}

fn known_slot(uid: &AlleleUid) -> usize {
    let [a, b, ..] = uid.vrs_digest;
    usize::from(u16::from_le_bytes([a, b])) % KNOWN_LABELS
}

/// Notes that `label` gives `uid` at the place that its sort key names.
fn note_label(uid: &AlleleUid, label: Label) {
    KNOWN.with_borrow_mut(|known| {
        if known.is_empty() {
            known.resize(KNOWN_LABELS, None);
        }
        if let Some(entry) = known.get_mut(known_slot(uid)) {
            *entry = Some((*uid, label));
        }
    });
}

fn known_label(uid: &AlleleUid) -> Option<Label> {
    KNOWN.with_borrow(|known| {
        let (noted, label) = (*known.get(known_slot(uid))?)?;
        (noted == *uid).then_some(label)
    })
}

/// Finds the shortest label for `allele`; `None` asks for its digest.
fn find_label(allele: &TileAllele, contig: ContigId) -> Option<Label> {
    let uid = &allele.uid;
    let fits = |label: &Label| {
        compute(uid.coord_system, contig, allele.pos_0based, *label).as_ref() == Some(uid)
    };
    // The sort key holds contig and position, so an equal identifier at this place has one label.
    let one_base = uid.anchor_sort_key == linear_key(contig, allele.pos_0based, 1);
    if !one_base && uid.anchor_sort_key != linear_key(contig, allele.pos_0based, 2) {
        return None;
    }
    let found = known_label(uid).or_else(|| {
        if one_base {
            one_base_ref_labels().find(fits)
        } else {
            (16..32).map(Label::OneBaseIndel).find(fits)
        }
    })?;
    note_label(uid, found);
    Some(found)
}

fn write_bytes(w: &mut BitWriter, bytes: &[u8]) {
    for &byte in bytes {
        w.bits(u32::from(byte), 8);
    }
}

/// Encodes the packed form, or `None` if the alleles are not on one coordinate system, inside
/// `window` and in ascending position.
pub(crate) fn encode_packed(alleles: &[TileAllele], window: WindowId) -> Option<Vec<u8>> {
    let coord = alleles.first()?.uid.coord_system;
    let start = u32::try_from(window.start_pos_0based()).ok()?;
    let count = u32::try_from(alleles.len()).ok()?;
    let rice = rice_parameter(count, WINDOW_SIZE_BP);
    let mut w = BitWriter::new();
    let mut previous = 0_u32;
    for a in alleles {
        let offset = a.pos_0based.checked_sub(start)?;
        if a.uid.coord_system != coord || offset >= WINDOW_SIZE_BP {
            return None;
        }
        w.rice(offset.checked_sub(previous)?, rice);
        previous = offset;
        match find_label(a, window.contig) {
            Some(Label::Snv(code)) => w.bits(u32::from(code), LABEL_BITS),
            Some(Label::OneBaseIndel(code)) => {
                w.bits(LABEL_ONE_BASE_INDEL, LABEL_BITS);
                w.bits(u32::from(code), 5);
            }
            _ => write_digest(&mut w, a, window.contig),
        }
    }
    let mut out = coord.0.to_vec();
    out.push(rice.to_le_bytes()[0]);
    out.extend_from_slice(&w.finish());
    Some(out)
}

fn write_digest(w: &mut BitWriter, a: &TileAllele, contig: ContigId) {
    let key = &a.uid.anchor_sort_key;
    let [.., b0, b1, b2, b3, _, _, _, _] = *key;
    let ref_len = u32::from_be_bytes([b0, b1, b2, b3]);
    if *key == linear_key(contig, a.pos_0based, ref_len) {
        w.bits(LABEL_DIGEST, LABEL_BITS);
        w.exp_golomb(ref_len);
    } else {
        w.bits(LABEL_FULL, LABEL_BITS);
        write_bytes(w, key);
    }
    write_bytes(w, &a.uid.vrs_digest);
}

/// Reader for either form. The fixed-stride columns stay in the tile's bytes, which every method
/// takes; the packed form is decoded once.
#[derive(Debug, Clone)]
pub(crate) enum AlleleDirectory {
    Columns(SoaOffsets),
    Packed(Arc<PackedAlleles>),
}

impl AlleleDirectory {
    pub(crate) fn shared_coord(&self, bytes: &[u8]) -> Option<CoordSystemDigest> {
        match self {
            Self::Columns(soa) if soa.count > 0 && soa.uniform_coord => {
                soa.coord_at(bytes, 0).copied().map(CoordSystemDigest)
            }
            Self::Columns(_) => None,
            Self::Packed(p) => Some(p.coord),
        }
    }

    pub(crate) fn allele_pos(&self, bytes: &[u8], allele_idx: u32) -> Option<u32> {
        let idx = usize::try_from(allele_idx).ok()?;
        match self {
            Self::Columns(soa) => (idx < soa.count).then(|| soa.pos_at(bytes, idx)).flatten(),
            Self::Packed(p) => p.positions.get(idx).copied(),
        }
    }

    pub(crate) fn allele(
        &self,
        bytes: &[u8],
        allele_idx: u32,
    ) -> Result<Option<TileAllele>, CoreError> {
        let Ok(idx) = usize::try_from(allele_idx) else {
            return Ok(None);
        };
        match self {
            Self::Columns(soa) if idx < soa.count => soa.allele(bytes, idx).map(Some),
            Self::Columns(_) => Ok(None),
            Self::Packed(p) => Ok(p.allele(idx)),
        }
    }

    pub(crate) fn allele_index(&self, bytes: &[u8], uid: &AlleleUid) -> Option<u32> {
        let idx = match self {
            Self::Columns(soa) => soa.index_of(bytes, uid)?,
            Self::Packed(p) => p.index_of(uid)?,
        };
        u32::try_from(idx).ok()
    }

    /// Alleles at positions `start..=end` in ascending position.
    pub(crate) fn alleles_between(
        &self,
        bytes: &[u8],
        start: u32,
        end: u32,
    ) -> Result<Vec<(u32, TileAllele)>, CoreError> {
        let entry = |idx: usize, allele: TileAllele| {
            u32::try_from(idx)
                .map(|idx| (idx, allele))
                .map_err(|_| CoreError::IntegerOverflow {
                    context: "SoA allele index",
                })
        };
        match self {
            Self::Columns(soa) => soa
                .ranks_between(bytes, start, end)?
                .into_iter()
                .map(|idx| entry(idx, soa.allele(bytes, idx)?))
                .collect(),
            Self::Packed(p) => p
                .ranks(start, end)
                .filter_map(|idx| Some((idx, p.allele(idx)?)))
                .map(|(idx, allele)| entry(idx, allele))
                .collect(),
        }
    }
}

impl SoaOffsets {
    fn coord_at<'a>(&self, bytes: &'a [u8], idx: usize) -> Option<&'a [u8; 24]> {
        let idx = if self.uniform_coord { 0 } else { idx };
        read_chunk::<24>(bytes.get(self.coord_start..)?, idx)
    }

    fn pos_at(&self, bytes: &[u8], idx: usize) -> Option<u32> {
        read_le_u32(bytes.get(self.pos_start..)?, idx)
    }

    fn vrs_at<'a>(&self, bytes: &'a [u8], idx: usize) -> Option<&'a [u8; 24]> {
        read_chunk::<24>(bytes.get(self.vrs_start..)?, idx)
    }

    fn skey_at<'a>(&self, bytes: &'a [u8], idx: usize) -> Option<&'a [u8; 16]> {
        read_chunk::<16>(bytes.get(self.skey_start..)?, idx)
    }

    fn pos_perm_at(&self, bytes: &[u8], rank: usize) -> Option<usize> {
        if self.pos_sorted {
            return Some(rank);
        }
        usize::try_from(read_le_u32(bytes.get(self.pos_perm_start..)?, rank)?).ok()
    }

    fn vrs_perm_at(&self, bytes: &[u8], rank: usize) -> Option<usize> {
        if self.vrs_sorted {
            return Some(rank);
        }
        usize::try_from(read_le_u32(bytes.get(self.vrs_perm_start..)?, rank)?).ok()
    }

    fn allele(&self, bytes: &[u8], idx: usize) -> Result<TileAllele, CoreError> {
        let (Some(&coord), Some(pos_0based), Some(&vrs_digest), Some(&anchor_sort_key)) = (
            self.coord_at(bytes, idx),
            self.pos_at(bytes, idx),
            self.vrs_at(bytes, idx),
            self.skey_at(bytes, idx),
        ) else {
            return Err(codec_err("truncated SoA allele column"));
        };
        Ok(TileAllele {
            uid: AlleleUid {
                coord_system: CoordSystemDigest(coord),
                anchor_sort_key,
                vrs_digest,
            },
            pos_0based,
        })
    }

    /// Binary search over the digest order.
    fn index_of(&self, bytes: &[u8], uid: &AlleleUid) -> Option<usize> {
        if self.count == 0
            || (self.uniform_coord && self.coord_at(bytes, 0) != Some(&uid.coord_system.0))
        {
            return None;
        }
        let (mut lo, mut hi) = (0_usize, self.count);
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let cand = self.vrs_perm_at(bytes, mid)?;
            let order = self
                .vrs_at(bytes, cand)?
                .cmp(&uid.vrs_digest)
                .then_with(|| {
                    let key = self.skey_at(bytes, cand);
                    key.map_or(Ordering::Less, |k| k.cmp(&uid.anchor_sort_key))
                })
                .then_with(|| {
                    let coord = self.coord_at(bytes, cand);
                    coord.map_or(Ordering::Less, |c| c.cmp(&uid.coord_system.0))
                });
            match order {
                Ordering::Less => lo = mid + 1,
                Ordering::Greater => hi = mid,
                Ordering::Equal => return Some(cand),
            }
        }
        None
    }

    fn ranks_between(&self, bytes: &[u8], start: u32, end: u32) -> Result<Vec<usize>, CoreError> {
        let at = |rank: usize| -> Result<(usize, u32), CoreError> {
            let idx = self
                .pos_perm_at(bytes, rank)
                .ok_or_else(|| codec_err("corrupt SoA pos_perm"))?;
            let pos = self
                .pos_at(bytes, idx)
                .ok_or_else(|| codec_err("corrupt SoA pos_col"))?;
            Ok((idx, pos))
        };
        let (mut lo, mut hi) = (0_usize, self.count);
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if at(mid)?.1 < start {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        let mut out = Vec::new();
        for rank in lo..self.count {
            let (idx, pos) = at(rank)?;
            if pos > end {
                break;
            }
            out.push(idx);
        }
        Ok(out)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
#[path = "allele_directory_tests.rs"]
mod tests;
