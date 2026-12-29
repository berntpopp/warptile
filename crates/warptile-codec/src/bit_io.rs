//! Little-endian bit streams with Exp-Golomb integers and Golomb-Rice coded subject sets.
//!
//! A set of `k` ids below `universe` costs close to its entropy when the ids are spread evenly,
//! and decodes in a few instructions per id.

use crate::RoaringBitmap as Bitmap;
use warptile_core::CoreError;

use crate::bitmap_from_ids;
use crate::wire_ext::codec_err;

const RICE_BITS: u32 = 4;

/// Appends bits, least significant first.
#[derive(Debug, Default)]
pub struct BitWriter {
    out: Vec<u8>,
    acc: u64,
    filled: u32,
}

impl BitWriter {
    /// Starts a stream.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            out: Vec::new(),
            acc: 0,
            filled: 0,
        }
    }

    /// Appends the low `count <= 32` bits of `value`; higher bits must be zero.
    pub fn bits(&mut self, value: u32, count: u32) {
        debug_assert!(count <= 32 && (count == 32 || value >> count == 0));
        self.acc |= u64::from(value) << self.filled;
        self.filled += count;
        while self.filled >= 8 {
            let [low, ..] = self.acc.to_le_bytes();
            self.out.push(low);
            self.acc >>= 8;
            self.filled -= 8;
        }
    }

    /// Appends one flag.
    pub fn flag(&mut self, value: bool) {
        self.bits(u32::from(value), 1);
    }

    /// Appends `value` in Exp-Golomb code: small values take few bits.
    pub fn exp_golomb(&mut self, value: u32) {
        let v = u64::from(value) + 1;
        let extra = v.ilog2();
        self.bits(0, extra);
        self.flag(true);
        let low = v & ((1_u64 << extra) - 1);
        self.bits(u32::try_from(low).unwrap_or(0), extra);
    }

    /// Appends `gap` in Golomb-Rice code with `rice < 32` plain low bits.
    pub fn rice(&mut self, gap: u32, rice: u32) {
        let mut high = gap >> rice;
        while high >= 32 {
            self.bits(0, 32);
            high -= 32;
        }
        self.bits(0, high);
        self.flag(true);
        self.bits(gap & ((1 << rice) - 1), rice);
    }

    /// Appends `set`, whose ids all lie below `universe`.
    pub fn subject_set(&mut self, set: &Bitmap, universe: u32) {
        let card = u32::try_from(set.cardinality()).unwrap_or(u32::MAX);
        let inverted = card > universe / 2;
        self.flag(inverted);
        let flipped = inverted.then(|| set.flip(0..universe));
        let set = flipped.as_ref().unwrap_or(set);
        let card = u32::try_from(set.cardinality()).unwrap_or(u32::MAX);
        self.exp_golomb(card);
        if card == 0 {
            return;
        }
        let rice = rice_parameter(card, universe);
        self.bits(rice, RICE_BITS);
        let mut next = 0_u32;
        for id in set.iter() {
            self.rice(id - next, rice);
            next = id + 1;
        }
    }

    /// Ends the stream, padding the last byte with zero bits.
    #[must_use]
    pub fn finish(mut self) -> Vec<u8> {
        if self.filled > 0 {
            let [low, ..] = self.acc.to_le_bytes();
            self.out.push(low);
        }
        self.out
    }
}

/// Rice parameter, at most 15, for `card` ids spread evenly below `universe`.
#[must_use]
pub fn rice_parameter(card: u32, universe: u32) -> u32 {
    // log2(mean gap * ln 2), rounded up.
    let mean_ln2 = u64::from(universe - card.min(universe)) * 710 / (u64::from(card.max(1)) << 10);
    let bits = if mean_ln2 == 0 {
        0
    } else {
        mean_ln2.ilog2() + 1
    };
    bits.min((1 << RICE_BITS) - 1)
}

/// Estimated bits that [`BitWriter::subject_set`] needs for `card` ids.
#[must_use]
pub fn subject_set_cost(card: u64, universe: u32) -> u64 {
    let card = card.min(u64::from(universe).saturating_sub(card));
    let small = u32::try_from(card).unwrap_or(u32::MAX);
    if small == 0 {
        return 2;
    }
    let header = 6 + 2 * u64::from(small.ilog2() + 1);
    let rice = rice_parameter(small, universe);
    header + card * u64::from(rice + 1) + (u64::from(universe) >> rice)
}

/// Reads a stream written by [`BitWriter`].
#[derive(Debug, Clone)]
pub struct BitReader<'a> {
    bytes: &'a [u8],
    /// Next byte to load.
    at: usize,
    acc: u64,
    filled: u32,
}

impl<'a> BitReader<'a> {
    /// Starts reading `bytes`.
    #[must_use]
    pub const fn new(bytes: &'a [u8]) -> Self {
        Self {
            bytes,
            at: 0,
            acc: 0,
            filled: 0,
        }
    }

    /// Loads whole bytes until at least 56 bits are buffered or the input ends.
    fn refill(&mut self) {
        let rest = self.bytes.get(self.at..).unwrap_or_default();
        if let Some(word) = rest.first_chunk::<8>() {
            self.acc |= u64::from_le_bytes(*word) << self.filled;
            let taken = (63 - self.filled) >> 3;
            self.at += usize::try_from(taken).unwrap_or(0);
            self.filled += taken * 8;
            return;
        }
        for &byte in rest {
            if self.filled > 56 {
                break;
            }
            self.acc |= u64::from(byte) << self.filled;
            self.filled += 8;
            self.at += 1;
        }
    }

    fn take(&mut self, count: u32) {
        self.acc >>= count;
        self.filled -= count;
    }

    /// Reads `count <= 32` bits.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] at the end of the stream.
    pub fn bits(&mut self, count: u32) -> Result<u32, CoreError> {
        if self.filled < count {
            self.refill();
            if self.filled < count {
                return Err(codec_err("bit stream ends early"));
            }
        }
        let value = self.acc & ((1_u64 << count) - 1);
        self.take(count);
        u32::try_from(value).map_err(|_| codec_err("bit field too wide"))
    }

    /// Reads one flag.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] at the end of the stream.
    pub fn flag(&mut self) -> Result<bool, CoreError> {
        Ok(self.bits(1)? != 0)
    }

    /// Reads zeros up to the next one bit and returns their number, at most `limit`.
    fn unary(&mut self, limit: u32) -> Result<u32, CoreError> {
        let mut zeros = 0_u32;
        loop {
            if self.filled <= 32 {
                self.refill();
            }
            if self.filled == 0 {
                return Err(codec_err("bit stream ends early"));
            }
            let run = self.acc.trailing_zeros().min(self.filled);
            zeros += run;
            if zeros > limit {
                return Err(codec_err("bit stream has an overlong prefix"));
            }
            if run < self.filled {
                self.take(run);
                self.take(1);
                return Ok(zeros);
            }
            self.acc = 0;
            self.filled = 0;
        }
    }

    /// Reads an integer written by [`BitWriter::exp_golomb`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for a truncated or oversized code.
    pub fn exp_golomb(&mut self) -> Result<u32, CoreError> {
        let extra = self.unary(32)?;
        let low = u64::from(self.bits(extra)?);
        u32::try_from((1_u64 << extra) + low - 1).map_err(|_| codec_err("oversized bit code"))
    }

    /// Reads an integer below `limit` written by [`BitWriter::rice`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for a truncated code or a larger integer.
    pub fn rice(&mut self, rice: u32, limit: u32) -> Result<u32, CoreError> {
        let high = u64::from(self.unary(limit >> rice.min(31))?) << rice.min(31);
        let value = high + u64::from(self.bits(rice)?);
        u32::try_from(value)
            .ok()
            .filter(|v| *v < limit)
            .ok_or_else(|| codec_err("bit code out of range"))
    }

    /// Reads a set written by [`BitWriter::subject_set`] for the same `universe`.
    ///
    /// `ids` is scratch space.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for truncated input or ids outside `universe`.
    pub fn subject_set(&mut self, universe: u32, ids: &mut Vec<u32>) -> Result<Bitmap, CoreError> {
        let inverted = self.subject_ids(universe, ids)?;
        let set = bitmap_from_ids(ids);
        Ok(if inverted { set.flip(0..universe) } else { set })
    }

    /// Reads what [`Self::subject_set`] does as ascending `ids`. If the result is `true`, the set
    /// holds all others below `universe`.
    pub(crate) fn subject_ids(
        &mut self,
        universe: u32,
        ids: &mut Vec<u32>,
    ) -> Result<bool, CoreError> {
        let inverted = self.flag()?;
        let card = self.exp_golomb()?;
        if card > universe {
            return Err(codec_err("subject set larger than its universe"));
        }
        ids.clear();
        if card > 0 {
            let rice = self.bits(RICE_BITS)?;
            let mut next = 0_u32;
            for _ in 0..card {
                let id = next.saturating_add(self.rice(rice, universe)?);
                if id >= universe {
                    return Err(codec_err("subject id outside the set universe"));
                }
                ids.push(id);
                next = id + 1;
            }
        }
        Ok(inverted)
    }

    /// Checks that only zero padding of less than a byte is left.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for trailing data.
    pub fn finish(mut self) -> Result<(), CoreError> {
        self.refill();
        let loaded_all = self.at >= self.bytes.len();
        let mask = (1_u64 << self.filled.min(63)) - 1;
        if !loaded_all || self.filled >= 8 || self.acc & mask != 0 {
            return Err(codec_err("trailing data after bit stream"));
        }
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn integers_and_flags_round_trip() {
        let values = [0, 1, 2, 7, 8, 65_535, 65_536, u32::MAX - 1, u32::MAX];
        let mut w = BitWriter::new();
        for v in values {
            w.exp_golomb(v);
            w.flag(v % 2 == 1);
            w.bits(v & 0x7F, 7);
            w.bits(v, 32);
        }
        let bytes = w.finish();
        let mut r = BitReader::new(&bytes);
        for v in values {
            assert_eq!(r.exp_golomb().unwrap(), v);
            assert_eq!(r.flag().unwrap(), v % 2 == 1);
            assert_eq!(r.bits(7).unwrap(), v & 0x7F);
            assert_eq!(r.bits(32).unwrap(), v);
        }
        r.finish().unwrap();
    }

    fn check(sets: &[Bitmap], universe: u32) -> usize {
        let mut w = BitWriter::new();
        for s in sets {
            w.subject_set(s, universe);
        }
        let bytes = w.finish();
        let mut r = BitReader::new(&bytes);
        let mut ids = Vec::new();
        for s in sets {
            assert_eq!(&r.subject_set(universe, &mut ids).unwrap(), s);
        }
        r.finish().unwrap();
        for cut in 0..bytes.len().min(40) {
            let mut r = BitReader::new(&bytes[..cut]);
            let mut good = 0;
            while good < sets.len() && r.subject_set(universe, &mut ids).is_ok() {
                good += 1;
            }
            assert!(good < sets.len() || r.finish().is_err() || cut == bytes.len());
        }
        bytes.len()
    }

    #[test]
    fn sets_round_trip_at_every_density() {
        for universe in [1_u32, 2, 63, 2_504, 65_536] {
            let mut sets = vec![
                Bitmap::new(),
                Bitmap::from_range(0..universe),
                Bitmap::of(&[0]),
                Bitmap::of(&[universe - 1]),
                Bitmap::from_range(universe / 2..universe),
                Bitmap::from_range(universe - 1 - (universe - 1) / 3..universe),
            ];
            for step in [2_u32, 3, 17, 400] {
                sets.push((0..universe).step_by(step as usize).collect());
            }
            check(&sets, universe);
        }
    }

    #[test]
    fn evenly_spread_sets_cost_close_to_their_entropy() {
        let mut state = 7_u64;
        let mut random = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            u32::try_from(state >> 40).unwrap()
        };
        for k in [1_u32, 10, 100, 600] {
            let set: Bitmap = (0..k).map(|_| random() % 2_504).collect();
            let card = u32::try_from(set.cardinality()).unwrap();
            let p = f64::from(card) / 2_504.0;
            let entropy = -2_504.0 * (p * p.log2() + (1.0 - p) * (1.0 - p).log2());
            let sets = vec![set; 8];
            let bits = f64::from(u32::try_from(check(&sets, 2_504)).unwrap());
            assert!(
                bits < entropy * 1.06 + 22.0,
                "{k}: {bits} against {entropy}"
            );
        }
    }
}
