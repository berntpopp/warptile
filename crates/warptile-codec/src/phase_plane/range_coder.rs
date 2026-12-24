//! Adaptive binary range coder (the carry-propagating byte coder known from `LZMA`).

use warptile_core::CoreError;

use crate::wire_ext::codec_err;

const PROB_BITS: u32 = 12;
const ADAPT_SHIFT: u16 = 5;
const TOP: u32 = 1 << 24;

/// Adaptive probability that the next bit is zero.
#[derive(Debug, Clone, Copy)]
pub(super) struct Prob(u16);

impl Prob {
    pub(super) const EVEN: Self = Self(1 << (PROB_BITS - 1));

    fn bound(self, range: u32) -> u32 {
        (range >> PROB_BITS) * u32::from(self.0)
    }

    const fn update(&mut self, bit: bool) {
        if bit {
            self.0 -= self.0 >> ADAPT_SHIFT;
        } else {
            self.0 += ((1 << PROB_BITS) - self.0) >> ADAPT_SHIFT;
        }
    }
}

pub(super) struct Encoder {
    low: u64,
    range: u32,
    /// Last byte that a carry can still change, followed by `pending` bytes of `0xFF`.
    cache: u8,
    pending: u64,
    started: bool,
    out: Vec<u8>,
}

impl Encoder {
    pub(super) const fn new() -> Self {
        Self {
            low: 0,
            range: u32::MAX,
            cache: 0,
            pending: 0,
            started: false,
            out: Vec::new(),
        }
    }

    pub(super) fn encode(&mut self, prob: &mut Prob, bit: bool) {
        let bound = prob.bound(self.range);
        if bit {
            self.low += u64::from(bound);
            self.range -= bound;
        } else {
            self.range = bound;
        }
        prob.update(bit);
        while self.range < TOP {
            self.range <<= 8;
            self.shift_low();
        }
    }

    fn shift_low(&mut self) {
        let [_, _, _, carry, top, ..] = self.low.to_be_bytes();
        if carry != 0 || top != 0xFF {
            if self.started {
                self.out.push(self.cache.wrapping_add(carry));
            }
            for _ in 0..self.pending {
                self.out.push(0xFF_u8.wrapping_add(carry));
            }
            self.pending = 0;
            self.started = true;
            self.cache = top;
        } else {
            self.pending += 1;
        }
        self.low = (self.low & 0x00FF_FFFF) << 8;
    }

    /// Trailing zero bytes are left out; [`Decoder`] reads zeros past the end.
    pub(super) fn finish(mut self) -> Vec<u8> {
        for _ in 0..5 {
            self.shift_low();
        }
        while self.out.last() == Some(&0) {
            self.out.pop();
        }
        self.out
    }
}

pub(super) struct Decoder<'a> {
    code: u32,
    range: u32,
    bytes: std::slice::Iter<'a, u8>,
    /// Bytes read past the end.
    missing: u32,
}

impl<'a> Decoder<'a> {
    pub(super) fn new(bytes: &'a [u8]) -> Self {
        let mut out = Self {
            code: 0,
            range: u32::MAX,
            bytes: bytes.iter(),
            missing: 0,
        };
        for _ in 0..4 {
            out.pull();
        }
        out
    }

    fn pull(&mut self) {
        let byte = self.bytes.next().copied().unwrap_or_else(|| {
            self.missing += 1;
            0
        });
        self.code = (self.code << 8) | u32::from(byte);
    }

    pub(super) fn decode(&mut self, prob: &mut Prob) -> bool {
        let bound = prob.bound(self.range);
        let bit = self.code >= bound;
        if bit {
            self.code -= bound;
            self.range -= bound;
        } else {
            self.range = bound;
        }
        prob.update(bit);
        while self.range < TOP {
            self.range <<= 8;
            self.pull();
        }
        bit
    }

    /// Checks that the input ended where the encoder stopped.
    pub(super) fn finish(&self) -> Result<(), CoreError> {
        if self.bytes.len() > 4 {
            return Err(codec_err("trailing bytes after haplotype order bits"));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;

    #[test]
    fn skewed_and_random_bits_round_trip() {
        for (count, skew) in [
            (0_u32, 2_u32),
            (1, 2),
            (50_000, 2),
            (50_000, 500),
            (300_000, 60_000),
        ] {
            let mut state = 7_u32;
            let bits: Vec<bool> = (0..count)
                .map(|_| {
                    state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    (state >> 8).is_multiple_of(skew)
                })
                .collect();
            let mut enc = Encoder::new();
            let mut probs = [Prob::EVEN; 2];
            for (i, &bit) in bits.iter().enumerate() {
                enc.encode(&mut probs[i % 2], bit);
            }
            let bytes = enc.finish();
            if skew > 100 {
                assert!(bytes.len() < bits.len() / 100, "{} bytes", bytes.len());
            }
            let mut dec = Decoder::new(&bytes);
            let mut probs = [Prob::EVEN; 2];
            for (i, &bit) in bits.iter().enumerate() {
                assert_eq!(dec.decode(&mut probs[i % 2]), bit, "bit {i} of {count}");
            }
            dec.finish().unwrap();
        }
    }
}
