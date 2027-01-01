//! Round-trip, validation, and property tests for every `warptile-codec` codec.
//!
//! The posting planes and the Complement-BSI live in the `codec_roundtrip/` submodules.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

#[path = "codec_roundtrip/bsi.rs"]
mod bsi;
#[path = "codec_roundtrip/perf_v2.rs"]
mod perf_v2;
#[path = "codec_roundtrip/planes.rs"]
mod planes;

/// Deterministic xorshift64* generator shared by the test modules.
pub struct Lcg(u64);

impl Lcg {
    #[must_use]
    pub fn new(seed: u64) -> Self {
        Self(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1)
    }

    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    pub fn below(&mut self, n: u64) -> u64 {
        if n == 0 { 0 } else { self.next_u64() % n }
    }

    pub fn chance(&mut self, numerator: u64, denominator: u64) -> bool {
        self.below(denominator) < numerator
    }
}
