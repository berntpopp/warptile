//! Deterministic byte-mutation helper shared by the decoder robustness tests of several crates
//! (included with `#[path]`).
//!
//! The same mutations run on every machine. A failure prints the iteration, so it can be
//! reproduced by rerunning the test.

/// Mutations per seed file. Large enough to hit every branch of the small seeds, small enough to
/// keep each test within a few seconds in a debug build.
pub const ROUNDS: u32 = 1500;

struct XorShift(u64);

impl XorShift {
    fn below(&mut self, bound: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        usize::try_from(self.0 % u64::try_from(bound.max(1)).unwrap()).unwrap()
    }

    fn byte(&mut self) -> u8 {
        u8::try_from(self.below(256)).unwrap()
    }
}

fn mutate(seed: &[u8], rng: &mut XorShift) -> Vec<u8> {
    let mut out = seed.to_vec();
    for _ in 0..=rng.below(3) {
        if out.is_empty() {
            break;
        }
        let at = rng.below(out.len());
        match rng.below(7) {
            0 => out[at] ^= 1 << rng.below(8),
            1 => out[at] = rng.byte(),
            2 => out[at] = [0, 1, 0x7F, 0x80, 0xFF][rng.below(5)],
            3 => out.truncate(at),
            4 => out.insert(at, rng.byte()),
            5 => {
                // A maximal varint or a huge fixed-width length.
                for (dst, src) in out[at..].iter_mut().zip([0xFF, 0xFF, 0xFF, 0xFF, 0x0F]) {
                    *dst = src;
                }
            }
            _ => {
                let end = (at + 1 + rng.below(16)).min(out.len());
                let chunk = out[at..end].to_vec();
                let to = rng.below(out.len());
                for (dst, src) in out[to..].iter_mut().zip(chunk) {
                    *dst = src;
                }
            }
        }
    }
    out
}

/// Feeds the intact seed and [`ROUNDS`] mutations of it to `decode`, which must return normally.
///
/// `repair` runs after each mutation, typically to fix checksums so that the mutation reaches the
/// decoder behind them. `decode` returns whether the input was accepted.
pub fn check_never_panics(
    name: &str,
    seed: &[u8],
    repair: impl Fn(&mut Vec<u8>),
    decode: impl Fn(&[u8]) -> bool,
) {
    assert!(decode(seed), "{name}: the unmodified seed must decode");
    let mut rng = XorShift(0x9E37_79B9_7F4A_7C15);
    for round in 0..ROUNDS {
        let mut input = mutate(seed, &mut rng);
        repair(&mut input);
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| decode(&input)));
        assert!(
            outcome.is_ok(),
            "{name}: decoder panicked in round {round} on {input:02x?}"
        );
    }
}

/// CRC32 as used by every Warptile wire format.
pub fn crc32(bytes: &[u8]) -> u32 {
    let mut writer = warptile_core::wire::WireWriter::new();
    writer.write_raw(bytes);
    writer.crc32()
}

/// `repair` for formats without a checksum.
#[allow(dead_code)]
pub fn no_repair(_: &mut Vec<u8>) {}

/// `repair` for formats ending in a CRC32 over everything before it.
#[allow(dead_code)]
pub fn fix_trailing_crc(bytes: &mut Vec<u8>) {
    if let Some(body) = bytes.len().checked_sub(4) {
        let crc = crc32(&bytes[..body]).to_le_bytes();
        bytes[body..].copy_from_slice(&crc);
    }
}
