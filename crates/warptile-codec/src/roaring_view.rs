//! Pure-Rust zero-copy [`RoaringStripeView`] for single-stripe (`0..=65,535`) Portable Roaring
//! bitmaps.
//!
//! Eliminates `croaring` C-heap allocations and FFI crossings on hot `.wtl` read paths while
//! preserving 100% wire parity with the Roaring Format Specification (Portable).

use warptile_core::CoreError;

/// Canonical 8-byte Portable Roaring encoding of an empty bitmap.
pub const EMPTY_PORTABLE_ROARING: [u8; 8] = [0x3a, 0x30, 0, 0, 0, 0, 0, 0];

/// Portable Roaring cookie for bitmaps without run containers.
const SERIAL_COOKIE_NO_RUN: u32 = 12_346;
/// Portable Roaring cookie (low 16 bits) for bitmaps with a run-container bitset.
const SERIAL_COOKIE_RUN: u32 = 12_347;
/// Maximum cardinality of an Array container; larger containers are 8-KiB Bitmaps.
const MAX_ARRAY_CARD: u32 = 4_096;
/// Exact byte length of a Roaring Bitmap container (`1024 * 8`).
pub const ROARING_BITMAP_BYTES: usize = 8_192;
/// Number of `u64` words covering one `65,536`-subject stripe.
pub const STRIPE_WORD_COUNT: usize = 1_024;

#[inline]
fn read_u16_le(bytes: &[u8], off: usize) -> Option<u16> {
    let slice = bytes.get(off..off.checked_add(2)?)?;
    Some(u16::from_le_bytes(slice.try_into().ok()?))
}

#[inline]
fn read_u32_le(bytes: &[u8], off: usize) -> Option<u32> {
    let slice = bytes.get(off..off.checked_add(4)?)?;
    Some(u32::from_le_bytes(slice.try_into().ok()?))
}

fn codec_err(msg: impl Into<String>) -> CoreError {
    CoreError::Codec(msg.into())
}

#[derive(Clone, Copy)]
enum BitOp {
    Set,
    Clear,
    Xor,
}

#[inline]
fn apply_word(dst: &mut u64, mask: u64, op: BitOp) {
    match op {
        BitOp::Set => *dst |= mask,
        BitOp::Clear => *dst &= !mask,
        BitOp::Xor => *dst ^= mask,
    }
}

#[inline]
fn apply_bit(out: &mut [u64], id: u16, op: BitOp) {
    let word = usize::from(id >> 6);
    if let Some(dst) = out.get_mut(word) {
        apply_word(dst, 1_u64 << (id & 63), op);
    }
}

/// Applies `[start, end]` (inclusive, `start <= end`) across `out` at word granularity.
fn apply_run(out: &mut [u64], start: u16, end: u16, op: BitOp) {
    if out.is_empty() {
        return;
    }
    let w_start = usize::from(start >> 6);
    if w_start >= out.len() {
        return;
    }
    let w_end = usize::from(end >> 6);
    let lo_mask = u64::MAX << (start & 63);
    let hi_mask = u64::MAX >> (63 - (end & 63));
    if w_start == w_end {
        if let Some(dst) = out.get_mut(w_start) {
            apply_word(dst, lo_mask & hi_mask, op);
        }
        return;
    }
    if let Some(dst) = out.get_mut(w_start) {
        apply_word(dst, lo_mask, op);
    }
    let mid_end = w_end.min(out.len());
    if let Some(mid) = out.get_mut(w_start.saturating_add(1)..mid_end) {
        match op {
            BitOp::Set => mid.fill(u64::MAX),
            BitOp::Clear => mid.fill(0),
            BitOp::Xor => {
                for w in mid {
                    *w = !*w;
                }
            }
        }
    }
    if let Some(dst) = out.get_mut(w_end) {
        apply_word(dst, hi_mask, op);
    }
}

/// Zero-copy borrowed view of a single-stripe (`0..=65,535`) Portable Roaring bitmap.
///
/// Borrows directly from `.wtl` wire slices with zero heap allocation and zero C FFI calls.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RoaringStripeView<'a> {
    /// Empty bitmap (`cardinality == 0`).
    Empty,
    /// Sorted unique little-endian `u16` values (`1..=4096` elements).
    Array {
        /// Raw little-endian `u16` bytes (`len == 2 * cardinality`).
        bytes: &'a [u8],
        /// Exact element count.
        cardinality: u32,
    },
    /// Dense 8-KiB little-endian bitplane (`4097..=65536` elements).
    Bitmap {
        /// Borrowed 8-KiB container bytes (`1024 x u64` little-endian).
        bytes: &'a [u8; ROARING_BITMAP_BYTES],
        /// Exact element count from the container header.
        cardinality: u32,
    },
    /// Sorted disjoint `(start_le: u16, len_minus_1_le: u16)` run pairs.
    Run {
        /// Raw little-endian `(u16, u16)` run bytes (`len == 4 * num_runs`).
        bytes: &'a [u8],
        /// Number of runs (`>= 1`).
        num_runs: u16,
        /// Exact element count across all runs.
        cardinality: u32,
    },
}

impl<'a> RoaringStripeView<'a> {
    /// Parses an exact Portable Roaring slice restricted to a single stripe (`0..=65,535`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `bytes` is truncated, has trailing bytes, is malformed,
    /// or contains values `>= 65,536`.
    pub fn parse(bytes: &'a [u8]) -> Result<Self, CoreError> {
        let cookie =
            read_u32_le(bytes, 0).ok_or_else(|| codec_err("invalid portable Roaring bitmap"))?;
        if cookie == SERIAL_COOKIE_NO_RUN {
            return Self::parse_no_run(bytes);
        }
        if (cookie & 0xFFFF) == SERIAL_COOKIE_RUN {
            return Self::parse_with_run(bytes, cookie);
        }
        Err(codec_err("invalid portable Roaring bitmap"))
    }

    fn parse_no_run(bytes: &'a [u8]) -> Result<Self, CoreError> {
        let size =
            read_u32_le(bytes, 4).ok_or_else(|| codec_err("invalid portable Roaring bitmap"))?;
        if size == 0 {
            if bytes.len() != 8 {
                return Err(codec_err("portable Roaring bitmap length mismatch"));
            }
            return Ok(Self::Empty);
        }
        if size > 1 {
            return Err(codec_err(
                "portable Roaring bitmap exceeds stripe width (multiple containers)",
            ));
        }
        let key =
            read_u16_le(bytes, 8).ok_or_else(|| codec_err("invalid portable Roaring bitmap"))?;
        let card_m1 =
            read_u16_le(bytes, 10).ok_or_else(|| codec_err("invalid portable Roaring bitmap"))?;
        let offset =
            read_u32_le(bytes, 12).ok_or_else(|| codec_err("invalid portable Roaring bitmap"))?;
        if key != 0 {
            return Err(codec_err("portable Roaring subject exceeds stripe width"));
        }
        if offset != 16 {
            return Err(codec_err("invalid portable Roaring container offset"));
        }
        let body = bytes
            .get(16..)
            .ok_or_else(|| codec_err("invalid portable Roaring bitmap"))?;
        Self::parse_non_run_body(body, u32::from(card_m1) + 1)
    }

    fn parse_with_run(bytes: &'a [u8], cookie: u32) -> Result<Self, CoreError> {
        let size = (cookie >> 16) + 1;
        if size > 1 {
            return Err(codec_err(
                "portable Roaring bitmap exceeds stripe width (multiple containers)",
            ));
        }
        let run_bitset = *bytes
            .get(4)
            .ok_or_else(|| codec_err("invalid portable Roaring bitmap"))?;
        let key =
            read_u16_le(bytes, 5).ok_or_else(|| codec_err("invalid portable Roaring bitmap"))?;
        let card_m1 =
            read_u16_le(bytes, 7).ok_or_else(|| codec_err("invalid portable Roaring bitmap"))?;
        if key != 0 {
            return Err(codec_err("portable Roaring subject exceeds stripe width"));
        }
        let cardinality = u32::from(card_m1) + 1;
        // Per Roaring Portable Spec: when SERIAL_COOKIE is set and container count < 4,
        // the offset header is omitted and container data starts immediately at byte 9.
        let body = bytes
            .get(9..)
            .ok_or_else(|| codec_err("invalid portable Roaring bitmap"))?;
        if run_bitset & 1 != 0 {
            Self::parse_run_body(body, cardinality)
        } else {
            Self::parse_non_run_body(body, cardinality)
        }
    }

    fn parse_non_run_body(body: &'a [u8], cardinality: u32) -> Result<Self, CoreError> {
        if cardinality <= MAX_ARRAY_CARD {
            let expected = usize::try_from(cardinality)
                .ok()
                .and_then(|c| c.checked_mul(2))
                .ok_or_else(|| codec_err("portable Roaring array length overflow"))?;
            if body.len() != expected {
                return Err(codec_err("portable Roaring bitmap length mismatch"));
            }
            let mut prev: Option<u16> = None;
            for chunk in body.as_chunks::<2>().0 {
                let val = u16::from_le_bytes(*chunk);
                if prev.is_some_and(|p| val <= p) {
                    return Err(codec_err(
                        "portable Roaring array container is unsorted or has duplicates",
                    ));
                }
                prev = Some(val);
            }
            Ok(Self::Array {
                bytes: body,
                cardinality,
            })
        } else {
            let arr: &'a [u8; ROARING_BITMAP_BYTES] = body
                .try_into()
                .map_err(|_| codec_err("portable Roaring bitmap length mismatch"))?;
            let mut actual = 0_u32;
            for chunk in arr.as_chunks::<8>().0 {
                actual = actual.saturating_add(u64::from_le_bytes(*chunk).count_ones());
            }
            if actual != cardinality {
                return Err(codec_err("portable Roaring bitmap cardinality mismatch"));
            }
            Ok(Self::Bitmap {
                bytes: arr,
                cardinality,
            })
        }
    }

    fn parse_run_body(body: &'a [u8], cardinality: u32) -> Result<Self, CoreError> {
        let num_runs =
            read_u16_le(body, 0).ok_or_else(|| codec_err("invalid portable Roaring run header"))?;
        if num_runs == 0 {
            return Err(codec_err("empty portable Roaring run container"));
        }
        let run_bytes = body
            .get(2..)
            .ok_or_else(|| codec_err("invalid portable Roaring run body"))?;
        let expected = usize::from(num_runs) * 4;
        if run_bytes.len() != expected {
            return Err(codec_err("portable Roaring bitmap length mismatch"));
        }
        let mut total = 0_u32;
        let mut prev_end: Option<u32> = None;
        for chunk in run_bytes.as_chunks::<4>().0 {
            let start = u16::from_le_bytes([chunk[0], chunk[1]]);
            let len_m1 = u16::from_le_bytes([chunk[2], chunk[3]]);
            let start32 = u32::from(start);
            let end32 = start32 + u32::from(len_m1);
            if end32 > u32::from(u16::MAX) {
                return Err(codec_err("portable Roaring run overflows u16"));
            }
            if prev_end.is_some_and(|pe| start32 <= pe) {
                return Err(codec_err("portable Roaring runs overlap or unsorted"));
            }
            total = total.saturating_add(u32::from(len_m1) + 1);
            prev_end = Some(end32);
        }
        if total != cardinality {
            return Err(codec_err("portable Roaring run cardinality mismatch"));
        }
        Ok(Self::Run {
            bytes: run_bytes,
            num_runs,
            cardinality,
        })
    }

    /// Returns `true` when the bitmap contains zero elements.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        matches!(self, Self::Empty)
    }

    /// Number of elements in the bitmap (`0..=65,536`).
    #[must_use]
    pub const fn cardinality(&self) -> u32 {
        match self {
            Self::Empty => 0,
            Self::Array { cardinality, .. }
            | Self::Bitmap { cardinality, .. }
            | Self::Run { cardinality, .. } => *cardinality,
        }
    }

    /// Returns `true` if `id` is a member of the bitmap, without allocating or crossing FFI.
    #[must_use]
    pub fn contains(&self, id: u16) -> bool {
        match *self {
            Self::Empty => false,
            Self::Bitmap { bytes, .. } => {
                let byte = bytes.get(usize::from(id >> 3)).copied().unwrap_or(0);
                (byte >> (id & 7)) & 1 != 0
            }
            Self::Array { bytes, .. } => {
                let chunks = bytes.as_chunks::<2>().0;
                chunks
                    .binary_search_by_key(&id, |c| u16::from_le_bytes(*c))
                    .is_ok()
            }
            Self::Run { bytes, .. } => {
                let runs = bytes.as_chunks::<4>().0;
                let idx = runs.partition_point(|c| {
                    let start = u16::from_le_bytes([c[0], c[1]]);
                    let len_m1 = u16::from_le_bytes([c[2], c[3]]);
                    start.saturating_add(len_m1) < id
                });
                runs.get(idx).is_some_and(|c| {
                    let start = u16::from_le_bytes([c[0], c[1]]);
                    let len_m1 = u16::from_le_bytes([c[2], c[3]]);
                    id >= start && id <= start.saturating_add(len_m1)
                })
            }
        }
    }

    /// Smallest element in the bitmap, if non-empty.
    #[must_use]
    pub fn minimum(&self) -> Option<u16> {
        match *self {
            Self::Empty => None,
            Self::Array { bytes, .. } | Self::Run { bytes, .. } => read_u16_le(bytes, 0),
            Self::Bitmap { bytes, .. } => {
                for (w_idx, chunk) in bytes.as_chunks::<8>().0.iter().enumerate() {
                    let word = u64::from_le_bytes(*chunk);
                    if word != 0 {
                        let bit = word.trailing_zeros();
                        let val = u32::try_from(w_idx)
                            .ok()?
                            .saturating_mul(64)
                            .saturating_add(bit);
                        return u16::try_from(val).ok();
                    }
                }
                None
            }
        }
    }

    /// Largest element in the bitmap, if non-empty.
    #[must_use]
    pub fn maximum(&self) -> Option<u16> {
        match *self {
            Self::Empty => None,
            Self::Array { bytes, .. } => {
                let last = bytes.len().checked_sub(2)?;
                read_u16_le(bytes, last)
            }
            Self::Run { bytes, .. } => {
                let last = bytes.len().checked_sub(4)?;
                let start = read_u16_le(bytes, last)?;
                let len_m1 = read_u16_le(bytes, last.checked_add(2)?)?;
                start.checked_add(len_m1)
            }
            Self::Bitmap { bytes, .. } => {
                for (w_idx, chunk) in bytes.as_chunks::<8>().0.iter().enumerate().rev() {
                    let word = u64::from_le_bytes(*chunk);
                    if word != 0 {
                        let bit = 63_u32.saturating_sub(word.leading_zeros());
                        let val = u32::try_from(w_idx)
                            .ok()?
                            .saturating_mul(64)
                            .saturating_add(bit);
                        return u16::try_from(val).ok();
                    }
                }
                None
            }
        }
    }

    /// Overwrites `out` with the bitset representation of `self`.
    pub fn fill_words(&self, out: &mut [u64]) {
        match *self {
            Self::Empty => out.fill(0),
            Self::Bitmap { bytes, .. } => {
                let words = bytes.as_chunks::<8>().0;
                let n = out.len().min(words.len());
                if let (Some(dst), Some(src)) = (out.get_mut(..n), words.get(..n)) {
                    for (d, s) in dst.iter_mut().zip(src) {
                        *d = u64::from_le_bytes(*s);
                    }
                }
                if let Some(tail) = out.get_mut(n..) {
                    tail.fill(0);
                }
            }
            Self::Array { bytes, .. } => {
                out.fill(0);
                for chunk in bytes.as_chunks::<2>().0 {
                    apply_bit(out, u16::from_le_bytes(*chunk), BitOp::Set);
                }
            }
            Self::Run { bytes, .. } => {
                out.fill(0);
                for chunk in bytes.as_chunks::<4>().0 {
                    let start = u16::from_le_bytes([chunk[0], chunk[1]]);
                    let len_m1 = u16::from_le_bytes([chunk[2], chunk[3]]);
                    apply_run(out, start, start.saturating_add(len_m1), BitOp::Set);
                }
            }
        }
    }

    /// Computes `out[w] = active[w] & !self[w]` in a single pass with zero temporary buffers.
    pub fn fill_complement_words(&self, active: &[u64], out: &mut [u64]) {
        let n = out.len().min(active.len());
        match *self {
            Self::Empty => {
                if let (Some(dst), Some(src)) = (out.get_mut(..n), active.get(..n)) {
                    dst.copy_from_slice(src);
                }
                if let Some(tail) = out.get_mut(n..) {
                    tail.fill(0);
                }
            }
            Self::Bitmap { bytes, .. } => {
                let words = bytes.as_chunks::<8>().0;
                let m = n.min(words.len());
                if let (Some(dst), Some(act), Some(src)) =
                    (out.get_mut(..m), active.get(..m), words.get(..m))
                {
                    for ((d, &a), s) in dst.iter_mut().zip(act).zip(src) {
                        *d = a & !u64::from_le_bytes(*s);
                    }
                }
                if let (Some(dst), Some(act)) = (out.get_mut(m..n), active.get(m..n)) {
                    dst.copy_from_slice(act);
                }
                if let Some(tail) = out.get_mut(n..) {
                    tail.fill(0);
                }
            }
            Self::Array { .. } | Self::Run { .. } => {
                if let (Some(dst), Some(src)) = (out.get_mut(..n), active.get(..n)) {
                    dst.copy_from_slice(src);
                }
                if let Some(tail) = out.get_mut(n..) {
                    tail.fill(0);
                }
                self.clear_from_words(out);
            }
        }
    }

    /// Unions `self` into `out` in place (`out |= self`).
    pub fn or_into_words(&self, out: &mut [u64]) {
        self.apply_words(out, BitOp::Set);
    }

    /// Clears all members of `self` from `out` in place (`out &= !self`).
    pub fn clear_from_words(&self, out: &mut [u64]) {
        self.apply_words(out, BitOp::Clear);
    }

    /// Toggles all members of `self` in `out` in place (`out ^= self`).
    pub fn xor_into_words(&self, out: &mut [u64]) {
        self.apply_words(out, BitOp::Xor);
    }

    fn apply_words(&self, out: &mut [u64], op: BitOp) {
        match *self {
            Self::Empty => {}
            Self::Bitmap { bytes, .. } => {
                for (dst, chunk) in out.iter_mut().zip(bytes.as_chunks::<8>().0) {
                    apply_word(dst, u64::from_le_bytes(*chunk), op);
                }
            }
            Self::Array { bytes, .. } => {
                for chunk in bytes.as_chunks::<2>().0 {
                    apply_bit(out, u16::from_le_bytes(*chunk), op);
                }
            }
            Self::Run { bytes, .. } => {
                for chunk in bytes.as_chunks::<4>().0 {
                    let start = u16::from_le_bytes([chunk[0], chunk[1]]);
                    let len_m1 = u16::from_le_bytes([chunk[2], chunk[3]]);
                    apply_run(out, start, start.saturating_add(len_m1), op);
                }
            }
        }
    }

    /// Invokes `f` for every member in strictly ascending order.
    pub fn for_each_id(&self, mut f: impl FnMut(u16)) {
        match *self {
            Self::Empty => {}
            Self::Array { bytes, .. } => {
                for chunk in bytes.as_chunks::<2>().0 {
                    f(u16::from_le_bytes(*chunk));
                }
            }
            Self::Run { bytes, .. } => {
                for chunk in bytes.as_chunks::<4>().0 {
                    let start = u16::from_le_bytes([chunk[0], chunk[1]]);
                    let len_m1 = u16::from_le_bytes([chunk[2], chunk[3]]);
                    for v in start..=start.saturating_add(len_m1) {
                        f(v);
                    }
                }
            }
            Self::Bitmap { bytes, .. } => {
                for (w_idx, chunk) in bytes.as_chunks::<8>().0.iter().enumerate() {
                    let mut word = u64::from_le_bytes(*chunk);
                    let base = u32::try_from(w_idx).unwrap_or(0).saturating_mul(64);
                    while word != 0 {
                        let bit = word.trailing_zeros();
                        word &= word.wrapping_sub(1);
                        if let Ok(id) = u16::try_from(base.saturating_add(bit)) {
                            f(id);
                        }
                    }
                }
            }
        }
    }

    /// Computes `popcnt(self & mask)` without allocating or calling into `croaring`.
    #[must_use]
    pub fn and_cardinality_words(&self, mask: &[u64]) -> u64 {
        match *self {
            Self::Empty => 0,
            Self::Array { bytes, .. } => {
                let mut total = 0_u64;
                for chunk in bytes.as_chunks::<2>().0 {
                    let id = u16::from_le_bytes(*chunk);
                    if let Some(&w) = mask.get(usize::from(id >> 6)) {
                        total += (w >> (id & 63)) & 1;
                    }
                }
                total
            }
            Self::Bitmap { bytes, .. } => {
                let mut total = 0_u64;
                for (&m, chunk) in mask.iter().zip(bytes.as_chunks::<8>().0) {
                    total += u64::from((m & u64::from_le_bytes(*chunk)).count_ones());
                }
                total
            }
            Self::Run { bytes, .. } => {
                let mut total = 0_u64;
                for chunk in bytes.as_chunks::<4>().0 {
                    let start = u16::from_le_bytes([chunk[0], chunk[1]]);
                    let len_m1 = u16::from_le_bytes([chunk[2], chunk[3]]);
                    total += run_and_popcnt(mask, start, start.saturating_add(len_m1));
                }
                total
            }
        }
    }

    /// Materializes `self` as a boxed `u64` word slice of length `word_len` (clamped to `1024`).
    #[must_use]
    pub fn to_words(&self, word_len: usize) -> Box<[u64]> {
        let len = word_len.min(STRIPE_WORD_COUNT);
        let mut out = vec![0_u64; len].into_boxed_slice();
        self.fill_words(&mut out);
        out
    }
}

fn run_and_popcnt(mask: &[u64], start: u16, end: u16) -> u64 {
    let w_start = usize::from(start >> 6);
    if w_start >= mask.len() {
        return 0;
    }
    let w_end = usize::from(end >> 6);
    let lo_mask = u64::MAX << (start & 63);
    let hi_mask = u64::MAX >> (63 - (end & 63));
    if w_start == w_end {
        return mask
            .get(w_start)
            .map_or(0, |&w| u64::from((w & lo_mask & hi_mask).count_ones()));
    }
    let mut total = mask
        .get(w_start)
        .map_or(0, |&w| u64::from((w & lo_mask).count_ones()));
    let mid_end = w_end.min(mask.len());
    if let Some(mid) = mask.get(w_start.saturating_add(1)..mid_end) {
        for &w in mid {
            total += u64::from(w.count_ones());
        }
    }
    if let Some(&w) = mask.get(w_end) {
        total += u64::from((w & hi_mask).count_ones());
    }
    total
}
