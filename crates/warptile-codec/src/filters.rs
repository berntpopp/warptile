//! Byte-shuffle and IEEE-754 `BitRound` pre-compression filters.
//!
//! * [`byte_shuffle`] / [`byte_unshuffle`]: lossless lane transposition for fixed-width
//!   little-endian arrays (`u16`, `u32`, `f32`, `[u8; 3]`, etc.), grouping correlated high-order
//!   bytes together before Zstd or LZ compression.
//! * [`bitround_f32`] / [`bitround_f32_slice`]: controlled IEEE-754 mantissa rounding to
//!   `keep_bits` significant mantissa bits using round-to-nearest-even, preserving `NaN`, `±Inf`,
//!   sign bits, and `±0.0`.

use warptile_core::CoreError;

use crate::wire_ext::codec_err;

/// Transposes a contiguous array of `elem_size`-byte elements into `elem_size` separate byte
/// lanes (lane `0` holds byte `0` of every element, lane `1` holds byte `1`, etc.).
///
/// # Errors
/// Returns [`CoreError::Codec`] if `elem_size == 0` or `src.len()` is not a multiple of
/// `elem_size`.
pub fn byte_shuffle(src: &[u8], elem_size: usize) -> Result<Vec<u8>, CoreError> {
    if elem_size == 0 {
        return Err(codec_err("byte_shuffle elem_size must be non-zero"));
    }
    if !src.len().is_multiple_of(elem_size) {
        return Err(codec_err(format!(
            "byte_shuffle input length {} is not a multiple of elem_size {elem_size}",
            src.len()
        )));
    }
    if elem_size == 1 || src.is_empty() {
        return Ok(src.to_vec());
    }
    let count = src.len() / elem_size;
    let mut dst = vec![0_u8; src.len()];
    for (elem_idx, chunk) in src.chunks_exact(elem_size).enumerate() {
        for (lane, &byte) in chunk.iter().enumerate() {
            if let Some(slot) = dst.get_mut(lane * count + elem_idx) {
                *slot = byte;
            }
        }
    }
    Ok(dst)
}

/// Inverts [`byte_shuffle`], reconstructing interleaved `elem_size`-byte elements from byte lanes.
///
/// # Errors
/// Returns [`CoreError::Codec`] if `elem_size == 0` or `src.len()` is not a multiple of
/// `elem_size`.
pub fn byte_unshuffle(src: &[u8], elem_size: usize) -> Result<Vec<u8>, CoreError> {
    if elem_size == 0 {
        return Err(codec_err("byte_unshuffle elem_size must be non-zero"));
    }
    if !src.len().is_multiple_of(elem_size) {
        return Err(codec_err(format!(
            "byte_unshuffle input length {} is not a multiple of elem_size {elem_size}",
            src.len()
        )));
    }
    if elem_size == 1 || src.is_empty() {
        return Ok(src.to_vec());
    }
    let count = src.len() / elem_size;
    let mut dst = vec![0_u8; src.len()];
    for (lane, lane_slice) in src.chunks_exact(count).enumerate() {
        for (elem_idx, &byte) in lane_slice.iter().enumerate() {
            if let Some(slot) = dst.get_mut(elem_idx * elem_size + lane) {
                *slot = byte;
            }
        }
    }
    Ok(dst)
}

/// Rounds the IEEE-754 binary32 mantissa of `val` to `keep_bits` kept mantissa bits (`1..=23`)
/// using round-to-nearest-even (ties to even).
///
/// * If `keep_bits >= 23`, returns `val` unchanged.
/// * Preserves `NaN`, `±Inf`, and `±0.0` bit-for-bit.
/// * Values whose rounded mantissa overflows the maximum finite exponent round cleanly to `±Inf`
///   with the original sign bit preserved.
#[must_use]
pub fn bitround_f32(val: f32, keep_bits: u8) -> f32 {
    if keep_bits >= 23 || !val.is_finite() || val == 0.0 {
        return val;
    }
    let bits = val.to_bits();
    let sign = bits & 0x8000_0000_u32;
    let mag = bits & 0x7FFF_FFFF_u32;
    let drop_bits = 23_u32 - u32::from(keep_bits);
    let drop_mask = (1_u32 << drop_bits) - 1;
    let half = 1_u32 << (drop_bits - 1);
    let lsb = (mag >> drop_bits) & 1;
    let round_add = (half - 1) + lsb;
    let rounded_mag = mag.saturating_add(round_add) & !drop_mask;
    f32::from_bits(sign | rounded_mag)
}

/// Applies [`bitround_f32`] element-wise across `values`.
#[must_use]
pub fn bitround_f32_slice(values: &[f32], keep_bits: u8) -> Vec<f32> {
    values.iter().map(|&v| bitround_f32(v, keep_bits)).collect()
}

#[cfg(test)]
mod tests {
    use proptest::prelude::*;

    use super::*;

    #[test]
    fn byte_shuffle_roundtrip_and_lane_layout() -> Result<(), CoreError> {
        let input: Vec<u16> = vec![0x0102, 0x0304, 0x0506, 0x0708];
        let raw: Vec<u8> = input.iter().flat_map(|v| v.to_le_bytes()).collect();
        let shuffled = byte_shuffle(&raw, 2)?;
        assert_eq!(
            shuffled,
            vec![0x02, 0x04, 0x06, 0x08, 0x01, 0x03, 0x05, 0x07]
        );
        let restored = byte_unshuffle(&shuffled, 2)?;
        assert_eq!(restored, raw);

        assert_eq!(byte_shuffle(&[], 4)?, Vec::<u8>::new());
        assert_eq!(byte_unshuffle(&[], 4)?, Vec::<u8>::new());
        assert_eq!(byte_shuffle(&raw, 1)?, raw);
        assert!(byte_shuffle(&raw, 0).is_err());
        assert!(byte_unshuffle(&raw, 0).is_err());
        assert!(byte_shuffle(&raw, 3).is_err());
        assert!(byte_unshuffle(&raw, 3).is_err());
        Ok(())
    }

    #[test]
    fn bitround_f32_specials_and_ties_to_even() {
        assert!(bitround_f32(f32::NAN, 8).is_nan());
        assert_eq!(bitround_f32(f32::INFINITY, 8), f32::INFINITY);
        assert_eq!(bitround_f32(f32::NEG_INFINITY, 8), f32::NEG_INFINITY);
        assert_eq!(bitround_f32(0.0_f32, 8).to_bits(), 0.0_f32.to_bits());
        assert_eq!(bitround_f32(-0.0_f32, 8).to_bits(), (-0.0_f32).to_bits());

        // keep_bits >= 23 is an exact identity.
        let pi = std::f32::consts::PI;
        assert_eq!(bitround_f32(pi, 23).to_bits(), pi.to_bits());
        assert_eq!(bitround_f32(pi, 30).to_bits(), pi.to_bits());

        // Ties-to-even at keep_bits = 1 (grid 1.0, 1.5, 2.0):
        // 1.25 is halfway between 1.0 (lsb=0) and 1.5 (lsb=1) -> rounds to 1.0.
        assert_eq!(bitround_f32(1.25_f32, 1), 1.0_f32);
        // 1.75 is halfway between 1.5 (lsb=1) and 2.0 (lsb=0) -> rounds to 2.0.
        assert_eq!(bitround_f32(1.75_f32, 1), 2.0_f32);
        // Symmetric for negative values.
        assert_eq!(bitround_f32(-1.25_f32, 1), -1.0_f32);
        assert_eq!(bitround_f32(-1.75_f32, 1), -2.0_f32);

        // Overflow near f32::MAX rounds cleanly to ±Inf without flipping sign.
        assert_eq!(bitround_f32(f32::MAX, 1), f32::INFINITY);
        assert_eq!(bitround_f32(-f32::MAX, 1), f32::NEG_INFINITY);

        // Slice helper matches scalar.
        let vals = [0.0_f32, -0.0, 1.25, 1.75, -1.75, f32::INFINITY];
        let out = bitround_f32_slice(&vals, 1);
        assert_eq!(out.len(), vals.len());
        for (&a, &b) in out.iter().zip(vals.iter()) {
            assert_eq!(a.to_bits(), bitround_f32(b, 1).to_bits());
        }
    }

    proptest! {
        #[test]
        fn prop_byte_shuffle_lossless(
            elem_size in 1usize..=16,
            count in 0usize..=128,
            seed in any::<u64>(),
        ) {
            let mut state = seed.wrapping_add(1);
            let mut data = Vec::with_capacity(elem_size * count);
            for _ in 0..(elem_size * count) {
                state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
                data.push(u8::try_from(state >> 56).unwrap_or(0));
            }
            let shuffled = byte_shuffle(&data, elem_size).map_err(|e| TestCaseError::fail(e.to_string()))?;
            prop_assert_eq!(shuffled.len(), data.len());
            let back = byte_unshuffle(&shuffled, elem_size).map_err(|e| TestCaseError::fail(e.to_string()))?;
            prop_assert_eq!(back, data);
        }

        #[test]
        fn prop_bitround_clears_dropped_mantissa_and_bounds_error(
            bits in any::<u32>(),
            keep_bits in 1u8..=23,
        ) {
            let val = f32::from_bits(bits);
            let rounded = bitround_f32(val, keep_bits);
            if val.is_nan() {
                prop_assert!(rounded.is_nan());
            } else if !val.is_finite() || val == 0.0 {
                prop_assert_eq!(rounded.to_bits(), val.to_bits());
            } else {
                prop_assert_eq!(rounded.is_sign_negative(), val.is_sign_negative());
                let drop_bits = 23_u32 - u32::from(keep_bits);
                if drop_bits > 0 && rounded.is_finite() {
                    let drop_mask = (1_u32 << drop_bits) - 1;
                    prop_assert_eq!(rounded.to_bits() & drop_mask, 0);
                }
                if rounded.is_finite() && val.is_normal() && val.abs() < f32::MAX / 2.0 {
                    let rel_err = ((rounded - val) / val).abs();
                    let bound = 2.0_f32.powi(-i32::from(keep_bits));
                    prop_assert!(rel_err <= bound * 1.0001, "val={val} rounded={rounded} rel={rel_err} bound={bound}");
                }
            }
        }
    }
}
