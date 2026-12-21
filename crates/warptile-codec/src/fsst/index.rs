//! Contiguous `< 16 KiB` L1d-resident lookup index for [`super::FsstSymbolTable`].
//!
//! Stores `sym_u64: [u64; 256]` + `sym_len: [u8; 256]` (`2.25 KiB`) inline for 8-byte store
//! decompression, paired with flat 4-way inline hash buckets (`slots4`) and 2-way inline
//! `slots3`/`slots2` buckets (plus lossless overflow chains) to eliminate pointer chasing on
//! compression.

const NO_CODE: u8 = 0xFF;
const HASH_PRIME: u64 = 0x9E37_79B9_7F4A_7C15;
const SLOTS2_LEN: usize = 512;
const SLOTS3_LEN: usize = 1024;
const SLOTS4_LEN: usize = 1024;

/// Contiguous L1d-resident (`~14.5 KiB`) lookup structure for 8-byte word matching and expansion.
#[derive(Debug, Clone)]
pub(super) struct FsstIndex {
    pub(super) sym_u64: [u64; 256],
    pub(super) sym_mask: [u64; 256],
    pub(super) sym_len: [u8; 256],
    pub(super) single: [u8; 256],
    pub(super) slots2: [[u8; 2]; SLOTS2_LEN],
    pub(super) overflow2: [u8; 256],
    pub(super) slots3: [[u8; 2]; SLOTS3_LEN],
    pub(super) overflow3: [u8; 256],
    pub(super) slots4: [[u8; 4]; SLOTS4_LEN],
    pub(super) overflow4: [u8; 256],
    pub(super) max_sym_len: u8,
    pub(super) has_len_ge2: bool,
}

impl FsstIndex {
    pub(super) const fn empty() -> Self {
        Self {
            sym_u64: [0; 256],
            sym_mask: [0; 256],
            sym_len: [0; 256],
            single: [NO_CODE; 256],
            slots2: [[NO_CODE; 2]; SLOTS2_LEN],
            overflow2: [NO_CODE; 256],
            slots3: [[NO_CODE; 2]; SLOTS3_LEN],
            overflow3: [NO_CODE; 256],
            slots4: [[NO_CODE; 4]; SLOTS4_LEN],
            overflow4: [NO_CODE; 256],
            max_sym_len: 0,
            has_len_ge2: false,
        }
    }

    #[inline]
    pub(super) fn hash2(word: u64) -> usize {
        usize::try_from((word & 0xFFFF).wrapping_mul(HASH_PRIME) >> 55).unwrap_or(0)
    }

    #[inline]
    pub(super) fn hash3(word: u64) -> usize {
        usize::try_from((word & 0x00FF_FFFF).wrapping_mul(HASH_PRIME) >> 54).unwrap_or(0)
    }

    #[inline]
    pub(super) fn hash4(word: u64) -> usize {
        usize::try_from((word & 0xFFFF_FFFF).wrapping_mul(HASH_PRIME) >> 54).unwrap_or(0)
    }

    pub(super) fn insert_slot2(&mut self, bucket: usize, code: u8) {
        let Some([s0, s1]) = self.slots2.get_mut(bucket) else {
            return;
        };
        if *s0 == NO_CODE {
            *s0 = code;
        } else if *s1 == NO_CODE {
            *s1 = code;
        } else {
            let prev = *s1;
            *s1 = code;
            if let Some(ov) = self.overflow2.get_mut(usize::from(code)) {
                *ov = prev;
            }
        }
    }

    pub(super) fn insert_slot3(&mut self, bucket: usize, code: u8) {
        let Some([s0, s1]) = self.slots3.get_mut(bucket) else {
            return;
        };
        if *s0 == NO_CODE {
            *s0 = code;
        } else if *s1 == NO_CODE {
            *s1 = code;
        } else {
            let prev = *s1;
            *s1 = code;
            if let Some(ov) = self.overflow3.get_mut(usize::from(code)) {
                *ov = prev;
            }
        }
    }

    /// Appends `code` (inserted in descending length order `8..=4`) into `slots4[bucket]`.
    pub(super) fn push_slot4_ordered(&mut self, bucket: usize, code: u8) {
        let Some(slot) = self.slots4.get_mut(bucket) else {
            return;
        };
        for entry in slot.iter_mut() {
            if *entry == NO_CODE {
                *entry = code;
                return;
            }
        }
        let [.., s3] = *slot;
        let mut tail = usize::from(s3);
        while let Some(&next) = self.overflow4.get(tail) {
            if next == NO_CODE {
                break;
            }
            tail = usize::from(next);
        }
        if let Some(ov) = self.overflow4.get_mut(tail) {
            *ov = code;
        }
    }

    #[inline]
    fn probe_fixed2(
        &self,
        slots: &[[u8; 2]],
        overflow: &[u8; 256],
        bucket: usize,
        masked: u64,
        len: usize,
    ) -> Option<(u8, usize)> {
        let &[c0, c1] = slots.get(bucket)?;
        if c0 == NO_CODE {
            return None;
        }
        if self.sym_u64.get(usize::from(c0)).copied() == Some(masked) {
            return Some((c0, len));
        }
        let mut c = c1;
        while c != NO_CODE {
            let idx = usize::from(c);
            if self.sym_u64.get(idx).copied() == Some(masked) {
                return Some((c, len));
            }
            c = overflow.get(idx).copied().unwrap_or(NO_CODE);
        }
        None
    }

    /// Fast path when at least 8 input bytes remain (`sym_len <= 8` is always in bounds).
    #[inline]
    pub(super) fn longest_match_word(&self, word: u64) -> Option<(u8, usize)> {
        if self.has_len_ge2 {
            if let Some(&[c0, c1, c2, c3]) = self.slots4.get(Self::hash4(word))
                && c0 != NO_CODE
            {
                for c in [c0, c1, c2] {
                    if c == NO_CODE {
                        break;
                    }
                    let idx = usize::from(c);
                    let mask = self.sym_mask.get(idx).copied().unwrap_or(0);
                    if (word & mask) == self.sym_u64.get(idx).copied().unwrap_or(0) {
                        return Some((c, usize::from(self.sym_len.get(idx).copied().unwrap_or(0))));
                    }
                }
                let mut c = c3;
                while c != NO_CODE {
                    let idx = usize::from(c);
                    let mask = self.sym_mask.get(idx).copied().unwrap_or(0);
                    if (word & mask) == self.sym_u64.get(idx).copied().unwrap_or(0) {
                        return Some((c, usize::from(self.sym_len.get(idx).copied().unwrap_or(0))));
                    }
                    c = self.overflow4.get(idx).copied().unwrap_or(NO_CODE);
                }
            }
            if let Some(m) = self.probe_fixed2(
                &self.slots3,
                &self.overflow3,
                Self::hash3(word),
                word & 0x00FF_FFFF,
                3,
            ) {
                return Some(m);
            }
            if let Some(m) = self.probe_fixed2(
                &self.slots2,
                &self.overflow2,
                Self::hash2(word),
                word & 0xFFFF,
                2,
            ) {
                return Some(m);
            }
        }
        let b0 = usize::try_from(word & 0xFF).unwrap_or(0);
        let c1 = self.single.get(b0).copied().unwrap_or(NO_CODE);
        (c1 != NO_CODE).then_some((c1, 1))
    }

    /// Tail path when `1 <= rem < 8` bytes remain in the input.
    #[inline]
    pub(super) fn longest_match_tail(&self, word: u64, rem: usize) -> Option<(u8, usize)> {
        if self.has_len_ge2 {
            if rem >= 4
                && let Some(&[c0, c1, c2, c3]) = self.slots4.get(Self::hash4(word))
                && c0 != NO_CODE
            {
                for c in [c0, c1, c2] {
                    if c == NO_CODE {
                        break;
                    }
                    let idx = usize::from(c);
                    let len = usize::from(self.sym_len.get(idx).copied().unwrap_or(0));
                    if len <= rem
                        && (word & self.sym_mask.get(idx).copied().unwrap_or(0))
                            == self.sym_u64.get(idx).copied().unwrap_or(0)
                    {
                        return Some((c, len));
                    }
                }
                let mut c = c3;
                while c != NO_CODE {
                    let idx = usize::from(c);
                    let len = usize::from(self.sym_len.get(idx).copied().unwrap_or(0));
                    if len <= rem
                        && (word & self.sym_mask.get(idx).copied().unwrap_or(0))
                            == self.sym_u64.get(idx).copied().unwrap_or(0)
                    {
                        return Some((c, len));
                    }
                    c = self.overflow4.get(idx).copied().unwrap_or(NO_CODE);
                }
            }
            if rem >= 3
                && let Some(m) = self.probe_fixed2(
                    &self.slots3,
                    &self.overflow3,
                    Self::hash3(word),
                    word & 0x00FF_FFFF,
                    3,
                )
            {
                return Some(m);
            }
            if rem >= 2
                && let Some(m) = self.probe_fixed2(
                    &self.slots2,
                    &self.overflow2,
                    Self::hash2(word),
                    word & 0xFFFF,
                    2,
                )
            {
                return Some(m);
            }
        }
        let b0 = usize::try_from(word & 0xFF).unwrap_or(0);
        let c1 = self.single.get(b0).copied().unwrap_or(NO_CODE);
        (c1 != NO_CODE).then_some((c1, 1))
    }
}

pub(super) fn pack_symbol_u64(sym: &[u8]) -> (u64, u64) {
    let mut buf = [0_u8; 8];
    if let Some(dst) = buf.get_mut(..sym.len()) {
        dst.copy_from_slice(sym);
    }
    let word = u64::from_le_bytes(buf);
    let mask = if sym.len() >= 8 {
        u64::MAX
    } else {
        (1_u64 << (sym.len() * 8)) - 1
    };
    (word, mask)
}

#[inline]
pub(super) fn load_tail_u64(tail: &[u8]) -> u64 {
    let mut buf = [0_u8; 8];
    if let Some(dst) = buf.get_mut(..tail.len()) {
        dst.copy_from_slice(tail);
    }
    u64::from_le_bytes(buf)
}
