//! Forward-streaming cursor over [`CallabilityPlane`] `4 kb` sub-blocks.
//!
//! Instead of cloning a `4 kb` Roaring checkpoint and replaying all preceding `XOR` deltas on
//! every locus, [`CallabilityForwardCursor`] maintains the live `(slice0, slice1)` planes in
//! L1-resident 8-KiB [`StripeBitset`] buffers and applies each `XOR` delta at most once during
//! monotonic window scans. Non-monotonic jumps safely reset to the target sub-block's checkpoint.

use warptile_core::{CallabilityBand, CoreError, WindowId};

use crate::bitset::StripeBitset;
use crate::callability::{
    CallabilityPlane, CallabilitySubBlock, PolarBitmap, SUBBLOCK_BP, window_offset_of,
};

const SUBBLOCK_BP_U16: u16 = 4096;
const _: () = assert!(SUBBLOCK_BP == 4096);

/// Reusable forward-streaming cursor for evaluating `SampleRefPass` masks across loci in one
/// `64 kb` [`CallabilityPlane`].
#[derive(Debug, Clone)]
pub struct CallabilityForwardCursor {
    window: WindowId,
    active_is_empty: bool,
    active: StripeBitset,
    blocks: Vec<CallabilitySubBlock>,
    cur_block: Option<usize>,
    next_delta: usize,
    s0: StripeBitset,
    s1: StripeBitset,
}

impl CallabilityForwardCursor {
    /// Constructs a cursor for `plane`, decoding its `active` bitmap and `4 kb` sub-blocks once.
    ///
    /// # Errors
    /// Returns [`CoreError`] if the active bitmap or underlying `WBSI` sub-blocks are malformed.
    pub fn new(plane: &CallabilityPlane) -> Result<Self, CoreError> {
        let active_bmp = plane.active();
        let active_is_empty = active_bmp.is_empty();
        let mut active = StripeBitset::new();
        let blocks = if active_is_empty {
            Vec::new()
        } else {
            active.fill_from_roaring(active_bmp)?;
            plane.decode_blocks()?
        };
        Ok(Self {
            window: plane.window(),
            active_is_empty,
            active,
            blocks,
            cur_block: None,
            next_delta: 0,
            s0: StripeBitset::new(),
            s1: StripeBitset::new(),
        })
    }

    /// Host `64 kb` window covered by this cursor.
    #[must_use]
    pub const fn window(&self) -> WindowId {
        self.window
    }

    /// Advances the cursor to `pos_0based` and writes the `SampleRefPass` mask for `min_band`
    /// into `out` using pure L1-resident [`StripeBitset`] operations (zero Roaring allocations).
    ///
    /// Monotonic ascending positions advance incrementally through `XOR` deltas; non-monotonic
    /// jumps or sub-block transitions safely reload the target sub-block's checkpoint.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if `pos_0based` lies outside [`Self::window`], or
    /// [`CoreError::Codec`] if a stored bitmap contains an out-of-range subject id.
    pub fn advance_and_fill_ref_pass(
        &mut self,
        pos_0based: u32,
        min_band: CallabilityBand,
        out: &mut StripeBitset,
    ) -> Result<(), CoreError> {
        let offset = window_offset_of(self.window, pos_0based)?;
        if self.active_is_empty {
            out.clear_all();
            return Ok(());
        }
        if min_band == CallabilityBand::Band0Uncallable {
            out.clone_from(&self.active);
            return Ok(());
        }
        let blk_idx = usize::from(offset / SUBBLOCK_BP_U16);
        let off_in_blk = offset % SUBBLOCK_BP_U16;
        let Some(block) = self.blocks.get(blk_idx) else {
            out.clear_all();
            return Ok(());
        };

        let need_reset = self.cur_block != Some(blk_idx)
            || self
                .next_delta
                .checked_sub(1)
                .and_then(|prev| block.deltas.get(prev))
                .is_some_and(|d| d.offset_in_block > off_in_blk);

        if need_reset {
            load_polar_bitmap(&block.slice0, &self.active, &mut self.s0)?;
            load_polar_bitmap(&block.slice1, &self.active, &mut self.s1)?;
            self.cur_block = Some(blk_idx);
            self.next_delta = 0;
        }

        if !block.is_covered(off_in_blk) {
            out.clear_all();
            return Ok(());
        }

        while let Some(d) = block.deltas.get(self.next_delta)
            && d.offset_in_block <= off_in_blk
        {
            if !d.slice0_xor.is_empty() {
                self.s0.xor_from_roaring(&d.slice0_xor)?;
            }
            if !d.slice1_xor.is_empty() {
                self.s1.xor_from_roaring(&d.slice1_xor)?;
            }
            self.next_delta += 1;
        }

        match min_band {
            CallabilityBand::Band0Uncallable => {
                out.clone_from(&self.active);
            }
            CallabilityBand::Band1Low => {
                out.clone_from(&self.s0);
                out.or_inplace(&self.s1);
                out.and_inplace(&self.active);
            }
            CallabilityBand::Band2Medium => {
                out.clone_from(&self.s1);
                out.and_inplace(&self.active);
            }
            CallabilityBand::Band3HighPass => {
                out.clone_from(&self.s0);
                out.and_inplace(&self.s1);
                out.and_inplace(&self.active);
            }
        }
        Ok(())
    }
}

fn load_polar_bitmap(
    pb: &PolarBitmap,
    active: &StripeBitset,
    dst: &mut StripeBitset,
) -> Result<(), CoreError> {
    if pb.is_complement {
        dst.clone_from(active);
        if !pb.stored.is_empty() {
            dst.clear_from_roaring(&pb.stored)?;
        }
        Ok(())
    } else if pb.stored.is_empty() {
        dst.clear_all();
        Ok(())
    } else {
        dst.fill_from_roaring(&pb.stored)
    }
}
