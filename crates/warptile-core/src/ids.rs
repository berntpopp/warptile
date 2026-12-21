//! Explicit fixed-width domain identifiers and geometric constants.
//!
//! No wire offset or cohort count uses `usize` or signed `i32`.

use std::fmt;

use serde::{Deserialize, Serialize};

use crate::error::CoreError;

/// Number of pseudonymized human subjects in one horizontal stripe (`W = 65,536`).
pub const STRIPE_WIDTH: u32 = 65_536;
/// Number of stripes required to cover `N = 10^9` subjects (`15,259 * 65,536 = 1,000,013,824`).
pub const BILLION_SUBJECT_STRIPES: u32 = 15_259;
/// Genomic width in base pairs of one locus-major window (`64 kb`).
pub const WINDOW_SIZE_BP: u32 = 65_536;
/// Maximum number of consecutive stripes bundled into one `.wtl` Super-Tile.
pub const MAX_STRIPES_PER_SUPERTILE: u16 = 256;
/// Maximum number of immutable `.warp` capsules packed into one `.blob` pack.
pub const CAPSULES_PER_BLOB_PACK: u8 = 64;
/// Stripe-local carrier threshold separating Common (`>= 512`) and Rare (`< 512`) planes.
pub const COMMON_PLANE_THRESHOLD: u32 = 512;

/// Globally unique pseudonymized subject identifier.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct GlobalSubjectId(pub u64);

impl GlobalSubjectId {
    /// Extracts the horizontal [`SubjectStripeId`] (`id >> 16`).
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if the stripe index exceeds `u32::MAX`.
    pub fn stripe_id(self) -> Result<SubjectStripeId, CoreError> {
        let shifted = self.0 >> 16;
        let raw = u32::try_from(shifted).map_err(|_| CoreError::IntegerOverflow {
            context: "GlobalSubjectId stripe_id (u32)",
        })?;
        Ok(SubjectStripeId(raw))
    }

    /// Extracts the stripe-local [`LocalSubjectId`] (`id & 0xFFFF`).
    #[must_use]
    pub const fn local_id(self) -> LocalSubjectId {
        let masked = self.0 & 0xFFFF;
        // Safety by construction: masked is strictly in 0..=65535.
        #[allow(clippy::cast_possible_truncation)]
        let local = masked as u16;
        LocalSubjectId(local)
    }

    /// Reconstructs a [`GlobalSubjectId`] from its stripe and local coordinates.
    #[must_use]
    pub const fn from_stripe_and_local(stripe: SubjectStripeId, local: LocalSubjectId) -> Self {
        Self(((stripe.0 as u64) << 16) | (local.0 as u64))
    }
}

impl fmt::Display for GlobalSubjectId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.0)
    }
}

/// Horizontal stripe index covering 65,536 pseudonymized humans.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct SubjectStripeId(pub u32);

impl SubjectStripeId {
    /// Returns the Super-Tile stripe group (`stripe_id / 256`).
    #[must_use]
    pub const fn stripe_group(self) -> u32 {
        self.0 / (MAX_STRIPES_PER_SUPERTILE as u32)
    }

    /// Returns the stripe's offset within its Super-Tile (`0..256`).
    #[must_use]
    pub const fn offset_in_group(self) -> u16 {
        let rem = self.0 % (MAX_STRIPES_PER_SUPERTILE as u32);
        // Safety by construction: rem is strictly in 0..=255.
        #[allow(clippy::cast_possible_truncation)]
        let offset = rem as u16;
        offset
    }
}

/// Subject slot within a single [`SubjectStripeId`] (`0..=65_535`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct LocalSubjectId(pub u16);

/// Immutable identifier assigned to every ingested VCF/GVCF or assembly callset.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct CallsetId(pub u64);

/// Append-only versioned coordinate/catalog epoch for delta varint encoding.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct CatalogEpochId(pub u16);

/// Monotonic MVCC manifest snapshot sequence number.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct SnapshotSeq(pub u64);

/// Compact contig identifier scoped to a coordinate system / catalog epoch.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct ContigId(pub u16);

/// Offset (`0..=65_535`) within a `64 kb` [`WindowId`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct WindowOffset(pub u16);

/// Identifier for one `64 kb` genomic / `rGFA`-snarl window.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct WindowId {
    /// Contig index.
    pub contig: ContigId,
    /// Zero-based window index (`pos_0based / 65_536`).
    pub window_idx: u32,
}

impl WindowId {
    /// Maps a 0-based linear coordinate to its enclosing window and local offset.
    #[must_use]
    pub const fn from_linear_pos(contig: ContigId, pos_0based: u32) -> (Self, WindowOffset) {
        let window_idx = pos_0based / WINDOW_SIZE_BP;
        let rem = pos_0based % WINDOW_SIZE_BP;
        // Safety by construction: rem is strictly in 0..=65535.
        #[allow(clippy::cast_possible_truncation)]
        let offset = WindowOffset(rem as u16);
        (Self { contig, window_idx }, offset)
    }

    /// Inclusive 0-based start coordinate of this window.
    #[must_use]
    pub const fn start_pos_0based(self) -> u64 {
        (self.window_idx as u64) * (WINDOW_SIZE_BP as u64)
    }

    /// Exclusive 0-based end coordinate of this window.
    #[must_use]
    pub const fn end_pos_0based(self) -> u64 {
        self.start_pos_0based() + (WINDOW_SIZE_BP as u64)
    }
}

/// Identifier for one `.wtl` Super-Tile (`64 kb` window × up to 256 stripes).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct SuperTileId {
    /// Genomic or snarl window.
    pub window: WindowId,
    /// Group of up to 256 stripes (`stripe_id / 256`).
    pub stripe_group: u32,
}

impl SuperTileId {
    /// Computes the Super-Tile containing `(window, stripe)`.
    #[must_use]
    pub const fn from_window_and_stripe(window: WindowId, stripe: SubjectStripeId) -> Self {
        Self {
            window,
            stripe_group: stripe.stripe_group(),
        }
    }
}

/// Monotonic identifier for detached vertical sub-column files.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct FieldId(pub u32);

impl FieldId {
    /// Genotype (`GT`) plane.
    pub const GT: Self = Self(1);
    /// Filter (`FILTER`) plane.
    pub const FILTER: Self = Self(2);
    /// Genotype quality (`GQ`) plane.
    pub const GQ: Self = Self(3);
    /// Read depth (`DP`) plane.
    pub const DP: Self = Self(4);
    /// Variant allele fraction (`VAF`) plane.
    pub const VAF: Self = Self(5);
    /// `VCFv4.5` local allelic depths (`LAD`).
    pub const LAD: Self = Self(6);
    /// `VCFv4.5` local genotype likelihoods (`LPL`).
    pub const LPL: Self = Self(7);
    /// Phase set (`PS`).
    pub const PS: Self = Self(8);
    /// `VCFv4.5` 5-methylcytosine modification (`M5mC`).
    pub const M5MC: Self = Self(9);
    /// `VCFv4.5` 5-hydroxymethylcytosine modification (`M5hmC`).
    pub const M5HMC: Self = Self(10);
    /// First `FieldId` reserved for detached annotation columns.
    pub const ANNOTATION_BASE: Self = Self(1024);
}

/// Identifier for a `.blob` pack container holding up to 64 `.warp` capsules.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct BlobPackId(pub u64);

/// Slot index (`0..64`) inside a `.blob` pack container.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct PackSlot(pub u8);

/// Explicit 64-bit wire byte offset.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct ByteOffset(pub u64);

/// Explicit 32-bit wire byte length.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct ByteLen(pub u32);

/// Explicit 64-bit cohort allele or subject count (overflow-safe past `2^32`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(transparent)]
pub struct CohortCount(pub u64);
