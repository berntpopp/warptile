//! Panic-free, zero-indexing little-endian binary framing helpers and magic constants.

use crate::error::CoreError;

/// Magic header for `.warp` v1 callset capsules.
pub const MAGIC_WARP_V1: [u8; 8] = *b"WARP\x01\x00\x00\x00";
/// Footer sentinel for `.warp` v1 callset capsules.
pub const MAGIC_WARP_END_V1: [u8; 8] = *b"WARPEND1";
/// Magic header for `.wtl` v1 Super-Tiles.
pub const MAGIC_WTL_V1: [u8; 8] = *b"WTL1\x01\x00\x00\x00";
/// Magic header for `.blob` capsule pack containers (up to 64 capsules).
pub const MAGIC_BLOB_PACK_V1: [u8; 8] = *b"WPBL\x01\x00\x00\x00";
/// Magic header for MVCC catalog manifests.
pub const MAGIC_MANIFEST_V1: [u8; 8] = *b"WMNF\x01\x00\x00\x00";
/// Magic header for Puffin-framed deletion and modality vector blobs.
pub const MAGIC_PUFFIN_V1: [u8; 4] = *b"PFA1";
/// Magic header for detached `.wtl.col` vertical sub-column files.
pub const MAGIC_COLUMN_V1: [u8; 8] = *b"WCOL\x01\x00\x00\x00";
/// Magic header for co-partitioned `.wtl.ann` annotation tables.
pub const MAGIC_ANNOTATION_V1: [u8; 8] = *b"WANN\x01\x00\x00\x00";
/// Magic header for Warptile AEAD-authenticated symmetric envelope containers (`WARPENC1`).
pub const MAGIC_WARPENC_V1: [u8; 8] = *b"WARPENC1";
/// Magic header for durable sharded WAL segment files.
pub const MAGIC_WAL_V1: [u8; 8] = *b"WWAL\x01\x00\x00\x00";

/// Little-endian append-only binary writer that never panics or uses unchecked indexing.
#[derive(Debug, Default, Clone)]
pub struct WireWriter {
    buf: Vec<u8>,
}

impl WireWriter {
    /// Creates an empty writer.
    #[must_use]
    pub const fn new() -> Self {
        Self { buf: Vec::new() }
    }

    /// Creates a writer that appends to `buf`.
    #[must_use]
    pub const fn after(buf: Vec<u8>) -> Self {
        Self { buf }
    }

    /// Creates a writer with preallocated capacity.
    #[must_use]
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            buf: Vec::with_capacity(capacity),
        }
    }

    /// Returns the number of written bytes.
    #[must_use]
    pub fn len(&self) -> usize {
        self.buf.len()
    }

    /// Returns `true` if no bytes have been written.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.buf.is_empty()
    }

    /// Borrows the encoded bytes.
    #[must_use]
    pub fn as_slice(&self) -> &[u8] {
        &self.buf
    }

    /// Consumes the writer and returns the backing buffer.
    #[must_use]
    pub fn into_bytes(self) -> Vec<u8> {
        self.buf
    }

    /// Appends a single byte.
    pub fn write_u8(&mut self, value: u8) {
        self.buf.push(value);
    }

    /// Appends a little-endian `u16`.
    pub fn write_u16(&mut self, value: u16) {
        self.buf.extend_from_slice(&value.to_le_bytes());
    }

    /// Appends a little-endian `u32`.
    pub fn write_u32(&mut self, value: u32) {
        self.buf.extend_from_slice(&value.to_le_bytes());
    }

    /// Appends a little-endian `u64`.
    pub fn write_u64(&mut self, value: u64) {
        self.buf.extend_from_slice(&value.to_le_bytes());
    }

    /// Appends a little-endian `i32`.
    pub fn write_i32(&mut self, value: i32) {
        self.buf.extend_from_slice(&value.to_le_bytes());
    }

    /// Appends a little-endian `i64`.
    pub fn write_i64(&mut self, value: i64) {
        self.buf.extend_from_slice(&value.to_le_bytes());
    }

    /// Appends a little-endian `f32`.
    pub fn write_f32(&mut self, value: f32) {
        self.buf.extend_from_slice(&value.to_le_bytes());
    }

    /// Appends a little-endian `f64`.
    pub fn write_f64(&mut self, value: f64) {
        self.buf.extend_from_slice(&value.to_le_bytes());
    }

    /// Appends an unsigned LEB128 varint with a 1-2 byte fast path.
    #[inline]
    pub fn write_varint_u64(&mut self, mut value: u64) {
        if value < 0x80 {
            self.buf.push(u8::try_from(value).unwrap_or(0));
            return;
        }
        if value < 0x4000 {
            let b0 = u8::try_from((value & 0x7f) | 0x80).unwrap_or(0);
            let b1 = u8::try_from(value >> 7).unwrap_or(0);
            self.buf.extend_from_slice(&[b0, b1]);
            return;
        }
        loop {
            let low = u8::try_from(value & 0x7f).unwrap_or(0);
            value >>= 7;
            if value == 0 {
                self.buf.push(low);
                break;
            }
            self.buf.push(low | 0x80);
        }
    }

    /// Appends raw bytes without a length prefix.
    pub fn write_raw(&mut self, bytes: &[u8]) {
        self.buf.extend_from_slice(bytes);
    }

    /// Appends a `u32`-length-prefixed byte slice.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if `bytes.len()` exceeds `u32::MAX`.
    pub fn write_bytes_u32(&mut self, bytes: &[u8]) -> Result<(), CoreError> {
        let len = u32::try_from(bytes.len())
            .map_err(|_| err_integer_overflow("wire byte slice length (u32)"))?;
        self.write_u32(len);
        self.buf.extend_from_slice(bytes);
        Ok(())
    }

    /// Appends a `u32`-length-prefixed UTF-8 string.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if `text.len()` exceeds `u32::MAX`.
    pub fn write_str_u32(&mut self, text: &str) -> Result<(), CoreError> {
        self.write_bytes_u32(text.as_bytes())
    }

    /// Computes IEEE CRC32 over the current buffer contents.
    #[must_use]
    pub fn crc32(&self) -> u32 {
        crc32fast::hash(&self.buf)
    }
}

/// Bounds-checked little-endian binary reader without slice indexing or panics.
#[derive(Debug, Clone)]
pub struct WireCursor<'a> {
    data: &'a [u8],
    pos: usize,
}

impl<'a> WireCursor<'a> {
    /// Creates a new cursor positioned at byte `0`.
    #[must_use]
    pub const fn new(data: &'a [u8]) -> Self {
        Self { data, pos: 0 }
    }

    /// Returns the current byte offset.
    #[must_use]
    pub const fn position(&self) -> usize {
        self.pos
    }

    /// Returns the remaining unread byte count.
    #[must_use]
    pub fn remaining(&self) -> usize {
        self.data.len().saturating_sub(self.pos)
    }

    /// Returns `true` if all bytes have been consumed.
    #[must_use]
    pub fn is_eof(&self) -> bool {
        self.pos >= self.data.len()
    }

    /// Consumes and returns exactly `count` bytes.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] if fewer than `count` bytes remain.
    #[inline]
    pub fn read_slice(&mut self, count: usize) -> Result<&'a [u8], CoreError> {
        let Some(end) = self.pos.checked_add(count) else {
            return Err(err_integer_overflow("wire cursor advance"));
        };
        let Some(slice) = self.data.get(self.pos..end) else {
            return Err(err_wire_eof(count, self.remaining()));
        };
        self.pos = end;
        Ok(slice)
    }

    /// Reads a fixed-size byte array of length `N`.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] if fewer than `N` bytes remain.
    #[inline]
    pub fn read_array<const N: usize>(&mut self) -> Result<[u8; N], CoreError> {
        let slice = self.read_slice(N)?;
        <[u8; N]>::try_from(slice).map_err(|_| err_wire_eof(N, slice.len()))
    }

    /// Verifies an 8-byte magic header against `expected`.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`], and [`CoreError::unknown_magic`] on mismatch.
    #[inline]
    pub fn expect_magic(&mut self, expected: [u8; 8]) -> Result<(), CoreError> {
        let actual = self.read_array::<8>()?;
        if actual != expected {
            return Err(err_invalid_magic(expected, actual));
        }
        Ok(())
    }

    /// Reads a single byte.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] at end of buffer.
    #[inline]
    pub fn read_u8(&mut self) -> Result<u8, CoreError> {
        let Some(&b) = self.data.get(self.pos) else {
            return Err(err_wire_eof(1, self.remaining()));
        };
        self.pos += 1;
        Ok(b)
    }

    /// Reads a little-endian `u16`.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] if fewer than 2 bytes remain.
    #[inline]
    pub fn read_u16(&mut self) -> Result<u16, CoreError> {
        Ok(u16::from_le_bytes(self.read_array::<2>()?))
    }

    /// Reads a little-endian `u32`.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] if fewer than 4 bytes remain.
    #[inline]
    pub fn read_u32(&mut self) -> Result<u32, CoreError> {
        Ok(u32::from_le_bytes(self.read_array::<4>()?))
    }

    /// Reads a little-endian `u64`.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] if fewer than 8 bytes remain.
    #[inline]
    pub fn read_u64(&mut self) -> Result<u64, CoreError> {
        Ok(u64::from_le_bytes(self.read_array::<8>()?))
    }

    /// Reads a little-endian `i32`.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] if fewer than 4 bytes remain.
    #[inline]
    pub fn read_i32(&mut self) -> Result<i32, CoreError> {
        Ok(i32::from_le_bytes(self.read_array::<4>()?))
    }

    /// Reads a little-endian `i64`.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] if fewer than 8 bytes remain.
    #[inline]
    pub fn read_i64(&mut self) -> Result<i64, CoreError> {
        Ok(i64::from_le_bytes(self.read_array::<8>()?))
    }

    /// Reads a little-endian `f32`.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] if fewer than 4 bytes remain.
    #[inline]
    pub fn read_f32(&mut self) -> Result<f32, CoreError> {
        Ok(f32::from_le_bytes(self.read_array::<4>()?))
    }

    /// Reads a little-endian `f64`.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] if fewer than 8 bytes remain.
    #[inline]
    pub fn read_f64(&mut self) -> Result<f64, CoreError> {
        Ok(f64::from_le_bytes(self.read_array::<8>()?))
    }

    /// Reads an unsigned LEB128 varint up to 64 bits with a 1-2 byte fast path.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] or [`CoreError::InvalidVarint`].
    #[inline]
    pub fn read_varint_u64(&mut self) -> Result<u64, CoreError> {
        let b0 = self.read_u8()?;
        if (b0 & 0x80) == 0 {
            return Ok(u64::from(b0));
        }
        let b1 = self.read_u8()?;
        if (b1 & 0x80) == 0 {
            return Ok(u64::from(b0 & 0x7f) | (u64::from(b1) << 7));
        }
        let mut result: u64 = u64::from(b0 & 0x7f) | (u64::from(b1 & 0x7f) << 7);
        let mut shift: u32 = 14;
        loop {
            let byte = self.read_u8()?;
            let payload = u64::from(byte & 0x7f);
            if shift == 63 && payload > 1 {
                return Err(err_invalid_varint());
            }
            result |= payload << shift;
            if (byte & 0x80) == 0 {
                return Ok(result);
            }
            let Some(next_shift) = shift.checked_add(7) else {
                return Err(err_invalid_varint());
            };
            shift = next_shift;
            if shift >= 64 {
                return Err(err_invalid_varint());
            }
        }
    }

    /// Reads a `u32`-length-prefixed byte slice.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] or [`CoreError::IntegerOverflow`].
    #[inline]
    pub fn read_bytes_u32(&mut self) -> Result<&'a [u8], CoreError> {
        let len_u32 = self.read_u32()?;
        let len = usize::try_from(len_u32)
            .map_err(|_| err_integer_overflow("wire byte slice length (usize)"))?;
        self.read_slice(len)
    }

    /// Reads a `u32`-length-prefixed UTF-8 string.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] or [`CoreError::Codec`] on invalid UTF-8.
    pub fn read_str_u32(&mut self) -> Result<String, CoreError> {
        let raw = self.read_bytes_u32()?;
        std::str::from_utf8(raw)
            .map(ToOwned::to_owned)
            .map_err(err_invalid_utf8)
    }
}

/// Verifies an IEEE CRC32 checksum over `payload`.
///
/// # Errors
/// Returns [`CoreError::ChecksumMismatch`] when the computed CRC32 differs from `expected`.
#[inline]
pub fn verify_crc32(payload: &[u8], expected: u32) -> Result<(), CoreError> {
    let actual = crc32fast::hash(payload);
    if actual != expected {
        return Err(err_checksum_mismatch(expected, actual));
    }
    Ok(())
}

#[cold]
#[inline(never)]
fn err_wire_eof(needed: usize, remaining: usize) -> CoreError {
    CoreError::WireEof { needed, remaining }
}

#[cold]
#[inline(never)]
fn err_integer_overflow(context: &'static str) -> CoreError {
    CoreError::IntegerOverflow { context }
}

#[cold]
#[inline(never)]
fn err_invalid_magic(expected: [u8; 8], actual: [u8; 8]) -> CoreError {
    CoreError::unknown_magic(expected, actual)
}

#[cold]
#[inline(never)]
fn err_invalid_varint() -> CoreError {
    CoreError::InvalidVarint
}

#[cold]
#[inline(never)]
fn err_checksum_mismatch(expected: u32, actual: u32) -> CoreError {
    CoreError::ChecksumMismatch { expected, actual }
}

#[cold]
#[inline(never)]
fn err_invalid_utf8(err: std::str::Utf8Error) -> CoreError {
    CoreError::Codec(format!("invalid UTF-8 string: {err}"))
}
