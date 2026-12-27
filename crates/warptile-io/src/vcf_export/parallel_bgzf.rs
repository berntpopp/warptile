//! `BGZF` output whose blocks are compressed by all threads. The blocks are those of
//! [`bgzf::io::Writer`], so the bytes do not depend on the number of threads.

use std::io::{self, Write};

use noodles::bgzf::{
    self,
    io::writer::{Builder, CompressionLevel},
};
use rayon::prelude::*;

/// Uncompressed bytes per block of [`bgzf::io::Writer`].
const BLOCK_BYTES: usize = 65_495;
/// Blocks that a thread compresses in a row.
const RUN_BYTES: usize = 8 * BLOCK_BYTES;

/// Collects output and compresses it in parallel. [`Self::finish`] ends the stream; without it the
/// file has no end marker, as after an error.
pub struct ParallelBgzf<W: Write> {
    inner: W,
    /// Not yet compressed.
    pending: Vec<u8>,
    limit: usize,
    level: CompressionLevel,
}

impl<W: Write> ParallelBgzf<W> {
    /// With the usual effort.
    #[must_use]
    pub fn new(inner: W) -> Self {
        Self {
            inner,
            pending: Vec::new(),
            limit: RUN_BYTES
                .saturating_mul(rayon::current_num_threads())
                .saturating_mul(4),
            level: CompressionLevel::default(),
        }
    }

    /// Compresses less well, in a third of the time.
    #[must_use]
    pub fn fast(inner: W) -> Self {
        let mut out = Self::new(inner);
        out.level = CompressionLevel::FAST;
        out
    }

    fn compress(&mut self, len: usize) -> io::Result<()> {
        let level = self.level;
        let ready = self.pending.get(..len).unwrap_or_default();
        let runs = ready
            .par_chunks(RUN_BYTES)
            .map(|run| {
                let builder = Builder::default().set_compression_level(level);
                let mut writer = builder.build_from_writer(Vec::new());
                writer.write_all(run)?;
                writer.flush()?;
                Ok(writer.into_inner())
            })
            .collect::<io::Result<Vec<_>>>()?;
        for run in runs {
            self.inner.write_all(&run)?;
        }
        self.pending.drain(..len);
        Ok(())
    }

    /// Writes the rest and the end marker.
    ///
    /// # Errors
    /// Returns the errors of the writer.
    pub fn finish(mut self) -> io::Result<W> {
        self.compress(self.pending.len())?;
        bgzf::io::Writer::new(self.inner).finish()
    }
}

impl<W: Write> Write for ParallelBgzf<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.pending.extend_from_slice(buf);
        if self.pending.len() >= self.limit {
            // Only whole blocks: more bytes may follow.
            self.compress(self.pending.len() / RUN_BYTES * RUN_BYTES)?;
        }
        Ok(buf.len())
    }

    /// Does nothing, since a flush would cut a block short.
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn bytes_are_those_of_the_serial_writer() {
        let data: Vec<u8> = (0_u32..9_000_000)
            .map(|i| (i.wrapping_mul(2_654_435_761) >> 27).to_le_bytes()[0])
            .collect();
        for len in [0, 1, BLOCK_BYTES, BLOCK_BYTES + 1, RUN_BYTES, data.len()] {
            for piece in [997, 70_000, 8_000_000] {
                let mut serial = bgzf::io::Writer::new(Vec::new());
                let mut parallel = ParallelBgzf::new(Vec::new());
                parallel.limit = 2 * RUN_BYTES;
                for part in data.get(..len).unwrap().chunks(piece) {
                    serial.write_all(part).unwrap();
                    parallel.write_all(part).unwrap();
                }
                assert!(
                    serial.finish().unwrap() == parallel.finish().unwrap(),
                    "{len} {piece}"
                );
            }
        }
    }
}
