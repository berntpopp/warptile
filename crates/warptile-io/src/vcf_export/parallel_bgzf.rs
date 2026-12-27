//! `BGZF` output whose blocks are compressed by all threads. The blocks are those of
//! [`bgzf::io::Writer`], so the bytes do not depend on the number of threads.

use std::io::{self, Write};
use std::sync::mpsc::{Receiver, TryRecvError, channel};
use std::thread;

use noodles::bgzf::{
    self,
    io::writer::{Builder, CompressionLevel},
};
use rayon::prelude::*;

/// Uncompressed bytes per block of [`bgzf::io::Writer`].
const BLOCK_BYTES: usize = 65_495;
/// Blocks that a thread compresses in a row.
const RUN_BYTES: usize = 8 * BLOCK_BYTES;

/// Compressed blocks, and the memory of the bytes that were compressed.
type Compressed = (io::Result<Vec<Vec<u8>>>, Vec<u8>);

/// Collects output and compresses it in parallel, while the caller makes more. [`Self::finish`] ends the stream; without it the
/// file has no end marker, as after an error.
pub struct ParallelBgzf<W: Write> {
    inner: W,
    /// Not yet compressed.
    pending: Vec<u8>,
    /// Blocks that the pool compresses now. They come before `pending`.
    running: Option<Receiver<Compressed>>,
    /// Memory to use again.
    spare: Vec<u8>,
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
            running: None,
            spare: Vec::new(),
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

    /// Starts to compress the first `len` bytes, after the ones before are written.
    fn compress(&mut self, len: usize) -> io::Result<()> {
        self.write_running()?;
        let mut ready = std::mem::take(&mut self.spare);
        std::mem::swap(&mut ready, &mut self.pending);
        self.pending
            .extend_from_slice(ready.get(len..).unwrap_or_default());
        ready.truncate(len);
        let level = self.level;
        let (sender, receiver) = channel();
        rayon::spawn(move || {
            let runs = compress_runs(&ready, level);
            ready.clear();
            // Nobody waits after an error.
            let _ = sender.send((runs, ready));
        });
        self.running = Some(receiver);
        Ok(())
    }

    fn write_running(&mut self) -> io::Result<()> {
        let Some(receiver) = self.running.take() else {
            return Ok(());
        };
        let (runs, spare) = wait(&receiver)?;
        self.spare = spare;
        for run in runs? {
            self.inner.write_all(&run)?;
        }
        Ok(())
    }

    /// Writes the rest and the end marker.
    ///
    /// # Errors
    /// Returns the errors of the writer.
    pub fn finish(mut self) -> io::Result<W> {
        self.compress(self.pending.len())?;
        self.write_running()?;
        bgzf::io::Writer::new(self.inner).finish()
    }
}

fn compress_runs(bytes: &[u8], level: CompressionLevel) -> io::Result<Vec<Vec<u8>>> {
    bytes
        .par_chunks(RUN_BYTES)
        .map(|run| {
            let builder = Builder::default().set_compression_level(level);
            let mut writer = builder.build_from_writer(Vec::new());
            writer.write_all(run)?;
            writer.flush()?;
            Ok(writer.into_inner())
        })
        .collect()
}

/// Waits for the blocks. A thread of the pool works meanwhile, since it may be the only one.
fn wait(receiver: &Receiver<Compressed>) -> io::Result<Compressed> {
    loop {
        match receiver.try_recv() {
            Ok(done) => return Ok(done),
            Err(TryRecvError::Disconnected) => break,
            Err(TryRecvError::Empty) => match rayon::yield_now() {
                Some(rayon::Yield::Executed) => {}
                Some(rayon::Yield::Idle) => thread::yield_now(),
                None => return receiver.recv().map_err(io::Error::other),
            },
        }
    }
    Err(io::Error::other("the compression of a block failed"))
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
    fn one_thread_that_writes_and_compresses_does_not_wait_for_itself() {
        let data = vec![7; 5 * RUN_BYTES];
        let write = || {
            let mut out = ParallelBgzf::new(Vec::new());
            out.limit = RUN_BYTES;
            { data.chunks(70_000) }.for_each(|part| out.write_all(part).unwrap());
            out.finish().unwrap()
        };
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build();
        assert!(pool.unwrap().install(write) == write());
    }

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
