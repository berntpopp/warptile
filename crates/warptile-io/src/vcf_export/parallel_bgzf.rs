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
const RUN_BYTES: usize = 2 * BLOCK_BYTES;
/// Maximum uncompressed bytes buffered per compression batch (caps memory and L3 pressure at high
/// thread counts).
const MAX_LIMIT_BYTES: usize = 16 * 1024 * 1024;

/// Where the compressed blocks of a stream start.
pub(super) struct BlockStarts(Vec<u64>);

impl BlockStarts {
    /// Notes the blocks of `run`, which was written after the ones before.
    fn extend(&mut self, mut run: &[u8]) -> io::Result<()> {
        while !run.is_empty() {
            // The last field of the block header is the size of the block less one.
            let size = run.get(16..18).and_then(|b| <[u8; 2]>::try_from(b).ok());
            let size = usize::from(u16::from_le_bytes(size.unwrap_or_default())) + 1;
            run = run
                .get(size..)
                .ok_or_else(|| io::Error::other("a compressed block is cut short"))?;
            let start = self.0.last().copied().unwrap_or_default();
            self.0
                .push(start.saturating_add(u64::try_from(size).unwrap_or(u64::MAX)));
        }
        Ok(())
    }

    /// Virtual position of the byte at `offset` of the uncompressed stream, if its block has been
    /// written. All blocks but the last hold [`BLOCK_BYTES`].
    pub(super) fn resolve(&self, offset: u64) -> Option<bgzf::VirtualPosition> {
        let block_bytes = u64::try_from(BLOCK_BYTES).ok()?;
        let start = self.0.get(usize::try_from(offset / block_bytes).ok()?)?;
        let within = u16::try_from(offset % block_bytes).ok()?;
        bgzf::VirtualPosition::try_from((*start, within)).ok()
    }
}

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
    /// Uncompressed bytes so far.
    len: u64,
    starts: BlockStarts,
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
                .saturating_mul(4)
                .clamp(RUN_BYTES, MAX_LIMIT_BYTES),
            level: CompressionLevel::default(),
            len: 0,
            starts: BlockStarts(vec![0]),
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
            self.starts.extend(&run)?;
            self.inner.write_all(&run)?;
        }
        Ok(())
    }

    /// Writes the rest and the end marker.
    ///
    /// # Errors
    /// Returns the errors of the writer.
    pub fn finish(self) -> io::Result<W> {
        self.finish_with_starts().map(|(inner, _)| inner)
    }

    /// As [`Self::finish`], with the places of all blocks.
    pub(super) fn finish_with_starts(mut self) -> io::Result<(W, BlockStarts)> {
        self.compress(self.pending.len())?;
        self.write_running()?;
        let inner = bgzf::io::Writer::new(self.inner).finish()?;
        Ok((inner, self.starts))
    }

    /// Uncompressed bytes written so far.
    pub(super) const fn position(&self) -> u64 {
        self.len
    }

    /// Blocks written so far.
    pub(super) const fn starts(&self) -> &BlockStarts {
        &self.starts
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
        self.len = self
            .len
            .saturating_add(u64::try_from(buf.len()).unwrap_or(u64::MAX));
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
    fn offsets_lead_to_the_bytes() {
        use std::io::Read as _;
        let data: Vec<u8> = (0_u32..1_500_000)
            .map(|i| (i.wrapping_mul(2_654_435_761) >> 25).to_le_bytes()[0])
            .collect();
        let mut out = ParallelBgzf::new(Vec::new());
        out.limit = RUN_BYTES;
        { data.chunks(70_000) }.for_each(|part| out.write_all(part).unwrap());
        assert_eq!(out.position(), 1_500_000);
        assert!(out.starts().resolve(0).is_some());
        assert!(out.starts().resolve(1_499_999).is_none());
        let (file, starts) = out.finish_with_starts().unwrap();
        let mut reader = bgzf::io::Reader::new(io::Cursor::new(file));
        for at in [0, 1, 65_494, 65_495, 65_496, 700_000, 1_499_990] {
            reader.seek(starts.resolve(at).unwrap()).unwrap();
            let mut read = [0; 10];
            reader.read_exact(&mut read).unwrap();
            let at = usize::try_from(at).unwrap();
            assert_eq!(read, data.get(at..at + 10).unwrap());
        }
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
