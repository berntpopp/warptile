//! Reads an uncompressed or `BGZF` stream in large pieces. The blocks of a piece are decompressed by
//! all threads, right to their place.

use std::fs::File;
use std::io::{self, BufRead, ErrorKind, Read};
use std::sync::{Arc, Mutex, PoisonError};

use aws_lc_rs::digest::{Context as ShaContext, SHA256};
use noodles::bgzf;
use rayon::prelude::*;

/// Compressed bytes read at once (`4 MiB` megachunk framing, ~64 BGZF blocks).
const READ_BYTES: u64 = 4 * 1024 * 1024;
/// Blocks that a thread decompresses in a row.
const RUN_BLOCKS: usize = 8;
/// Bytes to read at a time while the header is parsed.
const HEADER_BYTES: usize = 256 * 1024;
/// Length of a block without data, and the most data that one can have.
const MIN_BLOCK: usize = 26;
const MAX_DATA: usize = 1 << 16;

/// Bytes whose memory is used again without clearing it, which would take longer than to read a
/// file with few threads.
#[derive(Default)]
pub(super) struct Buffer {
    /// Those behind `len` are left from before.
    bytes: Vec<u8>,
    len: usize,
}

impl Buffer {
    pub(super) fn as_slice(&self) -> &[u8] {
        self.bytes.get(..self.len).unwrap_or_default()
    }

    pub(super) fn truncate(&mut self, len: usize) {
        self.len = self.len.min(len);
    }

    pub(super) fn push(&mut self, bytes: &[u8]) {
        self.grow(bytes.len()).copy_from_slice(bytes);
    }

    pub(super) fn remove_first(&mut self, count: usize) {
        let count = count.min(self.len);
        self.bytes.copy_within(count..self.len, 0);
        self.len -= count;
    }

    /// Makes the buffer longer by `count` bytes and returns these, which can have any value.
    fn grow(&mut self, count: usize) -> &mut [u8] {
        let start = self.len;
        self.len = start.saturating_add(count);
        if self.bytes.len() < self.len {
            self.bytes.resize(self.len, 0);
        }
        self.bytes.get_mut(start..self.len).unwrap_or_default()
    }
}

/// Streaming `Read` wrapper computing exact raw-file SHA-256 on the fly before decompression
/// (#65.1: eliminates a second full-file read after ingest).
pub(super) struct HashingReader<R> {
    inner: R,
    hasher: Arc<Mutex<Option<ShaContext>>>,
}

impl<R: Read> HashingReader<R> {
    pub(super) fn new(inner: R) -> (Self, HashHandle) {
        let hasher = Arc::new(Mutex::new(Some(ShaContext::new(&SHA256))));
        (
            Self {
                inner,
                hasher: Arc::clone(&hasher),
            },
            HashHandle(hasher),
        )
    }
}

impl<R: Read> Read for HashingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        if n > 0
            && let Some(slice) = buf.get(..n)
            && let Some(ctx) = self
                .hasher
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .as_mut()
        {
            ctx.update(slice);
        }
        Ok(n)
    }
}

/// Shared handle finalizing the lowercase hex SHA-256 computed by [`HashingReader`].
pub(super) struct HashHandle(Arc<Mutex<Option<ShaContext>>>);

impl HashHandle {
    pub(super) fn finish(&self) -> Option<String> {
        let ctx = self
            .0
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .take()?;
        let digest = ctx.finish();
        let mut hex = String::with_capacity(digest.as_ref().len().saturating_mul(2));
        for &b in digest.as_ref() {
            for nibble in [b >> 4, b & 0x0f] {
                hex.push(char::from_digit(u32::from(nibble), 16).unwrap_or('0'));
            }
        }
        Some(hex)
    }
}

/// The bytes of a file after decompression. [`Read`] and [`BufRead`] are meant for its header.
pub(super) struct Pieces<'r> {
    input: Input<'r>,
    /// Bytes for [`BufRead`], of which the first `taken` were consumed.
    ahead: Buffer,
    taken: usize,
    hash: Option<HashHandle>,
}

enum Input<'r> {
    Plain(Box<dyn Read + Send + 'r>),
    Blocks {
        file: Box<dyn Read + Send + 'r>,
        /// Compressed bytes that were not used yet.
        packed: Vec<u8>,
    },
}

impl<'r> Pieces<'r> {
    pub(super) fn plain(reader: impl Read + Send + 'r) -> Self {
        Self::new(Input::Plain(Box::new(reader)), None)
    }

    pub(super) fn plain_hashed(reader: impl Read + Send + 'r) -> Self {
        let (wrapped, handle) = HashingReader::new(reader);
        Self::new(Input::Plain(Box::new(wrapped)), Some(handle))
    }

    /// Those of a `BGZF` file, which is read from its start.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(super) fn compressed(file: File) -> Self {
        let packed = Vec::new();
        Self::new(
            Input::Blocks {
                file: Box::new(file),
                packed,
            },
            None,
        )
    }

    /// Those of a `BGZF` file with on-the-fly raw-file SHA-256 hashing.
    pub(super) fn compressed_hashed(file: File) -> Self {
        let (wrapped, handle) = HashingReader::new(file);
        Self::new(
            Input::Blocks {
                file: Box::new(wrapped),
                packed: Vec::new(),
            },
            Some(handle),
        )
    }

    fn new(input: Input<'r>, hash: Option<HashHandle>) -> Self {
        Self {
            input,
            ahead: Buffer {
                bytes: Vec::new(),
                len: 0,
            },
            taken: 0,
            hash,
        }
    }

    /// Drains any unread trailing bytes (e.g. a 0-data `BGZF` EOF block) and returns the exact
    /// lowercase hex SHA-256 of the raw underlying file.
    pub(super) fn finish_sha256(&mut self) -> io::Result<Option<String>> {
        let Some(handle) = self.hash.take() else {
            return Ok(None);
        };
        match &mut self.input {
            Input::Plain(reader) => {
                let _ = io::copy(reader, &mut io::sink())?;
            }
            Input::Blocks { file, .. } => {
                let _ = io::copy(file, &mut io::sink())?;
            }
        }
        Ok(handle.finish())
    }

    /// Appends the next bytes to `to`, about `size` of them; `false` at the end of the input.
    pub(super) fn append(&mut self, to: &mut Buffer, size: usize) -> io::Result<bool> {
        let rest = self.ahead.as_slice().get(self.taken..).unwrap_or_default();
        if !rest.is_empty() {
            to.push(rest);
            self.ahead = Buffer::default();
            self.taken = 0;
            return Ok(true);
        }
        match &mut self.input {
            Input::Plain(reader) => {
                let before = to.len;
                while to.len - before < size.max(1) {
                    let count = (size - (to.len - before)).clamp(1, HEADER_BYTES);
                    let read = read_some(reader, to.grow(count))?;
                    to.truncate(to.len - (count - read));
                    if read == 0 {
                        break;
                    }
                }
                Ok(to.len > before)
            }
            Input::Blocks { file, packed } => loop {
                let (runs, used, data) = whole_blocks(packed, size)?;
                if data < size.max(1) && file.take(READ_BYTES).read_to_end(packed)? > 0 {
                    continue;
                }
                if used == 0 && !packed.is_empty() {
                    return Err(ErrorKind::UnexpectedEof.into());
                }
                decompress(packed, &runs, to)?;
                packed.drain(..used);
                return Ok(data > 0);
            },
        }
    }
}

fn read_some(reader: &mut impl Read, to: &mut [u8]) -> io::Result<usize> {
    loop {
        match reader.read(to) {
            Err(e) if e.kind() == ErrorKind::Interrupted => {}
            result => return result,
        }
    }
}

/// Consecutive blocks: the end of their compressed bytes, and the size of their data.
type Run = (usize, usize);

/// The runs of whole blocks at the start of `packed` with up to about `size` bytes of data, the
/// compressed bytes and the bytes of data of all of them.
pub(super) fn whole_blocks(packed: &[u8], size: usize) -> io::Result<(Vec<Run>, usize, usize)> {
    let mut runs: Vec<Run> = Vec::new();
    let (mut at, mut data, mut count) = (0_usize, 0_usize, 0_usize);
    while data < size.max(1)
        && let Some(low_high) = packed.get(at + 16..at + 18)
    {
        if packed.get(at..at + 2) != Some(&[0x1f, 0x8b]) {
            return Err(io::Error::new(
                ErrorKind::InvalidData,
                "invalid BGZF block magic",
            ));
        }
        let len = usize::from(u16::from_le_bytes(low_high.try_into().unwrap_or_default())) + 1;
        if len < MIN_BLOCK {
            return Err(io::Error::new(ErrorKind::InvalidData, "invalid BGZF block"));
        }
        let Some(block) = packed.get(at..at + len) else {
            break;
        };
        let of_block = block.last_chunk().map_or(0, |n| u32::from_le_bytes(*n));
        let of_block = usize::try_from(of_block).unwrap_or(usize::MAX);
        if of_block > MAX_DATA {
            return Err(io::Error::new(ErrorKind::InvalidData, "invalid BGZF ISIZE"));
        }
        at += len;
        data += of_block;
        match runs.last_mut() {
            Some((end, sum)) if !count.is_multiple_of(RUN_BLOCKS) => {
                *end = at;
                *sum += of_block;
            }
            _ => runs.push((at, of_block)),
        }
        count += 1;
    }
    Ok((runs, at, data))
}

/// Inflates a sequence of complete BGZF blocks in parallel via Rayon and returns their
/// concatenated uncompressed bytes (`packed` must contain exact complete BGZF blocks).
pub(super) fn decompress_bgzf_megachunk(packed: &[u8]) -> io::Result<Vec<u8>> {
    if packed.is_empty() {
        return Ok(Vec::new());
    }
    let (runs, used, _data) = whole_blocks(packed, usize::MAX)?;
    if used != packed.len() {
        return Err(io::Error::new(
            ErrorKind::UnexpectedEof,
            "incomplete trailing BGZF block in megachunk",
        ));
    }
    let mut out = Buffer::default();
    decompress(packed, &runs, &mut out)?;
    let mut bytes = out.bytes;
    bytes.truncate(out.len);
    Ok(bytes)
}

/// Appends the data of `runs` to `to`.
fn decompress<'a>(packed: &'a [u8], runs: &[Run], to: &mut Buffer) -> io::Result<()> {
    let mut left = to.grow(runs.iter().map(|r| r.1).sum());
    let mut start = 0;
    let mut work = Vec::with_capacity(runs.len());
    for &(end, data) in runs {
        let (out, rest) = left.split_at_mut_checked(data).unwrap_or_default();
        work.push((packed.get(start..end).unwrap_or_default(), out));
        (left, start) = (rest, end);
    }
    let empty: &'a [u8] = &[];
    let inflate = |reader: &mut bgzf::io::Reader<&'a [u8]>,
                   (packed, out): (&'a [u8], &mut [u8])| {
        *reader.get_mut() = packed;
        reader.read_exact(out)?;
        // Blocks behind the last data are checked too.
        match reader.fill_buf()? {
            [] => Ok(()),
            _ => Err(ErrorKind::InvalidData.into()),
        }
    };
    if work.len() <= 1 || rayon::current_thread_index().is_some() {
        let mut reader = bgzf::io::Reader::new(empty);
        work.into_iter()
            .try_for_each(|item| inflate(&mut reader, item))
    } else {
        work.into_par_iter()
            .try_for_each_init(|| bgzf::io::Reader::new(empty), inflate)
    }
}

impl Read for Pieces<'_> {
    fn read(&mut self, to: &mut [u8]) -> io::Result<usize> {
        let count = self.fill_buf()?.read(to)?;
        self.consume(count);
        Ok(count)
    }
}

impl BufRead for Pieces<'_> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.taken >= self.ahead.len {
            let mut ahead = std::mem::take(&mut self.ahead);
            ahead.truncate(0);
            self.taken = 0;
            self.append(&mut ahead, HEADER_BYTES)?;
            self.ahead = ahead;
        }
        Ok(self.ahead.as_slice().get(self.taken..).unwrap_or_default())
    }

    fn consume(&mut self, count: usize) {
        self.taken = self.taken.saturating_add(count).min(self.ahead.len);
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::io::{Seek as _, Write as _};

    use super::*;

    fn file(bytes: &[u8]) -> File {
        let mut file = tempfile::tempfile().unwrap();
        file.write_all(bytes).unwrap();
        file.rewind().unwrap();
        file
    }

    fn compressed(data: &[u8]) -> Vec<u8> {
        let mut writer = bgzf::io::Writer::new(Vec::new());
        for part in data.chunks(50_000) {
            writer.write_all(part).unwrap();
            // Blocks of different sizes.
            if part.len() % 7 != 0 {
                writer.flush().unwrap();
            }
        }
        writer.finish().unwrap()
    }

    #[test]
    fn pieces_join_to_the_whole_input() {
        let data: Vec<u8> = (0_u32..3_000_001)
            .map(|i| (i.wrapping_mul(2_654_435_761) >> 27).to_le_bytes()[0])
            .collect();
        let packed = compressed(&data);
        for size in [1, 100_000, 1 << 20, usize::MAX] {
            for pieces in [
                Pieces::compressed(file(&packed)),
                Pieces::plain(data.as_slice()),
            ] {
                let mut pieces = pieces;
                // A header is read first.
                let mut head = vec![0; 1_000];
                pieces.read_exact(&mut head).unwrap();
                let mut out = Buffer::default();
                out.push(&head);
                if matches!(pieces.input, Input::Plain(_)) && size == 1 {
                    continue;
                }
                while pieces.append(&mut out, size).unwrap() {}
                assert!(out.as_slice() == data, "{size}");
                assert!(!pieces.append(&mut out, size).unwrap());
            }
        }
    }

    #[test]
    fn damaged_blocks_are_errors() {
        let packed = compressed(&vec![b'x'; 200_000]);
        let read = |bytes: &[u8]| {
            let (mut pieces, mut out) = (Pieces::compressed(file(bytes)), Buffer::default());
            while pieces.append(&mut out, 1 << 20)? {}
            Ok::<usize, io::Error>(out.len)
        };
        assert_eq!(read(&packed).unwrap(), 200_000);
        assert!(read(&packed[..packed.len() - 1]).is_err());
        for at in [0, 16, packed.len() / 2, packed.len() - 40] {
            let mut bad = packed.clone();
            bad[at] ^= 0x15;
            assert!(read(&bad).is_err(), "{at}");
        }
    }
}
