//! Finished parts of the capsules of a bulk load, until the end of the file completes the capsules.
//!
//! Every window adds a part per sample. Most are too small to compress them on their own. When they
//! take too much memory, they move to a temporary file, compressed for many samples at once. In the
//! end the capsules are completed in groups, because
//! together they take many times the memory of the file.

use std::fs::File;
use std::io::{ErrorKind, Read, Seek, SeekFrom, Write};
use std::path::PathBuf;

use rayon::prelude::*;
use warptile_capsule::{SealedContigChunk, WarpCapsuleData, WarpCapsuleWriter};
use warptile_core::{ContigId, CoreError, EnvelopeCryptor};

use super::bulk_stream_types::StreamedCapsule;

/// Size of the capsules completed at once. Packing them takes several times as much memory.
const MAX_COMPLETED: u64 = 256 * 1024 * 1024;
/// Capsules are completed in multiples of the number that is stored together.
const GROUP: usize = 64;
/// Groups completed at once if they are small.
const MAX_GROUPS: u64 = 32;
const LEVEL: i32 = 1;

/// Parts of one sample in memory.
#[derive(Debug, Default)]
pub(super) struct HeldParts {
    bytes: Vec<u8>,
    /// Size of the capsule so far.
    capsule_len: u64,
}

/// Parts that were moved to the file, compressed for [`GROUP`] samples at a time.
#[derive(Debug, Clone, Copy)]
struct Frame {
    at: u64,
    len: usize,
    raw_len: usize,
}

/// Capsules of a bulk load, completed on demand in the order of the samples.
#[derive(Debug)]
pub struct HeldCapsules {
    samples: Vec<(String, WarpCapsuleData)>,
    parts: Vec<HeldParts>,
    /// Without it, everything stays in memory.
    directory: Option<PathBuf>,
    file: Option<File>,
    /// For each move to the file, one frame for every [`GROUP`] samples.
    moves: Vec<Vec<Frame>>,
    max_held: usize,
    raw_sections: bool,
    next: usize,
}

impl HeldParts {
    pub(super) fn add(&mut self, part: &SealedContigChunk) -> Result<(), CoreError> {
        self.bytes.extend(part.contig.0.to_le_bytes());
        self.bytes.extend(part.chunk_ord.to_le_bytes());
        for n in [
            part.record_count,
            part.ref_block_count,
            part.spanning_count,
            part.witness_count,
            part.raw_len,
            part.crc32,
            length(part.stored.len())?,
        ] {
            self.bytes.extend(n.to_le_bytes());
        }
        self.bytes.extend(&part.stored);
        let len = u64::try_from(part.stored.len()).unwrap_or(u64::MAX);
        self.capsule_len = self.capsule_len.saturating_add(len);
        Ok(())
    }

    pub(super) fn take(&mut self) -> Result<Vec<SealedContigChunk>, CoreError> {
        read_parts(&std::mem::take(self).bytes)
    }
}

/// Bytes before the stored ones of a part.
const HEADER: usize = 32;

fn length(len: usize) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow {
        context: "capsule part length",
    })
}

fn read_parts(mut bytes: &[u8]) -> Result<Vec<SealedContigChunk>, CoreError> {
    let broken = || CoreError::Codec("temporary capsule parts are damaged".to_owned());
    let mut parts = Vec::new();
    while !bytes.is_empty() {
        let (header, rest) = bytes.split_first_chunk::<HEADER>().ok_or_else(broken)?;
        let (ids, numbers) = header.split_first_chunk::<4>().ok_or_else(broken)?;
        let [a, b, c, d] = *ids;
        let mut numbers = numbers.as_chunks().0.iter().map(|n| u32::from_le_bytes(*n));
        let mut number = || numbers.next().ok_or_else(broken);
        let mut part = SealedContigChunk {
            contig: ContigId(u16::from_le_bytes([a, b])),
            chunk_ord: u16::from_le_bytes([c, d]),
            record_count: number()?,
            ref_block_count: number()?,
            spanning_count: number()?,
            witness_count: number()?,
            raw_len: number()?,
            crc32: number()?,
            stored: Vec::new(),
        };
        let len = usize::try_from(number()?).map_err(|_| broken())?;
        let (stored, rest) = rest.split_at_checked(len).ok_or_else(broken)?;
        part.stored = stored.to_vec();
        parts.push(part);
        bytes = rest;
    }
    Ok(parts)
}

impl HeldCapsules {
    /// `raw_sections` tells whether the parts are not compressed yet.
    pub(super) fn new(
        samples: usize,
        directory: Option<PathBuf>,
        max_held: usize,
        raw_sections: bool,
    ) -> Self {
        Self {
            samples: Vec::new(),
            parts: (0..samples).map(|_| HeldParts::default()).collect(),
            directory,
            file: None,
            moves: Vec::new(),
            max_held,
            raw_sections,
            next: 0,
        }
    }

    pub(super) fn parts_mut(&mut self) -> &mut [HeldParts] {
        &mut self.parts
    }

    /// Moves the parts to the file if they take too much memory.
    pub(super) fn bound_memory(&mut self) -> Result<(), CoreError> {
        let held: usize = self.parts.iter().map(|p| p.bytes.capacity()).sum();
        let Some(directory) = self.directory.as_ref().filter(|_| held > self.max_held) else {
            return Ok(());
        };
        let failed = |e: std::io::Error| {
            CoreError::Storage(format!("temporary file in {}: {e}", directory.display()))
        };
        let file = match &mut self.file {
            Some(file) => file,
            none => none.insert(tempfile::tempfile_in(directory).map_err(failed)?),
        };
        let mut at = file.stream_position().map_err(failed)?;
        let mut frames = Vec::with_capacity(self.parts.len().div_ceil(GROUP));
        // A few at a time, so that the compressed ones take little memory.
        for parts in self
            .parts
            .chunks_mut(GROUP * rayon::current_num_threads().max(1))
        {
            let packed: Vec<_> = parts
                .par_chunks_mut(GROUP)
                .map(pack_group)
                .collect::<std::io::Result<_>>()
                .map_err(failed)?;
            for (raw_len, packed) in packed {
                file.write_all(&packed).map_err(failed)?;
                let len = packed.len();
                frames.push(Frame { at, len, raw_len });
                at = at.saturating_add(u64::try_from(len).unwrap_or(u64::MAX));
            }
        }
        self.moves.push(frames);
        Ok(())
    }

    /// Ends the parts. `samples` have the rest of what the capsules contain.
    pub(super) fn finish(&mut self, samples: Vec<(String, WarpCapsuleData)>) {
        self.samples = samples;
    }

    /// Completes the next capsules; none if there are no more.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the temporary file cannot be read, and errors of
    /// `cryptor`, which must be the one of the bulk load.
    pub fn next_capsules(
        &mut self,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<StreamedCapsule>, CoreError> {
        let left = self.samples.len().saturating_sub(self.next);
        let ahead = self.parts.iter().skip(self.next).take(GROUP);
        let group_len = ahead.map(|p| p.capsule_len).sum::<u64>().max(1);
        let groups = (MAX_COMPLETED / group_len).clamp(1, MAX_GROUPS);
        let count = usize::try_from(groups).unwrap_or(1).saturating_mul(GROUP);
        let count = count.min(left);
        let mut bytes = vec![Vec::new(); count];
        if let Some(file) = &mut self.file {
            // Groups start at multiples of their size.
            let first = self.next / GROUP;
            for frames in &self.moves {
                read_move(file, frames.get(first..), &mut bytes)
                    .map_err(|e| CoreError::Storage(format!("read temporary file: {e}")))?;
            }
        }
        let parts = self.parts.iter_mut().skip(self.next);
        for (bytes, part) in bytes.iter_mut().zip(parts) {
            bytes.append(&mut part.bytes);
            part.bytes = Vec::new();
        }
        let samples: Vec<_> = self
            .samples
            .iter_mut()
            .skip(self.next)
            .take(count)
            .collect();
        self.next = self.next.saturating_add(count);
        let raw = self.raw_sections;
        samples
            .into_par_iter()
            .zip(bytes)
            .map(|((name, data), bytes)| {
                let parts = read_parts(&bytes)?;
                drop(bytes);
                // An envelope takes more space than the calls of a window. Without one, joining
                // saves too little for the time it takes.
                let write = if cryptor.is_some() {
                    WarpCapsuleWriter::join_chunks
                } else {
                    WarpCapsuleWriter::stitch_chunks
                };
                let capsule_bytes = write(data, parts, cryptor, raw)?;
                data.site_calls = None;
                Ok(StreamedCapsule {
                    sample_name: std::mem::take(name),
                    callset_id: data.callset_id,
                    subject: data.subject,
                    capsule_bytes,
                    header_template_sha256: data.header_template_sha256,
                    provenance: std::mem::take(&mut data.provenance),
                })
            })
            .collect()
    }
}

/// Takes the parts of up to [`GROUP`] samples. Returns their compressed form, in which the lengths
/// come first, and its size before.
fn pack_group(parts: &mut [HeldParts]) -> std::io::Result<(usize, Vec<u8>)> {
    let len: usize = parts.iter().map(|p| p.bytes.len() + LENGTH).sum();
    let mut raw = Vec::with_capacity(len);
    for part in &*parts {
        let len = u64::try_from(part.bytes.len()).unwrap_or(u64::MAX);
        raw.extend(len.to_le_bytes());
    }
    for part in parts {
        raw.append(&mut part.bytes);
        part.bytes = Vec::new();
    }
    Ok((raw.len(), zstd::bulk::compress(&raw, LEVEL)?))
}

/// Bytes of a length in a frame.
const LENGTH: usize = 8;

/// Appends the parts of consecutive samples, whose groups come first in `frames`.
fn read_move(
    file: &mut File,
    frames: Option<&[Frame]>,
    bytes: &mut [Vec<u8>],
) -> std::io::Result<()> {
    let groups = bytes.chunks_mut(GROUP).zip(frames.unwrap_or_default());
    let mut read = Vec::new();
    for (group, frame) in groups {
        let mut packed = vec![0; frame.len];
        file.seek(SeekFrom::Start(frame.at))?;
        file.read_exact(&mut packed)?;
        read.push((group, packed, frame.raw_len));
    }
    read.into_par_iter()
        .try_for_each(|(group, packed, raw_len)| {
            let raw = zstd::bulk::decompress(&packed, raw_len)?;
            unpack_group(&raw, group).ok_or_else(|| ErrorKind::InvalidData.into())
        })
}

/// Appends the parts in the frame `raw` to those of its samples. `None` if it is damaged.
fn unpack_group(raw: &[u8], group: &mut [Vec<u8>]) -> Option<()> {
    let (lengths, mut raw) = raw.split_at_checked(group.len().checked_mul(LENGTH)?)?;
    for (bytes, len) in group.iter_mut().zip(lengths.as_chunks().0) {
        let len = usize::try_from(u64::from_le_bytes(*len)).ok()?;
        let (parts, rest) = raw.split_at_checked(len)?;
        bytes.extend(parts);
        raw = rest;
    }
    raw.is_empty().then_some(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    fn part(n: u8, ord: u16) -> SealedContigChunk {
        SealedContigChunk {
            contig: ContigId(3),
            chunk_ord: ord,
            record_count: 1,
            ref_block_count: 2,
            spanning_count: 3,
            witness_count: 4,
            raw_len: 5,
            crc32: 0xdead_beef,
            stored: vec![n; 1_000 + usize::from(n)],
        }
    }

    #[test]
    fn parts_come_back_from_memory_and_file_in_order() {
        let dir = tempfile::tempdir().unwrap();
        // The samples from `first` on are read, which start a group.
        for (samples, first) in [(5_usize, 0_usize), (150, 64), (150, 128)] {
            let mut held = HeldCapsules::new(samples, Some(dir.path().to_owned()), 1, true);
            let has = |n: usize, ord: u16| n + 1 < samples || ord == 1;
            let number = |n: usize| u8::try_from(n).unwrap();
            for ord in 0..3_u16 {
                for (n, parts) in held.parts_mut().iter_mut().enumerate() {
                    // The last sample has fewer parts.
                    if has(n, ord) {
                        parts.add(&part(number(n), ord)).unwrap();
                    }
                }
                if ord < 2 {
                    held.bound_memory().unwrap();
                }
            }
            assert_eq!(held.moves.len(), 2);
            let mut bytes = vec![Vec::new(); samples - first];
            let file = held.file.as_mut().unwrap();
            for frames in &held.moves {
                read_move(file, frames.get(first / GROUP..), &mut bytes).unwrap();
            }
            for (n, bytes) in (first..).zip(&mut bytes) {
                bytes.append(&mut held.parts[n].bytes);
                let ords = (0..3).filter(|ord| has(n, *ord));
                let expected: Vec<_> = ords.map(|ord| part(number(n), ord)).collect();
                assert_eq!(read_parts(bytes).unwrap(), expected);
                assert!(read_parts(&bytes[..bytes.len() - 1]).is_err());
            }
            // Frames of another number of samples, or cut ones.
            let raw = pack_group(&mut held.parts[..3]).unwrap();
            let raw = zstd::bulk::decompress(&raw.1, raw.0).unwrap();
            assert_eq!(unpack_group(&raw, &mut vec![Vec::new(); 3]), Some(()));
            assert_eq!(
                unpack_group(&raw[..raw.len() - 1], &mut vec![Vec::new(); 3]),
                None
            );
            assert_eq!(unpack_group(&raw, &mut vec![Vec::new(); 2]), None);
        }
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0);
    }
}
