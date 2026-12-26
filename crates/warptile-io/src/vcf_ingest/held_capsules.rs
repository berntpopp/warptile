//! Finished parts of the capsules of a bulk load, until the end of the file completes the capsules.
//!
//! Every window adds a part per sample. Parts are kept compressed, and move to a temporary file
//! when they take too much memory. In the end the capsules are completed in groups, because
//! together they take many times the memory of the file.

use std::fs::File;
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::path::PathBuf;

use rayon::prelude::*;
use warptile_capsule::{SealedContigChunk, WarpCapsuleData, WarpCapsuleWriter};
use warptile_core::{ContigId, CoreError, EnvelopeCryptor};
use zstd::bulk::Compressor;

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

/// Compressor of parts, which is costly to create.
#[derive(Default)]
pub(super) struct PartPacker(Option<Compressor<'static>>);

impl PartPacker {
    fn pack(&mut self, part: &[u8]) -> Result<Vec<u8>, CoreError> {
        let failed = |e: std::io::Error| CoreError::Codec(format!("compress capsule part: {e}"));
        let compressor = match &mut self.0 {
            Some(compressor) => compressor,
            none => none.insert(Compressor::new(LEVEL).map_err(failed)?),
        };
        compressor.compress(part).map_err(failed)
    }
}

/// Capsules of a bulk load, completed on demand in the order of the samples.
#[derive(Debug)]
pub struct HeldCapsules {
    samples: Vec<(String, WarpCapsuleData)>,
    parts: Vec<HeldParts>,
    /// Without it, everything stays in memory.
    directory: Option<PathBuf>,
    file: Option<File>,
    /// For each move to the file, where the parts of every sample start, and the end.
    moves: Vec<Vec<u64>>,
    max_held: usize,
    raw_sections: bool,
    next: usize,
}

impl HeldParts {
    /// Adds a part. Only `raw` ones can be compressed.
    pub(super) fn add(
        &mut self,
        part: &SealedContigChunk,
        raw: bool,
        zstd: &mut PartPacker,
    ) -> Result<(), CoreError> {
        let packed = raw.then(|| zstd.pack(&part.stored)).transpose()?;
        let stored = packed.as_ref().unwrap_or(&part.stored);
        self.bytes.reserve(stored.len().saturating_add(HEADER));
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
            length(stored.len())?,
        ] {
            self.bytes.extend(n.to_le_bytes());
        }
        self.bytes.extend(stored);
        let len = u64::try_from(part.stored.len()).unwrap_or(u64::MAX);
        self.capsule_len = self.capsule_len.saturating_add(len);
        Ok(())
    }
}

impl HeldParts {
    /// Takes the parts, which were added with this `raw`.
    pub(super) fn take(&mut self, raw: bool) -> Result<Vec<SealedContigChunk>, CoreError> {
        read_parts(&std::mem::take(self).bytes, raw)
    }
}

/// Bytes before the stored ones of a part.
const HEADER: usize = 36;

fn length(len: usize) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow {
        context: "capsule part length",
    })
}

fn read_parts(mut bytes: &[u8], raw: bool) -> Result<Vec<SealedContigChunk>, CoreError> {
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
        let as_usize = |n: u32| usize::try_from(n).map_err(|_| broken());
        let (len, packed_len) = (as_usize(number()?)?, as_usize(number()?)?);
        let (packed, rest) = rest.split_at_checked(packed_len).ok_or_else(broken)?;
        part.stored = if raw {
            zstd::bulk::decompress(packed, len).map_err(|_| broken())?
        } else {
            packed.to_vec()
        };
        if part.stored.len() != len {
            return Err(broken());
        }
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
        let mut out = BufWriter::with_capacity(1 << 20, file);
        let mut places = Vec::with_capacity(self.parts.len().saturating_add(1));
        for part in &mut self.parts {
            places.push(at);
            out.write_all(&part.bytes).map_err(failed)?;
            at = at.saturating_add(u64::try_from(part.bytes.len()).unwrap_or(u64::MAX));
            part.bytes = Vec::new();
        }
        out.flush().map_err(failed)?;
        places.push(at);
        self.moves.push(places);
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
            for places in &self.moves {
                read_move(file, places.get(self.next..), &mut bytes)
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
                let parts = read_parts(&bytes, raw)?;
                drop(bytes);
                let capsule_bytes = WarpCapsuleWriter::stitch_chunks(data, parts, cryptor, raw)?;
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

/// Appends the parts of consecutive samples, whose places come first in `places`.
fn read_move(
    file: &mut File,
    places: Option<&[u64]>,
    bytes: &mut [Vec<u8>],
) -> std::io::Result<()> {
    let places = places.unwrap_or_default();
    let Some(first) = places.first() else {
        return Ok(());
    };
    file.seek(SeekFrom::Start(*first))?;
    for (bytes, (start, end)) in bytes
        .iter_mut()
        .zip(places.iter().zip(places.iter().skip(1)))
    {
        let len = end.saturating_sub(*start);
        let got = Read::by_ref(file).take(len).read_to_end(bytes)?;
        if u64::try_from(got).unwrap_or(0) != len {
            return Err(std::io::ErrorKind::UnexpectedEof.into());
        }
    }
    Ok(())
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
        for raw in [true, false] {
            let mut held = HeldCapsules::new(5, Some(dir.path().to_owned()), 1, raw);
            for ord in 0..3_u16 {
                for (n, parts) in (0..).zip(held.parts_mut()) {
                    // The last sample has fewer parts.
                    if n < 4 || ord == 1 {
                        let packer = &mut PartPacker::default();
                        parts.add(&part(n, ord), raw, packer).unwrap();
                    }
                }
                if ord < 2 {
                    held.bound_memory().unwrap();
                }
            }
            assert_eq!(held.moves.len(), 2);
            let mut bytes = vec![Vec::new(); 3];
            let file = held.file.as_mut().unwrap();
            for places in &held.moves {
                read_move(file, places.get(2..), &mut bytes).unwrap();
            }
            for (at, bytes) in bytes.iter_mut().enumerate() {
                bytes.append(&mut held.parts[2 + at].bytes);
                let n = u8::try_from(2 + at).unwrap();
                let expected: Vec<_> = (0..3)
                    .filter(|ord| n < 4 || *ord == 1)
                    .map(|ord| part(n, ord))
                    .collect();
                assert_eq!(read_parts(bytes, raw).unwrap(), expected);
                assert!(read_parts(&bytes[..bytes.len() - 1], raw).is_err());
            }
        }
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0);
    }
}
