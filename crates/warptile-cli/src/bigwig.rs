//! Reads all values of a `bigWig` file, as described in Kent et al. 2010
//! (<https://doi.org/10.1093/bioinformatics/btq351>).

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{Read as _, Seek as _, SeekFrom};
use std::path::{Path, PathBuf};

use flate2::read::ZlibDecoder;
use warptile_core::CoreError;
use warptile_core::wire::WireCursor;

const MAGIC: u32 = 0x888F_FC26;
const CONTIG_TREE_MAGIC: u32 = 0x78CA_8C91;
const INDEX_MAGIC: u32 = 0x2468_ACE0;
/// Bytes before the data of a block.
const SECTION_HEADER: usize = 24;
/// Largest block and node accepted, so that a corrupt length cannot demand unbounded memory.
const MAX_BYTES: u64 = 1 << 28;

/// Half-open 0-based interval and its value.
pub type Value = ((u32, u32), f32);

/// Compressed values of a part of a contig.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Block {
    contig: u32,
    start: u32,
    offset: u64,
    size: u64,
}

pub struct BigWig {
    path: PathBuf,
    file: File,
    len: u64,
    contig_tree: u64,
    index: u64,
    /// Size of the largest block, 0 if they are not compressed.
    largest_block: u32,
}

/// Whether the file starts like a `bigWig` file.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors.
pub fn is_bigwig(path: &Path) -> Result<bool, CoreError> {
    let failed = |e| CoreError::Storage(format!("read {}: {e}", path.display()));
    let mut start = Vec::new();
    let file = File::open(path).map_err(failed)?;
    file.take(4).read_to_end(&mut start).map_err(failed)?;
    Ok(start == MAGIC.to_le_bytes())
}

impl BigWig {
    pub fn open(path: &Path) -> Result<Self, CoreError> {
        let failed = |e| CoreError::Storage(format!("read {}: {e}", path.display()));
        let file = File::open(path).map_err(failed)?;
        let mut out = Self {
            path: path.to_owned(),
            len: file.metadata().map_err(failed)?.len(),
            file,
            contig_tree: 0,
            index: 0,
            largest_block: 0,
        };
        let header = out.bytes(0, 64)?;
        let mut cur = WireCursor::new(&header);
        // Magic, version and number of zoom levels.
        cur.read_u64()?;
        out.contig_tree = cur.read_u64()?;
        // Start of the data.
        cur.read_u64()?;
        out.index = cur.read_u64()?;
        // Field counts, autoSql and summary.
        cur.read_u32()?;
        cur.read_u64()?;
        cur.read_u64()?;
        out.largest_block = cur.read_u32()?;
        Ok(out)
    }

    fn damaged(&self, what: &str) -> CoreError {
        CoreError::Codec(format!(
            "{}: damaged bigWig file: {what}",
            self.path.display()
        ))
    }

    fn bytes(&mut self, offset: u64, len: u64) -> Result<Vec<u8>, CoreError> {
        if len > MAX_BYTES || offset.saturating_add(len) > self.len {
            return Err(self.damaged("it ends early"));
        }
        let mut bytes = Vec::new();
        self.file
            .seek(SeekFrom::Start(offset))
            .and_then(|_| self.file.by_ref().take(len).read_to_end(&mut bytes))
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", self.path.display())))?;
        Ok(bytes)
    }

    /// Calls `item` with the content of each leaf item of the tree with its root at `root`. An
    /// inner item ends with the offset of its child.
    fn walk(
        &mut self,
        root: u64,
        (leaf_len, inner_len): (u32, u32),
        mut item: impl FnMut(&[u8]) -> Result<(), CoreError>,
    ) -> Result<(), CoreError> {
        let mut open = vec![root];
        // Every node takes at least four bytes, so more visits mean that the tree has a loop.
        let mut left = self.len / 4;
        while let Some(node) = open.pop() {
            left = left.checked_sub(1).ok_or_else(|| self.damaged("loop"))?;
            let start = self.bytes(node, 4)?;
            let mut cur = WireCursor::new(&start);
            let leaf = cur.read_u8()? == 1;
            cur.read_u8()?;
            let count = u64::from(cur.read_u16()?);
            let len = if leaf { leaf_len } else { inner_len };
            let items = self.bytes(node.saturating_add(4), count.saturating_mul(len.into()))?;
            let items = items.chunks_exact(usize::try_from(len).unwrap_or(usize::MAX).max(1));
            if leaf {
                items.into_iter().try_for_each(&mut item)?;
            } else {
                for inner in items {
                    let child = inner.last_chunk::<8>().map(|c| u64::from_le_bytes(*c));
                    open.push(child.ok_or_else(|| self.damaged("tree"))?);
                }
            }
        }
        Ok(())
    }

    /// Names of the contigs and their blocks, ascending by position.
    pub fn contigs(&mut self) -> Result<Vec<(String, Vec<Block>)>, CoreError> {
        let header = self.bytes(self.contig_tree, 32)?;
        let mut cur = WireCursor::new(&header);
        let magic = cur.read_u32()?;
        cur.read_u32()?;
        let (key, value) = (cur.read_u32()?, cur.read_u32()?);
        if magic != CONTIG_TREE_MAGIC || value != 8 || key == 0 || key > 1 << 16 {
            return Err(self.damaged("contigs"));
        }
        let mut names: BTreeMap<u32, String> = BTreeMap::new();
        let len = key.saturating_add(8);
        self.walk(self.contig_tree.saturating_add(32), (len, len), |item| {
            let mut cur = WireCursor::new(item);
            let name = cur.read_slice(usize::try_from(key).unwrap_or(usize::MAX))?;
            let name = name.split(|b| *b == 0).next().unwrap_or_default();
            let name = String::from_utf8_lossy(name).into_owned();
            names.insert(cur.read_u32()?, name);
            Ok(())
        })?;
        let magic = self.bytes(self.index, 48)?;
        if WireCursor::new(&magic).read_u32()? != INDEX_MAGIC {
            return Err(self.damaged("index"));
        }
        let mut blocks: BTreeMap<u32, Vec<Block>> = BTreeMap::new();
        self.walk(self.index.saturating_add(48), (32, 24), |item| {
            let mut cur = WireCursor::new(item);
            let (contig, start) = (cur.read_u32()?, cur.read_u32()?);
            cur.read_u64()?;
            let (offset, size) = (cur.read_u64()?, cur.read_u64()?);
            blocks.entry(contig).or_default().push(Block {
                contig,
                start,
                offset,
                size,
            });
            Ok(())
        })?;
        let mut out = Vec::new();
        for (contig, mut blocks) in blocks {
            blocks.sort_unstable();
            let name = names.remove(&contig);
            out.push((name.ok_or_else(|| self.damaged("contig number"))?, blocks));
        }
        Ok(out)
    }

    /// Values of a block. A value that is not a number counts as 0.
    pub fn read(&mut self, block: &Block) -> Result<Vec<Value>, CoreError> {
        let mut data = self.bytes(block.offset, block.size)?;
        if self.largest_block > 0 {
            let limit = u64::from(self.largest_block).min(MAX_BYTES);
            let mut plain = Vec::new();
            ZlibDecoder::new(data.as_slice())
                .take(limit)
                .read_to_end(&mut plain)
                .map_err(|e| self.damaged(&e.to_string()))?;
            data = plain;
        }
        Self::values(block, &data).ok_or_else(|| self.damaged("block"))
    }

    fn values(block: &Block, data: &[u8]) -> Option<Vec<Value>> {
        let (header, items) = data.split_at_checked(SECTION_HEADER)?;
        let mut cur = WireCursor::new(header);
        let mut number = || cur.read_u32().ok();
        if number()? != block.contig {
            return None;
        }
        let (start, _end, step, span) = (number()?, number()?, number()?, number()?);
        let kind = cur.read_u8().ok()?;
        cur.read_u8().ok()?;
        let count = cur.read_u16().ok()?;
        let len = match kind {
            1 => 12,
            2 => 8,
            3 => 4,
            _ => return None,
        };
        let items = items.get(..usize::from(count).checked_mul(len)?)?;
        let mut next = start;
        let values = items.chunks_exact(len).map(|item| {
            let mut cur = WireCursor::new(item);
            let mut number = || cur.read_u32().ok();
            let range = match kind {
                1 => (number()?, number()?),
                2 => {
                    let start = number()?;
                    (start, start.checked_add(span)?)
                }
                _ => {
                    let start = next;
                    next = next.checked_add(step)?;
                    (start, start.checked_add(span)?)
                }
            };
            let value = f32::from_bits(number()?);
            Some((range, if value.is_nan() { 0.0 } else { value }))
        });
        values.collect()
    }
}
