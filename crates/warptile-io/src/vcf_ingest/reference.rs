//! The reference genome of an ingest: checks `REF` and moves indels in repeats to the left, like
//! `bcftools norm -f`.

use std::collections::{HashMap, VecDeque};
use std::fs::File;
use std::ops::Deref;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock, Weak};
use std::time::SystemTime;

use noodles::core::{Position, Region};
use noodles::fasta::fai;
use noodles::fasta::io::indexed_reader::Builder;
use warptile_catalog::frame::sha256_hex;
use warptile_core::CoreError;

use crate::contig::canonical_human_contig_id;

/// Most bases that an allele is moved. `bcftools norm` sorts its output over this distance too.
pub(super) const MAX_SHIFT: usize = 1000;

/// Fixed non-overlapping FASTA block size (`2 MiB`) shared across all cursors sweeping a genome.
pub(super) const BLOCK_BYTES: usize = 2 << 20;

/// Maximum cached FASTA bases retained per reference file (`256 MiB`, i.e., up to 128 blocks).
const MAX_CACHE_BYTES: usize = 256 << 20;

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct CacheKey {
    path: PathBuf,
    file_len: u64,
    modified: Option<SystemTime>,
    fai_digest: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct BlockKey {
    contig: Vec<u8>,
    block_idx: usize,
}

type CacheRegistry = Mutex<HashMap<CacheKey, Weak<SharedContigCache>>>;

static CONTIG_CACHE_REGISTRY: OnceLock<CacheRegistry> = OnceLock::new();

struct CacheState {
    /// Bounded byte-budgeted LRU of `(BlockKey, Arc<Bases>)`; back is most recently used.
    entries: VecDeque<(BlockKey, Arc<Bases>)>,
    cached_bytes: usize,
    max_bytes: usize,
    /// Per-block single-flight locks so concurrent cursors load each block once.
    loaders: HashMap<BlockKey, Weak<Mutex<()>>>,
}

impl CacheState {
    fn new(max_bytes: usize) -> Self {
        Self {
            entries: VecDeque::new(),
            cached_bytes: 0,
            max_bytes,
            loaders: HashMap::new(),
        }
    }
}

struct SharedContigCache {
    path: PathBuf,
    index: fai::Index,
    state: Mutex<CacheState>,
    block_reads: AtomicUsize,
    bytes_read: AtomicUsize,
}

impl std::fmt::Debug for SharedContigCache {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SharedContigCache")
            .field("path", &self.path)
            .field("block_reads", &self.block_reads.load(Ordering::Relaxed))
            .finish_non_exhaustive()
    }
}

impl SharedContigCache {
    fn new(path: PathBuf, index: fai::Index) -> Self {
        Self {
            path,
            index,
            state: Mutex::new(CacheState::new(MAX_CACHE_BYTES)),
            block_reads: AtomicUsize::new(0),
            bytes_read: AtomicUsize::new(0),
        }
    }

    fn failed(&self, e: &dyn std::fmt::Display) -> CoreError {
        CoreError::Storage(format!("read {}: {e}", self.path.display()))
    }

    fn resolve_record(&self, contig: &str) -> Result<(Vec<u8>, usize), CoreError> {
        let records = self.index.as_ref();
        let known = canonical_human_contig_id(contig);
        let is_alias = |name: &[u8]| {
            let name = std::str::from_utf8(name).ok();
            known.is_some() && name.and_then(canonical_human_contig_id) == known
        };
        let named = records.iter().find(|r| r.name() == contig.as_bytes());
        let record = named.or_else(|| records.iter().find(|r| is_alias(r.name())));
        let record = record.ok_or_else(|| {
            let path = self.path.display();
            CoreError::Codec(format!("contig '{contig}' is not in {path}"))
        })?;
        let length = usize::try_from(record.length()).unwrap_or(usize::MAX);
        Ok((record.name().to_vec(), length))
    }

    fn get_cached(state: &mut CacheState, key: &BlockKey) -> Option<Arc<Bases>> {
        let pos = state.entries.iter().position(|(k, _)| k == key)?;
        if pos.saturating_add(1) < state.entries.len()
            && let Some(entry) = state.entries.remove(pos)
        {
            state.entries.push_back(entry);
        }
        state.entries.back().map(|(_, bases)| Arc::clone(bases))
    }

    fn load_block(
        &self,
        record_name: &[u8],
        contig_len: usize,
        block_idx: usize,
    ) -> Result<Arc<Bases>, CoreError> {
        let key = BlockKey {
            contig: record_name.to_vec(),
            block_idx,
        };
        let loader = {
            let mut state = self
                .state
                .lock()
                .map_err(|_| CoreError::Storage("reference block cache poisoned".to_owned()))?;
            if let Some(hit) = Self::get_cached(&mut state, &key) {
                return Ok(hit);
            }
            state.loaders.retain(|_, weak| weak.strong_count() > 0);
            if let Some(existing) = state.loaders.get(&key).and_then(Weak::upgrade) {
                existing
            } else {
                let created = Arc::new(Mutex::new(()));
                state.loaders.insert(key.clone(), Arc::downgrade(&created));
                created
            }
        };

        let _load_guard = loader
            .lock()
            .map_err(|_| CoreError::Storage("reference block loader poisoned".to_owned()))?;
        {
            let mut state = self
                .state
                .lock()
                .map_err(|_| CoreError::Storage("reference block cache poisoned".to_owned()))?;
            if let Some(hit) = Self::get_cached(&mut state, &key) {
                return Ok(hit);
            }
        }

        let bases = self.read_block(record_name, contig_len, block_idx)?;
        {
            let mut state = self
                .state
                .lock()
                .map_err(|_| CoreError::Storage("reference block cache poisoned".to_owned()))?;
            if let Some(pos) = state.entries.iter().position(|(k, _)| k == &key)
                && let Some((_, old)) = state.entries.remove(pos)
            {
                state.cached_bytes = state.cached_bytes.saturating_sub(old.text.len());
            }
            state.cached_bytes = state.cached_bytes.saturating_add(bases.text.len());
            state.entries.push_back((key, Arc::clone(&bases)));
            while state.entries.len() > 1
                && state.cached_bytes > state.max_bytes
                && let Some((_, evicted)) = state.entries.pop_front()
            {
                state.cached_bytes = state.cached_bytes.saturating_sub(evicted.text.len());
            }
        }
        Ok(bases)
    }

    fn read_block(
        &self,
        record_name: &[u8],
        contig_len: usize,
        block_idx: usize,
    ) -> Result<Arc<Bases>, CoreError> {
        let start = block_idx.saturating_mul(BLOCK_BYTES);
        let end = start.saturating_add(BLOCK_BYTES).min(contig_len);
        let first = Position::new(start.saturating_add(1));
        let (Some(first), Some(last)) = (first, Position::new(end).filter(|_| start < end)) else {
            return Ok(Arc::new(Bases {
                start: 0,
                text: Vec::new(),
                length: contig_len,
            }));
        };
        let mut reader = Builder::default()
            .set_index(self.index.clone())
            .build_from_path(&self.path)
            .map_err(|e| self.failed(&e))?;
        let region = Region::new(record_name, first..=last);
        let found = reader.query(&region).map_err(|e| self.failed(&e))?;
        let bases = found.sequence().as_ref().to_ascii_uppercase();
        if bases.len() != end - start || !bases.iter().all(u8::is_ascii_alphabetic) {
            return Err(self.failed(&"the .fai index does not fit the file"));
        }
        self.block_reads.fetch_add(1, Ordering::Relaxed);
        self.bytes_read.fetch_add(bases.len(), Ordering::Relaxed);
        Ok(Arc::new(Bases {
            start,
            text: bases,
            length: contig_len,
        }))
    }

    fn bases_view(&self, contig: &str, start: usize, end: usize) -> Result<BasesView, CoreError> {
        let (record_name, length) = self.resolve_record(contig)?;
        let end = end.min(length);
        if start >= end {
            return Ok(BasesView::Owned(Bases {
                length,
                ..Bases::default()
            }));
        }
        let first_block = start / BLOCK_BYTES;
        let last_block = end.saturating_sub(1) / BLOCK_BYTES;
        if first_block == last_block {
            let block = self.load_block(&record_name, length, first_block)?;
            return Ok(BasesView::Shared(block));
        }
        let mut text = Vec::with_capacity(end.saturating_sub(start));
        for block_idx in first_block..=last_block {
            let block = self.load_block(&record_name, length, block_idx)?;
            let slice_start = start.saturating_sub(block.start);
            let slice_end = end.saturating_sub(block.start).min(block.text.len());
            if let Some(piece) = block.text.get(slice_start..slice_end) {
                text.extend_from_slice(piece);
            }
        }
        Ok(BasesView::Owned(Bases {
            start,
            text,
            length,
        }))
    }
}

/// Borrowed reference slice: zero-copy `Arc<Bases>` inside one cached block, or stitched across
/// adjacent cached blocks when a site straddles a [`BLOCK_BYTES`] boundary.
pub(super) enum BasesView {
    Shared(Arc<Bases>),
    Owned(Bases),
}

impl Deref for BasesView {
    type Target = Bases;

    fn deref(&self) -> &Self::Target {
        match self {
            Self::Shared(arc) => arc,
            Self::Owned(bases) => bases,
        }
    }
}

fn shared_cache_for(
    key: CacheKey,
    canonical_path: PathBuf,
    index: &fai::Index,
) -> Result<Arc<SharedContigCache>, CoreError> {
    let registry = CONTIG_CACHE_REGISTRY.get_or_init(|| Mutex::new(HashMap::new()));
    let mut map = registry
        .lock()
        .map_err(|_| CoreError::Storage("reference cache registry poisoned".to_owned()))?;
    map.retain(|_, weak| weak.strong_count() > 0);
    if let Some(existing) = map.get(&key).and_then(Weak::upgrade) {
        return Ok(existing);
    }
    let cache = Arc::new(SharedContigCache::new(canonical_path, index.clone()));
    map.insert(key, Arc::downgrade(&cache));
    Ok(cache)
}

/// A `FASTA` file with its `.fai` index.
#[derive(Debug, Clone)]
pub struct ReferenceGenome {
    digest: String,
    cache: Arc<SharedContigCache>,
}

impl ReferenceGenome {
    /// Opens a `FASTA` file that can be compressed with `bgzip`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the file or an index (`.fai`, and `.gzi` if compressed) is
    /// missing or cannot be read.
    pub fn open(path: &Path) -> Result<Self, CoreError> {
        let beside = |extension: &str| {
            let mut name = path.as_os_str().to_owned();
            name.push(extension);
            PathBuf::from(name)
        };
        let failed = |path: &Path, e: &dyn std::fmt::Display| {
            CoreError::Storage(format!("read {}: {e}", path.display()))
        };
        let file = File::open(path).map_err(|e| failed(path, &e))?;
        let meta = file.metadata().map_err(|e| failed(path, &e))?;
        let index_path = beside(".fai");
        let is_compressed = path.extension().is_some_and(|e| e == "gz" || e == "bgz");
        for needed in [
            Some(&index_path),
            is_compressed.then(|| beside(".gzi")).as_ref(),
        ] {
            if let Some(missing) = needed.filter(|path| !path.exists()) {
                return Err(CoreError::Storage(format!(
                    "{} is missing; make it with `samtools faidx {}`",
                    missing.display(),
                    path.display()
                )));
            }
        }
        let bytes = std::fs::read(&index_path).map_err(|e| failed(&index_path, &e))?;
        let index = fai::fs::read(&index_path).map_err(|e| failed(&index_path, &e))?;
        let digest = sha256_hex(&bytes);
        // Preserve symlink filename/extension so sibling `.fai`/`.gzi` and `.gz` detection match.
        let open_path = std::path::absolute(path).unwrap_or_else(|_| path.to_owned());
        let _ = Builder::default()
            .set_index(index.clone())
            .build_from_path(&open_path)
            .map_err(|e| failed(path, &e))?;
        let key = CacheKey {
            path: open_path.clone(),
            file_len: meta.len(),
            modified: meta.modified().ok(),
            fai_digest: digest.clone(),
        };
        let cache = shared_cache_for(key, open_path, &index)?;
        Ok(Self { digest, cache })
    }

    /// SHA-256 of the `.fai` index, which tells genomes apart by the names and lengths of their
    /// contigs without reading all bases.
    #[must_use]
    pub fn index_digest(&self) -> &str {
        &self.digest
    }

    pub(super) const fn reader(&self) -> GenomeReader<'_> {
        GenomeReader { genome: self }
    }

    #[cfg(test)]
    pub(super) fn block_reads(&self) -> usize {
        self.cache.block_reads.load(Ordering::Relaxed)
    }

    #[cfg(test)]
    pub(super) fn bytes_read(&self) -> usize {
        self.cache.bytes_read.load(Ordering::Relaxed)
    }

    #[cfg(test)]
    pub(super) fn cached_block_count(&self) -> usize {
        self.cache.state.lock().map_or(0, |s| s.entries.len())
    }

    #[cfg(test)]
    pub(super) fn set_cache_max_bytes_for_test(&self, max_bytes: usize) {
        if let Ok(mut state) = self.cache.state.lock() {
            state.max_bytes = max_bytes;
        }
    }

    #[cfg(test)]
    fn cache_weak(&self) -> Weak<SharedContigCache> {
        Arc::downgrade(&self.cache)
    }
}

/// Reads parts of a [`ReferenceGenome`].
pub(super) struct GenomeReader<'g> {
    genome: &'g ReferenceGenome,
}

/// Bases of a contig in upper case, from the 0-based position `start` on.
#[derive(Default)]
pub(super) struct Bases {
    start: usize,
    text: Vec<u8>,
    /// Length of the whole contig.
    length: usize,
}

impl Bases {
    pub(super) const fn start_pos(&self) -> usize {
        self.start
    }

    pub(super) fn bases(&self) -> &[u8] {
        &self.text
    }
}

impl GenomeReader<'_> {
    /// Returns a zero-copy view of `[start, end)` from the shared block cache when inside one
    /// [`BLOCK_BYTES`] block, or stitches adjacent cached blocks across a block boundary.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an unknown contig, and [`CoreError::Storage`] if the file
    /// cannot be read or does not fit its index.
    pub(super) fn bases_view(
        &mut self,
        contig: &str,
        start: usize,
        end: usize,
    ) -> Result<BasesView, CoreError> {
        self.genome.cache.bases_view(contig, start, end)
    }

    /// Reads `contig`, which can have the other usual name (`1` or `chr1`), from `start` to `end` or
    /// to its end.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an unknown contig, and [`CoreError::Storage`] if the file
    /// cannot be read or does not fit its index.
    #[cfg(test)]
    pub(super) fn bases(
        &mut self,
        contig: &str,
        start: usize,
        end: usize,
    ) -> Result<Bases, CoreError> {
        let view = self.bases_view(contig, start, end)?;
        let length = view.length;
        let clamped = end.min(length);
        if start >= clamped {
            return Ok(Bases {
                length,
                ..Bases::default()
            });
        }
        let from = start.saturating_sub(view.start);
        let to = clamped.saturating_sub(view.start).min(view.text.len());
        let text = view.text.get(from..to).unwrap_or_default().to_vec();
        Ok(Bases {
            start,
            text,
            length,
        })
    }
}

/// The base that stands for an ambiguity code in `VCF`: the first one that it can be.
pub(super) const fn plain(base: u8) -> u8 {
    match base {
        b'M' | b'R' | b'W' | b'D' | b'H' | b'V' => b'A',
        b'S' | b'Y' | b'B' => b'C',
        b'K' => b'G',
        other => other,
    }
}

/// Shared IUPAC reference base equality rule used by both `Site::check` and `normalize.rs`.
pub(super) const fn ref_base_agrees(given: u8, genome_base: u8) -> bool {
    let given = given.to_ascii_uppercase();
    let genome_upper = genome_base.to_ascii_uppercase();
    given == genome_upper
        || (plain(genome_upper) != genome_upper && (given == plain(genome_upper) || given == b'N'))
}

/// Columns of a line that tell its alleles.
pub(super) struct Site<'l> {
    /// 0-based `POS`.
    pub(super) pos: usize,
    pub(super) reference: &'l str,
    pub(super) alts: &'l str,
}

/// What [`Site::align`] did.
#[derive(Debug, PartialEq, Eq)]
pub(super) enum Aligned {
    /// Every allele is where it belongs.
    Same,
    /// An allele could be moved, but not in this line: it also has an allele that is not a sequence,
    /// or the repeat is longer than [`MAX_SHIFT`].
    Kept,
    /// 0-based position, `REF` and `ALT` of the line instead.
    Moved(usize, String, String),
}

fn is_sequence(allele: &str) -> bool {
    !allele.is_empty() && allele.bytes().all(|b| b.is_ascii_alphabetic())
}

impl Site<'_> {
    /// Compares `REF` with the genome.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if they differ.
    pub(super) fn check(&self, genome: &Bases) -> Result<(), CoreError> {
        let from = self.pos.checked_sub(genome.start);
        let end = self.pos.saturating_add(self.reference.len());
        let here = from.and_then(|from| genome.text.get(from..end.checked_sub(genome.start)?));
        let Some(here) = here else {
            return Err(CoreError::Codec(format!(
                "REF ends at {end}, behind the end of the contig in the reference genome ({})",
                genome.length
            )));
        };
        // Structural variants often have no base.
        if self.reference == "N" && !self.alts.split(',').any(is_sequence) {
            return Ok(());
        }
        let agrees = |(given, base): (u8, &u8)| ref_base_agrees(given, *base);
        if self.reference.bytes().zip(here).all(agrees) {
            return Ok(());
        }
        let short = |bases: &[u8]| {
            let text = String::from_utf8_lossy(bases.get(..50).unwrap_or(bases)).into_owned();
            text + if bases.len() > 50 { "..." } else { "" }
        };
        Err(CoreError::Codec(format!(
            "REF '{}' differs from the reference genome, which has '{}' at {}; is the file from \
             another assembly?",
            short(self.reference.as_bytes()),
            short(here),
            self.pos.saturating_add(1)
        )))
    }

    /// Moves every indel of the line as far to the left as the repeat it is in goes. The line then
    /// starts at the leftmost of its alleles, and trimming gives each of them its own position.
    pub(super) fn align(&self, genome: &Bases) -> Aligned {
        let before = self.pos.checked_sub(genome.start);
        let before = before.and_then(|end| genome.text.get(..end));
        let before = before.unwrap_or_default();
        let reference = self.reference.to_ascii_uppercase();
        let alts = || self.alts.split(',');
        let mut shift = Some(0);
        for alt in alts().filter(|alt| is_sequence(alt)) {
            // Only indels can be moved.
            if alt.len() != reference.len() {
                let own = shift_of(reference.as_bytes(), &alt.to_ascii_uppercase(), before);
                shift = shift.zip(own).map(|(a, b)| a.max(b));
            }
        }
        let shift = match shift {
            Some(0) => return Aligned::Same,
            Some(shift) if alts().all(is_sequence) => shift,
            _ => return Aligned::Kept,
        };
        let added = before.iter().skip(before.len().saturating_sub(shift));
        let added: String = added.map(|b| char::from(plain(*b))).collect();
        let mut alleles = vec![format!("{added}{reference}")];
        alleles.extend(alts().map(|alt| added.clone() + &alt.to_ascii_uppercase()));
        // The start stays: without it, the longest move could not be found again by trimming.
        while alleles.iter().all(|a| a.len() > 1) && {
            let mut last = alleles.iter().map(|a| a.as_bytes().last());
            let first = last.next();
            last.all(|base| Some(base) == first)
        } {
            for allele in &mut alleles {
                allele.pop();
            }
        }
        let alts = alleles.split_off(1).join(",");
        let reference = alleles.pop().unwrap_or_default();
        Aligned::Moved(self.pos.saturating_sub(shift), reference, alts)
    }
}

/// How far the indel between `reference` and `alt` can be moved into the bases `before` it; `None`
/// if that is more than [`MAX_SHIFT`].
fn shift_of(reference: &[u8], alt: &str, before: &[u8]) -> Option<usize> {
    let alt = alt.as_bytes();
    let (short, long) = if reference.len() < alt.len() {
        (reference, alt)
    } else {
        (alt, reference)
    };
    let same = short.iter().rev().zip(long.iter().rev());
    let same = same.take_while(|(a, b)| a == b).count();
    // Without the bases they share at the end, one base of the shorter allele is left. Else the last
    // bases differ.
    let Some((anchor, _)) = short.split_first().filter(|_| same >= short.len()) else {
        return Some(0);
    };
    let long = long.get(..=long.len().checked_sub(short.len())?)?;
    // One base after the other moves from the end of the longer allele to its start.
    let before = |back: usize| Some(plain(*before.get(before.len().checked_sub(back)?)?));
    let mut shift = 0_usize;
    loop {
        let first = if shift == 0 {
            Some(*anchor)
        } else {
            before(shift)
        };
        let last = match long.len().checked_sub(shift.saturating_add(1)) {
            Some(at) => long.get(at).copied(),
            None => before(shift.saturating_add(1).saturating_sub(long.len())),
        };
        // Unknown bases are not a repeat.
        let goes_on = first == last && first.is_some_and(|b| b"ACGT".contains(&b));
        if !goes_on || before(shift.saturating_add(1)).is_none() {
            return Some(shift);
        }
        if shift == MAX_SHIFT {
            return None;
        }
        shift = shift.saturating_add(1);
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::string_slice)]
#[path = "reference_tests.rs"]
mod tests;
