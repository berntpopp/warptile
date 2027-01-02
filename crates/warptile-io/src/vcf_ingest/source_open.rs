//! Source opening helpers for `VariantSource`: stdin (`-`) streaming detection, on-the-fly
//! raw-file SHA-256 hashing (#65.1), and `.tbi`/`.csi` indexed BGZF region seeking (#40).

use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read, Seek, SeekFrom};
use std::num::NonZero;
use std::path::Path;
use std::sync::{Mutex, PoisonError};

use flate2::bufread::MultiGzDecoder;
use noodles::bgzf;
use warptile_core::CoreError;

use super::pieces::Pieces;
use super::region::{IndexedBgzfBody, IngestRegion, validate_regions_against_header};
use super::source::{BGZF_EOF, GZIP, VariantSource, is_bgzf, names_bgzf, read_probe};

/// Returns `true` when `path` denotes standard input (`-`).
#[must_use]
pub fn is_stdin_path(path: &Path) -> bool {
    path.as_os_str() == "-"
}

/// Opens a `VCF`, `BGZF` `VCF`, `BCF`, or stdin (`-`) variant source, enabling on-the-fly
/// SHA-256 hashing for regular files (#65.1) and `.tbi`/`.csi` indexed BGZF chunk seeking when
/// `regions` is non-empty and a companion index exists (#40).
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors or [`CoreError::Codec`] for unsupported
/// compression, truncated `BGZF`, or malformed headers.
pub(super) fn open_path_with_regions(
    path: &Path,
    regions: &[IngestRegion],
) -> Result<VariantSource<'static>, CoreError> {
    if is_stdin_path(path) {
        let src = open_stdin()?;
        let header_contigs = header_contig_names(&src.header);
        validate_regions_against_header(regions, &header_contigs)?;
        return Ok(src);
    }
    if let Some(uri) = path
        .to_str()
        .filter(|s| crate::tabix_remote::is_remote_input_uri(s))
    {
        return open_remote_uri_with_regions(uri, regions);
    }
    let io_err = |e: io::Error| CoreError::Storage(format!("read {}: {e}", path.display()));
    let mut file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
    if !is_bgzf(path, &mut file)? {
        let src = VariantSource::vcf_of(Pieces::plain_hashed(BufReader::with_capacity(
            256 * 1024,
            file,
        )))?;
        let header_contigs = header_contig_names(&src.header);
        validate_regions_against_header(regions, &header_contigs)?;
        return Ok(src);
    }
    let mut magic = Vec::with_capacity(3);
    bgzf::io::Reader::new(&mut file)
        .take(3)
        .read_to_end(&mut magic)
        .map_err(io_err)?;
    file.rewind().map_err(io_err)?;
    let is_bcf = magic == b"BCF";

    if !regions.is_empty() {
        let mut header_src = if is_bcf {
            VariantSource::bcf_of(Pieces::compressed_hashed(file))?
        } else {
            VariantSource::vcf_of(Pieces::compressed_hashed(file))?
        };
        let header_contigs = header_contig_names(&header_src.header);
        validate_regions_against_header(regions, &header_contigs)?;
        if let Some(indexed_body) = IndexedBgzfBody::try_open(path, regions, &header_contigs)? {
            header_src.replace_body(Pieces::plain(indexed_body));
            return Ok(header_src);
        }
        return Ok(header_src);
    }

    let pieces = Pieces::compressed_hashed(file);
    if is_bcf {
        VariantSource::bcf_of(pieces)
    } else {
        VariantSource::vcf_of(pieces)
    }
}

fn header_contig_names(header: &noodles::vcf::Header) -> Vec<String> {
    header.contigs().keys().cloned().collect()
}

fn remote_tokio_handle() -> Result<tokio::runtime::Handle, CoreError> {
    static FALLBACK_RT: std::sync::OnceLock<Result<tokio::runtime::Runtime, String>> =
        std::sync::OnceLock::new();
    if let Ok(handle) = tokio::runtime::Handle::try_current() {
        return Ok(handle);
    }
    let rt = FALLBACK_RT.get_or_init(|| {
        tokio::runtime::Builder::new_multi_thread()
            .worker_threads(2)
            .enable_all()
            .build()
            .map_err(|e| e.to_string())
    });
    match rt {
        Ok(rt) => Ok(rt.handle().clone()),
        Err(e) => Err(CoreError::Storage(format!(
            "create fallback Tokio runtime for remote gs:// I/O: {e}"
        ))),
    }
}

fn build_remote_range_source(
    uri: &str,
) -> Result<std::sync::Arc<dyn crate::tabix_remote::RemoteByteRangeSource>, CoreError> {
    if uri.starts_with("http://") {
        return Ok(std::sync::Arc::new(
            crate::tabix_remote::HttpRangeSource::parse(uri)?,
        ));
    }
    if let Some(rest) = uri.strip_prefix("gs://") {
        let Some((bucket, key)) = rest.split_once('/') else {
            return Err(CoreError::Codec(format!(
                "remote gs:// input URI must include bucket and object key: {uri}"
            )));
        };
        if bucket.is_empty() || key.is_empty() {
            return Err(CoreError::Codec(format!(
                "remote gs:// input URI has empty bucket or object key: {uri}"
            )));
        }
        // Build a bucket-level store (empty prefix) and pass `key` ONCE to avoid double-prefixing.
        let bucket_uri = warptile_catalog::StoreUri::parse(&format!("gs://{bucket}"))?;
        let (store, _) = bucket_uri.build_existing()?;
        let handle = remote_tokio_handle()?;
        return Ok(std::sync::Arc::new(
            crate::tabix_remote::ObjectStoreRangeSource::new(store, key, uri, handle),
        ));
    }
    Err(CoreError::Codec(format!(
        "unsupported remote input scheme: {uri}"
    )))
}

fn open_remote_uri_with_regions(
    uri: &str,
    regions: &[IngestRegion],
) -> Result<VariantSource<'static>, CoreError> {
    if regions.is_empty() {
        return Err(CoreError::Codec(format!(
            "remote indexed input {uri} requires at least one --region for byte-range slicing"
        )));
    }
    let source = build_remote_range_source(uri)?;
    let stream = crate::tabix_remote::open_remote_indexed_bgzf(source, regions, &[])?;
    let combined = Cursor::new(stream.header_bytes).chain(stream.body);
    let src = if stream.is_bcf {
        VariantSource::bcf_of(Pieces::plain(combined))?
    } else {
        VariantSource::vcf_of(Pieces::plain(combined))?
    };
    let header_contigs = header_contig_names(&src.header);
    validate_regions_against_header(regions, &header_contigs)?;
    Ok(src)
}

/// Opens ONLY the header of `path` (supporting remote `http://`/`gs://` BGZF files without
/// requiring `--region` or downloading the body, used by `sample_count`, `sample_names`, and
/// `inspect_vcf_headers`).
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on I/O, truncated BGZF, or malformed
/// header errors.
pub(super) fn open_path_header_only(path: &Path) -> Result<VariantSource<'static>, CoreError> {
    if let Some(uri) = path
        .to_str()
        .filter(|s| crate::tabix_remote::is_remote_input_uri(s))
    {
        let source = build_remote_range_source(uri)?;
        let (is_bcf, header_bytes, _contigs) =
            crate::tabix_remote::fetch_remote_bgzf_header(source)?;
        let reader = Pieces::plain(Cursor::new(header_bytes));
        return if is_bcf {
            VariantSource::bcf_of(reader)
        } else {
            VariantSource::vcf_of(reader)
        };
    }
    if is_stdin_path(path) {
        return open_stream(Peek(0));
    }
    open_path_with_regions(path, &[])
}

/// Raw stream wrapper verifying the trailing 28-byte `BGZF_EOF` block on piped stdin BGZF streams
/// so truncated stdin BGZF inputs fail closed instead of returning silent EOF (#40).
struct BgzfEofCheckedReader<R> {
    inner: R,
    tail: [u8; 28],
    filled: usize,
    checked: bool,
}

impl<R: Read> BgzfEofCheckedReader<R> {
    const fn new(inner: R) -> Self {
        Self {
            inner,
            tail: [0_u8; 28],
            filled: 0,
            checked: false,
        }
    }

    fn record_tail(&mut self, data: &[u8]) {
        if data.len() >= 28 {
            if let Some(last28) = data.get(data.len() - 28..) {
                self.tail.copy_from_slice(last28);
            }
            self.filled = 28;
        } else {
            let keep = self.filled.min(28 - data.len());
            let shift = self.filled.saturating_sub(keep);
            self.tail.copy_within(shift..self.filled, 0);
            if let Some(dst) = self.tail.get_mut(keep..keep + data.len()) {
                dst.copy_from_slice(data);
            }
            self.filled = keep + data.len();
        }
    }
}

impl<R: Read> Read for BgzfEofCheckedReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        if n > 0 {
            if let Some(chunk) = buf.get(..n) {
                self.record_tail(chunk);
            }
            return Ok(n);
        }
        if !self.checked {
            self.checked = true;
            if self.filled < 28 || self.tail != BGZF_EOF {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "stdin BGZF stream is truncated: the 28-byte BGZF end-of-file block is missing",
                ));
            }
        }
        Ok(0)
    }
}

/// What [`Peek`] has read of stdin, which [`open_stdin`] reads again.
static PEEKED: Mutex<Vec<u8>> = Mutex::new(Vec::new());

/// Reads stdin from its start, as often as wanted, until [`open_stdin`] takes what was read. The
/// number is the position.
struct Peek(usize);

impl Read for Peek {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut peeked = PEEKED.lock().unwrap_or_else(PoisonError::into_inner);
        let mut known = peeked.get(self.0..).unwrap_or_default();
        let count = if known.is_empty() {
            let count = io::stdin().read(buf)?;
            peeked.extend(buf.iter().take(count));
            count
        } else {
            known.read(buf)?
        };
        self.0 += count;
        Ok(count)
    }
}

fn open_stdin() -> Result<VariantSource<'static>, CoreError> {
    let mut peeked = PEEKED.lock().unwrap_or_else(PoisonError::into_inner);
    let start = Cursor::new(std::mem::take(&mut *peeked));
    drop(peeked);
    open_stream(start.chain(io::stdin()))
}

fn open_stream(mut stdin: impl Read + Send + 'static) -> Result<VariantSource<'static>, CoreError> {
    let io_err = |e: io::Error| CoreError::Storage(format!("read stdin: {e}"));
    let mut probe = Vec::with_capacity(18);
    stdin
        .by_ref()
        .take(18)
        .read_to_end(&mut probe)
        .map_err(io_err)?;
    if probe.starts_with(b"BCF") {
        return Err(CoreError::Codec(
            "stdin is uncompressed BCF; pipe BGZF BCF (`bcftools view -Ob`) or VCF".to_owned(),
        ));
    }
    let chained = Cursor::new(probe.clone()).chain(stdin);
    if !probe.starts_with(&GZIP) {
        return VariantSource::vcf_of(Pieces::plain(BufReader::with_capacity(256 * 1024, chained)));
    }
    let raw: Box<dyn Read + Send> = if names_bgzf(&probe) {
        Box::new(BgzfEofCheckedReader::new(chained))
    } else {
        Box::new(chained)
    };
    let mut gz = MultiGzDecoder::new(BufReader::with_capacity(256 * 1024, raw));
    let mut inner_magic = Vec::with_capacity(3);
    gz.by_ref()
        .take(3)
        .read_to_end(&mut inner_magic)
        .map_err(io_err)?;
    let is_bcf = inner_magic == b"BCF";
    let decoded = Cursor::new(inner_magic).chain(gz);
    if is_bcf {
        VariantSource::bcf_of(Pieces::plain(decoded))
    } else {
        VariantSource::vcf_of(Pieces::plain(decoded))
    }
}

/// Number of samples of the variant file `path`.
///
/// # Errors
/// Same as [`unusual_source`].
pub fn sample_count(path: &Path) -> Result<u64, CoreError> {
    let samples = VariantSource::open_header_only(path)?
        .header
        .sample_names()
        .len();
    Ok(u64::try_from(samples).unwrap_or(u64::MAX))
}

/// Sample names declared in the header of a `VCF`, `BGZF` `VCF`, or `BCF` file.
///
/// # Errors
/// Same as [`unusual_source`].
pub fn sample_names(path: &Path) -> Result<Vec<String>, CoreError> {
    Ok(VariantSource::open_header_only(path)?
        .header
        .sample_names()
        .iter()
        .cloned()
        .collect())
}

/// Contig names declared in `##contig` headers of `path`, in header order.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and [`CoreError::Codec`] for a malformed header.
pub fn header_contigs(path: &Path) -> Result<Vec<String>, CoreError> {
    Ok(VariantSource::open_header_only(path)?
        .header
        .contigs()
        .keys()
        .cloned()
        .collect())
}

/// What is unusual about the variant file `path` as a source of genotypes, for a warning.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and [`CoreError::Codec`] for a malformed header.
pub fn unusual_source(path: &Path) -> Result<Vec<&'static str>, CoreError> {
    if is_stdin_path(path)
        || path
            .to_str()
            .is_some_and(crate::tabix_remote::is_remote_input_uri)
    {
        return Ok(Vec::new());
    }
    let io_err = |e: io::Error| CoreError::Storage(format!("read {}: {e}", path.display()));
    let header = VariantSource::open(path)?.header;
    let mut out = Vec::new();
    if header.sample_names().is_empty() {
        out.push("it has no samples, so it adds one person without genotypes");
    } else if !header.formats().contains_key("GT") {
        out.push("its header defines no genotypes (FORMAT/GT)");
    }
    let mut file = File::open(path).map_err(io_err)?;
    if !is_bgzf(path, &mut file)? {
        let mut last = Vec::new();
        file.seek(SeekFrom::End(-1)).map_err(io_err)?;
        file.read_to_end(&mut last).map_err(io_err)?;
        if last != b"\n" {
            out.push("its last line has no end, so the file may be cut off");
        }
    }
    Ok(out)
}

fn multithreaded(file: File) -> bgzf::io::MultithreadedReader<File> {
    let cores = std::thread::available_parallelism().map_or(1, NonZero::get);
    let workers = NonZero::new(cores.min(6)).unwrap_or(NonZero::<usize>::MIN);
    bgzf::io::MultithreadedReader::with_worker_count(workers, file)
}

/// Opens a text file that can be compressed with `bgzip` or `gzip`. A truncated `gzip` file gives an
/// error when its end is read.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and [`CoreError::Codec`] on a truncated `BGZF` file.
pub fn open_text(path: &Path) -> Result<Box<dyn BufRead + Send>, CoreError> {
    let mut file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
    let probe = read_probe(path, &mut file)?;
    Ok(if probe.starts_with(&GZIP) && !names_bgzf(&probe) {
        let text = MultiGzDecoder::new(BufReader::with_capacity(256 * 1024, file));
        Box::new(BufReader::with_capacity(256 * 1024, text))
    } else if is_bgzf(path, &mut file)? {
        Box::new(multithreaded(file))
    } else {
        Box::new(BufReader::with_capacity(256 * 1024, file))
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::io::Write as _;

    use aws_lc_rs::digest::{Context, SHA256};

    use super::*;
    use crate::vcf_ingest::source::LineBatch;

    fn expected_sha256(bytes: &[u8]) -> String {
        use std::fmt::Write as _;
        let mut ctx = Context::new(&SHA256);
        ctx.update(bytes);
        let d = ctx.finish();
        let mut out = String::with_capacity(64);
        for b in d.as_ref() {
            let _ = write!(out, "{b:02x}");
        }
        out
    }

    #[test]
    fn on_the_fly_sha256_matches_raw_file_for_plain_and_bgzf() {
        let dir = tempfile::tempdir().unwrap();
        let vcf = concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr1,length=100000>\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
            "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n",
            "chr1\t200\t.\tC\tT\t.\tPASS\t.\tGT\t1/1\n",
        );

        let plain_path = dir.path().join("plain.vcf");
        std::fs::write(&plain_path, vcf).unwrap();
        let mut src = open_path_with_regions(&plain_path, &[]).unwrap();
        let mut batch = LineBatch::default();
        while src.next_batch(&mut batch).unwrap() {}
        assert_eq!(
            src.finish_sha256().unwrap().as_deref(),
            Some(expected_sha256(vcf.as_bytes()).as_str())
        );

        let bgz_path = dir.path().join("packed.vcf.gz");
        let mut w = bgzf::io::Writer::new(Vec::new());
        w.write_all(vcf.as_bytes()).unwrap();
        let gz_bytes = w.finish().unwrap();
        std::fs::write(&bgz_path, &gz_bytes).unwrap();
        let mut src_gz = open_path_with_regions(&bgz_path, &[]).unwrap();
        while src_gz.next_batch(&mut batch).unwrap() {}
        assert_eq!(
            src_gz.finish_sha256().unwrap().as_deref(),
            Some(expected_sha256(&gz_bytes).as_str())
        );
    }
}
