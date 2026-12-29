//! Streaming GA4GH `Crypt4GH` v1 (`.c4gh`) reader and writer over arbitrary [`std::io::Read`]
//! and [`std::io::Write`] streams with zeroized 64-KiB segment buffers.

use std::io::{self, Read, Write};

use warptile_core::CoreError;
use warptile_core::c4gh::{
    C4ghKeyPair, CRYPT4GH_MAC_LEN, CRYPT4GH_MAGIC, CRYPT4GH_NONCE_LEN, CRYPT4GH_SEGMENT_SIZE,
    CRYPT4GH_VERSION, MAX_C4GH_HEADER_PACKETS, MAX_C4GH_PACKET_BYTES, encode_c4gh_header,
    open_c4gh_segment, parse_c4gh_header, seal_c4gh_segment,
};
use zeroize::Zeroizing;

/// Streaming `Crypt4GH` v1 writer encrypting incoming plaintext in 64-KiB `ChaCha20-Poly1305`
/// segments directly to `inner`.
pub struct C4ghEncryptWriter<W: Write> {
    inner: W,
    session_key: Zeroizing<[u8; 32]>,
    buf: Zeroizing<Vec<u8>>,
    finished: bool,
    wrote_any_segment: bool,
}

impl<W: Write> C4ghEncryptWriter<W> {
    /// Creates a streaming `Crypt4GH` v1 writer, immediately writing the encrypted recipient header.
    ///
    /// # Errors
    /// Returns [`CoreError`] on randomness, header sealing, or underlying I/O failure.
    pub fn new(
        mut inner: W,
        recipient_pubkeys: &[[u8; 32]],
        sender: Option<&C4ghKeyPair>,
    ) -> Result<Self, CoreError> {
        let mut session_key = Zeroizing::new([0_u8; 32]);
        crate::crypto::fill_random(session_key.as_mut())?;
        let header = encode_c4gh_header(sender, recipient_pubkeys, &session_key)?;
        inner
            .write_all(&header)
            .map_err(|e| CoreError::Storage(format!("write Crypt4GH header: {e}")))?;
        Ok(Self {
            inner,
            session_key,
            buf: Zeroizing::new(Vec::with_capacity(CRYPT4GH_SEGMENT_SIZE)),
            finished: false,
            wrote_any_segment: false,
        })
    }

    fn flush_segment(&mut self) -> io::Result<()> {
        if self.buf.is_empty() && self.wrote_any_segment {
            return Ok(());
        }
        let sealed = seal_c4gh_segment(&self.session_key, &self.buf)
            .map_err(|e| io::Error::other(e.to_string()))?;
        self.inner.write_all(&sealed)?;
        self.buf.clear();
        self.wrote_any_segment = true;
        Ok(())
    }

    /// Flushes the final segment and returns the underlying writer.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O or encryption errors.
    pub fn finish(mut self) -> Result<W, CoreError> {
        if !self.finished {
            self.flush_segment()
                .map_err(|e| CoreError::Storage(format!("finish Crypt4GH stream: {e}")))?;
            self.inner
                .flush()
                .map_err(|e| CoreError::Storage(format!("flush Crypt4GH stream: {e}")))?;
            self.finished = true;
        }
        Ok(self.inner)
    }
}

impl<W: Write> Write for C4ghEncryptWriter<W> {
    fn write(&mut self, mut input: &[u8]) -> io::Result<usize> {
        let total = input.len();
        while !input.is_empty() {
            let room = CRYPT4GH_SEGMENT_SIZE.saturating_sub(self.buf.len());
            let take = room.min(input.len());
            let (head, tail) = input.split_at(take);
            self.buf.extend_from_slice(head);
            input = tail;
            if self.buf.len() == CRYPT4GH_SEGMENT_SIZE {
                self.flush_segment()?;
            }
        }
        Ok(total)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// Streaming `Crypt4GH` v1 reader decrypting 64-KiB `ChaCha20-Poly1305` segments on demand.
pub struct C4ghDecryptReader<R: Read> {
    inner: R,
    session_keys: Vec<Zeroizing<[u8; 32]>>,
    plain_buf: Zeroizing<Vec<u8>>,
    plain_pos: usize,
    eof: bool,
}

impl<R: Read> C4ghDecryptReader<R> {
    /// Reads and authenticates the `Crypt4GH` v1 header from `inner` using `recipient`.
    ///
    /// # Errors
    /// Returns [`CoreError`] on malformed header, authentication failure, or I/O error.
    pub fn new(mut inner: R, recipient: &C4ghKeyPair) -> Result<Self, CoreError> {
        let mut prefix = [0_u8; 16];
        inner
            .read_exact(&mut prefix)
            .map_err(|e| CoreError::Storage(format!("read Crypt4GH header prefix: {e}")))?;
        if prefix.get(..8) != Some(&CRYPT4GH_MAGIC[..]) {
            return Err(CoreError::InvalidMagic {
                expected: CRYPT4GH_MAGIC,
                actual: {
                    let mut got = [0_u8; 8];
                    if let Some(s) = prefix.get(..8) {
                        got.copy_from_slice(s);
                    }
                    got
                },
            });
        }
        let version = u32::from_le_bytes([prefix[8], prefix[9], prefix[10], prefix[11]]);
        if version != CRYPT4GH_VERSION {
            return Err(CoreError::Codec(format!(
                "unsupported Crypt4GH version {version}"
            )));
        }
        let pkt_count = u32::from_le_bytes([prefix[12], prefix[13], prefix[14], prefix[15]]);
        if pkt_count == 0 || pkt_count > MAX_C4GH_HEADER_PACKETS {
            return Err(CoreError::Codec(format!(
                "invalid Crypt4GH packet count {pkt_count}"
            )));
        }

        let mut header_bytes = Vec::from(prefix);
        for _ in 0..pkt_count {
            let mut len_buf = [0_u8; 4];
            inner
                .read_exact(&mut len_buf)
                .map_err(|e| CoreError::Storage(format!("read Crypt4GH packet len: {e}")))?;
            let pkt_len = u32::from_le_bytes(len_buf);
            if !(4..=MAX_C4GH_PACKET_BYTES).contains(&pkt_len) {
                return Err(CoreError::Codec(format!(
                    "invalid Crypt4GH packet length {pkt_len}"
                )));
            }
            let body_len =
                usize::try_from(pkt_len - 4).map_err(|_| CoreError::IntegerOverflow {
                    context: "Crypt4GH packet body length",
                })?;
            header_bytes.extend_from_slice(&len_buf);
            let old_len = header_bytes.len();
            header_bytes.resize(old_len.saturating_add(body_len), 0);
            if let Some(dst) = header_bytes.get_mut(old_len..) {
                inner
                    .read_exact(dst)
                    .map_err(|e| CoreError::Storage(format!("read Crypt4GH packet body: {e}")))?;
            }
        }
        let parsed = parse_c4gh_header(&header_bytes, recipient)?;
        Ok(Self {
            inner,
            session_keys: parsed.session_keys,
            plain_buf: Zeroizing::new(Vec::new()),
            plain_pos: 0,
            eof: false,
        })
    }

    fn refill(&mut self) -> io::Result<()> {
        if self.eof {
            return Ok(());
        }
        let cipher_seg_len = CRYPT4GH_NONCE_LEN + CRYPT4GH_SEGMENT_SIZE + CRYPT4GH_MAC_LEN;
        let mut raw = vec![0_u8; cipher_seg_len];
        let mut filled = 0_usize;
        while filled < cipher_seg_len {
            let Some(dst) = raw.get_mut(filled..) else {
                break;
            };
            let n = self.inner.read(dst)?;
            if n == 0 {
                break;
            }
            filled = filled.saturating_add(n);
        }
        if filled == 0 {
            self.eof = true;
            return Ok(());
        }
        raw.truncate(filled);
        let plain = open_c4gh_segment(&self.session_keys, &raw)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.to_string()))?;
        self.plain_buf = plain;
        self.plain_pos = 0;
        if filled < cipher_seg_len {
            self.eof = true;
        }
        Ok(())
    }
}

impl<R: Read> Read for C4ghDecryptReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        while self.plain_pos >= self.plain_buf.len() {
            if self.eof {
                return Ok(0);
            }
            self.refill()?;
        }
        let avail = self.plain_buf.get(self.plain_pos..).unwrap_or_default();
        let take = avail.len().min(out.len());
        if let (Some(dst), Some(src)) = (out.get_mut(..take), avail.get(..take)) {
            dst.copy_from_slice(src);
        }
        self.plain_pos = self.plain_pos.saturating_add(take);
        Ok(take)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::io::{Cursor, Read as _, Write as _};

    use warptile_core::c4gh::C4ghKeyPair;

    use super::{C4ghDecryptReader, C4ghEncryptWriter};

    #[test]
    fn streaming_c4gh_roundtrips_multi_segment_payload() {
        let recipient = C4ghKeyPair::generate().unwrap();
        let payload: Vec<u8> = (0..150_000_usize)
            .map(|i| u8::try_from((i * 13) % 256).unwrap())
            .collect();
        let mut sink = Vec::new();
        {
            let mut w =
                C4ghEncryptWriter::new(&mut sink, &[*recipient.public_key()], None).unwrap();
            for chunk in payload.chunks(4093) {
                w.write_all(chunk).unwrap();
            }
            let _ = w.finish().unwrap();
        }
        let mut r = C4ghDecryptReader::new(Cursor::new(&sink), &recipient).unwrap();
        let mut decoded = Vec::new();
        r.read_to_end(&mut decoded).unwrap();
        assert_eq!(decoded, payload);
    }
}
