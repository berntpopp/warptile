//! Bounded HTTP/1.1 header, body, and chunked-transfer wire parsing for [`super`] (#34).

use std::io::{BufRead as _, BufReader, Read as _};
use std::net::TcpStream;

use warptile_core::CoreError;

use super::{MAX_HTTP_HEADER_BYTES, MAX_HTTP_LINE_BYTES, header_value};

fn read_line_bounded(
    reader: &mut BufReader<TcpStream>,
    max_len: usize,
    out: &mut Vec<u8>,
    label: &str,
) -> Result<usize, CoreError> {
    out.clear();
    let cap = u64::try_from(max_len.saturating_add(1)).unwrap_or(u64::MAX);
    let n = reader
        .by_ref()
        .take(cap)
        .read_until(b'\n', out)
        .map_err(|e| CoreError::Storage(format!("read HTTP line from {label}: {e}")))?;
    if n > max_len {
        return Err(CoreError::Storage(format!(
            "HTTP line from {label} exceeds limit {max_len} bytes"
        )));
    }
    Ok(n)
}

pub(super) fn read_http_headers(
    reader: &mut BufReader<TcpStream>,
    label: &str,
) -> Result<(u16, Vec<(String, String)>), CoreError> {
    let mut header_bytes = Vec::new();
    let mut line = Vec::new();
    loop {
        let remaining = MAX_HTTP_HEADER_BYTES.saturating_sub(header_bytes.len());
        let n = read_line_bounded(reader, remaining, &mut line, label)?;
        if n == 0 {
            return Err(CoreError::Storage(format!(
                "unexpected EOF while reading HTTP headers from {label}"
            )));
        }
        if line == b"\r\n" || line == b"\n" {
            break;
        }
        header_bytes.extend_from_slice(&line);
    }
    let head = std::str::from_utf8(&header_bytes)
        .map_err(|e| CoreError::Storage(format!("non-UTF8 HTTP headers from {label}: {e}")))?;
    let mut lines = head.lines();
    let status_line = lines
        .next()
        .ok_or_else(|| CoreError::Storage(format!("empty HTTP response from {label}")))?;
    let status: u16 = status_line
        .split_ascii_whitespace()
        .nth(1)
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| CoreError::Storage(format!("invalid HTTP status {status_line:?}")))?;
    let mut headers = Vec::new();
    for hdr in lines {
        if let Some((k, v)) = hdr.split_once(':') {
            headers.push((k.trim().to_owned(), v.trim().to_owned()));
        }
    }
    Ok((status, headers))
}

pub(super) fn read_http_body(
    reader: &mut BufReader<TcpStream>,
    headers: &[(String, String)],
    max_bytes: usize,
    label: &str,
) -> Result<Vec<u8>, CoreError> {
    if let Some(te) = header_value(headers, "transfer-encoding") {
        let lower = te.to_ascii_lowercase();
        if lower.split(',').any(|tok| tok.trim() == "chunked") {
            return read_chunked_body(reader, max_bytes, label);
        }
        return Err(CoreError::Storage(format!(
            "unsupported Transfer-Encoding {te:?} from {label}"
        )));
    }
    if let Some(cl_str) = header_value(headers, "content-length") {
        let cl = cl_str
            .trim()
            .parse::<usize>()
            .map_err(|_| CoreError::Storage(format!("invalid Content-Length {cl_str:?}")))?;
        if cl > max_bytes {
            return Err(CoreError::Storage(format!(
                "HTTP Content-Length {cl} from {label} exceeds limit {max_bytes}"
            )));
        }
        let mut buf = vec![0_u8; cl];
        reader
            .read_exact(&mut buf)
            .map_err(|e| CoreError::Storage(format!("short HTTP body from {label}: {e}")))?;
        return Ok(buf);
    }
    let mut body = Vec::new();
    let cap = u64::try_from(max_bytes.saturating_add(1)).unwrap_or(u64::MAX);
    reader
        .take(cap)
        .read_to_end(&mut body)
        .map_err(|e| CoreError::Storage(format!("read HTTP body from {label}: {e}")))?;
    if body.len() > max_bytes {
        return Err(CoreError::Storage(format!(
            "HTTP response body from {label} exceeds limit {max_bytes}"
        )));
    }
    Ok(body)
}

fn read_chunked_body(
    reader: &mut BufReader<TcpStream>,
    max_bytes: usize,
    label: &str,
) -> Result<Vec<u8>, CoreError> {
    let mut out = Vec::new();
    let mut raw_line = Vec::new();
    loop {
        let n = read_line_bounded(reader, MAX_HTTP_LINE_BYTES, &mut raw_line, label)?;
        if n == 0 || !raw_line.ends_with(b"\n") {
            return Err(CoreError::Storage(format!(
                "truncated chunked HTTP body from {label}"
            )));
        }
        let line = std::str::from_utf8(&raw_line).map_err(|e| {
            CoreError::Storage(format!("non-UTF8 HTTP chunk header from {label}: {e}"))
        })?;
        let size_hex = line.split(';').next().unwrap_or("").trim();
        let chunk_len = usize::from_str_radix(size_hex, 16).map_err(|_| {
            CoreError::Storage(format!("invalid HTTP chunk size {size_hex:?} from {label}"))
        })?;
        if chunk_len == 0 {
            let mut trailer_bytes = 0_usize;
            loop {
                let m = read_line_bounded(reader, MAX_HTTP_LINE_BYTES, &mut raw_line, label)?;
                if m == 0 {
                    return Err(CoreError::Storage(format!(
                        "unexpected EOF inside HTTP chunked trailer from {label}"
                    )));
                }
                trailer_bytes = trailer_bytes.saturating_add(m);
                if trailer_bytes > MAX_HTTP_HEADER_BYTES {
                    return Err(CoreError::Storage(format!(
                        "HTTP chunked trailers from {label} exceed limit {MAX_HTTP_HEADER_BYTES}"
                    )));
                }
                if raw_line == b"\r\n" || raw_line == b"\n" {
                    break;
                }
            }
            return Ok(out);
        }
        if out.len().saturating_add(chunk_len) > max_bytes {
            return Err(CoreError::Storage(format!(
                "chunked HTTP body from {label} exceeds limit {max_bytes}"
            )));
        }
        let prev = out.len();
        out.resize(prev + chunk_len, 0);
        if let Some(dst) = out.get_mut(prev..prev + chunk_len) {
            reader
                .read_exact(dst)
                .map_err(|e| CoreError::Storage(format!("short HTTP chunk from {label}: {e}")))?;
        }
        let mut crlf = [0_u8; 2];
        reader
            .read_exact(&mut crlf)
            .map_err(|e| CoreError::Storage(format!("missing chunk CRLF from {label}: {e}")))?;
        if crlf != *b"\r\n" {
            return Err(CoreError::Storage(format!(
                "malformed chunk delimiter from {label}"
            )));
        }
    }
}
