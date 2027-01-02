//! SHA-256 deduplicated `VCF` header templates and per-callset provenance diffs.
//!
//! Millions of single-sample callsets produced by the same pipeline share an
//! identical `VCF` header apart from the sample column and a handful of volatile
//! lines (`##fileDate`, `##commandline`, tool versions). The shared part is stored
//! once as a [`VcfHeaderTemplate`] keyed by its canonical SHA-256 digest, while the
//! per-callset remainder is kept in a compact [`CallsetProvenanceDiff`]. The pair
//! reconstructs every header line exactly and in order via [`reconstruct_header`].
//!
//! Line framing is normalized, not preserved: output always uses `\n` terminators (also after the
//! last line), so `\r\n` input, blank lines, and a missing final newline are not reproduced.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use sha2::{Digest as _, Sha256};
use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};

use crate::wire_ext::{
    get_len, get_str, get_str_list, get_str_pairs, get_varint_u32, put_len, put_str, put_str_list,
    put_str_pairs,
};

/// Magic header for serialized [`HeaderTemplateStore`] snapshots.
pub const MAGIC_HEADER_STORE_V1: [u8; 8] = *b"WHDR\x01\x00\x00\x00";

/// Domain-separation prefix mixed into every template digest.
const TEMPLATE_HASH_DOMAIN: &[u8] = b"warptile-vcf-header-template-v1\n";

/// Prefix of the mandatory `VCF` file-format meta line.
const FILEFORMAT_PREFIX: &str = "##fileformat=";

/// Shared `VCF` header lines excluding the `#CHROM` sample columns, keyed by SHA-256.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct VcfHeaderTemplate {
    meta_lines: Vec<String>,
    fixed_columns: Vec<String>,
    sha256: [u8; 32],
}

impl VcfHeaderTemplate {
    /// Builds a template from `##` meta lines and the fixed `#CHROM ... [FORMAT]` columns.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if a line contains a newline, a column contains a tab or
    /// newline, or the first fixed column is not `#CHROM`.
    pub fn new(meta_lines: Vec<String>, fixed_columns: Vec<String>) -> Result<Self, CoreError> {
        if let Some(bad) = meta_lines.iter().find(|l| l.contains(['\n', '\r'])) {
            return Err(CoreError::Codec(format!(
                "VCF header meta line contains a newline: {bad:?}"
            )));
        }
        if fixed_columns.first().map(String::as_str) != Some("#CHROM") {
            return Err(CoreError::Codec(
                "VCF header fixed columns must start with #CHROM".to_owned(),
            ));
        }
        if let Some(bad) = fixed_columns
            .iter()
            .find(|c| c.contains(['\t', '\n', '\r']))
        {
            return Err(CoreError::Codec(format!(
                "VCF header fixed column contains a separator: {bad:?}"
            )));
        }
        let sha256 = canonical_digest(&meta_lines, &fixed_columns);
        Ok(Self {
            meta_lines,
            fixed_columns,
            sha256,
        })
    }

    /// Returns the shared `##` meta lines (excluding volatile per-callset lines).
    #[must_use]
    pub fn meta_lines(&self) -> &[String] {
        &self.meta_lines
    }

    /// Returns the fixed `#CHROM` header columns (without sample names).
    #[must_use]
    pub fn fixed_columns(&self) -> &[String] {
        &self.fixed_columns
    }

    /// Returns the canonical SHA-256 digest identifying this template.
    #[must_use]
    pub const fn sha256(&self) -> [u8; 32] {
        self.sha256
    }

    fn wire_encode_into(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        w.write_raw(&self.sha256);
        put_str_list(w, &self.meta_lines)?;
        put_str_list(w, &self.fixed_columns)
    }

    fn wire_decode_from(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        let stored = cur.read_array::<32>()?;
        let meta_lines = get_str_list(cur)?;
        let fixed_columns = get_str_list(cur)?;
        let template = Self::new(meta_lines, fixed_columns)?;
        if template.sha256 != stored {
            return Err(CoreError::Codec(
                "VCF header template SHA-256 mismatch".to_owned(),
            ));
        }
        Ok(template)
    }
}

/// Computes the canonical SHA-256 digest of template content.
fn canonical_digest(meta_lines: &[String], fixed_columns: &[String]) -> [u8; 32] {
    let mut hasher = Sha256::new();
    hasher.update(TEMPLATE_HASH_DOMAIN);
    for line in meta_lines {
        hasher.update(line.as_bytes());
        hasher.update(b"\n");
    }
    hasher.update(b"\x00");
    hasher.update(fixed_columns.join("\t").as_bytes());
    hasher.update(b"\n");
    hasher.finalize().into()
}

/// One positioned header line patch inside a [`CallsetProvenanceDiff`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct HeaderLinePatch {
    /// Extra lines: final 0-based meta-line index. Overrides: replaced template line index.
    pub position: u32,
    /// Raw header line text (without trailing newline).
    pub line: String,
}

/// Per-callset header remainder layered on a shared [`VcfHeaderTemplate`].
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CallsetProvenanceDiff {
    /// Sample column name (empty for sites-only headers).
    pub sample_name: String,
    /// `##fileformat` version string (e.g., `VCFv4.5`); empty if the header had none.
    pub header_version: String,
    /// Per-callset lines inserted at their final meta-line index (ascending positions).
    pub extra_header_lines: Vec<HeaderLinePatch>,
    /// Lines replacing template meta lines at the given template index.
    pub override_header_lines: Vec<HeaderLinePatch>,
    /// Caller provenance key-values (e.g., `("source", "DeepVariant-1.6")`); not emitted.
    pub caller_metadata: Vec<(String, String)>,
}

impl CallsetProvenanceDiff {
    /// Serializes this diff into compact wire bytes.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if a length cannot be framed.
    pub fn wire_encode_into(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        put_str(w, &self.sample_name)?;
        put_str(w, &self.header_version)?;
        put_patches(w, &self.extra_header_lines)?;
        put_patches(w, &self.override_header_lines)?;
        put_str_pairs(w, &self.caller_metadata)
    }

    /// Decodes a diff produced by [`Self::wire_encode_into`].
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] or [`CoreError::Codec`] on malformed input.
    pub fn wire_decode_from(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        Ok(Self {
            sample_name: get_str(cur)?,
            header_version: get_str(cur)?,
            extra_header_lines: get_patches(cur)?,
            override_header_lines: get_patches(cur)?,
            caller_metadata: get_str_pairs(cur)?,
        })
    }

    /// Serializes this diff as JSON for catalog/provenance export.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if JSON serialization fails.
    pub fn to_json(&self) -> Result<String, CoreError> {
        serde_json::to_string(self).map_err(|e| CoreError::Codec(format!("provenance JSON: {e}")))
    }

    /// Parses a diff from JSON produced by [`Self::to_json`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the JSON is malformed.
    pub fn from_json(text: &str) -> Result<Self, CoreError> {
        serde_json::from_str(text).map_err(|e| CoreError::Codec(format!("provenance JSON: {e}")))
    }
}

fn put_patches(w: &mut WireWriter, patches: &[HeaderLinePatch]) -> Result<(), CoreError> {
    put_len(w, patches.len())?;
    for patch in patches {
        w.write_varint_u64(u64::from(patch.position));
        put_str(w, &patch.line)?;
    }
    Ok(())
}

fn get_patches(cur: &mut WireCursor<'_>) -> Result<Vec<HeaderLinePatch>, CoreError> {
    let n = get_len(cur, 2)?;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let position = get_varint_u32(cur)?;
        let line = get_str(cur)?;
        out.push(HeaderLinePatch { position, line });
    }
    Ok(out)
}

/// Returns `true` for meta lines that vary per callset and must not enter the template.
#[must_use]
pub fn is_volatile_meta_line(line: &str) -> bool {
    let Some(body) = line.strip_prefix("##") else {
        return false;
    };
    let key = body.split('=').next().unwrap_or_default();
    matches!(
        key,
        "fileDate" | "source" | "commandline" | "cmdline" | "SAMPLE" | "PEDIGREE"
    ) || key.ends_with("Command")
        || key.ends_with("CommandLine")
        || key.ends_with("Version")
        || key.ends_with("_version")
        || key.starts_with("bcftools_")
}

/// Splits raw `VCF` header text into a shared template and a per-callset diff.
///
/// Parsing stops at the `#CHROM` line; any following data lines are ignored.
///
/// # Errors
/// Returns [`CoreError::Codec`] if the `#CHROM` line is missing, carries more than one
/// sample column or an empty sample name, or the template is invalid.
pub fn split_vcf_header(
    text: &str,
) -> Result<(VcfHeaderTemplate, CallsetProvenanceDiff), CoreError> {
    let mut diff = CallsetProvenanceDiff::default();
    let mut template_lines = Vec::new();
    let mut final_index: u32 = 0;
    let mut chrom_line = None;
    for (line_no, raw_line) in text.split('\n').enumerate() {
        let line = raw_line.strip_suffix('\r').unwrap_or(raw_line);
        if line.starts_with("#CHROM") {
            chrom_line = Some(line);
            break;
        }
        if line.is_empty() {
            continue;
        }
        if line_no == 0
            && let Some(version) = line.strip_prefix(FILEFORMAT_PREFIX)
            && !version.is_empty()
        {
            version.clone_into(&mut diff.header_version);
            continue;
        }
        if is_volatile_meta_line(line) {
            if let Some(source) = line.strip_prefix("##source=") {
                diff.caller_metadata
                    .push(("source".to_owned(), source.to_owned()));
            }
            diff.extra_header_lines.push(HeaderLinePatch {
                position: final_index,
                line: line.to_owned(),
            });
        } else {
            template_lines.push(line.to_owned());
        }
        final_index = final_index
            .checked_add(1)
            .ok_or(CoreError::IntegerOverflow {
                context: "VCF header line index",
            })?;
    }
    let chrom = chrom_line.ok_or_else(|| CoreError::Codec("VCF header lacks #CHROM".to_owned()))?;
    let columns: Vec<&str> = chrom.split('\t').collect();
    let fixed_len = if columns.get(8).copied() == Some("FORMAT") {
        9
    } else {
        8.min(columns.len())
    };
    let fixed: Vec<String> = columns
        .iter()
        .take(fixed_len)
        .map(|c| (*c).to_owned())
        .collect();
    let samples: Vec<&&str> = columns.iter().skip(fixed_len).collect();
    if samples.iter().any(|name| name.is_empty()) {
        return Err(CoreError::Codec(
            "VCF header has an empty sample name".to_owned(),
        ));
    }
    match samples.as_slice() {
        [] => {}
        [one] => (**one).clone_into(&mut diff.sample_name),
        _ => {
            return Err(CoreError::Codec(format!(
                "single-callset capsule header carries {} samples",
                samples.len()
            )));
        }
    }
    Ok((VcfHeaderTemplate::new(template_lines, fixed)?, diff))
}

/// Reconstructs every original header line, in order, from a template and its diff.
///
/// Overrides replace template lines by template index; extra lines are then inserted at
/// their final meta-line positions in ascending order. Each line ends with `\n`, whatever
/// terminators the source used.
#[must_use]
pub fn reconstruct_header(template: &VcfHeaderTemplate, diff: &CallsetProvenanceDiff) -> String {
    let mut lines: Vec<&str> = template.meta_lines.iter().map(String::as_str).collect();
    for patch in &diff.override_header_lines {
        if let Ok(idx) = usize::try_from(patch.position)
            && let Some(slot) = lines.get_mut(idx)
        {
            *slot = patch.line.as_str();
        }
    }
    let mut extras: Vec<&HeaderLinePatch> = diff.extra_header_lines.iter().collect();
    extras.sort_by_key(|p| p.position);
    for patch in extras {
        let idx = usize::try_from(patch.position)
            .unwrap_or(usize::MAX)
            .min(lines.len());
        lines.insert(idx, patch.line.as_str());
    }
    let mut out = String::new();
    if !diff.header_version.is_empty() {
        out.push_str(FILEFORMAT_PREFIX);
        out.push_str(&diff.header_version);
        out.push('\n');
    }
    for line in lines {
        out.push_str(line);
        out.push('\n');
    }
    out.push_str(&template.fixed_columns.join("\t"));
    if !diff.sample_name.is_empty() {
        out.push('\t');
        out.push_str(&diff.sample_name);
    }
    out.push('\n');
    out
}

/// SHA-256 deduplicated in-memory store of [`VcfHeaderTemplate`]s.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct HeaderTemplateStore {
    templates: BTreeMap<[u8; 32], VcfHeaderTemplate>,
    registrations: u64,
}

impl HeaderTemplateStore {
    /// Creates an empty store.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            templates: BTreeMap::new(),
            registrations: 0,
        }
    }

    /// Registers `template`, storing it only if its digest is new; returns the digest.
    pub fn register(&mut self, template: VcfHeaderTemplate) -> [u8; 32] {
        let digest = template.sha256;
        self.registrations = self.registrations.saturating_add(1);
        self.templates.entry(digest).or_insert(template);
        digest
    }

    /// Splits `header_text`, registers its template, and returns `(digest, diff)`.
    ///
    /// # Errors
    /// Propagates [`split_vcf_header`] failures.
    pub fn ingest_vcf_header(
        &mut self,
        header_text: &str,
    ) -> Result<([u8; 32], CallsetProvenanceDiff), CoreError> {
        let (template, diff) = split_vcf_header(header_text)?;
        Ok((self.register(template), diff))
    }

    /// Looks up a template by digest.
    #[must_use]
    pub fn get(&self, digest: &[u8; 32]) -> Option<&VcfHeaderTemplate> {
        self.templates.get(digest)
    }

    /// Returns `true` if a template with `digest` is stored.
    #[must_use]
    pub fn contains(&self, digest: &[u8; 32]) -> bool {
        self.templates.contains_key(digest)
    }

    /// All templates.
    pub fn templates(&self) -> impl Iterator<Item = &VcfHeaderTemplate> {
        self.templates.values()
    }

    /// Returns the number of unique templates stored.
    #[must_use]
    pub fn len(&self) -> usize {
        self.templates.len()
    }

    /// Returns `true` if no templates are stored.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.templates.is_empty()
    }

    /// Returns the total number of [`Self::register`] calls (including duplicates).
    #[must_use]
    pub const fn registrations(&self) -> u64 {
        self.registrations
    }

    /// Records `additional` duplicate callset registrations referencing an already-registered
    /// shared template in $O(1)$ without reparsing the header text.
    pub const fn record_duplicate_registrations(&mut self, additional: u64) {
        self.registrations = self.registrations.saturating_add(additional);
    }

    /// Retains only templates for which `keep(&digest)` returns `true`, returning the number of
    /// removed templates.
    pub fn retain(&mut self, mut keep: impl FnMut(&[u8; 32]) -> bool) -> usize {
        let before = self.templates.len();
        self.templates.retain(|digest, _| keep(digest));
        if self.templates.is_empty() {
            self.registrations = 0;
        }
        before.saturating_sub(self.templates.len())
    }

    /// Reconstructs the header of a callset whose template digest is `digest`.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if the digest is not registered.
    pub fn reconstruct(
        &self,
        digest: &[u8; 32],
        diff: &CallsetProvenanceDiff,
    ) -> Result<String, CoreError> {
        let template = self
            .get(digest)
            .ok_or_else(|| CoreError::NotFound("VCF header template digest".to_owned()))?;
        Ok(reconstruct_header(template, diff))
    }

    /// Serializes the store (`MAGIC_HEADER_STORE_V1 | count | templates | crc32`).
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if a length cannot be framed.
    pub fn wire_encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        w.write_raw(&MAGIC_HEADER_STORE_V1);
        w.write_u64(self.registrations);
        put_len(&mut w, self.templates.len())?;
        for template in self.templates.values() {
            template.wire_encode_into(&mut w)?;
        }
        let crc = w.crc32();
        w.write_u32(crc);
        Ok(w.into_bytes())
    }

    /// Decodes a store produced by [`Self::wire_encode`], verifying CRC32 and digests.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`],
    /// [`CoreError::WireEof`], or [`CoreError::Codec`] on malformed input.
    pub fn wire_decode(bytes: &[u8]) -> Result<Self, CoreError> {
        CoreError::reject_newer(MAGIC_HEADER_STORE_V1, bytes)?;
        let body_len = bytes.len().checked_sub(4).ok_or(CoreError::WireEof {
            needed: 4,
            remaining: bytes.len(),
        })?;
        let (body, crc_bytes) = bytes.split_at(body_len);
        let crc = u32::from_le_bytes(WireCursor::new(crc_bytes).read_array::<4>()?);
        verify_crc32(body, crc)?;
        let mut cur = WireCursor::new(body);
        cur.expect_magic(MAGIC_HEADER_STORE_V1)?;
        let registrations = cur.read_u64()?;
        let n = get_len(&mut cur, 34)?;
        let mut templates = BTreeMap::new();
        for _ in 0..n {
            let template = VcfHeaderTemplate::wire_decode_from(&mut cur)?;
            templates.insert(template.sha256, template);
        }
        if !cur.is_eof() {
            return Err(CoreError::Codec(
                "trailing bytes in header store".to_owned(),
            ));
        }
        Ok(Self {
            templates,
            registrations,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::{HeaderTemplateStore, reconstruct_header, split_vcf_header};

    #[test]
    fn lines_are_exact_and_framing_is_normalized() {
        let lf = "##fileformat=VCFv4.5\n##source=x\n##FILTER=<ID=q,Description=\" \">\n\
                  ##fileDate=1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS 1\n";
        let crlf = lf.replace('\n', "\r\n");
        let blank_line = lf.replacen('\n', "\n\n", 1);
        for text in [lf, crlf.as_str(), lf.trim_end(), blank_line.as_str()] {
            let rebuilt = split_vcf_header(text).map(|(t, d)| reconstruct_header(&t, &d));
            assert_eq!(rebuilt.ok().as_deref(), Some(lf), "{text:?}");
        }
        assert!(split_vcf_header(&lf.replace("S 1", "")).is_err());
    }

    #[test]
    fn retain_scrubs_unreferenced_templates() -> Result<(), warptile_core::CoreError> {
        let h1 = "##fileformat=VCFv4.5\n##INFO=<ID=A,Number=1,Type=Integer,Description=\"a\">\n\
                  #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";
        let h2 = "##fileformat=VCFv4.5\n##INFO=<ID=B,Number=1,Type=Integer,Description=\"b\">\n\
                  #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n";
        let mut store = HeaderTemplateStore::new();
        let (d1, diff1) = store.ingest_vcf_header(h1)?;
        let (d2, diff2) = store.ingest_vcf_header(h2)?;
        assert_eq!(store.len(), 2);
        assert_eq!(store.retain(|_| true), 0);
        assert_eq!(store.retain(|sha| *sha == d1), 1);
        assert_eq!(store.len(), 1);
        assert!(store.contains(&d1));
        assert!(!store.contains(&d2));
        assert_eq!(store.reconstruct(&d1, &diff1).ok().as_deref(), Some(h1));
        assert!(store.reconstruct(&d2, &diff2).is_err());

        let encoded = store.wire_encode()?;
        let decoded = HeaderTemplateStore::wire_decode(&encoded)?;
        assert_eq!(decoded, store);

        assert_eq!(store.retain(|_| false), 1);
        assert!(store.is_empty());
        assert_eq!(store.registrations(), 0);
        Ok(())
    }
}
