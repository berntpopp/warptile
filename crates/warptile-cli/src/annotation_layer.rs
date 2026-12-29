//! Annotation layers: what an annotator such as VEP or `SnpEff` says about the alleles of a store.
//!
//! A layer is one file, `annotations/<name>.wann` beside the site list, and refers to alleles only.
//! Annotating again replaces that file and leaves the genotypes alone. Its blocks, one per `64 kb`
//! window, repeat the encoded sites of the store, so that a layer stays valid when samples add
//! alleles; those have no annotation until the next import. The format is in
//! `docs/spec/wann-layer-v1.md`.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use serde_json::Value;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AlleleUid, CoreError, WindowId};

pub use crate::annotation_effects::{Effect, Impact, LofConfidence};
use crate::annotation_gene_table::GeneFields;
use crate::annotation_numbers::{NumberColumn, number_cell};
use crate::annotation_rules::NumberRule;
use crate::annotation_source::warn_if_outdated;
use crate::annotation_text::{TextField, WindowText, share_dictionaries};
use crate::layer_file::{self, Magic};
use crate::store_meta_v2::PendingSite;
use crate::store_sites::{RawBlock, SiteBlock, SiteFile};

/// Versions 1 to 3. The second has text fields and numbers per gene, the third the rules of numeric
/// fields. Each is written only for layers that need it.
const VERSIONS: [Magic; 3] = [
    Magic {
        file: *b"WANL\x01\x00\x00\x00",
        blocks: *b"WANB\x01\x00\x00\x00",
    },
    Magic {
        file: *b"WANL\x02\x00\x00\x00",
        blocks: *b"WANB\x02\x00\x00\x00",
    },
    Magic {
        file: *b"WANL\x03\x00\x00\x00",
        blocks: *b"WANB\x03\x00\x00\x00",
    },
];
const EXTENSION: &str = "wann";

/// A gene as the annotator names it.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub struct Gene {
    /// Symbol, or the identifier if there is none. Empty for alleles outside genes.
    pub symbol: String,
    /// Stable identifier, such as that of Ensembl; can be empty.
    pub id: String,
}

/// What the blocks of a layer refer to.
#[derive(Debug, Clone, Default)]
pub struct LayerHeader {
    /// Source, versions and digest of the input.
    pub origin: Value,
    /// Genes by index.
    pub genes: Vec<Gene>,
    /// Effects by index.
    pub effects: Vec<Effect>,
    /// Names of the numeric columns.
    pub fields: Vec<String>,
    /// Which number counts, per numeric column; the largest where the list ends.
    pub rules: Vec<NumberRule>,
    /// Text fields.
    pub text_fields: Vec<TextField>,
    /// The numbers are the largest over the genes of an allele, as in all files of version 1. Those of
    /// the single genes are not known.
    pub has_united_numbers: bool,
    /// A field has the largest number, but another one counts by its name: the version that wrote the
    /// file had no rules.
    pub ignores_rules: bool,
    /// Optional gene-level numeric and text columns indexed by `GeneId`.
    pub gene_fields: Arc<GeneFields>,
    /// File wire version when decoded from disk (keeps in-place header updates magic-compatible).
    pub wire_version: Option<usize>,
}

/// Annotation of the sites of one window.
pub struct LayerWindow {
    /// The sites at the time of the import.
    pub sites: SiteBlock,
    /// Per site, `None` if the input did not have it.
    pub rows: Vec<Option<Vec<GeneEffect>>>,
    /// The numeric fields (variant-level, plus gene-level columns materialized on decode).
    pub numbers: Vec<NumberColumn>,
    /// The text fields (variant-level, plus gene-level columns materialized on decode).
    pub text: WindowText,
}

/// Indices into [`LayerHeader::genes`] and [`LayerHeader::effects`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct GeneEffect {
    pub gene: u32,
    pub effect: u32,
}

impl LayerWindow {
    /// Encodes this window as an uncompressed block.
    ///
    /// # Errors
    /// Returns encoding errors.
    pub(crate) fn encode(
        &self,
        window: WindowId,
        header: &LayerHeader,
    ) -> Result<RawBlock, CoreError> {
        let sites = self.sites.raw();
        let mut w = WireWriter::with_capacity(sites.len().saturating_mul(2));
        w.write_bytes_u32(sites)?;
        for row in &self.rows {
            let len = row.as_ref().map_or(0, |r| r.len().saturating_add(1));
            w.write_varint_u64(u64::try_from(len).unwrap_or(u64::MAX));
        }
        for entry in self.rows.iter().flatten().flatten() {
            w.write_varint_u64(entry.gene.into());
            w.write_varint_u64(entry.effect.into());
        }
        let var_nums = self
            .numbers
            .get(..header.variant_field_count())
            .unwrap_or(&self.numbers);
        for column in var_nums {
            column.encode_best(&mut w);
        }
        if header.version() > 0 {
            for column in var_nums {
                column.encode_exceptions(&self.rows, &mut w);
            }
        }
        self.text.encode(header.variant_text_fields(), &mut w);
        Ok(RawBlock {
            window,
            count: self.sites.count(),
            raw: w.into_bytes(),
        })
    }

    fn decode(count: usize, raw: &[u8], header: &LayerHeader) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(raw);
        let sites = SiteBlock::from_raw(count, cur.read_bytes_u32()?.to_vec())?;
        let lengths = (0..count)
            .map(|_| cur.read_varint_u64())
            .collect::<Result<Vec<_>, _>>()?;
        let index = |value: u64, len: usize| {
            let known = usize::try_from(value).is_ok_and(|v| v < len);
            let index = u32::try_from(value).ok().filter(|_| known);
            index.ok_or_else(|| CoreError::Codec("annotation layer: unknown index".to_owned()))
        };
        let mut rows = Vec::with_capacity(count);
        for len in lengths {
            let Some(len) = len.checked_sub(1) else {
                rows.push(None);
                continue;
            };
            let mut row = Vec::new();
            for _ in 0..len {
                row.push(GeneEffect {
                    gene: index(cur.read_varint_u64()?, header.genes.len())?,
                    effect: index(cur.read_varint_u64()?, header.effects.len())?,
                });
            }
            rows.push(Some(row));
        }
        let numbers = header.variant_fields().iter();
        let mut numbers = numbers
            .map(|_| NumberColumn::decode_best(&mut cur, count))
            .collect::<Result<Vec<_>, CoreError>>()?;
        if header.version() > 0 {
            for (i, column) in numbers.iter_mut().enumerate() {
                column.decode_exceptions(&rows, header.rule(i), &mut cur)?;
            }
        }
        header
            .gene_fields
            .append_window_numbers(&rows, &mut numbers);
        let text = header.gene_fields.decode_window_text(
            &mut cur,
            raw,
            &rows,
            header.variant_text_fields(),
            &header.text_fields,
        )?;
        if !cur.is_eof() {
            return Err(CoreError::Codec(
                "annotation layer: a block is longer than its content".to_owned(),
            ));
        }
        Ok(Self {
            sites,
            rows,
            numbers,
            text,
        })
    }

    /// The number of `field` for an annotated `site` and the gene at position `gene` of its row, or
    /// the one of all its genes that counts without `gene`. `NaN` if there is none.
    pub fn number(&self, field: usize, site: usize, gene: Option<usize>) -> f32 {
        let column = self.numbers.get(field);
        column.map_or(f32::NAN, |c| c.get(site, gene))
    }

    /// For each site of `wanted`, its index among the sites of this window. Both lists ascend by
    /// position.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn locate(&self, wanted: &SiteBlock) -> Result<Vec<Option<usize>>, CoreError> {
        if wanted.digest() == self.sites.digest() {
            return Ok((0..self.rows.len()).map(Some).collect());
        }
        let known = self.sites.labels()?;
        let wanted = wanted.labels()?;
        let wanted = wanted.iter();
        let wanted = wanted.map(|w| (w.pos_0based, w.ref_bases, w.alt_bases, w.symbolic_span()));
        Ok(wanted.map(|w| find_site(&known, w)).collect())
    }
}

impl LayerHeader {
    /// The gene with an index.
    pub fn gene(&self, index: u32) -> Option<&Gene> {
        self.genes.get(usize::try_from(index).ok()?)
    }

    /// Which number of a numeric field counts.
    pub fn rule(&self, field: usize) -> NumberRule {
        self.rules.get(field).copied().unwrap_or_default()
    }

    /// Whether another number than the largest counts for a variant field, by its rule or its name.
    fn needs_rules(&self) -> bool {
        let of_names = self
            .variant_fields()
            .iter()
            .map(|name| NumberRule::of_name(name));
        let mut all = self.rules.iter().copied().chain(of_names);
        all.any(|rule| rule != NumberRule::Largest)
    }

    /// Gene and effect of an entry.
    pub fn resolve(&self, entry: GeneEffect) -> (Option<&Gene>, Option<&Effect>) {
        let effect = usize::try_from(entry.effect);
        let effect = effect.ok().and_then(|e| self.effects.get(e));
        (self.gene(entry.gene), effect)
    }

    /// Names of the columns that [`Self::push_columns`] writes, each after a tab.
    pub fn column_names(&self) -> String {
        let fixed = ["GENE", "GENE_ID", "IMPACT", "LOF", "CONSEQUENCE"].map(str::to_owned);
        let texts = self.text_fields.iter().map(|f| &f.name);
        let names = fixed.iter().chain(&self.fields).chain(texts);
        names.flat_map(|name| ["\t", name]).collect()
    }

    /// Appends the annotation of `site` of `window`: comma-separated per gene, then the numbers
    /// and the text fields as [`number_cell`] and [`WindowText::cell`] write them.
    /// `NA` stands for an allele without annotation and for a missing number, `.` for an empty
    /// text. `entries` are the indices of the genes to name, if not all.
    pub fn push_columns(
        &self,
        out: &mut String,
        window: Option<&LayerWindow>,
        site: Option<usize>,
        entries: Option<&[usize]>,
    ) {
        let row = window.zip(site).and_then(|(w, s)| w.rows.get(s)?.as_ref());
        let get = |e: &GeneEffect| {
            let (gene, effect) = self.resolve(*e);
            gene.zip(effect)
        };
        let columns: [fn(&Gene, &Effect) -> String; 5] = [
            |gene, _| gene.symbol.clone(),
            |gene, _| gene.id.clone(),
            |_, effect| effect.impact.name().to_owned(),
            |_, effect| effect.lof.name().to_owned(),
            |_, effect| effect.terms.clone(),
        ];
        let wanted = |i: &usize| entries.is_none_or(|entries| entries.contains(i));
        for column in columns {
            out.push('\t');
            let Some(row) = row else {
                out.push_str("NA");
                continue;
            };
            let row = row.iter().enumerate().filter(|(i, _)| wanted(i));
            let cells = row.filter_map(|(_, e)| get(e)).map(|(gene, effect)| {
                let cell = column(gene, effect);
                if cell.is_empty() {
                    ".".to_owned()
                } else {
                    cell
                }
            });
            let cells: Vec<String> = cells.collect();
            out.push_str(if cells.is_empty() { "." } else { "" });
            out.push_str(&cells.join(","));
        }
        for i in 0..self.fields.len() {
            out.push('\t');
            let column = window.and_then(|w| w.numbers.get(i));
            match column.zip(site).zip(row) {
                Some(((column, site), row)) => {
                    let genes = (0..row.len()).filter(wanted);
                    out.push_str(&number_cell(column, site, genes));
                }
                None => out.push_str("NA"),
            }
        }
        for i in 0..self.text_fields.len() {
            out.push('\t');
            match window.zip(site).zip(row) {
                Some(((window, site), row)) => {
                    let genes = (0..row.len()).filter(wanted);
                    let cell = window.text.cell(&self.text_fields, i, site, genes);
                    out.push_str(&cell);
                }
                None => out.push_str("NA"),
            }
        }
    }

    /// Position of the text field `name`.
    #[cfg_attr(not(test), allow(dead_code, reason = "for the filter language"))]
    pub fn text_field(&self, name: &str) -> Option<usize> {
        self.text_fields.iter().position(|f| f.name == name)
    }
}

/// Position, `REF` and `ALT` of an allele, and the reference bases that it spans if it is symbolic.
pub type SiteKey<'a> = (u32, &'a [u8], &'a [u8], Option<u32>);

/// Index of an allele in `sites`, which ascend by position.
pub fn find_site(sites: &[PendingSite<'_>], allele: SiteKey<'_>) -> Option<usize> {
    let (pos, ref_bases, alt_bases, span) = allele;
    let first = sites.partition_point(|s| s.pos_0based < pos);
    let here = sites.get(first..)?.iter();
    let here = here.take_while(|s| s.pos_0based == pos);
    here.enumerate()
        .find(|(_, s)| {
            s.ref_bases == ref_bases && s.alt_bases == alt_bases && s.symbolic_span() == span
        })
        .map(|(i, _)| first.saturating_add(i))
}

/// An open layer.
pub struct AnnotationLayer {
    pub header: LayerHeader,
    blocks: SiteFile,
}

impl AnnotationLayer {
    /// Opens the layer `name` below `dir`; `None` if there is none.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors and checksum or decoding errors.
    pub fn open(dir: &Path, name: &str) -> Result<Option<Self>, CoreError> {
        let path = layer_path(dir, name)?;
        let Some((version, header, blocks)) = layer_file::open_any(&path, &VERSIONS)? else {
            return Ok(None);
        };
        let header = LayerHeader::decode(&header, version)?;
        Ok(Some(Self { header, blocks }))
    }

    /// Same as [`Self::open`], for a layer that a command names.
    ///
    /// # Errors
    /// Same as [`Self::open`], and [`CoreError::NotFound`] with the known names.
    pub fn require(dir: &Path, name: &str) -> Result<Self, CoreError> {
        let layer = Self::require_any(dir, name)?;
        warn_if_outdated(dir, name, &layer.header);
        Ok(layer)
    }

    /// Same as [`Self::require`], without a warning about a layer of an older version.
    ///
    /// # Errors
    /// Same as [`Self::require`].
    pub fn require_any(dir: &Path, name: &str) -> Result<Self, CoreError> {
        if let Some(layer) = Self::open(dir, name)? {
            return Ok(layer);
        }
        let known = layer_names(dir)?.join(", ");
        let known = if known.is_empty() { "none" } else { &known };
        Err(CoreError::NotFound(format!(
            "annotation {name:?}; the store has: {known}. `warptile annotate --input` adds one"
        )))
    }

    /// Windows with data, ascending, and the sites in each.
    pub fn windows(&self) -> impl Iterator<Item = (WindowId, usize)> {
        self.blocks.entries().iter().map(|e| (e.window, e.count()))
    }

    /// Reads the annotation of the windows from `first` to `last`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors and checksum or decoding errors.
    pub fn load(
        &mut self,
        first: WindowId,
        last: WindowId,
    ) -> Result<Vec<(WindowId, LayerWindow)>, CoreError> {
        self.load_where(|window| (first..=last).contains(&window))
    }

    /// Reads the annotation of the windows for which `wanted` holds, ascending.
    ///
    /// # Errors
    /// Same as [`Self::load`].
    pub fn load_where(
        &mut self,
        wanted: impl Fn(WindowId) -> bool,
    ) -> Result<Vec<(WindowId, LayerWindow)>, CoreError> {
        use rayon::prelude::*;
        let entries = self.blocks.entries().iter();
        let entries = entries.filter(|e| wanted(e.window));
        let entries: Vec<_> = entries.cloned().collect();
        let bytes = self.blocks.read(&entries)?;
        let header = &self.header;
        entries
            .par_iter()
            .map(|entry| {
                let raw = bytes.unpack_raw(entry)?;
                let window = LayerWindow::decode(entry.count(), &raw, header)?;
                Ok((entry.window, window))
            })
            .collect()
    }
}

impl LayerHeader {
    /// Position in [`VERSIONS`] of the oldest version that can hold the layer.
    pub fn version(&self) -> usize {
        if let Some(v) = self.wire_version {
            return v;
        }
        if !self.ignores_rules && self.needs_rules() {
            return 2;
        }
        let has_numbers_per_gene = !self.variant_fields().is_empty() && !self.has_united_numbers;
        usize::from(has_numbers_per_gene || !self.variant_text_fields().is_empty())
    }

    /// Serializes the header, including any optional trailing gene-field block.
    ///
    /// # Errors
    /// Returns encoding errors.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        w.write_str_u32(&self.origin.to_string())?;
        let count = |len: usize| u64::try_from(len).unwrap_or(u64::MAX);
        w.write_varint_u64(count(self.genes.len()));
        for gene in &self.genes {
            w.write_str_u32(&gene.symbol)?;
            w.write_str_u32(&gene.id)?;
        }
        w.write_varint_u64(count(self.effects.len()));
        for effect in &self.effects {
            w.write_u8(effect.impact as u8);
            w.write_u8(effect.lof as u8);
            w.write_str_u32(&effect.terms)?;
        }
        let var_fields = self.variant_fields();
        w.write_varint_u64(count(var_fields.len()));
        for field in var_fields {
            w.write_str_u32(field)?;
        }
        if self.version() > 0 {
            TextField::encode_all(self.variant_text_fields(), &mut w)?;
        }
        if self.version() > 1 {
            for field in 0..var_fields.len() {
                w.write_u8(self.rule(field).code());
            }
        }
        self.gene_fields.encode(self.genes.len(), &mut w)?;
        Ok(w.into_bytes())
    }

    fn decode(bytes: &[u8], version: usize) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(bytes);
        let origin = serde_json::from_str(&cur.read_str_u32()?)
            .map_err(|e| CoreError::Codec(format!("annotation layer origin: {e}")))?;
        let mut out = Self {
            origin,
            wire_version: Some(version),
            ..Self::default()
        };
        for _ in 0..cur.read_varint_u64()? {
            out.genes.push(Gene {
                symbol: cur.read_str_u32()?,
                id: cur.read_str_u32()?,
            });
        }
        let unknown = || CoreError::Codec("annotation layer: unknown effect class".to_owned());
        for _ in 0..cur.read_varint_u64()? {
            let (impact, lof) = (usize::from(cur.read_u8()?), usize::from(cur.read_u8()?));
            out.effects.push(Effect {
                impact: *Impact::ALL.get(impact).ok_or_else(unknown)?,
                lof: *LofConfidence::ALL.get(lof).ok_or_else(unknown)?,
                terms: cur.read_str_u32()?,
            });
        }
        for _ in 0..cur.read_varint_u64()? {
            out.fields.push(cur.read_str_u32()?);
        }
        out.has_united_numbers = version == 0 && !out.fields.is_empty();
        out.ignores_rules = version < 2 && out.needs_rules();
        if version > 0 {
            out.text_fields = TextField::decode_all(&mut cur)?;
            if version > 1 {
                for _ in &out.fields {
                    out.rules.push(NumberRule::from_code(cur.read_u8()?)?);
                }
            }
        }
        if !cur.is_eof() {
            let gf = GeneFields::decode(&mut cur, out.genes.len(), &out.fields, &out.text_fields)?;
            if !cur.is_eof() {
                return Err(CoreError::Codec(
                    "annotation layer: the header is longer than its content".to_owned(),
                ));
            }
            out.set_gene_fields(gf)?;
        }
        Ok(out)
    }
}

/// Magic bytes for wire format `version` (`0`, `1`, or `2`).
#[must_use]
pub const fn magic_for_version(version: usize) -> Magic {
    match (version, VERSIONS) {
        (0, [m, _, _]) | (1, [_, m, _]) | (_, [_, _, m]) => m,
    }
}

pub(crate) fn layer_path(dir: &Path, name: &str) -> Result<PathBuf, CoreError> {
    layer_file::named_path(dir, name, "annotation layer", EXTENSION)
}

/// Names of the layers below `dir`, sorted.
///
/// # Errors
/// Returns [`CoreError::Storage`] if the directory cannot be read.
pub fn layer_names(dir: &Path) -> Result<Vec<String>, CoreError> {
    layer_file::names_in(dir, EXTENSION)
}

/// Writes the layer `name` below `dir`, replacing one of the same name. Returns its size.
///
/// # Errors
/// Returns encoding errors and [`CoreError::Storage`] on I/O errors.
pub fn write_layer(
    dir: &Path,
    name: &str,
    header: &LayerHeader,
    windows: &[(WindowId, LayerWindow)],
) -> Result<usize, CoreError> {
    let path = layer_path(dir, name)?;
    let blocks = windows
        .iter()
        .map(|(id, window)| window.encode(*id, header))
        .collect::<Result<Vec<_>, _>>()?;
    let version = magic_for_version(header.version());
    let pending = crate::annotation_run::cache::take_pending_vep_seen(dir, name);
    let written = layer_file::write(&path, version, &header.encode()?, &blocks)?;
    if header.origin.get("vep").is_none() {
        crate::annotation_run::cache::remove_vep_seen(dir, name);
    } else if let Some(pending) = pending {
        crate::annotation_run::cache::commit_pending_vep_seen(dir, name, pending, windows);
    }
    Ok(written)
}

/// Moves dictionaries of text fields that are small enough from the windows to the header, for which
/// it returns the fields.
pub fn share_texts(names: &[String], windows: &mut [(WindowId, LayerWindow)]) -> Vec<TextField> {
    let mut texts: Vec<&mut WindowText> = windows.iter_mut().map(|(_, w)| &mut w.text).collect();
    share_dictionaries(names, &mut texts)
}

/// Keeps the elements with a flag in `keep`.
pub fn retain<T>(list: &mut Vec<T>, keep: &[bool]) {
    let mut flags = keep.iter();
    list.retain(|_| flags.next().copied().unwrap_or(true));
}

/// Removes the alleles in `gone` from every layer below `dir`, with the numbers and texts that only they
/// have.
///
/// # Errors
/// Returns read, decoding and write errors.
pub fn erase_alleles(dir: &Path, gone: &BTreeSet<AlleleUid>) -> Result<(), CoreError> {
    crate::annotation_run::cache::prune_all_vep_seen(dir, gone)?;
    for name in layer_names(dir)? {
        let Some(mut layer) = AnnotationLayer::open(dir, &name)? else {
            continue;
        };
        let ids: Vec<WindowId> = layer.windows().map(|(w, _)| w).collect();
        let (Some(&first), Some(&last)) = (ids.first(), ids.last()) else {
            continue;
        };
        let mut windows = layer.load(first, last)?;
        let keep = windows
            .iter()
            .map(|(_, window)| {
                let sites = window.sites.sites()?.into_iter();
                Ok(sites.map(|s| !gone.contains(&s.allele_uid)).collect())
            })
            .collect::<Result<Vec<Vec<bool>>, CoreError>>()?;
        if keep.iter().flatten().all(|k| *k) {
            continue;
        }
        let saved = layer.header.detach_gene_fields();
        let var_texts = layer.header.text_fields.clone();
        for ((_, window), keep) in windows.iter_mut().zip(&keep) {
            window.numbers.truncate(layer.header.fields.len());
            // Also those that lose nothing, as the dictionary of the layer can change.
            let texts = window.text.draft(&window.rows, &var_texts, keep)?;
            if !keep.iter().all(|k| *k) {
                let mut sites = window.sites.sites()?;
                retain(&mut sites, keep);
                retain(&mut window.rows, keep);
                for column in &mut window.numbers {
                    column.retain(keep);
                }
                window.sites = SiteBlock::for_storage(&sites)?;
            }
            window.text = WindowText::build(&window.rows, texts)?;
        }
        windows.retain(|(_, window)| window.sites.count() > 0);
        let names: Vec<String> = var_texts.iter().map(|f| f.name.clone()).collect();
        layer.header.text_fields = share_texts(&names, &mut windows);
        layer.header.set_gene_fields(saved)?;
        write_layer(dir, &name, &layer.header, &windows)?;
    }
    Ok(())
}
