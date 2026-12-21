//! Bidirectional contig name and [`ContigId`] registry with ploidy classification and
//! `GRCh37`/`GRCh38` (`1 <-> chr1`, `MT <-> chrM`, `X <-> chrX`, `Y <-> chrY`) aliasing.

use std::collections::BTreeMap;

use noodles::vcf;
use serde::{Deserialize, Serialize};
use warptile_capsule::GRAPH_CONTIG;
use warptile_core::{ContigId, ContigPloidyKind, CoreError};

/// First dynamically allocated [`ContigId`] for non-canonical contig names.
const FIRST_DYNAMIC_CONTIG_ID: u16 = 26;

/// Bidirectional mapping between contig names (e.g., `"chr1"`, `"1"`, `"MT"`, `"sq0"`) and
/// [`ContigId`].
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ContigRegistry {
    name_to_id: BTreeMap<String, ContigId>,
    id_to_name: BTreeMap<ContigId, String>,
    next_dynamic: u16,
}

impl ContigRegistry {
    /// Creates an empty contig registry.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            name_to_id: BTreeMap::new(),
            id_to_name: BTreeMap::new(),
            next_dynamic: FIRST_DYNAMIC_CONTIG_ID,
        }
    }

    /// Creates a registry pre-populated with standard `GRCh38` human contigs (`chr1`..`chrM`).
    #[must_use]
    pub fn grch38_default() -> Self {
        let mut reg = Self::new();
        for n in 1_u16..=22 {
            reg.insert_pair(format!("chr{n}"), ContigId(n));
        }
        reg.insert_pair("chrX".to_owned(), ContigId(23));
        reg.insert_pair("chrY".to_owned(), ContigId(24));
        reg.insert_pair("chrM".to_owned(), ContigId(25));
        reg
    }

    /// Populates contig mappings from all `##contig` entries in a `VCF` header.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if more than `65,534` unique contigs are registered.
    pub fn register_vcf_header(&mut self, header: &vcf::Header) -> Result<(), CoreError> {
        for name in header.contigs().keys() {
            self.register(name)?;
        }
        Ok(())
    }

    /// Builds a new registry populated from a `VCF` header.
    ///
    /// # Errors
    /// Propagates [`Self::register_vcf_header`] errors.
    pub fn from_vcf_header(header: &vcf::Header) -> Result<Self, CoreError> {
        let mut reg = Self::new();
        reg.register_vcf_header(header)?;
        Ok(reg)
    }

    /// Registers `name` if absent and returns its [`ContigId`].
    ///
    /// Canonical human chromosomes (`chr1`..`chr22`, `chrX`, `chrY`, `chrM`, and bare
    /// `1`..`22`, `X`, `Y`, `M`, `MT` with case-insensitive `chr` prefixes) map deterministically
    /// onto [`ContigId`]s `1..=25` and alias onto any already-registered canonical counterpart
    /// while preserving the primary display name first registered in `id_to_name`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `name` is empty or [`CoreError::IntegerOverflow`] if
    /// all `ContigId` slots (`1..65535`) are exhausted.
    pub fn register(&mut self, name: &str) -> Result<ContigId, CoreError> {
        if name.is_empty() {
            return Err(CoreError::Codec("contig name cannot be empty".to_owned()));
        }
        if let Some(&id) = self.name_to_id.get(name) {
            return Ok(id);
        }
        if let Some(canonical) = canonical_human_contig_id(name) {
            if self.id_to_name.contains_key(&canonical) {
                self.name_to_id.insert(name.to_owned(), canonical);
            } else {
                self.insert_pair(name.to_owned(), canonical);
            }
            return Ok(canonical);
        }
        if let Some(aliased) = self.lookup_noncanonical_chr_alias(name) {
            self.name_to_id.insert(name.to_owned(), aliased);
            return Ok(aliased);
        }
        let id = self.allocate_dynamic_id()?;
        self.insert_pair(name.to_owned(), id);
        Ok(id)
    }

    /// Looks up the [`ContigId`] for `name`, resolving canonical human aliases (`1 <-> chr1`,
    /// `MT <-> chrM`, `X <-> chrX`, `Y <-> chrY`) and case-insensitive `chr` prefixes.
    #[must_use]
    pub fn id_of(&self, name: &str) -> Option<ContigId> {
        if let Some(&id) = self.name_to_id.get(name) {
            return Some(id);
        }
        if let Some(canonical) = canonical_human_contig_id(name)
            && self.id_to_name.contains_key(&canonical)
        {
            return Some(canonical);
        }
        self.lookup_noncanonical_chr_alias(name)
    }

    /// Looks up the primary registered contig name for `id`.
    #[must_use]
    pub fn name_of(&self, id: ContigId) -> Option<&str> {
        self.id_to_name.get(&id).map(String::as_str)
    }

    /// Returns the name of `id` or a synthetic `"contig_<id>"` fallback.
    #[must_use]
    pub fn name_or_fallback(&self, id: ContigId) -> String {
        self.name_of(id)
            .map_or_else(|| format!("contig_{}", id.0), str::to_owned)
    }

    /// Returns the inferred [`ContigPloidyKind`] for `id`.
    #[must_use]
    pub fn ploidy_kind(&self, id: ContigId) -> ContigPloidyKind {
        self.name_of(id)
            .map_or(ContigPloidyKind::Autosome, classify_contig_ploidy)
    }

    /// Returns `true` if `id` corresponds to the mitochondrial chromosome (`chrM`/`MT`).
    #[must_use]
    pub fn is_mitochondrial(&self, id: ContigId) -> bool {
        self.ploidy_kind(id) == ContigPloidyKind::Mitochondrial
    }

    /// Returns all `(ContigId, &str)` primary mappings in ascending [`ContigId`] order.
    pub fn iter(&self) -> impl Iterator<Item = (ContigId, &str)> {
        self.id_to_name
            .iter()
            .map(|(&id, name)| (id, name.as_str()))
    }

    /// Returns a map of non-autosomal contig ploidy kinds suitable for `EngineConfig`.
    #[must_use]
    pub fn ploidy_kind_map(&self) -> BTreeMap<ContigId, ContigPloidyKind> {
        self.id_to_name
            .iter()
            .filter_map(|(&id, name)| {
                let kind = classify_contig_ploidy(name);
                (kind != ContigPloidyKind::Autosome).then_some((id, kind))
            })
            .collect()
    }

    /// Returns the number of unique registered [`ContigId`]s.
    #[must_use]
    pub fn len(&self) -> usize {
        self.id_to_name.len()
    }

    /// Returns `true` if no contigs are registered.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.id_to_name.is_empty()
    }

    fn insert_pair(&mut self, name: String, id: ContigId) {
        self.name_to_id.insert(name.clone(), id);
        self.id_to_name.insert(id, name);
    }

    fn lookup_noncanonical_chr_alias(&self, name: &str) -> Option<ContigId> {
        if let Some(stripped) = strip_chr_prefix_case_insensitive(name) {
            if let Some(&id) = self.name_to_id.get(stripped) {
                return Some(id);
            }
            let lower_prefixed = format!("chr{stripped}");
            if let Some(&id) = self.name_to_id.get(&lower_prefixed) {
                return Some(id);
            }
        } else {
            let prefixed = format!("chr{name}");
            if let Some(&id) = self.name_to_id.get(&prefixed) {
                return Some(id);
            }
        }
        None
    }

    fn allocate_dynamic_id(&mut self) -> Result<ContigId, CoreError> {
        let mut candidate = self.next_dynamic.max(FIRST_DYNAMIC_CONTIG_ID);
        while candidate < GRAPH_CONTIG.0 {
            let id = ContigId(candidate);
            if !self.id_to_name.contains_key(&id) {
                self.next_dynamic = candidate.saturating_add(1);
                return Ok(id);
            }
            candidate = candidate.saturating_add(1);
        }
        Err(CoreError::IntegerOverflow {
            context: "ContigRegistry dynamic ContigId",
        })
    }
}

fn strip_chr_prefix_case_insensitive(name: &str) -> Option<&str> {
    let prefix = name.get(..3)?;
    if prefix.eq_ignore_ascii_case("chr") {
        let rest = name.get(3..)?;
        (!rest.is_empty()).then_some(rest)
    } else {
        None
    }
}

/// Maps standard human chromosome names (`chr1`..`chr22`, `1`..`22`, `chrX`/`X`, `chrY`/`Y`,
/// `chrM`/`M`/`MT`/`chrMT`, case-insensitive `chr` prefix) to deterministic [`ContigId`]s
/// (`1..=25`).
#[must_use]
pub fn canonical_human_contig_id(name: &str) -> Option<ContigId> {
    let stripped = strip_chr_prefix_case_insensitive(name).unwrap_or(name);
    if !stripped.starts_with('0')
        && stripped.bytes().all(|b| b.is_ascii_digit())
        && let Ok(n) = stripped.parse::<u16>()
        && (1..=22).contains(&n)
    {
        return Some(ContigId(n));
    }
    if stripped.eq_ignore_ascii_case("X") {
        Some(ContigId(23))
    } else if stripped.eq_ignore_ascii_case("Y") {
        Some(ContigId(24))
    } else if stripped.eq_ignore_ascii_case("M") || stripped.eq_ignore_ascii_case("MT") {
        Some(ContigId(25))
    } else {
        None
    }
}

/// Classifies a contig name into its [`ContigPloidyKind`].
#[must_use]
pub fn classify_contig_ploidy(name: &str) -> ContigPloidyKind {
    let stripped = strip_chr_prefix_case_insensitive(name).unwrap_or(name);
    if stripped.eq_ignore_ascii_case("X") {
        ContigPloidyKind::ChrX
    } else if stripped.eq_ignore_ascii_case("Y") {
        ContigPloidyKind::ChrY
    } else if stripped.eq_ignore_ascii_case("M") || stripped.eq_ignore_ascii_case("MT") {
        ContigPloidyKind::Mitochondrial
    } else {
        ContigPloidyKind::Autosome
    }
}
