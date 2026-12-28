//! GA4GH Phenopacket v2 JSON parser and Information-Content (IC) HPO gene prioritization.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use serde_json::Value;
use warptile_core::CoreError;

/// Parsed clinical phenotype context extracted from a GA4GH Phenopacket v2 JSON document or
/// explicit HPO term list.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct PhenopacketQuery {
    /// Subject/proband identifier (`subject.id`), if present in the Phenopacket.
    pub subject_id: Option<String>,
    /// Observed (non-excluded) HPO term identifiers (e.g., `HP:0001250`).
    pub observed_hpo: BTreeSet<String>,
    /// Explicitly excluded HPO term identifiers (`excluded: true`).
    pub excluded_hpo: BTreeSet<String>,
    /// Optional disease ontology IDs from `diseases[].term.id`.
    pub disease_ids: Vec<String>,
}

impl PhenopacketQuery {
    /// Parses a GA4GH Phenopacket v2 JSON string (also accepting v1 `phenotypicFeatures` shape).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on invalid JSON or non-object root.
    pub fn from_phenopacket_json(json_text: &str) -> Result<Self, CoreError> {
        let root: Value = serde_json::from_str(json_text)
            .map_err(|e| CoreError::Codec(format!("parse GA4GH Phenopacket JSON: {e}")))?;
        let obj = root
            .as_object()
            .ok_or_else(|| CoreError::Codec("Phenopacket root must be a JSON object".to_owned()))?;
        let subject_id = obj
            .get("subject")
            .and_then(|s| s.get("id"))
            .and_then(Value::as_str)
            .map(ToOwned::to_owned);
        let mut observed_hpo = BTreeSet::new();
        let mut excluded_hpo = BTreeSet::new();
        if let Some(features) = obj.get("phenotypicFeatures").and_then(Value::as_array) {
            for feat in features {
                let term_id = feat
                    .get("type")
                    .and_then(|t| t.get("id"))
                    .and_then(Value::as_str)
                    .or_else(|| feat.get("id").and_then(Value::as_str));
                let Some(raw_id) = term_id else {
                    continue;
                };
                if let Some(norm) = normalize_hpo_id(raw_id) {
                    let excluded = feat
                        .get("excluded")
                        .and_then(Value::as_bool)
                        .unwrap_or(false)
                        || feat
                            .get("negated")
                            .and_then(Value::as_bool)
                            .unwrap_or(false);
                    if excluded {
                        excluded_hpo.insert(norm);
                    } else {
                        observed_hpo.insert(norm);
                    }
                }
            }
        }
        let mut disease_ids = Vec::new();
        if let Some(diseases) = obj.get("diseases").and_then(Value::as_array) {
            for d in diseases {
                if let Some(id) = d
                    .get("term")
                    .and_then(|t| t.get("id"))
                    .and_then(Value::as_str)
                {
                    disease_ids.push(id.to_owned());
                }
            }
        }
        Ok(Self {
            subject_id,
            observed_hpo,
            excluded_hpo,
            disease_ids,
        })
    }

    /// Adds explicit HPO identifiers (e.g., from `--hpo HP:0001250,HP:0001263`).
    pub fn add_terms(&mut self, terms: impl IntoIterator<Item = impl AsRef<str>>) {
        for raw in terms {
            for part in raw.as_ref().split([',', ';', ' ', '\t', '\n']) {
                if let Some(norm) = normalize_hpo_id(part) {
                    self.observed_hpo.insert(norm);
                }
            }
        }
    }
}

/// Normalizes an HPO term identifier (`HP:0001250` or `hp_0001250`).
#[must_use]
pub fn normalize_hpo_id(raw: &str) -> Option<String> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return None;
    }
    let upper = trimmed.to_ascii_uppercase().replace('_', ":");
    if let Some(digits) = upper.strip_prefix("HP:")
        && digits.len() == 7
        && digits.bytes().all(|b| b.is_ascii_digit())
    {
        return Some(format!("HP:{digits}"));
    }
    None
}

/// Per-gene HPO match score and matched terms.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct GeneHpoMatch {
    /// Normalized Information-Content similarity score in `[0.0, 1.0]`.
    pub score: f64,
    /// Observed proband HPO terms associated with this gene.
    pub matched_terms: Vec<String>,
    /// Optional known inheritance hints for this gene (e.g. `"AD"`, `"AR"`, `"XL"`).
    pub inheritance_hints: Vec<String>,
}

/// Resnik Information-Content HPO gene prioritizer loaded from a standard `genes_to_phenotype.txt`
/// (or 2-column `GENE\tHP:xxxxxxx`) mapping table.
#[derive(Debug, Clone, Default)]
pub struct HpoPrioritizer {
    /// Uppercase gene symbol -> associated HPO terms.
    gene_terms: BTreeMap<String, BTreeSet<String>>,
    /// Uppercase gene symbol -> optional inheritance mode hints.
    gene_inheritance: BTreeMap<String, BTreeSet<String>>,
    /// HPO term -> Information Content `-ln(gene_count(term) / total_genes)`.
    term_ic: BTreeMap<String, f64>,
    /// Maximum IC (assigned to ultra-rare or single-gene HPO terms).
    max_ic: f64,
}

impl HpoPrioritizer {
    /// Parses a gene-to-HPO TSV file.
    ///
    /// Supports:
    /// * Standard HPO `genes_to_phenotype.txt` (`ncbi_gene_id\tgene_symbol\thpo_id\thpo_name...`)
    /// * Compact 2- or 3-column TSV (`gene_symbol\thpo_id[\tinheritance]`)
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if no valid `gene -> HPO` pairs were found.
    pub fn from_tsv(text: &str) -> Result<Self, CoreError> {
        let mut gene_terms: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
        let mut gene_inheritance: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
        for line in text.lines() {
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            if cols.len() < 2 {
                continue;
            }
            // Detect whether col[2] is an HPO term (standard 4+ col HPO format) or col[1] (2-col format).
            let (gene_raw, hpo_raw, inh_raw) =
                if let Some(hpo) = cols.get(2).and_then(|c| normalize_hpo_id(c)) {
                    let gene = cols.get(1).copied().unwrap_or_default();
                    let inh = cols.get(4).copied();
                    (gene, hpo, inh)
                } else if let Some(hpo) = cols.get(1).and_then(|c| normalize_hpo_id(c)) {
                    let gene = cols.first().copied().unwrap_or_default();
                    let inh = cols.get(2).copied();
                    (gene, hpo, inh)
                } else {
                    continue;
                };
            let gene = gene_raw.trim().to_ascii_uppercase();
            if gene.is_empty() || gene == "GENE_SYMBOL" || gene == "GENE" {
                continue;
            }
            gene_terms.entry(gene.clone()).or_default().insert(hpo_raw);
            if let Some(inh) = inh_raw
                .map(str::trim)
                .filter(|s| !s.is_empty() && *s != "-")
            {
                gene_inheritance
                    .entry(gene)
                    .or_default()
                    .insert(inh.to_ascii_uppercase());
            }
        }
        if gene_terms.is_empty() {
            return Err(CoreError::Codec(
                "HPO gene-to-phenotype file contained no valid GENE/HP:xxxxxxx mappings".to_owned(),
            ));
        }
        let total_genes = f64::from(u32::try_from(gene_terms.len()).unwrap_or(u32::MAX)).max(1.0);
        let mut term_counts: BTreeMap<String, u32> = BTreeMap::new();
        for terms in gene_terms.values() {
            for t in terms {
                let count = term_counts.entry(t.clone()).or_default();
                *count = count.saturating_add(1);
            }
        }
        let mut term_ic = BTreeMap::new();
        let max_ic = (total_genes + 1.0).ln().max(1.0);
        for (term, count) in term_counts {
            let ic = -((f64::from(count)) / (total_genes + 1.0)).ln();
            term_ic.insert(term, ic.max(0.1));
        }
        Ok(Self {
            gene_terms,
            gene_inheritance,
            term_ic,
            max_ic,
        })
    }

    /// Number of indexed genes.
    #[must_use]
    pub fn gene_count(&self) -> usize {
        self.gene_terms.len()
    }

    /// Information Content of `hpo_id`.
    #[must_use]
    pub fn ic_of(&self, hpo_id: &str) -> f64 {
        self.term_ic.get(hpo_id).copied().unwrap_or(self.max_ic)
    }

    /// Scores `gene_symbol` against `query` using normalized Information Content overlap,
    /// slightly penalizing genes explicitly associated with excluded phenotypes.
    #[must_use]
    pub fn score_gene(&self, gene_symbol: &str, query: &PhenopacketQuery) -> GeneHpoMatch {
        let key = gene_symbol.trim().to_ascii_uppercase();
        let inheritance_hints = self
            .gene_inheritance
            .get(&key)
            .map(|set| set.iter().cloned().collect())
            .unwrap_or_default();
        if query.observed_hpo.is_empty() {
            return GeneHpoMatch {
                score: 0.0,
                matched_terms: Vec::new(),
                inheritance_hints,
            };
        }
        let Some(terms) = self.gene_terms.get(&key) else {
            return GeneHpoMatch {
                score: 0.0,
                matched_terms: Vec::new(),
                inheritance_hints,
            };
        };
        let total_query_ic: f64 = query.observed_hpo.iter().map(|t| self.ic_of(t)).sum();
        if total_query_ic <= 0.0 {
            return GeneHpoMatch {
                score: 0.0,
                matched_terms: Vec::new(),
                inheritance_hints,
            };
        }
        let mut matched_ic = 0.0_f64;
        let mut matched_terms = Vec::new();
        for term in &query.observed_hpo {
            if terms.contains(term) {
                matched_ic += self.ic_of(term);
                matched_terms.push(term.clone());
            }
        }
        let mut excluded_penalty = 0.0_f64;
        for term in &query.excluded_hpo {
            if terms.contains(term) {
                excluded_penalty += 0.25 * self.ic_of(term);
            }
        }
        let raw_score = ((matched_ic - excluded_penalty) / total_query_ic).clamp(0.0, 1.0);
        GeneHpoMatch {
            score: raw_score,
            matched_terms,
            inheritance_hints,
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    const PHENOPACKET: &str = r#"{
        "id": "case-001",
        "subject": { "id": "PROBAND_1" },
        "phenotypicFeatures": [
            { "type": { "id": "HP:0001250", "label": "Seizure" } },
            { "type": { "id": "HP:0002376", "label": "Developmental regression" } },
            { "type": { "id": "HP:0001627", "label": "Abnormal heart morphology" }, "excluded": true }
        ],
        "diseases": [
            { "term": { "id": "OMIM:607208", "label": "Dravet syndrome" } }
        ]
    }"#;

    const HPO_GENES: &str = "\
#ncbi_gene_id\tgene_symbol\thpo_id\thpo_name
6323\tSCN1A\tHP:0001250\tSeizure
6323\tSCN1A\tHP:0002376\tDevelopmental regression
100\tGENERIC1\tHP:0001250\tSeizure
101\tGENERIC2\tHP:0001250\tSeizure
102\tCARDIAC\tHP:0001250\tSeizure
102\tCARDIAC\tHP:0001627\tAbnormal heart morphology
";

    #[test]
    fn phenopacket_and_ic_prioritization_rank_specific_gene_highest() {
        let query = PhenopacketQuery::from_phenopacket_json(PHENOPACKET).unwrap();
        assert_eq!(query.subject_id.as_deref(), Some("PROBAND_1"));
        assert_eq!(query.observed_hpo.len(), 2);
        assert!(query.excluded_hpo.contains("HP:0001627"));

        let prio = HpoPrioritizer::from_tsv(HPO_GENES).unwrap();
        let scn1a = prio.score_gene("SCN1A", &query);
        let generic = prio.score_gene("GENERIC1", &query);
        let cardiac = prio.score_gene("CARDIAC", &query);

        assert!((scn1a.score - 1.0).abs() < 1e-9);
        assert!(scn1a.score > generic.score);
        assert!(generic.score > cardiac.score);
        assert_eq!(scn1a.matched_terms.len(), 2);
    }
}
