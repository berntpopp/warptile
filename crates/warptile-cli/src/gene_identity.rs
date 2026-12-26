//! Which identifiers of an annotation mean the same gene.

use std::collections::BTreeMap;

use crate::annotation_layer::Gene;

/// For each gene the index of the gene that stands for it. An annotation with the transcripts of
/// Ensembl and `RefSeq` has two identifiers for one symbol: a number for `RefSeq`, and another one.
/// The first is taken for the second. If a symbol has several of a kind, nothing tells which belong
/// together, and all stay on their own.
pub fn representatives(genes: &[Gene]) -> Vec<u32> {
    let is_refseq = |gene: &Gene| gene.id.bytes().all(|b| b.is_ascii_digit());
    let mut of_symbol: BTreeMap<&str, [Vec<u32>; 2]> = BTreeMap::new();
    for (gene, index) in genes.iter().zip(0..) {
        if !gene.symbol.is_empty() && !gene.id.is_empty() {
            let [refseq, other] = of_symbol.entry(&gene.symbol).or_default();
            if is_refseq(gene) { refseq } else { other }.push(index);
        }
    }
    let mut pairs = BTreeMap::new();
    for [refseq, other] in of_symbol.values() {
        if let ([refseq], [other]) = (refseq.as_slice(), other.as_slice()) {
            pairs.insert(*refseq, *other);
        }
    }
    let indices = genes.iter().zip(0..).map(|(_, index)| index);
    indices
        .map(|index| pairs.get(&index).copied().unwrap_or(index))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_number_and_another_identifier_of_a_symbol_are_one_gene() {
        let genes = [
            ("PLA2G6", "8398"),
            ("PLA2G6", "ENSG00000184381"),
            // Two genes of one symbol, so that the number could mean either.
            ("TWICE", "ENSG01"),
            ("TWICE", "77"),
            ("TWICE", "ENSG02"),
            ("ALONE", "78"),
            ("OTHER", ""),
            ("OTHER", "79"),
            ("", ""),
        ];
        let genes = genes.map(|(symbol, id)| Gene {
            symbol: symbol.to_owned(),
            id: id.to_owned(),
        });
        assert_eq!(representatives(&genes), [1, 1, 2, 3, 4, 5, 6, 7, 8]);
    }
}
