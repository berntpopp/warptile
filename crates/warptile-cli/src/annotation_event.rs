//! The extent of symbolic alleles such as `<DEL>` in annotation files.

use warptile_core::ContigId;
use warptile_io::{SymbolicSvInput, symbolic_span};

/// What `INFO` says about a structural variant.
#[derive(Debug, Clone, Copy)]
pub struct Event<'a> {
    end: Option<u32>,
    length: Option<i32>,
    kind: Option<&'a str>,
}

impl<'a> Event<'a> {
    /// Reads the fields for the alternate allele `nth` of a record.
    pub fn of(value_of: &impl Fn(&str) -> Option<&'a str>, nth: usize) -> Self {
        let lengths: Vec<&str> = value_of("SVLEN").unwrap_or("").split(',').collect();
        let length = lengths.get(if lengths.len() == 1 { 0 } else { nth });
        Self {
            end: value_of("END").and_then(|text| text.parse().ok()),
            length: length.and_then(|text| text.parse().ok()),
            kind: value_of("SVTYPE"),
        }
    }

    /// The length of an insertion, which its end does not tell.
    pub fn insertion_length(self, alt: &str) -> Option<i32> {
        self.length.filter(|_| alt.starts_with("<INS"))
    }

    /// The reference bases that the allele spans, as an import of genotypes counts them.
    pub fn span(self, contig: ContigId, pos_0based: u32, ref_bases: &[u8], alt: &str) -> u32 {
        symbolic_span(&SymbolicSvInput {
            contig,
            pos_0based,
            ref_bases,
            alt_str: alt,
            info_end: self.end,
            info_svlen: self.length,
            info_svtype: self.kind,
            info_svclaim: None,
        })
    }
}
