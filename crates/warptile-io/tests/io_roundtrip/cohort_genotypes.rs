//! `CohortVcfWriter` text for hand-made genotype cells.

use warptile_catalog::GenotypeCell;
use warptile_core::{
    AllelePayload, AlleleUid, ContigId, CoordSystemDigest, LocusAnchor, SexKaryotype, VariantClass,
};
use warptile_io::{
    CohortSample, CohortVariantSite, CohortVcfFormat, CohortVcfOptions, CohortVcfWriter,
    ContigRegistry,
};

fn site(contig: ContigId, pos_0based: u32, reference: &[u8], alt: &[u8]) -> CohortVariantSite {
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len: u32::try_from(reference.len()).unwrap(),
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: reference.to_vec(),
        alt_bases: alt.to_vec(),
    };
    CohortVariantSite {
        contig,
        pos_0based,
        ref_bases: reference.to_vec(),
        alt_bases: alt.to_vec(),
        allele_uid: AlleleUid::compute(
            CoordSystemDigest::from_descriptor("GRCh38"),
            &anchor,
            &payload,
        ),
        variant_class: VariantClass::Snv,
        record_id: None,
    }
}

/// `(called copies, * copies, copies of the allele)`.
fn cells(calls: &[(u8, u8, u8)]) -> Vec<GenotypeCell> {
    calls
        .iter()
        .map(|&(ploidy, star, dosage)| GenotypeCell {
            ploidy,
            star,
            dosage,
            gq: if dosage > 0 { 50 } else { 0 },
            pass: dosage > 0,
            ..GenotypeCell::default()
        })
        .collect()
}

#[test]
fn text_rows_match_the_cells() {
    let contigs = ContigRegistry::grch38_default();
    let (chr1, chr_x) = (ContigId(1), contigs.id_of("chrX").unwrap());
    let sites = [
        site(chr1, 99, b"A", b"G"),
        site(chr1, 99, b"A", b"T"),
        site(chr_x, 49_999_999, b"C", b"T"),
    ];
    // Samples: female, male, unknown.
    let rows = [
        // 1/2, 1/*, ./1
        cells(&[(2, 0, 1), (2, 1, 1), (1, 0, 1)]),
        cells(&[(2, 0, 1), (2, 1, 0), (1, 0, 0)]),
        // 0/1, 1 (haploid), missing
        cells(&[(2, 0, 1), (1, 0, 1), (0, 0, 0)]),
    ];
    let samples = [SexKaryotype::XX, SexKaryotype::XY, SexKaryotype::Unknown]
        .into_iter()
        .zip(["f", "m", "u"])
        .map(|(karyotype, name)| CohortSample {
            name: name.to_owned(),
            karyotype,
        })
        .collect();
    let options = CohortVcfOptions {
        format: CohortVcfFormat::Vcf,
        genotypes: true,
        quality: true,
    };
    let mut writer =
        CohortVcfWriter::create(Vec::new(), &contigs, &sites, samples, options).unwrap();
    writer.write_sites(&sites, &rows).unwrap();
    let (bytes, records) = writer.finish().unwrap();
    assert_eq!(records, 2);
    let text = String::from_utf8(bytes).unwrap();
    let lines: Vec<Vec<&str>> = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    let gts = |line: &[&str]| -> Vec<String> {
        line[9..]
            .iter()
            .map(|s| s.split(':').next().unwrap().to_owned())
            .collect()
    };
    assert_eq!(&lines[0][..5], ["chr1", "100", ".", "A", "G,T,*"]);
    assert_eq!(gts(&lines[0]), ["1/2", "1/3", "./1"]);
    // Called copies 2 + 2 + 1; one of them is `*`.
    for field in ["AC=3,1,1", "AN=5", "AN_NON_STAR=4", "STAR_AC=1"] {
        assert!(
            lines[0][7].split(';').any(|kv| kv == field),
            "{field}: {}",
            lines[0][7]
        );
    }
    assert_eq!(&lines[1][..5], ["chrX", "50000000", ".", "C", "T"]);
    assert_eq!(gts(&lines[1]), ["0/1", "1", "./."]);
    assert!(lines[1][7].contains("AN=3"));
}
