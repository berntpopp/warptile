//! `CohortVcfWriter` text for hand-made genotype cells.

use std::io::Read as _;

use warptile_catalog::{CellPhase, GenotypeCell};
use warptile_core::{
    AllelePayload, AlleleUid, ContigId, CoordSystemDigest, LocusAnchor, OneCopy, ParIntervals,
    SexKaryotype, VariantClass,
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
        svlen: None,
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
            gq: if dosage > 0 { Some(50) } else { None },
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
        split_alleles: false,
        quality: true,
        contig_lengths: true,
    };
    let mut writer = CohortVcfWriter::create(
        Vec::new(),
        &contigs,
        &sites,
        samples,
        options,
        ParIntervals::grch38(),
    )
    .unwrap();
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

/// Codes `htslib` 1.25 writes for the same text: bit 0 of the first allele is set where the whole
/// genotype is phased and in haploid calls, and `0x81` ends a shorter genotype.
#[test]
fn bcf_marks_the_first_allele_as_phased_like_htslib() {
    let contigs = ContigRegistry::grch38_default();
    let sites = [site(ContigId(1), 99, b"A", b"C")];
    let cell = |ploidy, dosage, phase| GenotypeCell {
        ploidy,
        dosage,
        phase,
        ..GenotypeCell::default()
    };
    let plain = CellPhase::default;
    // 1, ./., .|., 0/1, 1|1, ./1
    let row = vec![
        cell(1, 1, plain().with_one_copy(OneCopy::Haploid)),
        cell(0, 0, plain()),
        cell(0, 0, plain().with_phased(true)),
        cell(2, 1, plain()),
        cell(2, 2, plain().with_phased(true)),
        cell(1, 1, plain().with_one_copy(OneCopy::Half)),
    ];
    let samples = (0..row.len()).map(|i| CohortSample {
        name: format!("s{i}"),
        karyotype: SexKaryotype::Unknown,
    });
    let options = CohortVcfOptions {
        format: CohortVcfFormat::Bcf,
        genotypes: true,
        split_alleles: false,
        quality: false,
        contig_lengths: true,
    };
    let par = ParIntervals::grch38();
    let mut writer = CohortVcfWriter::create(
        Vec::new(),
        &contigs,
        &sites,
        samples.collect(),
        options,
        par,
    )
    .unwrap();
    writer.write_sites(&sites, &[row]).unwrap();
    let (bytes, _) = writer.finish().unwrap();
    let mut raw = Vec::new();
    noodles::bgzf::io::Reader::new(&bytes[..])
        .read_to_end(&mut raw)
        .unwrap();
    let codes = [5, 0x81, 0, 0, 1, 1, 2, 4, 5, 5, 0, 4];
    assert!(raw.ends_with(&codes), "{:x?}", &raw[raw.len() - 16..]);
}

/// An export of `sites` without genotypes of one sample, decompressed.
fn without_calls(
    sites: &[CohortVariantSite],
    format: CohortVcfFormat,
    par: ParIntervals,
) -> Vec<u8> {
    let contigs = ContigRegistry::grch38_default();
    let sample = CohortSample {
        name: "s".to_owned(),
        karyotype: SexKaryotype::Unknown,
    };
    let options = CohortVcfOptions {
        format,
        genotypes: true,
        split_alleles: false,
        quality: false,
        contig_lengths: true,
    };
    let samples = vec![sample];
    let writer = CohortVcfWriter::create(Vec::new(), &contigs, sites, samples, options, par);
    let mut writer = writer.unwrap();
    let rows = vec![cells(&[(0, 0, 0)]); sites.len()];
    writer.write_sites(sites, &rows).unwrap();
    let (bytes, _) = writer.finish().unwrap();
    if format == CohortVcfFormat::Vcf {
        return bytes;
    }
    let mut raw = Vec::new();
    let mut reader = noodles::bgzf::io::Reader::new(&bytes[..]);
    reader.read_to_end(&mut raw).unwrap();
    raw
}

#[test]
fn the_header_has_the_contig_lengths_of_a_known_assembly() {
    let header = |sites: &[CohortVariantSite], par| {
        let text = without_calls(sites, CohortVcfFormat::Vcf, par);
        let text = String::from_utf8(text).unwrap();
        let lines = text.lines().filter_map(|l| l.strip_prefix("##contig="));
        lines.collect::<Vec<_>>().join(" ")
    };
    let sites = [1, 25].map(|contig| site(ContigId(contig), 99, b"A", b"C"));
    for (par, expected) in [
        (
            ParIntervals::grch38(),
            "<ID=chr1,length=248956422> <ID=chrM,length=16569>",
        ),
        // `chrM` of hg19 and b37 differ.
        (
            ParIntervals::grch37(),
            "<ID=chr1,length=249250621> <ID=chrM>",
        ),
        (
            ParIntervals::t2t_chm13v2(),
            "<ID=chr1,length=248387328> <ID=chrM,length=16569>",
        ),
        (ParIntervals::default(), "<ID=chr1> <ID=chrM>"),
    ] {
        assert_eq!(header(&sites, par), expected);
    }
    // No site may lie beyond the length.
    for (pos, expected) in [
        (248_956_421, "<ID=chr1,length=248956422>"),
        (248_956_422, "<ID=chr1>"),
    ] {
        let sites = [site(ContigId(1), pos, b"A", b"C")];
        assert_eq!(header(&sites, ParIntervals::grch38()), expected);
    }
}

#[test]
fn a_site_without_calls_has_no_frequency() {
    let sites = [site(ContigId(1), 99, b"A", b"C")];
    let export = |format| without_calls(&sites, format, ParIntervals::grch38());
    let text = String::from_utf8(export(CohortVcfFormat::Vcf)).unwrap();
    assert!(
        text.contains("\tAC=0;AN=0;AN_NON_STAR=0;STAR_AC=0;HOM_ALT=0;AF=.\t"),
        "{text}"
    );
    // One float with the code of a missing value.
    let missing = [0x15, 0x01, 0x00, 0x80, 0x7f];
    let raw = export(CohortVcfFormat::Bcf);
    assert!(raw.windows(missing.len()).any(|w| w == missing), "{raw:x?}");
}
