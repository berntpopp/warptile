//! Indexes that `CohortVcfWriter` makes while it writes, read with `noodles`.

use std::io::{BufRead as _, Cursor, Read as _};

use noodles::core::Position;
use noodles::csi::BinningIndex;
use noodles::{bgzf, csi, tabix};
use warptile_core::{
    AllelePayload, AlleleUid, ContigId, CoordSystemDigest, LocusAnchor, ParIntervals, VariantClass,
};
use warptile_io::{
    CohortVariantSite, CohortVcfFormat, CohortVcfOptions, CohortVcfWriter, ContigRegistry,
    FileIndex,
};

fn site(contig: u16, pos_0based: u32, ref_len: u32) -> CohortVariantSite {
    let anchor = LocusAnchor::Linear {
        contig: ContigId(contig),
        pos_0based,
        ref_len,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"<DEL>".to_vec(),
    };
    let coordinates = CoordSystemDigest::from_descriptor("GRCh38");
    CohortVariantSite {
        contig: ContigId(contig),
        pos_0based,
        ref_bases: b"A".to_vec(),
        alt_bases: if ref_len == 1 { &b"G"[..] } else { b"<DEL>" }.to_vec(),
        allele_uid: AlleleUid::compute(coordinates, &anchor, &payload),
        variant_class: VariantClass::Snv,
        record_id: None,
        svlen: None,
    }
}

fn export(sites: &[CohortVariantSite], format: CohortVcfFormat) -> (Vec<u8>, Option<FileIndex>) {
    let options = CohortVcfOptions {
        format,
        genotypes: true,
        split_alleles: false,
        quality: false,
        contig_lengths: true,
    };
    let contigs = ContigRegistry::grch38_default();
    let par = ParIntervals::grch38();
    let out = CohortVcfWriter::create(Vec::new(), &contigs, sites, Vec::new(), options, par);
    let mut out = out.unwrap().with_index(sites);
    for part in warptile_io::site_batches(sites, 500) {
        out.write_sites(part, &vec![Vec::new(); part.len()])
            .unwrap();
    }
    let (bytes, _, index) = out.finish_with_index().unwrap();
    (bytes, index)
}

/// Starts of the records that `index` leads to for the 0-based `pos` of its contig `id`.
fn found(bytes: &[u8], index: &dyn BinningIndex, id: usize, pos: u32, is_bcf: bool) -> Vec<u32> {
    let at = Position::try_from(usize::try_from(pos).unwrap() + 1).unwrap();
    let mut reader = bgzf::io::Reader::new(Cursor::new(bytes));
    let mut out = Vec::new();
    for chunk in index.query(id, (at..=at).into()).unwrap() {
        reader.seek(chunk.start()).unwrap();
        while reader.virtual_position() < chunk.end() {
            if is_bcf {
                let mut head = [0; 16];
                reader.read_exact(&mut head).unwrap();
                let word = |i: usize| u32::from_le_bytes(head[i..i + 4].try_into().unwrap());
                out.push(word(12));
                let mut rest = vec![0; (word(0) + word(4) - 8) as usize];
                reader.read_exact(&mut rest).unwrap();
            } else {
                let mut line = String::new();
                reader.read_line(&mut line).unwrap();
                let pos = line.split('\t').nth(1).unwrap();
                out.push(pos.parse::<u32>().unwrap() - 1);
            }
        }
    }
    out
}

/// Asks the index of a `.vcf.gz` and a `.bcf` for positions, and compares with all of `sites`.
fn check(sites: &[CohortVariantSite], extensions: [&str; 2]) {
    for (format, extension) in [CohortVcfFormat::VcfGz, CohortVcfFormat::Bcf]
        .into_iter()
        .zip(extensions)
    {
        let (bytes, index) = export(sites, format);
        let file = index.unwrap();
        assert_eq!(file.extension, extension);
        let index: Box<dyn BinningIndex> = if extension == "tbi" {
            Box::new(
                tabix::io::Reader::new(&file.bytes[..])
                    .read_index()
                    .unwrap(),
            )
        } else {
            Box::new(csi::io::Reader::new(&file.bytes[..]).read_index().unwrap())
        };
        let is_bcf = format == CohortVcfFormat::Bcf;
        let mut read = 0;
        let positions = sites.iter().step_by(97).chain(sites.last());
        for (contig, pos) in positions.map(|s| (s.contig, s.pos_0based)) {
            let id = usize::from(contig != sites[0].contig);
            let found = found(&bytes, &*index, id, pos, is_bcf);
            read += found.len();
            for site in sites.iter().filter(|s| s.contig == contig) {
                let end = warptile_catalog::allele_linear_locus(&site.allele_uid).unwrap();
                if site.pos_0based <= pos && pos < site.pos_0based + end.2 {
                    let times = found.iter().filter(|&&p| p == site.pos_0based).count();
                    assert_eq!(times, 1, "{extension}: {} at {pos}", site.pos_0based);
                }
            }
        }
        // Far less than everything for each of the positions.
        assert!(read < sites.len() * 40, "{read}");
        let counts = index.reference_sequences();
        let counts: Vec<u64> = counts
            .map(|s| s.metadata().unwrap().mapped_record_count())
            .collect();
        let of = |contig| sites.iter().filter(|s| s.contig == contig).count() as u64;
        let contigs = [sites[0].contig, sites.last().unwrap().contig];
        assert_eq!(counts, contigs.map(of), "{extension}");
    }
}

/// Every 100th site is a deletion over many bins.
fn sites(offset: u32) -> Vec<CohortVariantSite> {
    let len = |i: u32| if i % 100 == 3 { 300_000 } else { 1 };
    let first = (0..5000_u32).map(|i| site(2, offset + i * 700, len(i)));
    first
        .chain((0..3000_u32).map(|i| site(5, 40 + i * 900, len(i))))
        .collect()
}

#[test]
fn the_index_finds_every_record_that_overlaps_a_position() {
    check(&sites(1000), ["tbi", "csi"]);
}

/// `.tbi` ends at 2^29.
#[test]
fn long_contigs_get_a_csi() {
    check(&sites((1 << 29) - 1_000_000), ["csi", "csi"]);
    let last = |end| export(&[site(1, end - 1, 1)], CohortVcfFormat::VcfGz).1;
    assert_eq!(last(1 << 29).unwrap().extension, "tbi");
    assert_eq!(last((1 << 29) + 1).unwrap().extension, "csi");
    assert_eq!(last(u32::MAX).unwrap().extension, "csi");
}

#[test]
fn unsorted_records_and_plain_text_get_no_index() {
    let mut sites = sites(1000);
    assert!(export(&sites, CohortVcfFormat::Vcf).1.is_none());
    sites.swap(10, 11);
    assert!(export(&sites, CohortVcfFormat::Bcf).1.is_none());
    sites.swap(10, 11);
    sites.push(site(2, 9_000_000, 1));
    assert!(export(&sites, CohortVcfFormat::VcfGz).1.is_none());
    let (bytes, index) = export(&[], CohortVcfFormat::VcfGz);
    assert!(!bytes.is_empty() && index.is_some());
}
