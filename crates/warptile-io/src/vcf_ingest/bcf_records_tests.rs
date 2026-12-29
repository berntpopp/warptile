#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use warptile_core::StorageProfile;

use super::*;
use crate::vcf_ingest::VcfIngestOptions;
use crate::vcf_ingest::bulk_parse::HeaderInfo;
use crate::vcf_ingest::cells::Samples;
use crate::vcf_ingest::format_fields::FormatLayout;
use crate::vcf_ingest::genotype::ListedGts;
use crate::vcf_ingest::notes::IngestNotes;
use crate::vcf_ingest::text_cells::{TextColumns, list_genotypes};

const HEADER: &str = "##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description=\"\">
##contig=<ID=chr1,length=1000>
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"\">
##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"\">
##FORMAT=<ID=PID,Number=1,Type=String,Description=\"\">
##FORMAT=<ID=FT,Number=.,Type=String,Description=\"\">
##FORMAT=<ID=CH,Number=1,Type=Character,Description=\"\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
";

pub(in crate::vcf_ingest) fn header() -> vcf::Header {
    let mut header: vcf::Header = HEADER.parse().unwrap();
    *header.string_maps_mut() = vcf::header::StringMaps::try_from(&header).unwrap();
    header
}

/// Small generator of pseudorandom numbers.
struct Random(u64);

impl Random {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        usize::try_from(self.0 % u64::try_from(n).unwrap()).unwrap()
    }

    fn pick<T: Copy>(&mut self, items: &[T]) -> T {
        items[self.below(items.len())]
    }
}

/// A field with random values, most of them valid.
fn random_field(key: u8, r: &mut Random, out: &mut Vec<u8>) {
    out.extend([0x11, key]);
    let count = 1 + r.below(3);
    let descriptor = |kind: u8| (u8::try_from(count).unwrap() << 4) | kind;
    let strange = r.below(60) == 0;
    match key {
        // GT, whose code is that of its place among the strings of the header.
        2 => {
            out.push(descriptor(1));
            for _ in 0..3 * count {
                let code = r.pick(&[0, 1, 2, 3, 4, 5, 6, 0x81, 0x7f]);
                out.push(if strange {
                    r.pick(&[0x80, 0x83, 0x90])
                } else {
                    code
                });
            }
        }
        3 | 4 => {
            let width = r.pick(&[1, 2, 4]);
            out.push(descriptor([0, 1, 2, 0, 3][width]));
            for at in 0..3 * count {
                let first = at % count == 0;
                let low = [0, -128, -32_768, 0, i32::MIN][width];
                let value = match r.below(8) {
                    0 => low,
                    1 if !first || strange => low + 1,
                    2 if strange => low + 5,
                    3 => low + 8,
                    4 => -(low + 1),
                    5 => 0,
                    _ => i32::try_from(r.below(120)).unwrap(),
                };
                out.extend(&value.to_le_bytes()[..width]);
            }
        }
        5 => {
            out.push(descriptor(5));
            for at in 0..3 * count {
                let first = at % count == 0;
                let bits = match r.below(6) {
                    0 => 0x7f80_0001,
                    1 if !first || strange => 0x7f80_0002,
                    2 if strange => 0x7f80_0004,
                    3 => f32::INFINITY.to_bits(),
                    _ => r.pick(&[0.5_f32, 1e-9, 0.333_333_34, 1e10, -2.0]).to_bits(),
                };
                out.extend(bits.to_le_bytes());
            }
        }
        _ => {
            let texts: &[&str] = if strange {
                &["", "a:b", "a,", "\u{e4}", "%3A", "a\tb"]
            } else {
                &[".", "7", "x", "10_A_G", "a,b", "PASS", ".,b", "a b"]
            };
            out.push(0x77);
            for _ in 0..3 {
                let mut text = r.pick(texts).as_bytes().to_vec();
                text.resize(7, 0);
                out.extend(text);
            }
        }
    }
}

fn random_record(r: &mut Random) -> Vec<u8> {
    let info = u32::try_from(r.below(2)).unwrap();
    let mut samples = Vec::new();
    let mut fields = 0_u32;
    for key in [2, 3, 4, 5, 6, 7, 8] {
        if r.below(3) > 0 {
            random_field(key, r, &mut samples);
            fields += 1;
        }
    }
    if r.below(50) == 0 {
        samples.pop();
    }
    record_with(&samples, fields, info)
}

/// A record of three samples with the `fields` fields `samples`, and `info` fields for the site.
fn record_with(samples: &[u8], fields: u32, info: u32) -> Vec<u8> {
    let mut shared = Vec::new();
    shared.extend(0_i32.to_le_bytes());
    shared.extend(9_i32.to_le_bytes());
    shared.extend(1_i32.to_le_bytes());
    shared.extend(0x7f80_0001_u32.to_le_bytes());
    shared.extend(((2 << 16) | info).to_le_bytes());
    shared.extend(((fields << 24) | 3).to_le_bytes());
    // No identifier, A>C, PASS.
    shared.extend([0x07, 0x17, b'A', 0x17, b'C', 0x11, 0x00]);
    if info == 1 {
        shared.extend([0x11, 0x01, 0x11, 0x05]);
    }
    let mut out = Vec::new();
    for part in [shared.as_slice(), samples] {
        out.extend(u32::try_from(part.len()).unwrap().to_le_bytes());
    }
    out.extend(shared);
    out.extend(samples);
    out
}

/// Compares the samples of a record, of which `line` is the text, with those of the text.
fn assert_same_samples(columns: &BcfColumns, line: &str, header: &vcf::Header) {
    let info = HeaderInfo::new(header);
    let cols: Vec<&str> = line.splitn(10, '\t').collect();
    for profile in [StorageProfile::ClinicalDual, StorageProfile::LocusGt] {
        for strip_cohort_info in [false, true] {
            let options = VcfIngestOptions {
                storage_profile: profile,
                strip_cohort_info,
                ..VcfIngestOptions::default()
            };
            let format = FormatLayout::parse(cols[8], &options, &info).unwrap();
            for (alleles, depth) in [(2, None), (3, Some(5))] {
                let of_text = TextColumns::read(cols[9], &format, (3, alleles), depth, 1).unwrap();
                let of_record = columns.read(&format, alleles, depth, 1);
                for sample in 0..4 {
                    let cell = of_text.cell(sample);
                    assert_eq!(of_record.cell(sample), cell, "{line}");
                    let genotype = of_text.genotype(sample, &format);
                    assert_eq!(of_record.genotype(sample, &format), genotype, "{line}");
                    for field in (0..=format.roles.len()).filter(|at| format.gt != Some(*at)) {
                        let number = of_text.number(sample, field);
                        assert_eq!(of_record.number(sample, field), number, "{line} {field}");
                    }
                    if cell.is_some() {
                        let fields = |samples: &Samples<'_>| {
                            let notes = IngestNotes::default();
                            let fields = samples.fields(sample, &format, &notes);
                            (format!("{fields:?}"), notes.capped_gq())
                        };
                        assert_eq!(fields(&of_record), fields(&of_text), "{line}");
                    }
                }
            }
            if format.gt == Some(0) {
                for max_allele in [0, 1, 70] {
                    let list = list_genotypes(cols[9], 3, max_allele);
                    let of_record = columns.list_genotypes(3, max_allele);
                    let of_record = of_record.map(ListedGts::without_planes);
                    assert_eq!(of_record, list, "{line}");
                    assert_eq!(columns.list_genotypes(2, max_allele), None);
                }
            }
        }
    }
}

#[test]
fn samples_of_records_equal_those_of_their_text() {
    let header = header();
    let mut r = Random(0x9e37_79b9_7f4a_7c15);
    let (mut direct, mut valid, mut failed) = (0, 0, 0);
    for _ in 0..20_000 {
        let bytes = random_record(&mut r);
        let mut expected = String::new();
        let general = write_general(&bytes, &header, &mut expected);
        let mut line = String::new();
        match (convert(bytes, &header, &mut line), general) {
            (Ok(Some(columns)), Ok(())) => {
                direct += 1;
                let (site, _) = expected
                    .match_indices('\t')
                    .nth(8)
                    .map(|m| expected.split_at(m.0))
                    .unwrap();
                assert_eq!(line, site);
                assert_same_samples(&columns, &expected, &header);
            }
            (Ok(None), Ok(())) => {
                valid += 1;
                assert_eq!(line, expected);
            }
            (Err(a), Err(b)) => {
                failed += 1;
                assert_eq!(a.to_string(), b.to_string());
            }
            (a, b) => panic!("{:?} {b:?}", a.map(|_| ())),
        }
    }
    assert!(
        direct > 3_000 && valid > 1_000 && failed > 100,
        "{direct} {valid} {failed}"
    );
}

/// Every genotype of two codes says the same as its text, among others and alone.
#[test]
fn all_pairs_of_genotype_codes() {
    let header = header();
    let mut listed = 0;
    for a in 0..=u8::MAX {
        for b in 0..=u8::MAX {
            let seed = usize::from(a) * 7 + usize::from(b);
            let others = [[2, 3], [3, 3], [2, 2], [4, 3], [0, 0], [2, 0x81]];
            let mut codes = [0, 1, 2].map(|n| others[(n * n + seed) % (1 + seed % 6)]);
            codes[seed % 3] = [a, b];
            let mut samples = vec![0x11, 2, 0x21];
            samples.extend(codes.as_flattened());
            let bytes = record_with(&samples, 1, 0);
            let mut text = String::new();
            let general = write_general(&bytes, &header, &mut text);
            if let Some(columns) = convert(bytes, &header, &mut String::new()).unwrap_or(None) {
                general.unwrap();
                listed += 1;
                assert_same_samples(&columns, &text, &header);
            }
        }
    }
    assert!(listed > 10_000, "{listed}");
}

#[test]
fn broken_records_do_not_panic() {
    let header = header();
    let mut r = Random(0x51_7cc1_b727_2202);
    let mut refused = 0;
    for _ in 0..40_000 {
        let mut bytes = random_record(&mut r);
        for _ in 0..=r.below(3) {
            // Not the lengths, which are those of the parts read, nor the number of samples.
            let at = 8 + r.below(bytes.len() - 8);
            let of_samples = COUNTS_AT..COUNTS_AT + 3;
            if !of_samples.contains(&at) {
                let any = u8::try_from(r.below(256)).unwrap();
                bytes[at] = r.pick(&[0, 1, 3, 0x10, 0x11, 0x20, 0x71, 0x80, 0x81, 0xff, any]);
            }
        }
        let is_read = convert(bytes, &header, &mut String::new());
        refused += usize::from(is_read.is_err());
    }
    assert!(refused > 5_000, "{refused}");
}

#[test]
fn records_keep_their_order_and_errors_come_in_place() {
    let header = header();
    let mut file = Vec::new();
    let mut expected = Vec::new();
    let mut r = Random(7);
    for _ in 0..8_000 {
        let bytes = random_record(&mut r);
        let mut line = String::new();
        if write_general(&bytes, &header, &mut line).is_ok() {
            file.extend(bytes);
            expected.push(line);
        }
    }
    file.extend([1, 0, 0]);
    assert!(expected.len() > 2_000);
    let (places, used) = split_records(&file, true).map_err(|e| e.1).unwrap();
    assert_eq!((places.len(), used), (expected.len(), file.len() - 3));
    let mut direct = 0;
    for (place, expected) in places.into_iter().zip(&expected) {
        let (line, columns) = line_of_record(&file[place], None, &header).unwrap();
        if let Some(columns) = &columns {
            direct += 1;
            assert!(expected.starts_with(&format!("{line}\t")));
            assert_same_samples(columns, expected, &header);
        } else {
            assert_eq!(&line, expected);
        }
    }
    assert!(direct > 500, "{direct}");
    let (count, err) = split_records(&file, false).unwrap_err();
    assert_eq!(count, u64::try_from(expected.len()).unwrap());
    assert!(err.to_string().contains("truncated"), "{err}");
}
