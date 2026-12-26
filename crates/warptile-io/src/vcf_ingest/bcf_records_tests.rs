#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use super::*;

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
    let mut shared = Vec::new();
    shared.extend(0_i32.to_le_bytes());
    shared.extend(9_i32.to_le_bytes());
    shared.extend(1_i32.to_le_bytes());
    shared.extend(0x7f80_0001_u32.to_le_bytes());
    let info = u32::try_from(r.below(2)).unwrap();
    shared.extend(((2 << 16) | info).to_le_bytes());
    let mut samples = Vec::new();
    let mut fields = 0_u32;
    for key in [2, 3, 4, 5, 6, 7, 8] {
        if r.below(3) > 0 {
            random_field(key, r, &mut samples);
            fields += 1;
        }
    }
    shared.extend(((fields << 24) | 3).to_le_bytes());
    // No identifier, A>C, PASS.
    shared.extend([0x07, 0x17, b'A', 0x17, b'C', 0x11, 0x00]);
    if info == 1 {
        shared.extend([0x11, 0x01, 0x11, 0x05]);
    }
    if r.below(50) == 0 {
        samples.pop();
    }
    let mut out = Vec::new();
    for part in [&shared, &samples] {
        out.extend(u32::try_from(part.len()).unwrap().to_le_bytes());
    }
    out.extend(shared);
    out.extend(samples);
    out
}

#[test]
fn direct_text_equals_that_of_the_general_decoder() {
    let header = header();
    let mut r = Random(0x9e37_79b9_7f4a_7c15);
    let (mut direct, mut valid, mut failed, mut short) = (0, 0, 0, 0);
    for _ in 0..20_000 {
        let bytes = random_record(&mut r);
        let mut expected = String::new();
        let general = write_general(&bytes, &header, &mut expected);
        let split = 8 + usize::try_from(word(&bytes, 0).unwrap()).unwrap();
        let counts = word(&bytes, COUNTS_AT).unwrap();
        let is_direct = push_samples(&bytes[split..], counts, &header, false, &mut String::new());
        direct += usize::from(is_direct.is_some());
        let mut line = String::new();
        match (write_line(&bytes, &header, false, &mut line), general) {
            (Ok(false), Ok(())) => {
                valid += 1;
                assert_eq!(line, expected);
                let mut line = String::new();
                if write_line(&bytes, &header, true, &mut line).unwrap() {
                    short += 1;
                    assert_eq!(line, genotypes_of(&expected));
                } else {
                    assert_eq!(line, expected);
                }
            }
            (Err(a), Err(b)) => {
                failed += 1;
                assert!(is_direct.is_none(), "{b}");
                assert_eq!(a.to_string(), b.to_string());
            }
            (a, b) => panic!("{a:?} {b:?}"),
        }
    }
    assert!(
        direct > 3_000 && valid > direct && failed > 100 && short > 500,
        "{direct} {valid} {failed} {short}"
    );
}

/// `line` with cells that end after the first field.
fn genotypes_of(line: &str) -> String {
    let columns = line.split('\t').enumerate();
    let columns = columns.map(|(at, column)| match at {
        0..9 => column,
        _ => column.split(':').next().unwrap(),
    });
    columns.collect::<Vec<_>>().join("\t")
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
    for genotypes_only in [false, true] {
        let mut records = BcfRecords::new(Box::new(file.as_slice()));
        records.genotypes_only = genotypes_only.then(|| Arc::new(header.clone()));
        let (mut line, mut full) = (String::new(), None);
        let mut short = 0;
        for expected in &expected {
            assert!(records.next_line(&header, &mut line, &mut full).unwrap());
            if let Some(full) = &full {
                short += 1;
                assert_eq!(line, genotypes_of(expected));
                assert_eq!(full.samples().unwrap(), expected.splitn(10, '\t').nth(9));
            } else {
                assert_eq!(&line, expected);
            }
        }
        assert_eq!(short > 200, genotypes_only);
        let err = records.next_line(&header, &mut line, &mut full);
        let err = err.unwrap_err();
        assert!(err.to_string().contains("truncated"), "{err}");
    }
}
