//! Text `VCF` and binary `BCFv2.2` encodings of cohort records.

use std::fmt::Write as _;

use warptile_core::CoreError;

use super::cohort::{
    ALLELE_END, ALLELE_MISSING, Calls, CohortSample, CohortVcfOptions, Counts, Record,
};

/// `FILTER` of a record with at least one carrier whose source call failed a filter. The store
/// keeps one pass bit per call, not the filter name.
const NONPASS: &str = "WARP_NONPASS";

/// Header dictionary in `BCF` index order; [`header_text`] declares the IDs in this order.
#[derive(Clone, Copy)]
enum Key {
    Pass = 0,
    NonPass,
    Ac,
    An,
    AnNonStar,
    StarAc,
    HomAlt,
    Af,
    End,
    Gt,
    Gq,
}

const INFO_LINES: &str = "\
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in called genotypes\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Called alleles, including spanning deletions\">
##INFO=<ID=AN_NON_STAR,Number=1,Type=Integer,Description=\"Called alleles, excluding spanning deletions\">
##INFO=<ID=STAR_AC,Number=1,Type=Integer,Description=\"Spanning deletion (*) allele count\">
##INFO=<ID=HOM_ALT,Number=A,Type=Integer,Description=\"Subjects with two copies of the allele\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency (AC / AN)\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of a symbolic allele\">
";

pub(super) fn header_text<'a>(
    contigs: impl Iterator<Item = &'a str>,
    samples: &[CohortSample],
    options: CohortVcfOptions,
) -> String {
    let mut out = String::from(
        "##fileformat=VCFv4.5\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
    );
    let _ = writeln!(
        out,
        "##FILTER=<ID={NONPASS},Description=\"At least one carrier call did not pass its source \
         filters\">\n##source=warptile"
    );
    for name in contigs {
        let _ = writeln!(out, "##contig=<ID={name}>");
    }
    out.push_str(INFO_LINES);
    if options.genotypes {
        out.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
        if options.quality {
            out.push_str(
                "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality of \
                 carriers\">\n",
            );
        }
    }
    out.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
    if options.genotypes {
        out.push_str("\tFORMAT");
        for sample in samples {
            out.push('\t');
            out.push_str(&sample.name);
        }
    }
    out.push('\n');
    out
}

fn to_f64(v: u64) -> f64 {
    let hi = u32::try_from(v >> 32).unwrap_or(0);
    let lo = u32::try_from(v & u64::from(u32::MAX)).unwrap_or(0);
    f64::from(hi) * 4_294_967_296.0 + f64::from(lo)
}

fn frequencies(counts: &Counts) -> Vec<f32> {
    let an = to_f64(counts.an);
    counts
        .alts
        .iter()
        .map(|&(ac, _)| {
            if counts.an == 0 {
                0.0
            } else {
                crate::vcf_tags::f64_to_f32(to_f64(ac) / an)
            }
        })
        .collect()
}

fn join(values: impl Iterator<Item = String>) -> String {
    values.collect::<Vec<_>>().join(",")
}

fn text(bytes: &[u8]) -> Result<&str, CoreError> {
    std::str::from_utf8(bytes).map_err(|e| CoreError::Codec(format!("cohort allele UTF-8: {e}")))
}

pub(super) fn encode_text(record: &Record<'_>) -> Result<Vec<u8>, CoreError> {
    let counts = &record.counts;
    let mut line = String::new();
    let alts: Vec<&str> = record
        .alts
        .iter()
        .map(|a| text(a))
        .collect::<Result<_, _>>()?;
    let _ = write!(
        line,
        "{}\t{}\t{}\t{}\t{}\t.\t{}\tAC={};AN={};AN_NON_STAR={};STAR_AC={};HOM_ALT={};AF={}",
        record.contig,
        u64::from(record.pos_0based).saturating_add(1),
        record.id.unwrap_or("."),
        text(record.ref_bases)?,
        alts.join(","),
        match counts.pass {
            Some(true) => "PASS",
            Some(false) => NONPASS,
            None => ".",
        },
        join(counts.alts.iter().map(|(ac, _)| ac.to_string())),
        counts.an,
        counts.an.saturating_sub(counts.star),
        counts.star,
        join(counts.alts.iter().map(|(_, hom)| hom.to_string())),
        join(frequencies(counts).iter().map(ToString::to_string)),
    );
    if let Some(end) = record.end {
        let _ = write!(line, ";END={end}");
    }
    let mut out = line.into_bytes();
    if let Some(calls) = &record.calls {
        out.extend_from_slice(if calls.gq.is_empty() {
            b"\tGT"
        } else {
            b"\tGT:GQ"
        });
        let mut digits = String::new();
        for (i, call) in calls.alleles.chunks(calls.width.max(1)).enumerate() {
            out.push(b'\t');
            let phased = calls.phased.get(i).copied().unwrap_or(false);
            let separator = if phased { b'|' } else { b'/' };
            for (h, &allele) in call.iter().enumerate() {
                if allele == ALLELE_END {
                    break;
                }
                if h > 0 {
                    out.push(separator);
                }
                match u8::try_from(allele) {
                    Ok(a) if a < 10 => out.push(b'0' + a),
                    _ if allele == ALLELE_MISSING => out.push(b'.'),
                    _ => push_number(&mut out, &mut digits, allele),
                }
            }
            if let Some(&gq) = calls.gq.get(i) {
                out.push(b':');
                match gq {
                    Some(gq) => push_number(&mut out, &mut digits, gq),
                    None => out.push(b'.'),
                }
            }
        }
    }
    out.push(b'\n');
    Ok(out)
}

fn push_number(out: &mut Vec<u8>, digits: &mut String, value: impl std::fmt::Display) {
    digits.clear();
    let _ = write!(digits, "{value}");
    out.extend_from_slice(digits.as_bytes());
}

const BCF_INT8: u8 = 1;
const BCF_INT16: u8 = 2;
const BCF_INT32: u8 = 3;
const BCF_FLOAT: u8 = 5;
const BCF_CHAR: u8 = 7;
const QUAL_MISSING: u32 = 0x7F80_0001;

fn overflow(context: &'static str) -> CoreError {
    CoreError::IntegerOverflow { context }
}

fn put_descriptor(out: &mut Vec<u8>, len: usize, kind: u8) -> Result<(), CoreError> {
    if let Some(short) = u8::try_from(len).ok().filter(|&l| l < 15) {
        out.push((short << 4) | kind);
        return Ok(());
    }
    out.push(0xF0 | kind);
    let long = i32::try_from(len).map_err(|_| overflow("BCF vector length (i32)"))?;
    put_ints(out, &[long])
}

/// Writes a typed integer vector in the narrowest width whose reserved codes stay unused.
fn put_ints(out: &mut Vec<u8>, values: &[i32]) -> Result<(), CoreError> {
    let fits = |lo: i32, hi: i32| values.iter().all(|v| (lo..=hi).contains(v));
    if fits(-120, 127) {
        put_descriptor(out, values.len(), BCF_INT8)?;
        out.extend(
            values
                .iter()
                .filter_map(|&v| i8::try_from(v).ok())
                .flat_map(i8::to_le_bytes),
        );
    } else if fits(-32_760, 32_767) {
        put_descriptor(out, values.len(), BCF_INT16)?;
        out.extend(
            values
                .iter()
                .filter_map(|&v| i16::try_from(v).ok())
                .flat_map(i16::to_le_bytes),
        );
    } else {
        put_descriptor(out, values.len(), BCF_INT32)?;
        out.extend(values.iter().flat_map(|v| v.to_le_bytes()));
    }
    Ok(())
}

fn put_str(out: &mut Vec<u8>, bytes: &[u8]) -> Result<(), CoreError> {
    put_descriptor(out, bytes.len(), BCF_CHAR)?;
    out.extend_from_slice(bytes);
    Ok(())
}

fn count(v: u64) -> Result<i32, CoreError> {
    i32::try_from(v).map_err(|_| overflow("BCF allele count (i32)"))
}

fn put_info(out: &mut Vec<u8>, key: Key, values: &[u64]) -> Result<(), CoreError> {
    put_ints(out, &[key as i32])?;
    let values: Vec<i32> = values.iter().map(|&v| count(v)).collect::<Result<_, _>>()?;
    put_ints(out, &values)
}

pub(super) fn encode_bcf(record: &Record<'_>, n_samples: usize) -> Result<Vec<u8>, CoreError> {
    let counts = &record.counts;
    let mut shared = Vec::new();
    let contig = i32::try_from(record.contig_index).map_err(|_| overflow("BCF contig index"))?;
    let pos = i32::try_from(record.pos_0based).map_err(|_| overflow("BCF POS (i32)"))?;
    let ref_len = i32::try_from(record.ref_bases.len()).map_err(|_| overflow("BCF REF length"))?;
    let rlen = match record.end {
        Some(end) => i32::try_from(end)
            .map_err(|_| overflow("BCF END (i32)"))?
            .saturating_sub(pos),
        None => ref_len,
    };
    shared.extend_from_slice(&contig.to_le_bytes());
    shared.extend_from_slice(&pos.to_le_bytes());
    shared.extend_from_slice(&rlen.to_le_bytes());
    shared.extend_from_slice(&QUAL_MISSING.to_le_bytes());
    let n_info = 6_u32.saturating_add(u32::from(record.end.is_some()));
    let n_allele = u16::try_from(record.alts.len().saturating_add(1))
        .map_err(|_| overflow("BCF allele count (u16)"))?;
    shared.extend_from_slice(&((u32::from(n_allele) << 16) | n_info).to_le_bytes());
    let (n_fmt, n_sample) = match &record.calls {
        Some(calls) => (
            1_u32.saturating_add(u32::from(!calls.gq.is_empty())),
            u32::try_from(n_samples)
                .ok()
                .filter(|&n| n < (1 << 24))
                .ok_or_else(|| overflow("BCF sample count (u24)"))?,
        ),
        None => (0, 0),
    };
    shared.extend_from_slice(&((n_fmt << 24) | n_sample).to_le_bytes());
    put_str(&mut shared, record.id.unwrap_or(".").as_bytes())?;
    put_str(&mut shared, record.ref_bases)?;
    for alt in &record.alts {
        put_str(&mut shared, alt)?;
    }
    match counts.pass {
        Some(true) => put_ints(&mut shared, &[Key::Pass as i32])?,
        Some(false) => put_ints(&mut shared, &[Key::NonPass as i32])?,
        None => shared.push(0),
    }
    let copies: Vec<u64> = counts.alts.iter().map(|&(ac, _)| ac).collect();
    let homs: Vec<u64> = counts.alts.iter().map(|&(_, hom)| hom).collect();
    put_info(&mut shared, Key::Ac, &copies)?;
    put_info(&mut shared, Key::An, &[counts.an])?;
    let non_star = counts.an.saturating_sub(counts.star);
    put_info(&mut shared, Key::AnNonStar, &[non_star])?;
    put_info(&mut shared, Key::StarAc, &[counts.star])?;
    put_info(&mut shared, Key::HomAlt, &homs)?;
    put_ints(&mut shared, &[Key::Af as i32])?;
    let freqs = frequencies(counts);
    put_descriptor(&mut shared, freqs.len(), BCF_FLOAT)?;
    shared.extend(freqs.iter().flat_map(|f| f.to_le_bytes()));
    if let Some(end) = record.end {
        put_info(&mut shared, Key::End, &[u64::from(end)])?;
    }

    let indiv = match &record.calls {
        Some(calls) => encode_bcf_calls(calls, record.alts.len())?,
        None => Vec::new(),
    };
    let l_shared = u32::try_from(shared.len()).map_err(|_| overflow("BCF shared length"))?;
    let l_indiv = u32::try_from(indiv.len()).map_err(|_| overflow("BCF genotype length"))?;
    let mut out = Vec::with_capacity(shared.len().saturating_add(indiv.len()).saturating_add(8));
    out.extend_from_slice(&l_shared.to_le_bytes());
    out.extend_from_slice(&l_indiv.to_le_bytes());
    out.extend_from_slice(&shared);
    out.extend_from_slice(&indiv);
    Ok(out)
}

fn encode_bcf_calls(calls: &Calls, n_alts: usize) -> Result<Vec<u8>, CoreError> {
    let mut out = Vec::new();
    put_ints(&mut out, &[Key::Gt as i32])?;
    // GT code: (allele + 1) << 1, so 0 is missing; END is the end-of-vector sentinel. Bit 0 says
    // that the allele is phased. For the first allele it repeats what the others say, as VCF 4.4
    // implies; a haploid call is phased, and a haploid no-call is not. htslib writes the same codes.
    let wide = n_alts > 60;
    put_descriptor(
        &mut out,
        calls.width,
        if wide { BCF_INT16 } else { BCF_INT8 },
    )?;
    out.extend_from_slice(&calls.packed);
    let width = calls.width.max(1);
    for (i, &allele) in calls.alleles.iter().enumerate() {
        let next = calls.alleles.get(i.saturating_add(1));
        let is_haploid = i % width == 0 && (width == 1 || next == Some(&ALLELE_END));
        let phased = if is_haploid {
            allele != ALLELE_MISSING
        } else {
            calls.phased.get(i / width).copied().unwrap_or(false)
        };
        let code = allele.saturating_add(1).saturating_mul(2) | i16::from(phased);
        match (wide, allele == ALLELE_END) {
            (true, true) => out.extend_from_slice(&(i16::MIN + 1).to_le_bytes()),
            (true, false) => out.extend_from_slice(&code.to_le_bytes()),
            (false, true) => out.push(0x81),
            (false, false) => {
                out.push(u8::try_from(code).map_err(|_| overflow("BCF GT code (i8)"))?);
            }
        }
    }
    if calls.gq.is_empty() {
        return Ok(out);
    }
    put_ints(&mut out, &[Key::Gq as i32])?;
    if calls.gq.iter().any(|g| *g > Some(127)) {
        put_descriptor(&mut out, 1, BCF_INT16)?;
        out.extend(
            calls
                .gq
                .iter()
                .map(|g| g.map_or(i16::MIN, i16::from))
                .flat_map(i16::to_le_bytes),
        );
    } else {
        put_descriptor(&mut out, 1, BCF_INT8)?;
        out.extend(calls.gq.iter().map(|g| g.unwrap_or(0x80)));
    }
    Ok(out)
}
