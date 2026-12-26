#!/usr/bin/env python3
"""Write a deterministic cohort that covers the edge cases of the filter language.

Usage: make_cohort.py OUTDIR [--seed N] [--sites N] [--samples N] [--ambiguous]

wgs.vcf, wes.vcf           genotypes of two technologies (srs-wgs, srs-wes); some people have both
wgs.map.tsv, wes.map.tsv   `ingest --samples`: name, subject and sex
samples.tsv                `samples --input`: status, batch, family, role, kit, mean_depth
annotation.vcf             VEP style `CSQ`; some alleles are missing from it
coverage.tsv, targets.tsv  `coverage --list`, for depth files and for target regions (--targets)
coarse.tsv                 as coverage.tsv, for the sample that has only the level 10
exome.bed, panel.bed       region sets
genes.txt, ids.txt         value lists for `in @file`; empty.txt is one without values
definitions.txt            for `--definitions`

--ambiguous adds genotypes on which the specification is silent: half-calls, calls of women on chrY,
and insertions before their anchor base. Standard library only; the random generator is its own (not
`random`), so every Python version writes the same bytes.
"""
import argparse, os

LENGTHS = {"chr1": 248956422, "chrX": 156040895, "chrY": 57227415, "chrM": 16569}
PAR_X = ((10_000, 2_781_479), (155_701_382, 156_030_895))
SYMBOLS = ["PKD1", "PKD2", "PKHD1", "BRCA1", "BRCA2", "HNF1B", "TTN", "HLA-A", "7SK", "C1orf112",
           "COL4A5", "DMD", "SRY", "MT-ND1", "MT-RNR2", "RP11-34P13.7", "NPHS1", "NPHS2", "UMOD", "MUC1"]
CSQ = ["Allele", "Consequence", "IMPACT", "SYMBOL", "Gene", "Feature", "ALLELE_NUM", "LoF", "gnomADe_AF",
       "CADD_PHRED", "REVEL", "GERP++_RS", "CLIN_SIG"]
TERMS = {
    "HIGH": ["stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant",
             "start_lost", "stop_gained&splice_region_variant"],
    "MODERATE": ["missense_variant", "inframe_deletion", "inframe_insertion",
                 "missense_variant&splice_region_variant", "protein_altering_variant"],
    "LOW": ["synonymous_variant", "splice_region_variant&intron_variant", "stop_retained_variant"],
    "MODIFIER": ["intron_variant", "3_prime_UTR_variant", "5_prime_UTR_variant",
                 "upstream_gene_variant", "non_coding_transcript_exon_variant"],
}
QUALITIES = [0, 1, 3, 4, 5, 7, 9, 10, 12, 14, 15, 17, 19, 20, 21, 24, 25, 28, 29, 30, 35, 39, 40, 45, 49,
             50, 55, 59, 60, 70, 80, 90, 99]


class Lcg:
    """64-bit linear congruential generator."""

    def __init__(self, seed):
        self.state = seed & (2**64 - 1)
        for _ in range(4):
            self.below(2)

    def below(self, bound):
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) % 2**64
        return (self.state >> 33) % bound

    def chance(self, percent):
        return self.below(100) < percent

    def pick(self, items):
        return items[self.below(len(items))]

    def bases(self, count):
        return "".join(self.pick("ACGT") for _ in range(count))


def other_base(rng, base):
    return rng.pick([b for b in "ACGT" if b != base])


def make_people(rng, count):
    """Rows of (name, subject, sex, has_wgs, has_wes, attributes)."""
    people = []
    for i in range(1, count + 1):
        sex = "F" if rng.chance(50) else "M"
        family = role = "NA"
        if i <= 6:
            role = ("father", "mother", "child")[(i - 1) % 3]
            family = f"F{(i + 2) // 3}"
            sex = {"father": "M", "mother": "F", "child": "MF"[i // 6]}[role]
        if i in (count - 1, count):
            sex = "unknown"
        status = "case" if role == "child" or rng.chance(35) else "control"
        if role in ("father", "mother"):
            status = "control"
        if role == "NA" and rng.chance(10):
            status = "NA"
        attributes = {
            "status": status,
            "batch": rng.pick(["1", "2", "3", "3", "NA"]),
            "family": family,
            "role": role,
            "kit": rng.pick(["v8", "v8", "v6", "NA"]),
            "mean_depth": rng.pick(["NA", "12.5", "30", "31.2", "34", "38.9", "41"]),
        }
        if i == count // 2 + 1:
            attributes["batch"] = "2"  # it has only the depth level 10, see write_coverage
        people.append((f"S{i:02d}", i, sex, True, 3 <= i <= 16, attributes))
    for i in range(1, 4):
        attributes = {"status": rng.pick(["case", "control"]), "batch": "4", "family": "NA", "role": "NA",
                      "kit": "v8", "mean_depth": "80"}
        people.append((f"EX-{i}", 100 + i, "MF"[i % 2], False, True, attributes))
    return people


def make_alleles(rng):
    """One record as (REF, [ALT, ...])."""
    ref = rng.pick("ACGT")
    kind = rng.below(100)
    if kind < 58:
        return ref, [other_base(rng, ref)]
    if kind < 63:
        ref = rng.bases(2 + rng.below(3))
        return ref, [other_base(rng, ref[0]) + ref[1:-1] + other_base(rng, ref[-1])]
    if kind < 72:
        return ref, [ref + rng.bases(1 + rng.below(6))]
    if kind < 81:
        return ref + rng.bases(1 + rng.below(12)), [ref]
    if kind < 84:
        ref += rng.bases(2)
        return ref, [other_base(rng, ref[0]) + other_base(rng, ref[2])]
    if kind < 90:
        return ref, [b for b in "ACGT" if b != ref][: 2 + rng.below(2)]
    if kind < 92:
        return ref, [other_base(rng, ref), "*"]
    return rng.pick([
        ("CAG", ["C", "CAGAG", "TAG"]), ("GTTT", ["GTT", "GT", "G", "GTTTT"]), ("AC", ["AT", "GC"]),
        ("TCA", ["TCAG", "TGA"]), ("ATATA", ["ATA", "A", "ATATC"]), ("G", ["GA", "GAA", "T"]),
        ("CAA", ["CA", "TAA", "*"]), ("GAT", ["GCT", "GCC"]),
    ])


def make_records(rng, total):
    """All sites as dictionaries, sorted. `scope` says which technologies report a site."""
    records = []
    shares = (("chr1", 74, 1_000_000), ("chrX", 14, 40_000_000), ("chrY", 5, 12_000_000), ("chrM", 7, 50))
    for contig, share, start in shares:
        pos, count = start, total * share // 100
        i = 0
        while i < count:
            if contig == "chrX" and i == count // 5:
                pos = 155_800_001  # the second pseudoautosomal region
            if contig == "chrX" and i == 0:
                pos = 1_000_001
            if contig == "chrX" and i == 2 * count // 5:
                pos = 32_000_001
            ref, alts = make_alleles(rng)
            record = {"chrom": contig, "pos": pos, "ref": ref, "alts": alts, "scope": "both"}
            if contig == "chrM":
                record["scope"] = "wgs"
            elif rng.chance(4):
                record["scope"] = "wes"
            elif rng.chance(12):
                record["scope"] = "wgs"
            records.append(record)
            i += 1
            end = pos + len(ref)
            if contig == "chr1" and i % 90 == 0:
                # A deletion with explicit `*` and other alleles inside it, on one technology.
                deleted = rng.bases(9)
                star = {"chrom": contig, "scope": "wgs"}
                first = {**star, "pos": end + 1, "ref": deleted, "alts": [deleted[0]], "freq": 25}
                inside = {**star, "pos": end + 4, "ref": deleted[3], "alts": [other_base(rng, deleted[3]), "*"],
                          "freq": 30}
                plain = {**star, "pos": end + 6, "ref": deleted[5], "alts": [other_base(rng, deleted[5])]}
                records += [first, inside, plain]
                i += 3
                end += 12
            if contig == "chr1" and i % 110 == 0:
                # A structural variant; nothing else is inside.
                kind = rng.pick(["DEL", "DUP"])
                records.append({"chrom": contig, "pos": end + 5, "ref": rng.pick("ACGT"), "alts": [f"<{kind}>"],
                                "scope": "wgs", "info": f"SVTYPE={kind};END={end + 95}"})
                i += 1
                end += 100
            if record["scope"] == "both" and len(ref + "".join(alts)) == 2 and rng.chance(3):
                # The two technologies list different alleles.
                record["scope"] = "wgs"
                alt = rng.pick([b for b in "ACGT" if b not in (ref, alts[0])])
                records.append({**record, "alts": [alt], "scope": "wes"})
                i += 1
            if contig == "chr1" and i % 70 == 0:
                # A second record at the same position, with calls of its own.
                last = {k: v for k, v in records[-1].items() if k != "info"}
                same = {**last, "ref": "A", "alts": ["C"]}
                records[-1] = {**same, "alts": ["G"]}
                records.append(same)
                i += 1
            if contig != "chrM":
                pos = end + (rng.below(60) if rng.chance(25) else 60 + rng.below(1500))
            else:
                pos = end + 1 + rng.below(max(1, 2 * (LENGTHS["chrM"] - 1500) // max(1, count) - 8))
    records = [r for r in records if r["pos"] + 60 < LENGTHS[r["chrom"]]]
    order = {contig: i for i, contig in enumerate(LENGTHS)}
    return sorted(records, key=lambda r: (order[r["chrom"]], r["pos"]))


def in_par(contig, pos):
    return contig == "chrX" and any(start < pos <= end for start, end in PAR_X)


def draw_genotype(rng, record, sex, freq, missing, ambiguous):
    """List of allele numbers, `None` for a missing one; its length is the ploidy of the genotype."""
    contig = record["chrom"]
    ploidy = 2
    if contig == "chrY":
        if sex == "F":
            return [0] if ambiguous and rng.chance(3) else [None] * rng.pick((1, 2))
        ploidy = 1
    elif contig == "chrM":
        ploidy = 2 if record["diploid_calls"] else 1
    elif contig == "chrX" and sex == "M" and not in_par(contig, record["pos"]):
        ploidy = 1
    if rng.below(1000) < missing:
        return [None] * ploidy
    draw = lambda: 1 + rng.below(len(record["alts"])) if rng.below(1000) < freq else 0
    alleles = [draw() for _ in range(ploidy)]
    if ploidy == 1 and contig == "chrX" and record["diploid_calls"]:
        alleles *= 2  # callers without a ploidy map write one X as two equal copies
    if ambiguous and len(alleles) == 2 and rng.chance(2):
        alleles[rng.below(2)] = None
    return alleles


def cell_text(rng, alleles, fmt, alts):
    separator = "|" if rng.chance(30) else "/"
    gt = separator.join("." if a is None else str(a) for a in alleles)
    if fmt == "GT":
        return gt
    if all(a is None for a in alleles):
        return rng.pick([gt, gt + ":.", gt + ":0"])
    roll = rng.below(100)
    if roll < 4:
        return gt
    fields = {"GQ": rng.pick(QUALITIES)}
    if roll < 9:
        fields["GQ"] = "."
    elif roll < 13:
        fields["GQ"] = 0
    if "DP" in fmt or "AD" in fmt:
        fields["DP"], fields["AD"] = draw_reads(rng, alleles, alts)
    texts = [gt] + [str(fields[name]) for name in fmt.split(":")[1:]]
    # Fields at the end can be left out.
    while len(texts) > 2 and (texts[-1] == "." and rng.chance(50) or rng.chance(3)):
        texts.pop()
    return ":".join(texts)


def draw_reads(rng, alleles, alts):
    """`DP` and `AD` of a call with a genotype. They need not agree, as in real files."""
    dp = rng.pick([0, 1, 3, 4, 8, 10, 14, 20, 20, 25, 30, 31, 32, 40, 47, 60, 100, 200, 253, 254, 255, 256, 300,
                   511, 1000, 4000])
    left, reads = dp, []
    for number in range(1, alts + 1):
        copies = alleles.count(number)
        expected = dp * copies // len(alleles)
        own = expected + rng.below(7) - 3 if rng.chance(70) else rng.below(dp + 1)
        if not copies:
            own = rng.pick([0, 0, 0, 1, 2, 5])
        own = max(0, min(left, own))
        left -= own
        reads.append(own)
    if reads and rng.chance(4):
        reads[rng.below(len(reads))] += dp + rng.below(3)  # callers count DP and AD with other filters
    ad = [str(max(0, left - rng.pick([0, 0, 0, 1, 4])))] + [str(n) for n in reads]
    if rng.chance(4):
        ad[rng.below(len(ad))] = "."
    return "." if rng.chance(6) else dp, "." if rng.chance(6) else ",".join(ad)


def draw_calls(rng, records, people, ambiguous):
    """Adds `wgs` and `wes` to every record: genotype cells in the order of the samples of the file."""
    wgs = [p for p in people if p[3]]
    wes = [p for p in people if p[4]]
    for record in records:
        freq = record.get("freq", 0) * 10 or rng.pick([4, 4, 8, 8, 12, 20, 30, 50, 100, 200, 450, 900, 0])
        missing = rng.pick([0, 0, 10, 30, 30, 60, 150, 400, 1000 if rng.chance(20) else 30])
        record["diploid_calls"] = rng.chance(30)
        record["fmt"] = rng.pick(["GT:GQ:DP:AD"] * 8 + ["GT:AD:DP:GQ"] * 3 + ["GT:GQ:DP", "GT:GQ:AD", "GT:GQ", "GT:GQ", "GT"])
        filters = ["PASS"] * 8 + ["LowQual", "q10;SB", "."]
        record["filters"] = (rng.pick(filters), rng.pick(filters))
        first = {}
        cells = []
        for name, _, sex, *_ in wgs:
            first[name] = draw_genotype(rng, record, sex, freq, missing, ambiguous)
            cells.append(cell_text(rng, first[name], record["fmt"], len(record["alts"])))
        record["wgs"] = cells
        cells = []
        for name, _, sex, *_ in wes:
            own = draw_genotype(rng, record, sex, freq, missing + 40, ambiguous)
            if name in first and record["scope"] == "both" and rng.chance(85) and own[0] is not None:
                own = first[name]
            cells.append(cell_text(rng, own, record["fmt"], len(record["alts"])))
        record["wes"] = cells


def plant_de_novo(records, people):
    """Heterozygous calls of good quality in the two children, that nobody else has."""
    names = [p[0] for p in people if p[3]]
    chosen = [r for r in records if r["chrom"] == "chr1" and r["scope"] == "both" and len(r["alts"]) == 1]
    for i, record in enumerate(chosen[5:: max(1, len(chosen) // 12)]):
        child = names.index(("S03", "S06")[i % 2])
        record["wgs"] = ["0/1:45" if j == child else "0/0:40" for j in range(len(names))]
        record["fmt"], record["filters"] = "GT:GQ", ("PASS", "PASS")
        record["wes"] = ["0/0:30"] * len(record["wes"])


def vcf_text(records, samples, technology):
    lines = ["##fileformat=VCFv4.2", '##FILTER=<ID=PASS,Description="All filters passed">',
             '##FILTER=<ID=LowQual,Description="Low quality">', '##FILTER=<ID=q10,Description="Quality below 10">',
             '##FILTER=<ID=SB,Description="Strand bias">', '##ALT=<ID=DEL,Description="Deletion">',
             '##ALT=<ID=DUP,Description="Duplication">',
             '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
             '##INFO=<ID=END,Number=1,Type=Integer,Description="Last position">']
    lines += [f"##contig=<ID={c},length={n}>" for c, n in LENGTHS.items()]
    lines += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
              '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
              '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
              '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Reads of each allele">',
              "\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + samples)]
    for r in records:
        if r["scope"] in ("both", technology):
            lines.append("\t".join([r["chrom"], str(r["pos"]), ".", r["ref"], ",".join(r["alts"]), ".",
                                    r["filters"][technology == "wes"], r.get("info", "."), r["fmt"]] + r[technology]))
    return "\n".join(lines) + "\n"


def make_genes(rng, records):
    """Overlapping genes along each contig as (first, last, symbol, identifier)."""
    genes, number = {}, 0
    for contig in LENGTHS:
        places = [r["pos"] for r in records if r["chrom"] == contig]
        genes[contig] = []
        i = 0
        while i < len(places):
            size = 12 + rng.below(50)
            symbol = SYMBOLS[number] if number < len(SYMBOLS) else f"GENE{number}"
            if rng.chance(8) and number >= len(SYMBOLS):
                symbol = ""
            number += 1
            last = places[min(len(places) - 1, i + size)]
            genes[contig].append((places[i], last, symbol, f"ENSG{number:011d}"))
            i += size - rng.below(12) if rng.chance(80) else size + rng.below(12)
    return genes


def vep_name(ref, alts, alt):
    """How VEP names an allele in the field `Allele`."""
    plain = [a for a in alts if a != "*"]
    if any(len(a) != len(ref) for a in plain) and all(a[0] == ref[0] for a in plain) and alt != "*":
        return alt[1:] or "-"
    return alt


def make_transcripts(rng, record, number, alt, genes):
    """`CSQ` entries of one allele."""
    decimal = lambda digits, bound: f"{rng.below(bound) / 10**digits:.{digits}f}"
    frequency = rng.pick(["", "", "0", "0.0001", "0.00099", "0.001", "0.001", "0.0011", "0.01", "0.0005&0.002",
                          "3.2e-05", "0.25", "0.0" + str(1 + rng.below(9))])
    cadd = rng.pick(["", "0.5", "20", "24.9", "25", "25.1", "30", decimal(1, 450), decimal(1, 450)])
    gerp = rng.pick(["", "-12.3", "-2.5", "0", "2", "4.71", "5.5&-1", f"-{decimal(2, 1200)}"])
    significance = rng.pick([""] * 6 + ["benign", "uncertain_significance", "likely_pathogenic",
                                        "pathogenic&likely_pathogenic", "benign&pathogenic"])
    name = vep_name(record["ref"], record["alts"], alt)
    out = []

    def add(terms, impact, symbol, gene, lof, revel):
        lost = rng.chance(10)  # a transcript without the numbers that the others have
        out.append("|".join([name, terms, impact, symbol, gene, f"ENST{rng.below(10**8):011d}", str(number), lof,
                             "" if lost else frequency, "" if lost else cadd, revel, gerp, significance]))

    for _, _, symbol, gene in genes:
        level = rng.pick(["HIGH", "MODERATE", "MODERATE", "LOW", "MODIFIER", "MODIFIER"])
        for _ in range(1 + rng.below(4)):
            impact = level if rng.chance(60) else rng.pick(["MODIFIER", "MODIFIER", "LOW"])
            terms = rng.pick(TERMS[impact])
            lof = rng.pick(["HC", "HC", "LC", ""]) if impact == "HIGH" else ""
            # Differs between the transcripts and the genes of one allele.
            revel = rng.pick(["", decimal(3, 1000), "0.5"]) if impact == "MODERATE" else ""
            add(terms, impact, symbol, gene, lof, revel)
    if not genes:
        add("intergenic_variant", "MODIFIER", "", "", "", "")
    return out


def annotation_text(rng, records, genes):
    lines = ["##fileformat=VCFv4.2", '##VEP="v110" assembly="GRCh38.p14"']
    lines += [f"##contig=<ID={c},length={n}>" for c, n in LENGTHS.items()]
    lines += ['##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. '
              f'Format: {"|".join(CSQ)}">', "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    seen = set()
    for r in records:
        key = (r["chrom"], r["pos"], r["ref"], tuple(r["alts"]))
        if key in seen or "info" in r or rng.chance(6):
            continue
        seen.add(key)
        own = [g for g in genes[r["chrom"]] if g[0] <= r["pos"] <= g[1]]
        entries = []
        for number, alt in enumerate(r["alts"], 1):
            if alt != "*" and not rng.chance(4):
                entries += make_transcripts(rng, r, number, alt, own)
        info = "CSQ=" + ",".join(entries) if entries else "."
        lines.append("\t".join([r["chrom"], str(r["pos"]), ".", r["ref"], ",".join(r["alts"]), ".", ".", info]))
    return "\n".join(lines) + "\n"


def region_sets(rng, records):
    """Two BED files: about half of the sites with a margin, and the footprint of a few."""
    exome, panel = ["# capture kit v8", "track name=exome"], []
    for r in records:
        if r["chrom"] == "chrM":
            continue
        start = r["pos"] - 1
        if rng.chance(45):
            # The edges are close to the sites, so that an error of one base or in the padding shows.
            exome.append(f"{r['chrom']}\t{start - rng.below(15)}\t{start + 1 + rng.below(15)}\ttarget")
        elif rng.chance(30):
            exome.append(f"{r['chrom']}\t{start + 1 + rng.below(25)}\t{start + 40}")
        elif rng.chance(20):
            exome.append(f"{r['chrom']}\t{max(0, start - 60)}\t{start - rng.below(25)}")
        if rng.chance(6):
            panel.append(f"{r['chrom']}\t{start}\t{start + 1}")
        elif r["chrom"] == "chr1" and rng.chance(4):
            panel.append(f"{r['chrom']}\t{start + len(r['ref']) - 1}\t{start + len(r['ref'])}")
    return "\n".join(exome) + "\n", "\n".join(panel) + "\n"


def depth_text(rng, records, classes):
    """Depth like `mosdepth`: every base of the used parts of the contigs, in blocks."""
    lines = []
    for contig in LENGTHS:
        places = [r["pos"] for r in records if r["chrom"] == contig]
        if not places:
            continue
        end, last = 0, min(LENGTHS[contig], places[-1] + 500)
        pos = max(0, places[0] - 100)
        ahead = 0
        while end < last:
            while ahead < len(places) and places[ahead] <= pos:
                ahead += 1
            if ahead < len(places) and places[ahead] - pos > 20_000:
                pos = places[ahead] - 100  # nothing was sequenced between distant groups of sites
            # Many blocks end at a site, so that errors of one base show.
            end = min(last, pos + 1 + rng.below(4000 if contig != "chrM" else 150))
            near = [p for p in places[ahead: ahead + 200] if p <= end] if rng.chance(50) else []
            if near:
                end = max(pos + 1, near[-1] - rng.below(2))
            depth = rng.pick([0, 5, 9, 10, 15, 19, 20, 20, 25, 30, 32, 38, 60])
            if classes:
                depth = "0:10" if depth < 10 else "10:20" if depth < 20 else "20:inf"
            lines.append(f"{contig}\t{pos}\t{end}\t{depth}")
            pos = end
    return "\n".join(lines) + "\n"


def write(directory, name, text):
    with open(os.path.join(directory, name), "w", newline="\n") as out:
        out.write(text)


def write_coverage(rng, out, records, people):
    names = [p[0] for p in people if p[3]]
    measured, coarse = names[: len(names) // 2], names[len(names) // 2]
    shared = names[len(names) // 2 + 1: len(names) // 2 + 7] + ["EX-1", "EX-2"]
    for i, name in enumerate(measured + [coarse]):
        write(out, f"depth_{name}.bed", depth_text(rng, records, i % 7 == 6))
    write(out, "coverage.tsv", "".join(f"{n}\tdepth_{n}.bed\n" for n in measured))
    write(out, "coarse.tsv", f"{coarse}\tdepth_{coarse}.bed\n")
    write(out, "targets.tsv", "".join(f"{n}\texome.bed\n" for n in shared))


def create(outdir, seed=1, sites=3000, samples=40, ambiguous=False):
    os.makedirs(outdir, exist_ok=True)
    rng = Lcg(0xF117E5 + seed)
    people = make_people(rng, samples)
    records = make_records(rng, sites)
    if ambiguous:
        for record in records[::97]:
            if record["scope"] == "wgs" or record["alts"] == ["*"]:
                continue
            record["ref"], record["alts"] = "A", ["TA"]
    draw_calls(rng, records, people, ambiguous)
    plant_de_novo(records, people)
    for technology, column in (("wgs", 3), ("wes", 4)):
        own = [p for p in people if p[column]]
        write(outdir, f"{technology}.vcf", vcf_text(records, [p[0] for p in own], technology))
        rows = "".join(f"{p[0]}\t{p[1]}\t{p[2]}\n" for p in own)
        write(outdir, f"{technology}.map.tsv", "sample\tsubject_id\tsex\n" + rows)
    # The last person of the first file has no row in the sample table.
    listed = [p for p in people if p[1] != samples]
    columns = list(people[0][5])
    rows = ["\t".join([p[0]] + [p[5][c] for c in columns]) for p in listed]
    write(outdir, "samples.tsv", "\n".join(["\t".join(["sample"] + columns)] + rows) + "\n")
    genes = make_genes(rng, records)
    write(outdir, "annotation.vcf", annotation_text(rng, records, genes))
    exome, panel = region_sets(rng, records)
    write(outdir, "exome.bed", exome)
    write(outdir, "panel.bed", panel)
    write_coverage(rng, outdir, records, people)
    write(outdir, "genes.txt", "# kidney genes\nPKD1\n\nPKD2\nPKHD1\nHNF1B\nNOT_IN_DATA\n")
    write(outdir, "definitions.txt", "# project definitions\nharmful = impact >= MODERATE and\n"
          "    rare(gnomADe_AF, 0.001)\nsolid = carrier and gq >= 20\n\nkidney = gene in @genes.txt\n"
          "candidate = harmful and kidney\n")
    write(outdir, "empty.txt", "# nothing here\n\n")
    write(outdir, "ids.txt", "ENSG00000000004\nENSG00000000005\nENSG00000000030\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("outdir")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--sites", type=int, default=3000)
    parser.add_argument("--samples", type=int, default=40, help="samples of the first technology, at least 20")
    parser.add_argument("--ambiguous", action="store_true")
    args = parser.parse_args()
    if args.samples < 20:
        parser.error("--samples must be at least 20")
    create(**vars(args))


if __name__ == "__main__":
    main()
