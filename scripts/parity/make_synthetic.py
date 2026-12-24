#!/usr/bin/env python3
"""Write small deterministic VCFs that cover genotype edge cases for parity.py.

Usage: make_synthetic.py OUTDIR

One file per case, so that a failure names the feature that broke. Standard library only; the random
generator is its own (not `random`), so every Python version writes the same bytes.
"""
import os, sys

SAMPLES = 60
LENGTHS = {"chr1": 248956422, "chr2": 242193529, "chr22": 50818468,
           "chrX": 156040895, "chrY": 57227415}
FORMATS = {
    "GT": '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    "GQ": '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    "DP": '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
    "AD": '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    "PL": '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Genotype likelihoods">',
}


class Lcg:
    """64-bit linear congruential generator."""

    def __init__(self, seed):
        self.state = seed

    def below(self, bound):
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) % 2**64
        return (self.state >> 33) % bound

    def pick(self, items):
        return items[self.below(len(items))]


def genotype(rng, n_alt, ploidy=2, missing=5, half=0, alt_percent=20):
    """One GT string; `missing` and `half` are percentages."""
    sep = rng.pick("/|")
    if rng.below(100) < missing:
        return sep.join("." * ploidy)
    alleles = [str(1 + rng.below(n_alt)) if rng.below(100) < alt_percent else "0"
               for _ in range(ploidy)]
    if ploidy == 2 and rng.below(100) < half:
        alleles[rng.below(2)] = "."
    return sep.join(alleles)


def snv(rng):
    ref = rng.pick("ACGT")
    return ref, rng.pick([b for b in "ACGT" if b != ref])


def rows(rng, contig, positions, alleles, calls, fmt="GT"):
    for pos in positions:
        ref, alt = alleles(rng)
        yield contig, pos, ref, alt, fmt, [calls(rng, s, alt.count(",") + 1) for s in range(SAMPLES)]


def gt_only(rng):
    yield from rows(rng, "chr1", range(10001, 40001, 750), snv, lambda r, s, n: genotype(r, n))


def haploid(rng):
    """Haploid, diploid and mixed records on one autosome."""
    for kind, start in enumerate((100000, 200000, 300000)):
        def call(r, s, n, kind=kind):
            return genotype(r, n, 1 if kind == 0 or (kind == 2 and s % 3 == 0) else 2)
        yield from rows(rng, "chr1", range(start, start + 9000, 900), snv, call)


def half_call(rng):
    yield from rows(rng, "chr2", range(50001, 80001, 1000), snv,
                    lambda r, s, n: genotype(r, n, missing=10, half=30, alt_percent=40))


def star(rng):
    """Deletions followed by explicit `*` alleles and by records without them inside the span."""
    for base in range(500000, 700000, 20000):
        yield from rows(rng, "chr1", [base], lambda r: ("ACGTACGTAC", "A"),
                        lambda r, s, n: genotype(r, n))
        yield from rows(rng, "chr1", [base + 3], lambda r: ("T", "C,*"),
                        lambda r, s, n: genotype(r, n, alt_percent=35))
        yield from rows(rng, "chr1", [base + 5], lambda r: ("C", "*,G"),
                        lambda r, s, n: genotype(r, n, alt_percent=35))
        yield from rows(rng, "chr1", [base + 7], lambda r: ("T", "A"),
                        lambda r, s, n: genotype(r, n))


def multi_allelic_padding(rng):
    """Alleles that need suffix and prefix trimming, alone and next to other alleles."""
    shapes = [("CAG", "C,CAGAG,TAG"), ("GTTT", "GTT,GT,G,GTTTT"), ("AC", "AT,GC"),
              ("TCA", "TCAG,TGA"), ("ATATA", "ATA,A,ATATC"), ("G", "GA,GAA,T")]
    for i, shape in enumerate(shapes * 5):
        yield from rows(rng, "chr22", [16000001 + i * 5000], lambda r, shape=shape: shape,
                        lambda r, s, n: genotype(r, n, alt_percent=45))


def missing_values(rng):
    """Called genotypes whose GQ, DP, AD or PL is missing, zero, or dropped from the end."""
    def call(r, s, n):
        gt = genotype(r, n)
        full = [gt, r.pick([".", "0", "12", "25", "99"]), r.pick([".", "0", "3", "30"]),
                r.pick([".", ".,.", "10,12", "0,0"]), r.pick([".", "0,30,300"])]
        return ":".join(full[:1 + r.below(5)])
    yield from rows(rng, "chr2", range(1000001, 1060001, 1500), snv, call, "GT:GQ:DP:AD:PL")


def sex_chromosomes(rng):
    """Odd samples are male: haploid outside the GRCh38 pseudoautosomal regions, no chrY in females."""
    def non_par(r, s, n):
        return genotype(r, n, 1 if s % 2 else 2)

    def chr_y(r, s, n):
        return genotype(r, n, 1) if s % 2 else "."
    def diploid(r, s, n):
        return genotype(r, n)
    yield from rows(rng, "chrX", range(1000001, 1020001, 2000), snv, diploid)
    yield from rows(rng, "chrX", range(50000001, 50020001, 2000), snv, non_par)
    yield from rows(rng, "chrX", range(155800001, 155820001, 2000), snv, diploid)
    yield from rows(rng, "chrY", range(12000001, 12020001, 2000), snv, chr_y)


def sparse_sites(rng):
    """Isolated sites, including singletons, monomorphic records and fully missing records."""
    singleton = lambda r, s, n: "0/1" if s == 17 else "0/0"
    monomorphic = lambda r, s, n: "0/0"
    absent = lambda r, s, n: "./."
    for contig in ("chr1", "chr2", "chr22"):
        for i, call in enumerate((singleton, monomorphic, absent, singleton)):
            yield from rows(rng, contig, [20000001 + i * 7000013], snv, call)


def shared_positions(rng):
    """Several records per position with calls of their own, also at the trimmed place of an allele."""
    def call(r, s, n):
        # Haploid, half-called and missing calls that differ between the records of a position.
        return genotype(r, n, r.pick((1, 2, 2, 2)), missing=25, half=20, alt_percent=30)
    for pos in range(3000001, 3000001 + 65536 * 2, 1499):
        shapes = [("A", "C"), ("A", "G"), ("A", "T"), ("AT", "A"), ("ATT", "A"), ("A", "AG,AGG"),
                  ("ATTC", "ATTG,A")]
        shapes = [shape for shape in shapes if rng.below(2)] or shapes[:2]
        if ("ATT", "A") in shapes and ("ATTC", "ATTG,A") in shapes:
            shapes.append(("ATTCA", "ACA"))
        for shape in shapes:
            yield from rows(rng, "chr2", [pos], lambda r, shape=shape: shape, call)
        for shape in [("T", "G"), ("T", "A")][rng.below(3):]:
            yield from rows(rng, "chr2", [pos + 1], lambda r, shape=shape: shape, call)
        yield from rows(rng, "chr2", [pos + 3], lambda r: ("C", rng.pick("AT")), call)


CASES = (gt_only, haploid, half_call, star, multi_allelic_padding, missing_values,
         sex_chromosomes, sparse_sites, shared_positions)


def render(index, case):
    lines = ["##fileformat=VCFv4.3", '##FILTER=<ID=PASS,Description="All filters passed">']
    lines += [f"##contig=<ID={c},length={n}>" for c, n in LENGTHS.items()]
    lines += FORMATS.values()
    lines.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
                           + [f"S{i:03d}" for i in range(SAMPLES)]))
    for contig, pos, ref, alt, fmt, calls in case(Lcg(0xC0FFEE + index)):
        lines.append("\t".join([contig, str(pos), ".", ref, alt, ".", "PASS", ".", fmt] + calls))
    return "\n".join(lines) + "\n"


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    os.makedirs(sys.argv[1], exist_ok=True)
    for index, case in enumerate(CASES):
        with open(os.path.join(sys.argv[1], f"{case.__name__}.vcf"), "w", newline="\n") as out:
            out.write(render(index, case))


if __name__ == "__main__":
    main()
