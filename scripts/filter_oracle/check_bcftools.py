#!/usr/bin/env python3
"""Check the oracle itself against `bcftools view -i` on expressions that both can state.

Usage: check_bcftools.py [--bcftools PATH] [--seed N] [--work DIR]

Genotype checks use the file of one technology after `bcftools norm -m -any`, annotation checks
`bcftools +split-vep` on the records with one alternate allele. Each check may name a rule by which the
two tools differ on purpose, as a function that says for which alleles; it is confirmed that every
difference is of that kind. Exit code 1 on any other difference.
"""
import argparse, os, subprocess, sys, tempfile

import make_cohort
from model import bare, load, normalise
from oracle import Oracle

def parents(allele):
    return [allele.calls["srs-wgs"][name] for name in ("S01", "S02")]


# Rules by which bcftools differs. Each takes the cohort and the allele.
RULES = {
    "women-on-y": ("bcftools counts the empty genotypes of women on chrY as missing; in Warptile they have no "
                   "copy of the locus and are in neither count",
                   lambda c, a: bare(a.chrom) == "Y"),
    "not-listed": ("a call without a witness is known to have fewer than 2 reads only if its AD is complete and the "
                   "load has listed the line",
                   lambda c, a: not all(call.listed[0] or call.own for call in parents(a))),
    "no-genotype": ("bcftools also reads AD of a sample without a genotype",
                    lambda c, a: not all(call.called for call in parents(a))),
    "filter-dot": ("bcftools compares the text of FILTER; Warptile stores `.` as passing",
                   lambda c, a: a.filter == "."),
    "footprint": ("`norm` without a reference splits records but does not trim them, so that REF is longer, and a "
                  "symbolic allele reaches to its END; the specification takes the bases of the trimmed REF",
                  lambda c, a: a.trimmed or a.type == "symbolic"),
    "complex-length": ("ILEN only compares lengths; Warptile calls an allele `ins` or `del` if one of REF and ALT "
                       "is a part of the other, and `complex` otherwise",
                       lambda c, a: a.type in ("complex", "symbolic") or a.trimmed),
    "united": ("split-vep tests every transcript; Warptile unites those of a gene and keeps the highest impact and "
               "confidence and the largest number",
               lambda c, a: any(len(set(v)) > 1 for v in a.transcripts.values())),
}

# Name, expression of the oracle, arguments of bcftools, rule of the expected differences.
# {men}, {women}, {cases} and {controls} are files with sample names, {panel} and {exome} BED files.
GENOTYPE_CHECKS = [
    ("position", "chrom == chr1 and 1000000 <= pos < 1200000", 'CHROM="chr1" && POS>=1000000 && POS<1200000', None),
    ("singletons", "ac == 1", "AC=1", None),
    ("allele number", "an >= 60 and an < 80", "AN>=60 && AN<80", None),
    ("nobody called", "an == 0", "AN=0", None),
    ("frequency", "0.01 <= af < 0.05", "AF>=0.01 && AF<0.05", None),
    ("frequency above", "af > 0.25", "AF>0.25", None),
    ("heterozygotes", "hets >= 2", 'COUNT(GT="het")>=2', None),
    ("homozygotes, also with one copy", "homs == 2", '(COUNT(GT="AA")+COUNT(GT="A"))=2', None),
    ("carriers", "carriers == 3", 'COUNT(GT="alt")=3', None),
    ("without genotype", "count(everyone, nocall) >= 10", 'COUNT(GT="mis")>=10', "women-on-y"),
    ("fraction called", "frac(everyone, called) >= 0.95", "F_MISSING<=0.05", "women-on-y"),
    ("noncarriers", "count(everyone, noncarrier) >= 38", 'COUNT(GT="ref")>=38', None),
    ("good heterozygotes", "count(everyone, het and gq >= 30) >= 2", 'COUNT(GT="het" & GQ>=30)>=2', None),
    ("no poor carrier", "none(everyone, carrier and gq < 20)", 'COUNT(GT="alt" & GQ<20)=0', None),
    ("range of quality", "count(everyone, carrier and 20 <= gq < 40) >= 1", 'COUNT(GT="alt" & GQ>=20 & GQ<40)>=1',
     None),
    ("missing quality", "count(everyone, carrier and missing(gq)) >= 1", 'COUNT(GT="alt" & GQ=".")>=1', None),
    ("depth of carriers", "count(everyone, carrier and dp >= 20) >= 2", 'COUNT(GT="alt" & FMT/DP>=20)>=2', None),
    ("shallow carrier", "any(everyone, carrier and dp < 10)", 'COUNT(GT="alt" & FMT/DP<10)>=1', None),
    ("reads of the allele", "any(everyone, het and ad >= 10)", 'COUNT(GT="het" & FMT/AD[:1]>=10)>=1', None),
    ("no read of the allele", "any(everyone, carrier and ad == 0)", 'COUNT(GT="alt" & FMT/AD[:1]=0)>=1', None),
    ("unknown reads", "any(everyone, carrier and missing(ad))", 'COUNT(GT="alt" & FMT/AD[:1]=".")>=1', None),
    ("allele balance", "count(everyone, het and ab >= 0.25) >= 2",
     'COUNT(GT="het" & FMT/DP>0 & FMT/AD[:1]/FMT/DP>=0.25)>=2', None),
    ("both sides", "any(everyone, het and dp >= 10 and 0.3 <= ab <= 0.7)",
     'COUNT(GT="het" & FMT/DP>=10 & FMT/AD[:1]/FMT/DP>=0.3 & FMT/AD[:1]/FMT/DP<=0.7)>=1', None),
    ("balance of a child", 'any("S03", het and dp >= 10 and ab >= 0.25) and none("S01", carrier and ad >= 2)',
     'GT[2]="het" && FMT/DP[2]>=10 && FMT/AD[2:1]/FMT/DP[2]>=0.25 && '
     '(GT[0]!="alt" || FMT/AD[0:1]="." || FMT/AD[0:1]<2)', None),
    ("reads without the allele", "any(everyone, noncarrier and ad >= 2)", 'COUNT(GT="ref" & FMT/AD[:1]>=2)>=1', None),
    ("three such calls", "count(everyone, noncarrier and ad >= 3) >= 3", 'COUNT(GT="ref" & FMT/AD[:1]>=3)>=3', None),
    ("share without the allele", "any(everyone, noncarrier and ab >= 0.05)",
     'COUNT(GT="ref" & FMT/DP>0 & FMT/AD[:1]/FMT/DP>=0.05)>=1', None),
    ("depth of such a call", "any(everyone, noncarrier and ad >= 2 and dp >= 20)",
     'COUNT(GT="ref" & FMT/AD[:1]>=2 & FMT/DP>=20)>=1', None),
    ("few reads of parents", 'all("S01", noncarrier and ad < 2) and all("S02", noncarrier and ad < 2)',
     'GT[0]="ref" && GT[1]="ref" && FMT/AD[0:1]<2 && FMT/AD[1:1]<2 && FMT/AD[0:1]!="." && FMT/AD[1:1]!="."',
     "not-listed"),
    ("de novo with clean parents",
     'any("S03", het and dp >= 10 and ab >= 0.25) and none("S01", ad >= 2) and none("S02", ad >= 2)',
     'GT[2]="het" && FMT/DP[2]>=10 && FMT/AD[2:1]/FMT/DP[2]>=0.25 && (FMT/AD[0:1]="." || FMT/AD[0:1]<2) && '
     '(FMT/AD[1:1]="." || FMT/AD[1:1]<2)', "no-genotype"),
    ("filter", "any(everyone, carrier and pass)", 'FILTER="PASS" && COUNT(GT="alt")>=1', "filter-dot"),
    ("one sample", 'any("S03", het and gq >= 20)', 'GT[2]="het" && GQ[2]>=20', None),
    ("de novo", 'any("S03", het) and any("S01", noncarrier) and any("S02", noncarrier)',
     'GT[2]="het" && GT[0]="ref" && GT[1]="ref"', None),
    ("cases only", "count(cases, het) >= 2 and none(controls, carrier)",
     'COUNT(GT[@{cases}]="het")>=2 && COUNT(GT[@{controls}]="alt")=0', None),
    ("X-linked", "chrom == X and any(sex == 1, hom) and none(sex == 2, hom)",
     'CHROM="chrX" && (COUNT(GT[@{men}]="AA")+COUNT(GT[@{men}]="A"))>=1 && '
     '(COUNT(GT[@{women}]="AA")+COUNT(GT[@{women}]="A"))=0', None),
    ("single bases", "type == snv", 'TYPE="snp"', None),
    ("insertions", "type == ins", "ILEN>0", "complex-length"),
    ("deletions", "type == del", "ILEN<0", "complex-length"),
    ("regions", "in_bed(panel)", ["-T", "{panel}", "--targets-overlap", "1"], "footprint"),
    ("overlapping regions", "in_bed(exome_v8)", ["-T", "{exome}", "--targets-overlap", "1"], "footprint"),
]
ANNOTATION_CHECKS = [
    ("impact in a gene", "gene == PKD1 and impact == HIGH", 'SYMBOL="PKD1" && IMPACT="HIGH"', None),
    ("highest impact", "impact == LOW", 'IMPACT="LOW"', "united"),
    ("score", "CADD_PHRED >= 25", "CADD_PHRED>=25", None),
    ("score below", "CADD_PHRED < 20", "CADD_PHRED<20", None),
    ("score of a gene", "REVEL >= 0.5 and gene != PKD1", 'REVEL>=0.5 && SYMBOL!="PKD1"', None),
    ("lowest score", "REVEL < 0.3", "REVEL<0.3", "united"),
    ("confidence", "lof == HC and gene in (PKD1, PKD2, TTN)",
     'LoF="HC" && (SYMBOL="PKD1" || SYMBOL="PKD2" || SYMBOL="TTN")', None),
    ("one of several terms", "effect == splice_region_variant", 'Consequence~"splice_region_variant"', None),
]
SPLIT_COLUMNS = "SYMBOL,IMPACT,CADD_PHRED:Float,REVEL:Float,LoF,Consequence"


class Bcftools:
    def __init__(self, program):
        self.program = program

    def run(self, *args):
        done = subprocess.run([self.program, *args], capture_output=True, text=True)
        if done.returncode:
            sys.exit(f"bcftools {' '.join(args)}: {done.stderr.strip()}")
        return done.stdout

    @staticmethod
    def keys(text):
        """Alleles of the listed records, without `*`."""
        rows = (line.split("\t")[:5] for line in text.splitlines() if not line.startswith("#"))
        return {(chrom, *normalise(int(pos), ref, alt)) for chrom, pos, _, ref, alt in rows if alt != "*"}


def describe(cohort, directory):
    """Adds to the alleles what the rules look at."""
    for allele in cohort.alleles.values():
        allele.trimmed, allele.filter, allele.transcripts = False, "", {}
    with open(os.path.join(directory, "wgs.vcf")) as lines:
        for line in lines:
            if not line.startswith("#"):
                chrom, pos, _, ref, alts, _, filters = line.split("\t")[:7]
                for alt in (a for a in alts.split(",") if a != "*"):
                    allele = cohort.alleles[(chrom, *normalise(int(pos), ref, alt))]
                    allele.trimmed, allele.filter = allele.key != (chrom, int(pos), ref, alt), filters


def annotated_alleles(cohort, directory):
    """Alleles of the annotation records with one alternate allele; notes their transcripts."""
    found = set()
    with open(os.path.join(directory, "annotation.vcf")) as lines:
        for line in lines:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, _, info = line.rstrip("\n").split("\t")
            key = (chrom, *normalise(int(pos), ref, alt))
            if "," in alt or key not in cohort.alleles or info == ".":
                continue
            found.add(key)
            allele = cohort.alleles[key]
            for entry in info[4:].split(","):
                cells = entry.split("|")
                allele.transcripts.setdefault(cells[4], []).append((cells[2], cells[7], cells[10]))
    return found


def report(name, expression, filter_text, rule, cohort, mine, theirs):
    """Prints one check and returns whether it failed."""
    differ = mine ^ theirs
    applies = RULES[rule][1] if rule else lambda c, a: False
    unexplained = [k for k in sorted(differ) if not applies(cohort, cohort.alleles[k])]
    state = "FAILED" if unexplained else "equal" if not differ else f"{len(differ)} differ as expected: {rule}"
    print(f"{name}: {len(mine)} and {len(theirs)} alleles, {state}")
    print(f"    {expression}\n    {filter_text}")
    if unexplained:
        k = unexplained[0]
        side = "the oracle" if k in mine else "bcftools"
        print(f"    {len(unexplained)} without an explanation, such as {':'.join(map(str, k))}, only in {side}")
    return bool(unexplained)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--work", help="directory for the temporary directory")
    args = parser.parse_args()
    bcftools = Bcftools(args.bcftools)
    with tempfile.TemporaryDirectory(prefix="oracle-bcftools-", dir=args.work) as work:
        at = lambda name: os.path.join(work, name)
        make_cohort.create(work, seed=args.seed)
        cohort = load(work, technologies=("wgs",))
        describe(cohort, work)
        oracle = Oracle(cohort)
        files = {"panel": at("panel.bed"), "exome": at("exome.bed")}
        attributes = {s: cohort.attribute("status").get(s) for s in cohort.samples}
        for name, chosen in {"men": lambda s: cohort.sex[s] == "M", "women": lambda s: cohort.sex[s] == "F",
                             "cases": lambda s: attributes[s] == "case",
                             "controls": lambda s: attributes[s] == "control"}.items():
            files[name] = at(name)
            make_cohort.write(work, name, "".join(f"{s}\n" for s in cohort.samples if chosen(s)))
        # bcftools expects sorted, plain BED files.
        for name in ("panel", "exome"):
            with open(files[name]) as lines:
                rows = [line.split("\t")[:3] for line in lines if "\t" in line]
            order = list(make_cohort.LENGTHS)
            rows.sort(key=lambda r: (order.index(r[0]), int(r[1]), int(r[2])))
            files[name] = at(f"{name}.sorted.bed")
            make_cohort.write(work, f"{name}.sorted.bed", "".join("\t".join(r).rstrip("\n") + "\n" for r in rows))
        split = at("split.vcf")
        bcftools.run("norm", "-m", "-any", "-o", split, at("wgs.vcf"))
        assert bcftools.keys(open(split).read()) == set(cohort.alleles), "the alleles differ"
        failed = 0
        for name, expression, what, rule in GENOTYPE_CHECKS:
            what = [w.format(**files) for w in (["-i", what] if isinstance(what, str) else what)]
            theirs = bcftools.keys(bcftools.run("view", "-H", *what, split))
            shown = " ".join(what).replace(work + os.sep, "")
            failed += report(name, expression, shown, rule, cohort, set(oracle.select(expression)[0]), theirs)
        cohort = load(work)
        describe(cohort, work)
        subset = annotated_alleles(cohort, work)
        oracle = Oracle(cohort)
        bcftools.run("view", "-m2", "-M2", "-o", at("single.vcf"), at("annotation.vcf"))
        for name, expression, what, rule in ANNOTATION_CHECKS:
            theirs = bcftools.keys(bcftools.run("+split-vep", at("single.vcf"), "-d", "-c", SPLIT_COLUMNS, "-i", what))
            mine = set(oracle.select(expression)[0]) & subset
            failed += report(name, expression, what, rule, cohort, mine, theirs & subset)
    total = len(GENOTYPE_CHECKS) + len(ANNOTATION_CHECKS)
    print("\nRules by which the tools differ:")
    for name, (text, _) in RULES.items():
        print(f"  {name}: {text}")
    print(f"\n{total} checks, {failed} failed")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
