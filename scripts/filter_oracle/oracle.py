#!/usr/bin/env python3
"""Evaluate one expression of the filter language, slowly and directly from the input files.

Usage: oracle.py COHORT_DIR EXPR [--group NAME=EXPR] [--define NAME=EXPR] [--definitions FILE]
       oracle.py --readings

COHORT_DIR is the output of make_cohort.py. Prints CHROM POS REF ALT GENE of the selected alleles and,
on standard error, the numbers of selected and unknown alleles. GENE lists the genes for which the
expression held. This implementation shares nothing with that of Warptile. `--readings` explains how it
reads the rules that the specification leaves open.
"""
import argparse, sys
from fractions import Fraction

from language import LARGEST_DEPTH, NUMBERS, FilterError, Language, compare, compare_least, kleene, read_definitions
from model import IMPACTS, LOFS, READINGS, Call, Entry, bare, is_het, is_hom, is_witness, load

ORDERS = {"impact": IMPACTS, "lof": LOFS}


class Oracle:
    def __init__(self, cohort, groups=(), definitions=(), tested=None):
        self.cohort = cohort
        self.language = Language(cohort, groups, definitions, tested)

    def select(self, text):
        """Selected alleles as {(chrom, pos, ref, alt): genes}, and the set of unknown ones."""
        node = self.language.parse(text)
        selected, unknown = {}, set()
        for key, allele in self.cohort.alleles.items():
            counts = {}
            genes, undecided = [], False
            for entry in allele.entries or [Entry()]:
                value = kleene(node, lambda atom: self.holds(atom, allele, entry, counts))
                if value:
                    genes.append(entry.gene or "")
                undecided |= value is None
            if genes:
                selected[key] = frozenset(genes) - {""}
            elif undecided:
                unknown.add(key)
        return selected, unknown

    def holds(self, node, allele, entry, counts):
        kind = node[0]
        if kind == "samples":
            _, function, samples, op, number = node
            if id(samples) not in counts:
                counts[id(samples)] = self.count(samples, allele)
            count, present = counts[id(samples)]
            if function in NUMBERS and function != "callrate":
                calls = [(n, self.call(allele, n, samples.technology)) for n in samples.names]
                value = self.cohort.statistics(allele, calls)[function]
                return None if value is None else compare(value, op, number)
            if function in ("frac", "callrate"):
                if not present:
                    return None
                count = Fraction(count, present)
            return compare(count, op, number)
        if kind == "bed":
            start = allele.pos - 1
            return node[1].overlaps(allele.chrom, start, start + len(allele.ref), node[2])
        value = field_value(allele, entry, node[1])
        if kind == "missing":
            return value is None
        if value is None:
            return None
        if kind == "in":
            return bool(value & node[2]) if isinstance(value, set) else value in node[2]
        if isinstance(value, set):
            return (node[3] in value) == (node[2] == "==")
        return compare(value, node[2], node[3])

    def call(self, allele, name, technology):
        return allele.resolved[name] if technology is None else self.cohort.call_of(allele, name, technology)

    def count(self, samples, allele):
        """Samples that meet the condition, and samples with a copy of the locus."""
        count = present = 0
        for name in samples.names:
            if not self.cohort.has_copy(name, allele):
                continue
            present += 1
            call = self.call(allele, name, samples.technology)
            depth = None
            track = self.cohort.coverage.get(name)
            if samples.uses_depth and track:
                depth = tuple(track.reaches(allele.chrom, allele.pos, level) for level in samples.levels)
            key = (call.own, call.other, call.unknown, call.gq, call.passed, call.dp, call.ad, call.listed,
                   call.fraction, depth)
            if key not in samples.memo:
                samples.memo[key] = kleene(samples.condition, lambda a: genotype_holds(
                    a, call, samples.levels, depth, self.cohort))
            count += samples.memo[key] is True
        return count, present


def field_value(allele, entry, name):
    """Value of a field; `None` if it is missing. Sets are missing if they are empty."""
    if name == "chrom":
        return bare(allele.chrom)
    if name in ("pos", "ref", "alt", "type"):
        return getattr(allele, name)
    if name in allele.stats:
        return allele.stats[name]
    if name in ("gene", "gene_id"):
        return getattr(entry, name)
    if name in ORDERS:
        value = getattr(entry, name)
        return None if value is None else ORDERS[name].index(value)
    if name == "effect":
        return entry.effect or None
    if name in entry.numbers:
        return entry.numbers[name]
    return entry.texts.get(name) or None


def step(fraction):
    """Number of steps of 1 / 65535, rounded half up."""
    return (fraction * 65535 + Fraction(1, 2)).__floor__()


def reads_hold(node, call, rounded):
    """`dp`, `ad` and `ab` of a carrier."""
    dp, ad = call.dp, call.ad
    if rounded and dp is None:
        ad = None
    if rounded and not dp and ad:
        ad = None  # no fraction of 0 reads
    share = min(Fraction(ad, dp), Fraction(1)) if ad is not None and dp else None
    if node[0] == "missing":
        return {"dp": dp, "ad": ad, "ab": share}[node[1]] is None
    _, name, op, limit = node
    if name == "ab":
        if share is None:
            return None
        return compare(step(share), op, step(limit)) if rounded and dp >= LARGEST_DEPTH else compare(share, op, limit)
    value = dp if name == "dp" else ad
    if value is None:
        return None
    if rounded and name == "dp" and dp >= LARGEST_DEPTH:
        return compare_least(LARGEST_DEPTH, op, limit)
    if rounded and name == "ad" and ad > dp:
        return compare_least(min(dp, LARGEST_DEPTH) + 1, op, limit)
    if rounded and name == "ad" and dp >= LARGEST_DEPTH:
        least = (step(share) - Fraction(1, 2)) / 65535 * LARGEST_DEPTH
        return compare_least(max(0, least.__ceil__()), op, limit)
    return compare(value, op, limit)


def reads_of_others_hold(node, call, cohort):
    """`dp`, `ad` and `ab` of a call without the allele, as far as the store has them."""
    if call.listed is None:
        return None
    if is_witness(call.dp, call.ad) or not cohort.bulk and cohort.profile == "clinical-dual":
        # A witness does not tell a DP of 0 from a missing one.
        dp = call.dp or None if is_witness(call.dp, call.ad) else call.dp
        return reads_hold(node, Call(dp=dp, ad=call.ad), False)
    if not cohort.bulk or cohort.profile == "locus-gt":
        # The calls of chrM with reads of the allele are kept with their fraction.
        return reads_hold(node, call, True) if call.fraction and cohort.rounded else None
    has_ad, has_dp = call.listed
    if node[0] == "missing":
        return False if (has_ad if node[1] == "ad" else has_dp) else None
    _, name, op, limit = node
    if name == "dp" or not (has_ad if name == "ad" else has_dp):
        return None
    # Fewer than 2 reads and less than 3 % of all. One value on each side of the limit and itself are enough.
    end = Fraction(3, 100)
    possible = [0, 1] if name == "ad" else [v for v in (0, limit / 2, limit, (limit + end) / 2) if v < end]
    found = {compare(v, op, limit) for v in possible}
    return found.pop() if len(found) == 1 else None


def genotype_holds(node, call, levels, depth, cohort):
    if node[0] == "flag":
        return {
            "carrier": call.own > 0, "het": is_het(call), "hom": is_hom(call), "called": call.called,
            "noncarrier": call.called and call.own == 0, "nocall": not call.called,
            "pass": call.passed if call.own else None,
        }[node[1]]
    if node[1] == "depth":
        if node[0] == "missing":
            return depth is None
        return None if depth is None else depth[levels.index(node[3])]
    if node[1] in ("dp", "ad", "ab"):
        if call.own:
            return reads_hold(node, call, cohort.rounded)
        return reads_of_others_hold(node, call, cohort) if call.called else None
    if node[0] == "missing":
        return call.gq is None if call.own else None
    return None if not call.own or call.gq is None else compare(call.gq, node[2], node[3])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("cohort", nargs="?")
    parser.add_argument("expression", nargs="?")
    parser.add_argument("--group", action="append", default=[], metavar="NAME=EXPR")
    parser.add_argument("--define", action="append", default=[], metavar="NAME=EXPR")
    parser.add_argument("--definitions", metavar="FILE")
    parser.add_argument("--readings", action="store_true")
    parser.add_argument("--profile", default="clinical-dual")
    parser.add_argument("--ingest", choices=("bulk", "default"), default="bulk")
    args = parser.parse_args()
    if args.readings:
        for name, text in READINGS.items():
            print(f"{name}: {text}")
        return
    if args.expression is None:
        parser.error("COHORT_DIR and EXPR are needed")
    definitions = args.define + (read_definitions(args.definitions) if args.definitions else [])
    try:
        cohort = load(args.cohort)
        cohort.profile, cohort.bulk = args.profile, args.ingest == "bulk"
        oracle = Oracle(cohort, args.group, definitions)
        selected, unknown = oracle.select(args.expression)
    except FilterError as e:
        sys.exit(f"error: {e}")
    print("CHROM\tPOS\tREF\tALT\tGENE")
    for key, genes in selected.items():
        print(*key, ",".join(sorted(genes)) or ".", sep="\t")
    print(f"{len(selected)} selected, {len(unknown)} unknown", file=sys.stderr)


if __name__ == "__main__":
    main()
