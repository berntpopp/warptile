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

from language import FilterError, Language, compare, kleene, read_definitions
from model import IMPACTS, LOFS, READINGS, Entry, bare, is_het, is_hom, load

ORDERS = {"impact": IMPACTS, "lof": LOFS}


class Oracle:
    def __init__(self, cohort, groups=(), definitions=()):
        self.cohort = cohort
        self.language = Language(cohort, groups, definitions)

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
            if function == "frac":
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

    def count(self, samples, allele):
        """Samples that meet the condition, and samples with a copy of the locus."""
        count = present = 0
        for name in samples.names:
            if not self.cohort.has_copy(name, allele):
                continue
            present += 1
            if samples.technology is None:
                call = allele.resolved[name]
            else:
                call = self.cohort.call_of(allele, name, samples.technology)
            depth = None
            track = self.cohort.coverage.get(name)
            if samples.uses_depth and track:
                depth = tuple(track.reaches(allele.chrom, allele.pos, level) for level in samples.levels)
            key = (call.own, call.other, call.unknown, call.gq, call.passed, depth)
            if key not in samples.memo:
                samples.memo[key] = kleene(samples.condition, lambda a: genotype_holds(a, call, samples.levels, depth))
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


def genotype_holds(node, call, levels, depth):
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
    args = parser.parse_args()
    if args.readings:
        for name, text in READINGS.items():
            print(f"{name}: {text}")
        return
    if args.expression is None:
        parser.error("COHORT_DIR and EXPR are needed")
    definitions = args.define + (read_definitions(args.definitions) if args.definitions else [])
    try:
        oracle = Oracle(load(args.cohort), args.group, definitions)
        selected, unknown = oracle.select(args.expression)
    except FilterError as e:
        sys.exit(f"error: {e}")
    print("CHROM\tPOS\tREF\tALT\tGENE")
    for key, genes in selected.items():
        print(*key, ",".join(sorted(genes)) or ".", sep="\t")
    print(f"{len(selected)} selected, {len(unknown)} unknown", file=sys.stderr)


if __name__ == "__main__":
    main()
