#!/usr/bin/env python3
"""Compare the filter language of a `warptile` binary with the oracle.

Usage: compare.py WARPTILE [--seed N] [--random N] [--ingest bulk|default]
                  [--profile PROFILE] [--work DIR] [--show N]

Makes a cohort, imports it into a store in a new temporary directory, and runs
  1. the counts, genes and numbers of `query --mode summary`, which show errors of the import,
  2. every line of expressions.txt, 3. every line of errors.txt, which must be refused,
  4. random expressions
through both. Exit code 1 if anything differs. Differences under a reading that the specification leaves
open (`;; unclear`, see `oracle.py --readings`) are marked and counted apart, but are differences.
"""
import argparse, concurrent.futures, os, sys, tempfile
from collections import Counter

import make_cohort
from language import FilterError, read_definitions
from model import load
from oracle import Oracle
from random_expressions import generate
from store import NUMERIC_FIELDS, TEXT_FIELDS, Failed, Store, read_table

HERE = os.path.dirname(os.path.abspath(__file__))
OPTIONS = ("group", "define", "definitions", "unclear", "reason")
PROFILES = ("clinical-dual", "biobank-dual", "locus-bcf", "locus-gt")
EMPTY = ("", ".", "NA")


class Case:
    def __init__(self, line):
        self.expression, *options = (part.strip() for part in line.split(";;"))
        self.options = {name: [] for name in OPTIONS}
        for option in options:
            name, _, value = option.partition(" ")
            self.options[name].append(value.strip())
        # The only number that differs between the genes of an allele.
        if "REVEL" in self.expression and not self.options["unclear"]:
            self.options["unclear"].append("numbers")

    def __str__(self):
        used = [f"--{n} {v!r}" for n in ("group", "define", "definitions") for v in self.options[n]]
        return " ".join([self.expression] + used)


def read_cases(name):
    with open(os.path.join(HERE, name)) as lines:
        return [Case(line.rstrip("\n")) for line in lines if line.strip() and not line.startswith("#")]


def ask_oracle(cohort, case):
    """(selected, unknown), or the text of the error."""
    o = case.options
    try:
        files = [d for path in o["definitions"] for d in read_definitions(os.path.join(cohort.directory, path))]
        return Oracle(cohort, o["group"], o["define"] + files).select(case.expression)
    except FilterError as e:
        return str(e)


def ask_warptile(store, case, out):
    """({allele: genes}, status), or the text of the error."""
    o = case.options
    if os.path.exists(out):
        os.remove(out)
    try:
        status = store.run("where", expression=case.expression, out=out, groups=o["group"],
                           definitions=o["define"], definition_files=o["definitions"])
    except Failed as e:
        return str(e)
    selected = {}
    for row in read_table(out):
        key = (row["CHROM"], int(row["POS"]), row["REF"], row["ALT"])
        if key in selected:
            raise RuntimeError(f"{case}: {key} is listed twice")
        selected[key] = frozenset(g for g in row.get("GENE", "").split(",") if g not in EMPTY)
    return selected, status


def differences(expected, found):
    """Texts that describe how two results differ."""
    if isinstance(expected, str) and isinstance(found, str):
        return []
    if isinstance(expected, str):
        return [f"accepted, but must be refused: {expected}"]
    if isinstance(found, str):
        return [f"refused, but valid: {found.splitlines()[0]}"]
    (selected, unknown), (own, status) = expected, found
    out = []
    name = lambda key: ":".join(map(str, key))
    lost, extra = [k for k in selected if k not in own], [k for k in own if k not in selected]
    for text, keys in (("not selected", lost), ("selected, but should not be", extra)):
        if keys:
            out.append(f"{len(keys)} alleles {text}, such as {', '.join(map(name, keys[:3]))}")
    genes = [k for k in selected if k in own and selected[k] != own[k]]
    if genes:
        k = genes[0]
        out.append(f"{len(genes)} alleles with other genes, such as {name(k)}: "
                   f"{sorted(own[k])} instead of {sorted(selected[k])}")
    if status.get("selected") != len(own):
        out.append(f"the status has selected={status.get('selected')}, the table {len(own)} rows")
    if status.get("unknown") != len(unknown):
        out.append(f"unknown={status.get('unknown')} instead of {len(unknown)}")
    return out


def check_import(store, cohort, out):
    """Compares what `query --mode summary` says about every allele. Returns texts of differences."""
    wrong, seen = Counter(), set()
    example = {}

    def expect(what, key, got, wanted):
        close = isinstance(got, float) and isinstance(wanted, float) and abs(got - wanted) <= 2e-6 * abs(wanted)
        if got != wanted and not close:
            wrong[what] += 1
            example.setdefault(what, f"{':'.join(map(str, key))} has {got}, expected {wanted}")

    def number(text):
        return None if text in EMPTY else float(text)

    for contig in make_cohort.LENGTHS:
        store.run("summary", contig=contig, out=out)
        for row in read_table(out):
            key = (row["CHROM"], int(row["POS"]), row["REF"], row["ALT"])
            allele = cohort.alleles.get(key)
            if allele is None:
                expect("extra alleles", key, "a row", "none")
                continue
            seen.add(key)
            stats = allele.stats
            for column, name in (("AC", "ac"), ("AN", "an"), ("CARRIERS", "carriers")):
                expect(column, key, int(row[column]), stats[name])
            hwe = None if stats["hwe"] is None else float(stats["hwe"])
            expect("HWE", key, number(row["HWE_MID_P"]), hwe)
            genes = {g for g in row["GENE"].split(",") if g not in EMPTY}
            expect("genes", key, genes, {e.gene for e in allele.entries if e.gene})
            listed = ["" if g in EMPTY else g for g in row["GENE"].split(",")]

            def per_gene(field, read, value):
                """One cell stands for all genes that are listed."""
                cells = [read(c) for c in row[field].split(";")]
                cells = cells * len(listed) if len(cells) == 1 else cells
                own = Counter(zip(listed, cells, strict=True))
                expect(field, key, own, Counter((e.gene or "", value(e)) for e in allele.entries)
                       if allele.entries else Counter({("", read("NA")): 1}))

            for field in NUMERIC_FIELDS:
                largest = lambda e: float(e.numbers[field]) if field in e.numbers else None
                per_gene(field, lambda c: None if c in EMPTY else float(c), largest)
            for field in TEXT_FIELDS:
                texts = lambda e: frozenset(e.texts.get(field) or ())
                per_gene(field, lambda c: frozenset() if c in EMPTY else frozenset(c.split(",")), texts)
    for key in sorted(set(cohort.alleles) - seen):
        expect("missing alleles", key, "no row", "a row")
    return [f"{what}: {count} differ; {example[what]}" for what, count in wrong.items()]


def run_cases(title, cases, store, cohort, out, show, must_fail=False):
    """Returns the numbers of differences without and with an open reading."""
    counts = Counter()
    pool = concurrent.futures.ThreadPoolExecutor(os.cpu_count())
    answers = [pool.submit(ask_warptile, store, case, f"{out}.{i}") for i, case in enumerate(cases)]
    for case, answer in zip(cases, answers):
        expected = ask_oracle(cohort, case)
        # Some profiles do not have all fields.
        if isinstance(expected, str) != must_fail and (must_fail or not cohort.profile.startswith("locus")):
            raise SystemExit(f"error in the oracle's own list: {case}: {expected}")
        found = differences(expected, answer.result())
        if not found:
            continue
        notes = [f"open reading: {r}" for r in case.options["unclear"]]
        counts["open" if notes else "clear"] += 1
        if sum(counts.values()) <= show:
            print(f"  {case}{''.join(f'  [{n}]' for n in notes)}")
            for text in found + case.options["reason"][:1]:
                print(f"      {text}")
    print(f"{title}: {len(cases)} run, {counts['clear']} differ, and {counts['open']} more under open readings")
    return counts["clear"], counts["open"]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("warptile")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--random", type=int, default=300)
    parser.add_argument("--ingest", choices=("bulk", "default"), default="bulk")
    parser.add_argument("--profile", choices=PROFILES, default="clinical-dual")
    parser.add_argument("--work", help="directory for the temporary directory")
    parser.add_argument("--show", type=int, default=20, help="differences to print per part")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="filter-oracle-", dir=args.work) as work:
        directory = os.path.join(work, "cohort")
        make_cohort.create(directory, seed=args.seed)
        cohort = load(directory)
        cohort.profile, cohort.bulk = args.profile, args.ingest == "bulk"
        store, out = Store(args.warptile, directory, os.path.join(work, "store")), os.path.join(work, "out.tsv")
        failures = store.build(args.ingest == "bulk", args.profile)
        for action, message in failures.items():
            print(f"`{action}` failed: {message.splitlines()[0]}")
        found = check_import(store, cohort, out)
        print(f"import: {len(cohort.alleles)} alleles, {len(found)} columns differ")
        for text in found:
            print(f"  {text}")
        if isinstance(ask_warptile(store, Case("pos >= 1"), out), str):
            sys.exit("`pos >= 1` was refused, so this binary has no filter language, or other options than "
                     f"`command` in store.py: {ask_warptile(store, Case('pos >= 1'), out)}")
        drawn = [Case(text) for text in generate(cohort, args.random, args.seed)]
        results = [run_cases("expressions.txt", read_cases("expressions.txt"), store, cohort, out, args.show),
                   run_cases("errors.txt", read_cases("errors.txt"), store, cohort, out, args.show, must_fail=True),
                   run_cases("random", drawn, store, cohort, out, args.show)]
    if failures or found or any(sum(r) for r in results):
        sys.exit("DIFFERENT")
    print("EQUAL")


if __name__ == "__main__":
    main()
