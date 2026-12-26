#!/usr/bin/env python3
"""Checks what one read of a store showed while others changed it.

usage: visible.py SUMMARY.tsv MIN_BATCHES BATCH.vcf...

Every batch was imported in one step, so each must be there with all of its alleles or not at all,
and a batch of which only some alleles are listed was hidden in part."""
import sys


def carried(path):
    out = set()
    for line in open(path):
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        calls = {a for cell in fields[9:] for a in cell.split(":")[0].split("/")}
        for number, alt in enumerate(fields[4].split(","), 1):
            if str(number) in calls:
                out.add((int(fields[1]), fields[3], alt))
    return out


with open(sys.argv[1]) as table:
    names = next(table).rstrip("\n").split("\t")
    rows = [dict(zip(names, line.rstrip("\n").split("\t"))) for line in table]
shown = {(int(r["POS"]), r["REF"], r["ALT"]) for r in rows if r["AC"] != "0"}
batches = {path: carried(path) for path in sys.argv[3:]}
present = 0
for path, alleles in batches.items():
    others = set().union(*(a for p, a in batches.items() if p != path))
    own = alleles - others
    assert len(own) > 50, path
    if own & shown:
        assert own <= shown, f"{path}: {len(own - shown)} of {len(own)} alleles are hidden"
        present += 1
assert present >= int(sys.argv[2]), f"only {present} batches are there"
assert shown <= set().union(*batches.values()), "alleles of nobody"
print(present)
