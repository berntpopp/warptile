"""Compares two association tables: compare_plink.py WARPTILE PLINK2.

Joins by position and alleles, and prints the largest differences of BETA and P. PLINK 2 counts the
allele in its column A1, which may be the reference allele.
"""
import sys


def read(path):
    with open(path) as lines:
        head = next(lines).lstrip("#").split()
        for line in lines:
            yield dict(zip(head, line.split()))


def key(row):
    return row["CHROM"].removeprefix("chr"), row["POS"], row["REF"], row["ALT"]


ours = {key(row): row for row in read(sys.argv[1])}
beta, p, only_one, seen, unlike = [], [], 0, 0, []
for row in read(sys.argv[2]):
    mine = ours.get(key(row))
    if mine is None:
        only_one += 1
        continue
    seen += 1
    if (mine["P"] == "NA") != (row["P"] == "NA"):
        unlike.append((mine["P"], row["P"], *key(row), row.get("ERRCODE")))
        continue
    if row["P"] == "NA":
        continue
    theirs = float(row["BETA"]) * (1 if row["A1"] == row["ALT"] else -1)
    beta.append(abs(float(mine["BETA"]) - theirs) / max(abs(theirs), 1e-12))
    p.append(abs(float(mine["P"]) - float(row["P"])) / max(float(row["P"]), 1e-300))
print(f"{seen} shared, {len(ours) - seen} only here, {only_one} only in PLINK 2")
print(f"{len(unlike)} with a value from one tool only", *unlike[:3])
for name, values in (("BETA", beta), ("P", p)):
    values.sort()
    if values:
        print(f"{name}: median {values[len(values) // 2]:.1e}, largest {values[-1]:.1e} (relative)")
