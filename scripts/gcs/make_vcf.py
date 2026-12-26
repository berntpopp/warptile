#!/usr/bin/env python3
"""Writes a small random cohort VCF. usage: make_vcf.py SAMPLES SITES [BATCH]

Every BATCH has other samples and other sites."""
import random
import sys

samples, sites = int(sys.argv[1]), int(sys.argv[2])
batch = int(sys.argv[3]) if len(sys.argv) > 3 else 0
rng = random.Random(7 + batch)
prefix = f"B{batch}S" if batch else "S"
print("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>")
print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
print('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">')
print('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">')
names = "\t".join(f"{prefix}{i:03}" for i in range(samples))
print(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{names}")
pos = 10_000
for _ in range(sites):
    pos += rng.randint(1, 900)
    ref, alt = rng.choice([("A", "G"), ("C", "T"), ("G", "GA"), ("TCA", "T"), ("C", "A,G")])
    freq = 0.5 if samples == 1 else rng.choice([0.02, 0.1, 0.4])
    top = alt.count(",") + 1
    cells = []
    for _ in range(samples):
        calls = [str(rng.randint(1, top)) if rng.random() < freq else "0" for _ in "12"]
        gt = "./." if rng.random() < 0.03 else "/".join(sorted(calls))
        cells.append(f"{gt}:{rng.randint(5, 99)}:{rng.randint(4, 60)}")
    print(f"chr1\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:GQ:DP\t" + "\t".join(cells))
