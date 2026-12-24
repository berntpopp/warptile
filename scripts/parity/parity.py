#!/usr/bin/env python3
"""Whole-file parity gate: every allele Warptile reports must match bcftools, also when compacted.

Usage: parity.py --warptile BIN --vcf FILE.vcf.gz [--profile P] [--mode bulk|default] [--work DIR]
Needs `bcftools` (with the fill-tags plugin) on PATH. Exits 1 on any difference.
Alleles are compared after reference-free trimming (shared suffix, then shared prefix).
"""
import argparse, collections, os, subprocess, sys, tempfile


def trim(pos, ref, alt):
    if alt[:1] in "<*." or "[" in alt or "]" in alt:
        return pos, ref, alt
    ref, alt = ref.upper(), alt.upper()
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        pos, ref, alt = pos + 1, ref[1:], alt[1:]
    return pos, ref, alt


def run(cmd):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if p.returncode:
        sys.exit(f"FAILED ({p.returncode}): {' '.join(cmd)}\n{p.stderr[-2000:]}")
    return p.stdout


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--warptile", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--profile", default="clinical-dual")
    ap.add_argument("--mode", default="bulk", choices=["bulk", "default"])
    ap.add_argument("--work")
    a = ap.parse_args()
    work = tempfile.mkdtemp(prefix="parity-", dir=a.work)
    store = os.path.join(work, "store")
    run([a.warptile, "init", "--store", store, "--profile", a.profile])
    run([a.warptile, "ingest", "--store", store, "--input", a.vcf, "--modality", "srs-wgs"]
        + (["--bulk-load"] if a.mode == "bulk" else []))
    tagged = os.path.join(work, "t.bcf")
    run(["bcftools", "+fill-tags", a.vcf, "-Ob", "-o", tagged, "--", "-t", "AC,AN"])
    truth, collide, star = collections.OrderedDict(), set(), {}
    for line in run(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%AC\t%AN\n", tagged]).splitlines():
        c, p, r, alts, acs, an = line.split("\t")
        if alts == ".":
            continue
        for alt, ac in zip(alts.split(","), acs.split(",")):
            if alt == "*":
                star[(c, int(p))] = star.get((c, int(p)), 0) + int(ac)
                continue
            k = (c, *trim(int(p), r, alt))
            if k in truth:
                collide.add(k)
            truth[k] = (int(ac), int(an))
    failed = compare(a.warptile, store, truth, collide, star, work)
    run([a.warptile, "compact", "--store", store, "--force"])
    failed |= compare(a.warptile, store, truth, collide, star, work)
    print("PARITY FAILED" if failed else "PARITY OK")
    sys.exit(failed)


def compare(warptile, store, truth, collide, star, work):
    got = {}
    for c in sorted({k[0] for k in truth}):
        out = os.path.join(work, f"{c}.tsv")
        run([warptile, "query", "--store", store, "--mode", "summary", "--contig", c, "--out", out])
        rows = open(out).read().splitlines()
        col = {n: i for i, n in enumerate(rows[0].split("\t"))}
        for line in rows[1:]:
            f = line.split("\t")
            k = (f[col["CHROM"]], *trim(int(f[col["POS"]]), f[col["REF"]], f[col["ALT"]]))
            got[k] = (int(f[col["AC"]]), int(f[col["AN"]]))
    bad = collections.defaultdict(list)
    for k, t in truth.items():
        if k in collide:
            continue
        g = got.get(k)
        if g is None:
            bad["missing"].append((k, t))
        elif g[0] != t[0]:
            bad["AC"].append((k, t, g))
        elif g[1] != t[1]:
            bad["AN"].append((k, t, g))
    bad["extra"] = [(k, got[k]) for k in got if k not in truth]
    print(f"alleles={len(truth)} reported={len(got)} merged_duplicates={len(collide)} star_sites={len(star)} store={store}")
    failed = False
    for name in ("missing", "extra", "AC", "AN"):
        print(f"{name}: {len(bad[name])}")
        for x in bad[name][:5]:
            print("   ", str(x)[:300])
        failed |= bool(bad[name])
    return failed


if __name__ == "__main__":
    main()
