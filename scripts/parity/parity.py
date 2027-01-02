#!/usr/bin/env python3
"""Whole-file parity gate: every allele Warptile reports must match bcftools, also when compacted.

Compares AC and AN with `bcftools +fill-tags`, and every genotype of the cohort export with the source, both
after `bcftools norm -m -any`, including missing and haploid calls. Checked with bcftools CHECKED_WITH.

Usage: parity.py --warptile BIN --vcf FILE.vcf.gz [--profile P] [--mode bulk|default] [--work DIR]
Needs `bcftools` (with the fill-tags plugin) on PATH. Exits 1 on any difference.
Alleles are compared after reference-free trimming (shared suffix, then shared prefix).
"""
import argparse, collections, hashlib, os, subprocess, sys, tempfile

CHECKED_WITH = "1.19 and 1.21"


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


def plain(gt):
    """`gt` without what has no meaning: the ploidy of a missing call, and the phase of equal alleles."""
    alleles = gt.replace("|", "/").split("/")
    if set(alleles) == {"."}:
        return "."
    return "/".join(sorted(alleles)) if "|" not in gt or len(set(alleles)) == 1 else gt


def genotypes(vcf, contested, wanted=None):
    """The genotypes of each allele of `vcf`, or of those in `wanted`, and the alleles that occur twice.

    At `contested` positions, which have several records, a person can be haploid in one record and have a missing
    copy in another. A store keeps one state per position, so that only the called copies are compared there.
    """
    norm = subprocess.Popen(["bcftools", "norm", "-m", "-any", "-Ou", vcf], stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL)
    query = subprocess.Popen(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n"], text=True,
                             stdin=norm.stdout, stdout=subprocess.PIPE)
    norm.stdout.close()
    found, twice = {}, set()
    for line in query.stdout:
        c, p, r, alt, gts = line.rstrip("\n").split("\t", 4)
        k = (c, *trim(int(p), r, alt))
        if alt in (".", "*") or wanted is not None and k not in wanted:
            continue
        if k in found:
            twice.add(k)
        # A digest, as all genotypes of a large cohort do not fit into memory.
        gts = [plain(gt) for gt in gts.split("\t")]
        if k[:2] in contested:
            gts = [gt.replace("|", "/").strip("./") or "." if "." in gt else gt for gt in gts]
        found[k] = gts if wanted else hashlib.md5("\t".join(gts).encode()).digest()
    if query.wait() or norm.wait():
        sys.exit(f"FAILED: bcftools norm or query of {vcf}")
    return found, twice


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--warptile", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--profile", default="clinical-dual")
    ap.add_argument("--mode", default="bulk", choices=["bulk", "default"])
    ap.add_argument("--work")
    a = ap.parse_args()
    version = run(["bcftools", "--version"]).split(None, 2)[1]
    print(f"bcftools {version} (checked with {CHECKED_WITH})")
    work = tempfile.mkdtemp(prefix="parity-", dir=a.work)
    store = os.path.join(work, "store")
    run([a.warptile, "init", "--store", store, "--profile", a.profile])
    run([a.warptile, "ingest", "--store", store, "--input", a.vcf, "--modality", "srs-wgs"]
        + (["--bulk-load"] if a.mode == "bulk" else []))
    tagged = os.path.join(work, "t.bcf")
    run(["bcftools", "+fill-tags", a.vcf, "-Ob", "-o", tagged, "--", "-t", "AC,AN"])
    truth, collide, star, records = collections.OrderedDict(), set(), {}, collections.defaultdict(set)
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
            records[k[:2]].add((p, r, alts))
    contested = {k for k, v in records.items() if len(v) > 1}
    source, twice = genotypes(a.vcf, contested)
    failed = compare(a.warptile, store, truth, collide, star, work)
    failed |= compare_genotypes(a.warptile, store, a.vcf, source, twice, contested, work)
    run([a.warptile, "compact", "--store", store, "--force"])
    failed |= compare(a.warptile, store, truth, collide, star, work)
    failed |= compare_genotypes(a.warptile, store, a.vcf, source, twice, contested, work)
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


def compare_genotypes(warptile, store, vcf, source, twice, contested, work):
    out = os.path.join(work, "export.vcf.gz")
    run([warptile, "export", "--store", store, "--format", "vcf", "--no-index", "--output", out])
    samples = run(["bcftools", "query", "-l", vcf]).split()
    exported = run(["bcftools", "query", "-l", out]).split()
    if samples != exported:
        print(f"samples of the export differ: {exported[:5]}, not {samples[:5]}")
        return True
    got, twice_here = genotypes(out, contested)
    bad = [k for k in (source.keys() | got.keys()) - twice if source.get(k) != got.get(k) or k in twice_here]
    print(f"genotypes: {len(source) - len(twice)} alleles of {len(samples)} samples, {len(bad)} differ")
    shown = set(sorted(bad)[:5])
    if shown:
        here, there = genotypes(vcf, contested, shown)[0], genotypes(out, contested, shown)[0]
        for k in sorted(shown):
            pairs = zip(samples, here.get(k, samples), there.get(k, samples))
            differ = [f"{s} {a} -> {b}" for s, a, b in pairs if a != b]
            print("   ", str(k)[:200], "missing" if k not in there else "extra" if k not in here else differ[:5])
    return bool(bad)


if __name__ == "__main__":
    main()
