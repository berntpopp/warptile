"""Writes genome.fa, alleles.vcf and expected.tsv, the identifiers by ga4gh.vrs 2.3.3."""
import random, sys
from ga4gh.core import ga4gh_identify, sha512t24u
from ga4gh.vrs import models, normalize
from ga4gh.vrs.dataproxy import _DataProxy
n = int(sys.argv[1])
r = random.Random(11)
def genome():
    out = []
    while len(out) < 40 * n:
        kind = r.random()
        if kind < 0.5: out += r.choices("ACGT", k=r.randint(1, 20))
        else: out += r.choices("ACGT", k=r.randint(1, 5)) * r.randint(2, 9)
    return "".join(out)
seqs = {c: genome() for c in ("chr1", "chr2")}
acc = {c: "SQ." + sha512t24u(s.encode()) for c, s in seqs.items()}
class Proxy(_DataProxy):
    def get_sequence(self, identifier, start=None, end=None):
        c = next(c for c, a in acc.items() if identifier.endswith(a)); return seqs[c][start:end]
    def get_metadata(self, identifier):
        c = next(c for c, a in acc.items() if identifier.endswith(a)); return {"length": len(seqs[c]), "aliases": [f"ga4gh:{acc[c]}"]}
proxy = Proxy()
rows = []
for c, s in seqs.items():
    pos = 0
    while True:
        pos += r.randint(1, 60)
        if pos + 40 > len(s): break
        k = r.random()
        if k < 0.3: ref = s[pos]; alt = r.choice([b for b in "ACGT" if b != ref])
        elif k < 0.55: ref = s[pos:pos + 1 + r.randint(1, 12)]; alt = ref[0]
        elif k < 0.8:
            ref = s[pos]; m = r.randint(1, 12)
            alt = ref + (s[pos + 1:pos + 1 + m] if r.random() < 0.7 else "".join(r.choices("ACGT", k=m)))
        else:
            ref = s[pos:pos + r.randint(1, 6)]; alt = "".join(r.choices("ACGT", k=r.randint(1, 6)))
            if ref == alt: continue
        rows.append((c, pos, ref, alt))
with open("genome.fa", "w") as f:
    for c, s in seqs.items():
        s = "".join(b.lower() if r.random() < 0.3 else b for b in s)
        f.write(f">{c} test\n"); f.writelines(s[i:i + 70] + "\n" for i in range(0, len(s), 70))
with open("alleles.vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n##contig=<ID=chr1>\n##contig=<ID=chr2>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
    for i, (c, p, ref, alt) in enumerate(rows): f.write(f"{c}\t{p + 1}\ta{i}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t0/1\n")
with open("expected.tsv", "w") as f:
    for c, p, ref, alt in rows:
        a = models.Allele(location=models.SequenceLocation(sequenceReference=models.SequenceReference(refgetAccession=acc[c]), start=p, end=p + len(ref)), state=models.LiteralSequenceExpression(sequence=alt))
        a = normalize(a, proxy)
        st = a.state
        f.write("\t".join(map(str, [ga4gh_identify(a), a.location.start, a.location.end, getattr(st, "length", None) if st.type[0] == "R" else "NA", st.repeatSubunitLength if st.type[0] == "R" else "NA"])) + "\n")
print(len(rows))
