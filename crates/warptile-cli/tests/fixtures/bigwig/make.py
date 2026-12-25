"""Writes depth.bw with pyBigWig 0.3.30, and the same values as text."""
import gzip, random, pyBigWig
random.seed(5)
bw = pyBigWig.open("depth.bw", "w")
bw.addHeader([("chr1", 248956422), ("chrX", 156040895), ("other", 1000)], maxZooms=2)
rows = []
def add(contig, starts, ends, values):
    rows.extend(zip([contig] * len(starts), starts, ends, values))
# bedGraph sections with gaps
pos, s, e, v = 1000, [], [], []
for _ in range(3000):
    n = random.randint(1, 200); s.append(pos); e.append(pos + n); v.append(random.choice([0, 2.5, 3, 9.75, 10, 19, 20, 55]))
    pos += n + random.choice([0, 0, 0, 7])
bw.addEntries(["chr1"] * len(s), s, ends=e, values=[float(x) for x in v]); add("chr1", s, e, v)
# variableStep
s = [400000 + 30 * i + random.randint(0, 9) for i in range(2000)]; v = [float(random.randint(0, 30)) for _ in s]
bw.addEntries("chr1", s, values=v, span=20); add("chr1", s, [x + 20 for x in s], v)
# fixedStep
v = [float(random.randint(0, 30)) for _ in range(2500)]
bw.addEntries("chrX", 65000, values=v, span=5, step=8); s = [65000 + 8 * i for i in range(2500)]; add("chrX", s, [x + 5 for x in s], v)
bw.addEntries(["other"], [5], ends=[9], values=[50.0]); add("other", [5], [9], [50.0])
bw.close()
gzip.open("depth.bedgraph.gz", "wt").writelines(f"{c}\t{a}\t{b}\t{x:g}\n" for c, a, b, x in rows)
