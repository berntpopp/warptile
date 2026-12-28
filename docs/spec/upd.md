# Uniparental disomy (`upd`)

`warptile upd` finds autosomes, and segments of them, that a child has twice from one parent and not at all
from the other, for all trios in one pass over the store. This file defines the result.

```bash
warptile upd --store "$STORE" --pedigree families.ped --out upd.tsv --counts trios.tsv
```

Trios are those of [`de-novo`](de-novo.md). A site is a position where all three have a whole genotype and are
not all homozygous for the same allele. Of several alleles at a position, the most frequent one counts against
all others.

## What is evidence

The question is whether the child shares an allele with each parent at every site. If all is from the mother,
the father is like a stranger, and at some sites the child is `1/1` and the father `0/0`.

That the child is homozygous over a long segment, or has the same genotypes as one parent, is **no** evidence.
Both are common if the parents are related.

## Model

A hidden Markov model along each autosome with five states: usual inheritance, and for each parent isodisomy
(the same chromosome twice) and heterodisomy (both chromosomes of the parent). The result is the most likely
path. In each state, a genotype is possible or not:

| State | Possible genotypes of the child |
|---|---|
| usual | one allele from each parent |
| isodisomy | homozygous for an allele of the parent |
| heterodisomy | the genotype of the parent |

What is possible has probability 1 and the rest 0, mixed with the error rate `e` (`--error-rate`, 0.01) as
`(1 - e) P + e / 2 (1 - P)`. Where the child and the other parent are homozygous, `P` in the four states is
that of a stranger with the same or the opposite genotype, by the frequency of the allele in the store without
the trio. This is what tells a disomy from related parents with a few genotype errors. In a store with one
family the frequency is taken as 0.5.

A chromosome starts in each of the four states with probability `5e-6`. Within it, each begins with `1e-12` per
base pair and ends, or changes between isodisomy and heterodisomy, with `1e-8`.

Neighbouring segments from one parent are judged together: they need `--min-length` (5 Mb) and
`--min-evidence` (10) sites that only this parent explains.

## Output

One line for each segment. A chromosome with a crossover has several, for example isodisomy next to
heterodisomy.

| Column | Meaning |
|---|---|
| `PARENT` | `father` or `mother`, from whom both copies are |
| `TYPE` | `isodisomy`, `heterodisomy`, or `unclear` if the parent has fewer than 5 heterozygous sites there |
| `SITES` | sites of the segment |
| `ONLY_THIS_PARENT` | the genotype is impossible from both parents, but possible from this one alone |
| `AGAINST` | the genotype is possible from both parents, but not from this one alone; expected only by errors |
| `PARENT_HET_CHILD_HOM` | the parent is heterozygous and the child homozygous: all in isodisomy |
| `PARENT_HET_CHILD_HET` | both are heterozygous: all in heterodisomy |
| `PART_OF_CHROM` | part of the sites of the chromosome in this segment and its neighbours from the same parent; 1 is the whole chromosome |
| `QUALITY` | `10 log10` of how much more likely the genotypes are than with the usual inheritance |

`--counts` lists for each trio the sites outside of its segments and how many of them are impossible. With more
than 5 %, or with segments on more than two chromosomes, the parents or samples may be mixed up. The command
warns and marks the trio (`DOUBTFUL_PARENTS`). Unfiltered calls can exceed it without a mix-up: in raw gVCFs of three
real trios 5 to 6 % were impossible, with `--min-gq 20` 2 %, and with wrong parents 18 to 41 %.

## Limits

- **A deletion looks the same.** If the child has lost the copy of one parent and the caller writes the other
  as `1/1`, the segment is shown as isodisomy. Check the read depth, above all for short segments.
- Isodisomy is also a run of homozygosity in [`roh`](roh.md). A run there without a segment here is inherited
  from both parents, as with related parents.
- `chrX`, `chrY` and `chrM` are left out. A mosaic disomy, and one that arose after fertilization and is only in
  some cells, is not found, as the genotypes hardly change.
- A segment ends at its last site that says something. Heterodisomy has fewer such sites, so its ends are less
  exact: by up to 5 Mb in the simulation below, usually less than 1 Mb.

## Test

Simulated genotypes of 400 trios on three autosomes of 100 Mb with 8,000 sites each, where 0.5 % of all
genotypes are wrong and half of the parents share a segment of 30 Mb on each chromosome. All 20 planted
segments of 13 to 60 Mb were found with the right parent and type, and no others.
