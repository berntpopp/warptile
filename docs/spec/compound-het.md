# Compound heterozygous genotypes (`compound-het`)

`warptile compound-het` finds persons who have no intact copy of a gene, or may have none, given which
alleles count. This file defines the result.

```bash
warptile compound-het --store "$STORE" --where 'impact >= MODERATE and rare(gnomADe_AF, 0.01)' \
  --pedigree family.ped --out persons.tsv --pairs pairs.tsv --genes genes.tsv --by cases,controls
```

## Which alleles count

`--where` is needed and is the language of [filters](filter-language.md). It is evaluated for each gene, and
an allele counts only for the genes for which it holds: `HIGH` in one gene and `LOW` in its neighbour counts
for the first. Alleles without a gene name and those of the mitochondrial genome are left out and counted in
the status. A gene is a symbol with an identifier on a contig. A file with the transcripts of Ensembl and
RefSeq has two identifiers for one symbol. They are one gene, with the identifier of Ensembl, so that two
alleles count together even if one is selected by a transcript of Ensembl and the other by one of RefSeq.
Only if a symbol has several identifiers of one kind, nothing tells which belong together, and each is a
gene of its own; `--transcripts-with` at the import avoids this. `gene-test` keeps all identifiers apart.

## Class of a person in a gene

The first that applies:

| `CLASS` | Meaning |
|---|---|
| `hom` | both copies have the same allele |
| `hemi` | the person has one copy, and it has an allele: `chrX` outside the pseudoautosomal regions and `chrY` of a male, and genotypes that the caller wrote with one allele |
| `trans` | two heterozygous alleles are proven to be on different copies |
| `possible` | an assumed compound heterozygous person: there are two heterozygous alleles, and nothing tells their copies |
| `cis` | all pairs are proven to be on the same copy; only with `--cis` |

Persons with one heterozygous allele are not listed. A half called genotype such as `./1` counts as
heterozygous. `0/1` where a male has one copy is impossible; it is left out and counted in the status
(`heterozygous_on_one_copy`).

## Relation of two heterozygous alleles

The first that says anything decides:

1. **`genotype`**. One copy cannot have both alleles, so they are in trans:
   - they are two `ALT` alleles of one line, as `1/2`;
   - they turn the same base into different ones, on lines of their own;
   - one is a deletion of the position of the other, whose genotype has `*` for the other copy.

   A deletion over another allele without `*` proves nothing, since the two may be written differently in a
   repeat. The first point needs the capsules, which the profiles `locus-bcf` and `locus-gt` do not have.
   There, `1/2` of a substitution and an insertion at one position has no proof.
2. **`parents`**, if the origin of both alleles is proven (see below).
3. **`phase`**, if both genotypes are phased (`|`) in one phase set of one technology.
4. **`phase+parents`**. If an allele of a phase set has a proven origin, so has the whole set. This connects
   alleles in different sets, or one in a set with one that is not phased. A set whose alleles disagree is
   not used. Only the selected alleles of the gene take part.

If parents and phase disagree, the parents decide, and the pair is counted in the status
(`pairs_where_parents_and_phase_disagree`).

**Phase sets.** They come from `PS` (or `PSL`), or else from `PID` of GATK. All phased genotypes of a
chromosome without one are in one set, as the `VCF` specification says. A heterozygous genotype with `PGT` and
`PID` that is not phased itself (`0/1`) takes its set from `PID` and its copy from `PGT`; if the other copy has
another `ALT` allele, `PGT` does not tell which one it means and is not used.

[Capsules](warp-phase-sets.md) have the phase sets, so the profiles `clinical-dual` and `biobank-dual` do. If a
file declares them and the store did not keep them (`locus-bcf`, `locus-gt`, and files imported into
`biobank-dual` by older versions), its phased genotypes prove nothing, and a warning counts the persons this
affects.

## Origin of an allele

Parents come from `--pedigree` (`PED` or `FAM`: family, sample, father, mother), or else from the columns
`father` and `mother` of the sample table, as names or `id:NUMBER`. `0`, `.` and `NA` mean none. In `VARIANTS`
and `--pairs`, each heterozygous allele has one of:

| Origin | Father | Mother |
|---|---|---|
| `father` | has it | does not have it |
| `father` | has nothing else | has it besides another, or is not known |
| `new` | does not have it | does not have it |
| `either` | has it | has it |
| `not_father` | does not have it | is not known |
| `perhaps_father` | has it | is not known |
| `het` | is not known | is not known |

`mother`, `not_mother` and `perhaps_mother` are the reverse. Only `father` and `mother` are proof. A parent is
not known if they are not in the store or have no complete genotype at the position. In particular:

- One parent who has one allele and not the other proves nothing: the second allele could also be new.
  The names show such pairs, which are the first to look at.
- A new (de novo) allele can be on either copy, and only phase tells.
- A parent without a line for the site in a `VCF` of only variants is not known, and never taken as without the
  allele.

`--min-gq` 20 or 30 treats poorer genotypes as missing, in children and in parents. It is worth using with
parents, as `0/0` without reads would prove a wrong origin. Genotypes without `GQ` stay, and so do those
whose only `ALT` allele is `*`.

## Output

`--out` has one line per person and gene: `SAMPLE GENE GENE_ID CHROM START END CLASS EVIDENCE HOM HEMI HET
TRANS POSSIBLE CIS VARIANTS`. `HOM`, `HEMI` and `HET` count alleles, `TRANS`, `POSSIBLE` and `CIS` pairs of
heterozygous ones. `EVIDENCE` is what proves the pairs in trans. `VARIANTS` lists `POS:REF:ALT:STATE`, where
the state is `hom`, `hemi` or the origin; after 100 alleles `+N` follows. Positions are 1-based.

`--pairs` has one line per pair of heterozygous alleles, also in genes where the person has the class `hom`.
Those in cis need `--cis`.

`--genes` has one line per gene of which one of the persons or their parents has a selected allele: the
number of these alleles, and for each group in `--by` the persons and how many have each class, each person
once. A group is `everyone`, `cases`, `controls`, one named by `--group`, or a sample.

`--samples` restricts all three tables; parents need not be named in it.

Genotypes are read only in windows with a selected allele, and of these only the blocks of 4 kb and of alleles
that contain one. Capsules are read only for persons with two selected alleles of a gene that are phased in a
file with phase sets, or that lie within 50 bases of each other. A capsule must be decompressed as a whole, so
it is read once for as many contigs as have 2 million selected alleles together, and at most 16 million
genotypes of all capsules are held at a time.

## Choices that other programs make differently

- Pairs without proof are not dropped and not mixed with proven ones; they are the class `possible`.
- The state of health plays no part. `--by cases,controls` counts, and `--where` can use
  `none(controls, hom)`.
- Homozygous alleles and those on a single copy are classes of the same table, so that recessive inheritance
  is one request.

Compared pair by pair with the inheritance module of `variantcentrifuge` (commit `4ab5191`) on random trios,
pairs of child and parent, and single persons, with and without phase, no pair is proven to be in trans by one
and in cis by the other. Its names of the classes, and all differences:

| Here | `variantcentrifuge` |
|---|---|
| `trans` | `compound_heterozygous` |
| `possible` | `compound_heterozygous_possible`, `..._possible_missing_parents`, `..._possible_missing_parent_genotypes`, `..._possible_no_pedigree` |
| `cis` | not reported |

| Case | Here | `variantcentrifuge` |
|---|---|---|
| Both parents are there, and the genotypes are phased | the phase decides where the parents do not | the phase is not used |
| One parent is homozygous for the allele, the other has it once | it is from the first | `possible`, or no pair |
| Both alleles are in both parents, or both in the only parent, or both in neither | `possible`, as each could be from the other parent or new, unless phase tells | no pair, also if phase proves trans |
| `1/2` of one line | `trans` | `possible` unless phased, as the line was split |
| `PS` of one allele, `PID` and `PGT` of the other | `PS` counts for both | not compared |
| `0/1` on `chrX` of a male | left out | like any pair |
| Person who is not affected, without parents | like any person | not looked at |
