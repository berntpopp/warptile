# Filter language, version 1

One expression selects alleles, in every command that has `--where` (`query`, `export`, `gwas`,
`gene-test`, `compound-het` and `de-novo`). Parts of it also choose people and genotypes, see
[Association tests](#association-tests):

```
gene in (PKD1, PKD2) and impact >= MODERATE and rare(gnomADe_AF, 0.001)
af < 0.01 and count(cases, het) >= 2 and none(controls, carrier)
effect == missense_variant and CADD_PHRED >= 25 and any("NA12878", carrier and gq >= 20)
```

The whole expression is read and checked before any data: unknown fields, unknown values of a fixed
list, and comparisons of the wrong type are errors that name the place and the nearest known name.

## Grammar

```
expr       = and { "or" and }
and        = not { "and" not }
not        = [ "not" ] primary
primary    = "(" expr ")" | call | comparison | definition
comparison = operand op value | value op FIELD op value | FIELD [ "not" ] "in" list
           | operand op operand
op         = "==" | "!=" | "<" | "<=" | ">" | ">="
list       = "(" value { "," value } ")" | "@" FILE
value      = NUMBER | WORD | STRING
call       = "missing(" FIELD ")" | "rare(" FIELD "," NUMBER ")" 
           | "in_bed(" ( "@" FILE | NAME ) [ "," NUMBER ] ")"
           | ( "any" | "all" | "none" ) "(" samples ")"
operand    = FIELD | ( "count" | "frac" ) "(" samples ")"
           | ( "ac" | "an" | "af" | "hwe" | "callrate" ) "(" group [ "," TECHNOLOGY ] ")"
           | "abs(" operand "-" operand ")"
samples    = group "," genotype [ "," TECHNOLOGY ]
group      = WORD | STRING | comparison on an attribute of the sample table
genotype   = expression over the genotype fields below, of which all but gq and depth are
             conditions of their own, as carrier in "carrier and gq >= 20"
```

- Words of the language are lower case. `&&`, `||`, `!`, `=`, `&` and `|` are refused with a hint, as
  they mean different things in other tools.
- A chain such as `0.001 <= af < 0.01` needs both comparisons in the same direction.
- Text needs quotes, single or double, only if it has other characters than letters, digits, `_`,
  `.`, `-` and `:`. Field names with other characters are written in backticks.
- `@file` has one value per line; empty lines and lines that begin with `#` are skipped. An empty list
  is an error, and so is a region set without intervals.
- `in_bed` takes 0-based half-open BED intervals, from a file or from a region set stored with
  `warptile regions`, and holds if any base of the allele is in one. A number widens each interval by
  that many bases on both sides: `in_bed(exome_v8, 20)`.
  The bases of an allele are those of `REF`; a symbolic one such as `<DEL>` has all up to its `END`.
  Chromosomes that the store does not have give a warning, and an error if it has none of them.
- `#` begins a comment that ends with the line.
- The minus of `abs(qs - np)` needs spaces, as a word can have a `-`.
- Parentheses can be nested 64 deep, and an expression can have 10,000 conditions with its definitions
  filled in.

## Fields

| Field | Type | Meaning |
|---|---|---|
| `chrom`, `ref`, `alt` | text | as in the store; `chrom` also accepts the name with or without `chr`, and `M` for `MT`; a chromosome that the store does not have is an error |
| `pos` | number | 1-based position of the first base of `REF` |
| `type` | `snv`, `mnv`, `ins`, `del`, `complex`, `symbolic` | from `REF` and `ALT` |
| `ac`, `an`, `af` | number | over all samples of the store; `af` is missing if `an` is 0 |
| `carriers`, `hets`, `homs` | number | samples with the allele, with one of two copies, with only this allele |
| `hwe` | number | mid-p value of the Hardy-Weinberg test, rounded to 12 digits |
| `cn`, `qs`, `np`, `pe`, `sr` | number | of the call of a structural variant, from `FORMAT`: copy number, quality, number of points, and reads of pairs (`PE`, or else `PR`) and split reads; see [below](#one-carrier-at-a-time) |
| `gene`, `gene_id` | text | symbol and stable identifier |
| `impact` | `MODIFIER` < `LOW` < `MODERATE` < `HIGH` | |
| `lof` | `LC` < `HC` | LOFTEE; missing without a confidence. An annotation without any can only be asked `missing(lof)` |
| `effect` | set of Sequence Ontology terms | `==` and `in` hold if any term of the set is one of the values |
| any numeric field of the annotation | number | by its name, such as `CADD_PHRED` |
| any text field of the annotation | set of text | by its name, such as `CLIN_SIG`; `==` and `in` hold if any term of the set is one of the values, which are spelled as in the annotation |

Fields of the annotation come from the one that `--annotation` names, or else from `default`. Its names
win over definitions, never over the fields above; a definition that is hidden in this way is an error
where it is used.

A value of `effect` or of a text field that the annotation does not have is an error, also in a list. Genes
that it does not have are an error only if it has none of the list, and otherwise a warning. Text fields
with more than 4096 different values, such as `HGVSp`, are not checked: an unknown value finds nothing.

Numeric fields of the annotation are stored with 32 bits, and a number compared with one is rounded the
same way, so that `== 0.1` and `<= 0.1` hold for a stored 0.1. All other numbers have 64 bits. For `type`,
bases that `REF` and `ALT` share at their ends do not count: `CAA` to `CA` is a `del`.

## One gene at a time

An allele can affect several genes. The expression is evaluated for each gene with the values of that
gene alone, and an allele is selected if it holds for any of them. So
`gene == PKD1 and impact == HIGH` never joins `PKD1` with the impact on another gene. The output names
the genes for which it held. An allele without genes is evaluated once with these fields missing.
This also holds for the numeric fields: `gene == PKHD1 and REVEL >= 0.5` looks at the score for `PKHD1` only.
A number or text that the annotation states for the allele as such, such as `CLNSIG` of ClinVar's `INFO`, holds for
each gene and also for an allele without genes; see `wann-layer-v1.md`.

## One carrier at a time

`cn`, `qs`, `np`, `pe` and `sr` differ between the carriers of an allele. The expression is evaluated for each
carrier with the metrics of that carrier alone, and an allele is selected if it holds for any of them. So
`np >= 5 and (qs >= 200 or cn == 0)` never joins the `np` of one carrier with the `qs` of another,
`not (np < 5)` asks for a carrier with at least 5, and `missing(qs)` for one without `QS` but with another of these
metrics. Carriers with none of the five are not evaluated, unless this holds for all carriers of the allele: then the
expression is evaluated once with these fields missing.

## Missing values

A comparison with a missing value is neither true nor false but *unknown*, and so is its negation.
`and` and `or` follow Kleene: `false and unknown` is false, `true or unknown` is true, everything else
with an unknown part is unknown. Only alleles for which the expression is true are selected. The number
of alleles for which it was unknown is reported, so that none disappears unnoticed.

The counts and groups always cover the samples of the store, also in an `export --samples` of a few.

`missing(x)` is never unknown. `rare(x, L)` stands for `x < L or missing(x)`.

## Samples

`count(group, genotype)` is the number of samples of the group whose genotype condition is true.
`any` stands for `count(...) >= 1` and `none` for `count(...) == 0`. `frac` is the count divided by the
number of samples of the group that have a copy of the locus, so that females do not matter on Y; it is
missing if there are none. `all` stands for `frac(...) == 1`. An empty group is an error.

A group is `everyone`, one sample in quotes, a tag (`af(ukb) < 0.01`), a group given by `--group NAME=EXPR` or saved
with `samples --save-group NAME=EXPR`, a comparison on an attribute of the sample table
(`count(batch == 3, het)`), or `cases` and `controls`, which come from the attribute `status` with the coding that `gwas` accepts. In `gwas` and `gene-test` there is also `tested`,
see [Association tests](#association-tests). `--group` cannot give one of these names another meaning. The
expression of a `--group` can use `everyone`, `cases`, `controls`, tags, saved groups and the groups given before it as
conditions: `--group 'old=age >= 60' --group 'old_cases=old and cases'`.

A tag as a condition is true or false and never unknown: `not withdrawn` holds for all persons without this
tag. Tags and saved groups are described in [Sample table](sample-table-v2.md). The expression of a saved group
cannot use `@FILE` or `tested`. If a saved group cannot be evaluated any more, such as after `--remove ... --force`,
only the commands that use it stop.

A number without quotes equals an attribute however it is written, so that `batch == 3` finds `3.0`, while
`batch == "3"` finds only this text. A sample without a value is in neither `batch == 3` nor `batch != 3`.
The attribute `sex` is `1` for XY and `2` for XX; `M`, `male`, `F` and `female` in any case mean the same
(`sex == F`). It is missing for other karyotypes.

| Genotype field | Meaning |
|---|---|
| `carrier` | at least one copy of this allele |
| `het` | one copy and another allele, whichever |
| `hom` | only this allele, also with one copy on X, Y or MT |
| `noncarrier` | has a genotype, without this allele |
| `called`, `nocall` | has a genotype, has none |
| `pass` | the `FILTER` of the call |
| `gq` | genotype quality |
| `dp` | read depth of the call, `DP` of the VCF |
| `ad` | reads of this allele, from `AD` or `LAD` |
| `ab` | allele balance, `ad / dp` |
| `depth` | whether the coverage of the sample reaches a level, for every sample with coverage data |

- Samples without a copy of the locus, such as females on Y, meet none of these conditions.
- `none(controls, carrier)` also holds if controls have no genotype. `all(controls, noncarrier)` is the
  strict form.
- `gq` and `pass` are known for carriers only. A condition that would need them for other samples, such as `noncarrier and gq >= 20` or `not (gq < 20)`, is an error, not a count of zero.
- `gq` can be stored rounded down to 0, 1, 3, 5, 8, 10, 13, 15, 20, 25, 30, 40, 50, 60, 80 or 99, in old
  stores to a multiple of 5. Only `gq >= L` and `gq < L` with `L` in 5, 10, 15, 20, 25, 30, 40, 50, 60 are
  exact for both, and others are errors. `missing(gq)` and `rare(gq, L)` can be asked of carriers.
- `depth >= L` reads the coverage added with `warptile coverage`, not `DP` of the VCF. `L` must be a
  level that is stored for every track of the group; target regions of a capture kit reach every level.
  Other comparisons with `depth` are errors. For a sample without coverage data it is unknown, so the
  sample is not counted; their number is reported, and a group in which no sample has coverage is an error.
  `missing(depth)` holds for samples without coverage data. Coverage belongs to the person, so it does not
  depend on a technology that is given.

### Numbers of a group

`af(controls) < 0.001 and callrate(everyone) >= 0.98 and hwe(controls) >= 1e-6`

| Function | Meaning |
|---|---|
| `ac(GROUP)`, `an(GROUP)`, `af(GROUP)` | as the fields `ac`, `an` and `af`, over the samples of the group |
| `hwe(GROUP)` | as the field `hwe`: complete genotypes with two copies, so no men on chrX outside the pseudoautosomal regions |
| `callrate(GROUP)` | samples with a genotype, divided by the samples that have a copy of the locus |

They stand first in a comparison with a number, which cannot be a chain. `af(everyone)` equals `af`. `af`, `hwe` and
`callrate` are missing if no sample of the group counts, such as `callrate` on Y in a group of women. A
technology as the second argument has the meaning of [that of `count`](#several-vcfs-of-one-person).

### Reads of a call

`any("CHILD", het and dp >= 10 and 0.25 <= ab <= 0.75) and none(parents, ad >= 2)`

`dp`, `ad` and `ab` take every comparison and a chain, but no list. They come from the same record and
technology as the genotype. Those of carriers are in the capsules, not in the tiles, so only stores with
the profiles `clinical-dual` and `biobank-dual` have them. Everything else in the expression is decided
first, and only capsules of samples that still matter are read.

- `ab` is `ad` divided by `DP`, and 1 if `AD` is larger than `DP`. `DP` is stored for every carrier, while the sum
  of `AD` is not stored for sites with several alternate alleles. In bcftools it is
  `FMT/AD[:1] / FMT/DP` after `norm -m -any`. `FMT/VAF` of `+fill-tags` divides by the sum of `AD` instead,
  which is smaller than `DP` if a caller counts uninformative reads only in `DP`.
- A missing `DP` or `AD`, and for `ab` also a `DP` of 0, is unknown, never 0: neither `ad < 5` nor `not (ad < 5)`
  holds, and the sample is not counted. A warning tells for how many genotypes this mattered.
  `missing(dp)`, `missing(ad)`, `missing(ab)` and `rare(dp, L)` can be asked.
- `FORMAT/DP` is used, or `INFO/DP` in a file with one sample and no `FORMAT/DP`.
- The profile `biobank-dual` keeps `DP` as one byte, in which 255 stands for 255 and more, and `AD` as
  the fraction `AD / DP` in steps of 1 / 65535. With a `DP` up to 254, all three are exact. Above:
  - `dp >= L` and `dp < L` are exact for `L` up to 255. A comparison that would need more is an error.
  - `ab` and its limit are both rounded to these steps, which moves a limit by less than 0.00001.
  - `ad` is only known to be at least 255 times the fraction. A comparison that this does not decide is
    unknown.
  - An `AD` above `DP` is only known to be above it, and an `AD` without `DP`, or above a `DP` of 0,
    counts as missing.

A file that was stored with another `--mode` than that of the profile is rounded or exact by its own mode.

#### Calls without the allele

A call such as `0/0` with 2 or more reads of the allele, or 3 % of its `DP`, has a witness in the tiles, with
`AD` and `DP` up to 65535. So `none(parents, ad >= 2)` drops an allele that the child has if a parent is `0/0`
with 3 reads of it. Other such calls have fewer reads, if the VCF states them. What is known of them:

| Import | Without a witness |
| --- | --- |
| `--bulk-load`, `AD` in the VCF | `ad` is below 2; `ab` is below 0.03 if `DP` is above 0 |
| `--bulk-load`, `AD` missing | nothing |
| default in `clinical-dual` | `dp`, `ad` and `ab` as in the VCF |
| default in other profiles, `--collapse-hom-ref`, bulk loads of older releases | nothing |

- `ad >= 2`, `ad == 5` or `ab >= 0.05` are therefore false in the first row, `ad < 2` true, and `ad >= 1`,
  `ab >= 0.01` and `dp >= 10` unknown. Unknown is not false: neither `ad >= 2` nor `ad < 2` holds, the sample
  is not counted, and the warning includes it. `none(parents, ad >= 2)` so keeps alleles of which the reads of
  the parents are not known, as `none(parents, carrier)` keeps those without a genotype;
  `all(parents, noncarrier and ad < 2)` is the strict form.
- A bulk load does not record a line in which more than 1/16 of the samples and 2 lack `AD`, nor symbolic
  alleles such as `<DEL>`. Nothing is known there without a witness. The same is so where a file of the
  sample does not list the allele at all.
- A call of other alleles, such as `0/2` for the first one, is a call without the allele. Releases before this
  rule kept no witness for it.
- A witness does not tell a `DP` of 0 from a missing one: `missing(dp)` holds for both.
- A missing genotype has no `dp`, `ad` or `ab`, whatever the VCF says; the warning does not count it.
- `locus-bcf` has the witnesses and what a bulk load records, but no reads of carriers. A condition must not ask
  for these: `none(parents, carrier or ad >= 2)`. `locus-gt` has neither, so that `dp`, `ad` and `ab` are errors.
- `depth` tells whether a sample was covered, whatever its genotype.

So `frac(everyone, depth >= 20) >= 0.9` keeps alleles in regions that are covered in most samples, and
`all(controls, noncarrier and depth >= 20)` asks for controls that are known not to have the allele.

### Several VCFs of one person

A person has at most one current callset per technology (`srs-wgs`, `srs-wes`, ..., as in `--modality`).
Without a technology, the genotype is the one that Warptile resolves by its order of technologies: at
each position the first technology that has a genotype there decides, also about alleles that only
another one has. With one as the third argument, only callsets of this technology count, and samples without one have no call:

`any("P1", carrier, srs-wgs) and not any("P1", carrier, srs-wes)`

finds what the genome of P1 has and the exome does not. A technology that no sample of the group has is
an error.

## Choosing persons: `--samples`

`export`, `query` (but not `consequence`), `gwas`, `gene-test`, `pca`, `ld`, `prs`, `sex-check`, `relatedness`,
`compound-het`, `de-novo`, `upd`, `roh`, `heteroplasmy` and `samples` (for `--add-tag`, `--remove-tag` and `--set`)
take the same `--samples`:

1. `@FILE` is a file with one sample per line. Every line is a name, whatever it looks like.
2. Otherwise the text is divided at its commas. If every part is the name of a sample, `id:SUBJECT`, or the name of a
   group (a tag, a saved group, a `--group`, `everyone`, `cases`, `controls`), it is a **list**: all these persons.
   In an `export` they keep the order of the list, and a sample that is listed twice is an error.
3. Otherwise it is an **expression** on the sample table: `'ukb and not withdrawn'`, `'sex == 2 and age >= 60'`. A
   person for whom it is unknown is left out.

A sample called `ukb and x` is thus found by its name, and parentheses always force an expression:
`'(ukb and x)'`, unless a sample has this very name. A name that a sample and a tag or saved group share is an error
that asks for `id:SUBJECT` or `(NAME)`. A name of `--group` and the fixed groups come before a sample of the same
name. `--samples` can be repeated. Nobody left is an error. `ingest --samples` is something else: a table that
assigns subjects.

`gwas`, `gene-test`, `pca` and `ld` also have `--keep`, a file with samples. A person then needs both. In `pca` only
the persons of both make the components; the others of `--samples` are placed among them, and persons outside of
`--samples` are not in the result. To place everybody among the components of a group, use
`pca --samples ukb --loadings l` and then `pca --project l`.

What a command calculates from the chosen persons, and what from the whole store:

- The counts of `query`, the results of `gwas`, the components, correlations, and the frequencies of `ld`, `pca`,
  `relatedness` and `sex-check` are those of the chosen persons.
- `--where` always asks about the whole store, also `af` and `ac`. `af(ukb)` asks about a group.
- `gene-test --max-af`, the frequencies in `roh` and `upd`, `AC` and `AN` of `de-novo`, and the mean that `prs` takes
  for a missing genotype come from the whole store. What these commands say of a person thus does not depend on who else is chosen.

## Association tests

`gwas` and `gene-test` use the language in more places than `--where`. All options work together and with
`--keep`, `--related`, `--covariates`, `--case-control`, `--min-depth` and `--loco`.

**People: `--samples EXPR`.** An expression over the sample table, with the names of `--group`, `cases` and
`controls` as conditions: `--samples 'sex == 2 and age >= 60 and batch != 3'`. Only samples for which it is true
are tested. A missing attribute is unknown here too, so its sample is left out also by `batch != 3`; the
status (`people`) counts for how many samples this was so and which attributes they lack.

**The groups `tested`, `tested_cases` and `tested_controls`.** `tested` are the samples that pass `--keep` and
`--samples` and have every covariate and a value for at least one trait. With several traits it is the same group for all:
a sample that lacks one of the traits still counts, although the test of this trait leaves it out. `tested_cases` and
`tested_controls` need `--case-control` and a single trait. The numbers of these groups use the genotypes of
the test, so those of `--modality`, `--min-gq`, `--min-depth` and `--genotypes`. For one trait `ac(tested)` and
`an(tested)` are thus the columns `AC` and `AN` of `gwas`. Conditions on samples cannot use these groups.

**Genotypes: `--genotypes EXPR`.** A genotype condition such as
`gq >= 20 and dp >= 10 and (hom or 0.25 <= ab <= 0.75)`, asked for each alternate allele that a call carries.
If it does not hold, the call is missing for this allele: it never counts as a reference genotype, and no other
technology of the sample replaces it.

- An unknown answer fails too, such as `dp >= 10` without a `DP`; a warning counts these calls. Write
  `rare(...)`, `missing(dp) or dp >= 10` and so on to keep them.
- `*` is no allele here: `0/*` is not asked, while `bcftools` counts it as one with an alternate allele.
- Calls without an alternate allele are never asked, because stores do not keep `GQ`, `DP` and `AD` of all of
  them. Only `--min-gq` and `--min-depth` make them missing. A strict limit for carriers alone thus lowers
  frequencies a little; use the three options together if this matters.
- Each allele of a call `1/2` is judged by itself, as on the split lines of a VCF. `ab`, `ad`, `pass`, `het` and
  `hom` belong to an allele: if `ab` rules out one, only this one is missing, and the other keeps its copy.
- `gq` and `dp` belong to the whole call. If they alone rule it out, it is missing for all alleles of the position,
  also for those that it does not carry.
- `ab` is the reads of the allele divided by `dp`, so about 0.5 for each allele of a good `1/2`. After
  `bcftools norm -m-`, `AD` has only `REF` and one allele, and their ratio is about 1 there; divide by `DP`
  to get the same numbers.
- Every number that the command reads sees these calls as missing: `af`, `hwe`, counts and groups in `--where`,
  the alleles that `--loco` predicts from, and the frequencies of `gene-test`. Stored counts are not used, so
  the genotypes of all tested positions are read.
- `gq` needs any profile but `locus-gt`; `dp`, `ad` and `ab` need `clinical-dual` or `biobank-dual`. Other stores
  give an error. `depth` is refused, as `--min-depth` asks it of all genotypes.

**Masks: `gene-test --mask-where NAME=EXPR`.** Like `--where`, evaluated for each gene, but it makes one of
several masks.

## Definitions

`--define NAME=EXPR`, or `--definitions FILE` with one `NAME = EXPR` per line, names an expression that
others can use as a word. Lines can be continued by indenting the next one. A definition cannot have
the name of a field of an allele or genotype and cannot refer to itself. Syntax, names and self-reference are
checked in all definitions, but the fields in them only if the definition is used. A definition can also be a
condition on genotypes.

## Evaluation

The result does not depend on the order of evaluation. Fields of the site and the annotation and the
stored counts are read first; genotypes only for alleles that these leave undecided.
