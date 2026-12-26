# Filter language, version 1

One expression selects alleles, in every command that has `--where`:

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
primary    = "(" expr ")" | call | comparison | flag | definition
comparison = operand op value | value op FIELD op value | FIELD [ "not" ] "in" list
op         = "==" | "!=" | "<" | "<=" | ">" | ">="
list       = "(" value { "," value } ")" | "@" FILE
value      = NUMBER | WORD | STRING
call       = "missing(" FIELD ")" | "rare(" FIELD "," NUMBER ")" | "in_bed(@" FILE ")"
           | ( "any" | "all" | "none" ) "(" group "," genotype ")"
operand    = FIELD | "count(" group "," genotype ")"
group      = WORD | STRING | comparison on an attribute of the sample table
genotype   = expression over the genotype fields below
```

- Words of the language are lower case. `&&`, `||`, `!`, `=`, `&` and `|` are refused with a hint, as
  they mean different things in other tools.
- A chain such as `0.001 <= af < 0.01` needs both comparisons in the same direction.
- Text needs quotes, single or double, only if it has other characters than letters, digits, `_`,
  `.`, `-` and `:`. Field names with other characters are written in backticks.
- `@file` has one value per line; empty lines and lines that begin with `#` are skipped. An empty list
  is an error. `in_bed` takes 0-based half-open BED intervals and holds if any base of `REF` is in one.
- `#` begins a comment that ends with the line.

## Fields

| Field | Type | Meaning |
|---|---|---|
| `chrom`, `ref`, `alt` | text | as in the store; `chrom` also accepts the name with or without `chr` |
| `pos` | number | 1-based position of the first base of `REF` |
| `type` | `snv`, `mnv`, `ins`, `del`, `complex`, `symbolic` | from `REF` and `ALT` |
| `ac`, `an`, `af` | number | over all samples of the store; `af` is missing if `an` is 0 |
| `carriers`, `hets`, `homs` | number | samples with the allele, with one of two copies, with only this allele |
| `hwe` | number | mid-p value of the Hardy-Weinberg test |
| `gene`, `gene_id` | text | symbol and stable identifier |
| `impact` | `MODIFIER` < `LOW` < `MODERATE` < `HIGH` | |
| `lof` | `LC` < `HC` | LOFTEE; missing without a confidence |
| `effect` | set of Sequence Ontology terms | `==` and `in` hold if any term of the set is one of the values |
| any numeric field of the annotation | number | by its name, such as `CADD_PHRED` |
| any text field of the annotation | set of text | by its name, such as `CLIN_SIG`; `==` and `in` hold if any term of the set is one of the values, which are spelled as in the annotation |

Fields of the annotation need `--annotation`. Its names win over definitions, never over the fields above.

## One gene at a time

An allele can affect several genes. The expression is evaluated for each gene with the values of that
gene alone, and an allele is selected if it holds for any of them. So
`gene == PKD1 and impact == HIGH` never joins `PKD1` with the impact on another gene. The output names
the genes for which it held. An allele without genes is evaluated once with these fields missing.
A text that the annotation states for the allele as such, such as `CLNSIG` of ClinVar's `INFO`, holds for
each gene and also for an allele without genes; see `wann-layer-v1.md`.

## Missing values

A comparison with a missing value is neither true nor false but *unknown*, and so is its negation.
`and` and `or` follow Kleene: `false and unknown` is false, `true or unknown` is true, everything else
with an unknown part is unknown. Only alleles for which the expression is true are selected. The number
of alleles for which it was unknown is reported, so that none disappears unnoticed.

`missing(x)` is never unknown. `rare(x, L)` stands for `x < L or missing(x)`.

## Samples

`count(group, genotype)` is the number of samples of the group whose genotype condition is true.
`any` stands for `count(...) >= 1`, `none` for `count(...) == 0`, and `all` for a count equal to the size
of the group. An empty group is an error.

A group is `everyone`, one sample in quotes, a group given by `--group NAME=EXPR`, a comparison on
an attribute of the sample table (`count(batch == 3, het)`), or `cases` and `controls`, which come from
the attribute `status` with the coding that `gwas` accepts.

| Genotype field | Meaning |
|---|---|
| `carrier` | at least one copy of this allele |
| `het` | one copy and another allele, whichever |
| `hom` | only this allele, also with one copy on X, Y or MT |
| `noncarrier` | has a genotype, without this allele |
| `called`, `nocall` | has a genotype, has none |
| `pass` | the `FILTER` of the call |
| `gq` | genotype quality |

- Samples without a copy of the locus, such as females on Y, meet none of these conditions.
- `none(controls, carrier)` also holds if controls have no genotype. `all(controls, noncarrier)` is the
  strict form.
- `gq` and `pass` are known for carriers only. A condition that would need them for other samples, such
  as `noncarrier and gq >= 20` or `not (gq < 20)`, is an error, not a count of zero.
- `gq` can be stored rounded down to 0, 1, 3, 5, 8, 10, 13, 15, 20, 25, 30, 40, 50, 60, 80 or 99, in old
  stores to a multiple of 5. Only `gq >= L` and `gq < L` with `L` in 5, 10, 15, 20, 25, 30, 40, 50, 60 are
  exact for both, and others are errors.

## Definitions

`--define NAME=EXPR`, or `--definitions FILE` with one `NAME = EXPR` per line, names an expression that
others can use as a word. Lines can be continued by indenting the next one. A definition cannot have
the name of a field and cannot refer to itself.

## Evaluation

The result does not depend on the order of evaluation. Fields of the site and the annotation and the
stored counts are read first; genotypes only for alleles that these leave undecided.
