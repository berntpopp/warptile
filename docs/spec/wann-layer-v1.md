# Annotation layer (`.wann`), versions 1 to 3

A layer holds what an annotator (VEP, `SnpEff`, or a table) says about the alleles of a store. It is
one file, `warptile_meta/annotations/<name>.wann`, and refers to alleles only: importing again
replaces the file and changes no genotype. A store can have any number of layers.

Version 2 adds text fields and numbers per gene. A layer without numeric and text fields is written as
version 1, byte for byte as before, and both are read. A program that knows only version 1 refuses
version 2 by its magic.

Version 3 adds the rule of each numeric field, which says which number counts if transcripts disagree. It is
written if the rule of a field, or the one that its name stands for, is not the largest. Versions 1 and 2 have the
largest number of every field. If another one counts by the name of a field, such as `SIFT`, readers warn, and
importing again repairs it.

A numeric field of version 1 has only the largest number over all genes of an allele. Readers give it for
each gene and warn, as it can be that of another gene; importing again separates them (see
[Importing again](#importing-again)). Such a layer stays version 1 when alleles are erased from it.

Integers are little-endian. `varint` is LEB128; `str` is a `u32` length and UTF-8 bytes.

## File

| Part | Content |
|---|---|
| magic | `WANL\x01\0\0\0`; `WANL\x02\0\0\0` in version 2, `WANL\x03\0\0\0` in version 3 |
| `u32` | header length |
| `u32` | CRC32 of the header |
| header | see below |
| magic | `WANB\x01\0\0\0`; `WANB\x02\0\0\0` in version 2, `WANB\x03\0\0\0` in version 3 |
| `u32`, `u32` | length and CRC32 of the directory |
| directory | per window: contig `u16`, window `u32`, sites `u32`, raw length `u32`, packed length `u32`, CRC32 of the packed block `u32` |
| blocks | one Zstd frame per window, in directory order |

The directory and block frame are those of `alleles.wmeta` version 3, so a reader can fetch single
windows. Windows without an annotated allele are left out.

## Header

1. `str`: JSON with the provenance: `files` with name (`file`), absolute `path`, `sha256` and `format` of
   every input file, the version lines of the annotator (`annotator`), the transcript filter
   (`transcripts_with`), the number of alleles in the store at the time (`alleles_in_store`), and the
   version of Warptile (`warptile`). Older versions did not write `path` and `alleles_in_store`, and
   readers do not need them.
2. `varint` count of genes, each `str` symbol and `str` stable identifier.
3. `varint` count of effects, each `u8` impact (0 unknown, 1 modifier, 2 low, 3 moderate, 4 high),
   `u8` loss-of-function confidence (0 none, 1 low, 2 high), and `str` Sequence Ontology terms, sorted
   and joined by `&`.
4. `varint` count of numeric columns, each `str` name.
5. From version 2: `varint` count of text fields, each `str` name and `u8` place of the dictionary: 1 if
   it follows here, 0 if each block has its own.
6. Version 3 only: per numeric column, `u8` rule: 0 largest, 1 smallest, 2 nearest to zero, where of two at
   the same distance the positive one counts.
7. Optional gene-level field block (`GFLD`, present iff bytes remain after section 4/5/6 in versions 1–3):
   - `magic`: 4 bytes `GFLD`
   - `version`: `u8` (`1`)
   - `n_num_cols`: `varint` count of gene-level numeric columns (`<= 1024`), each:
     - `str` column name (non-empty, unique, must not collide with variant-level columns)
     - `genes.len()` IEEE-754 little-endian `f32` values (finite numbers or `NaN` = missing;
       `+/-Inf` is rejected on decode), indexed by `GeneId`
   - `n_text_cols`: `varint` count of gene-level text columns (`<= 1024`), each:
     - `str` column name (non-empty, unique, must not collide with variant-level or numeric columns)
     - `dict_len`: `varint` count of dictionary values (`<= 1,048,576`), followed by `dict_len` `str`
       entries (non-empty UTF-8, strictly ascending by bytes)
     - `genes.len()` little-endian `u32` indices into the dictionary (`u32::MAX` = missing), indexed by
       `GeneId`

   When no gene-level fields are attached, section 7 is omitted completely, preserving 100%
   byte-for-byte compatibility with existing v1–v3 `.wann` files. Attaching a gene-level table via
   `warptile annotate --gene-table` rewrites only the header (keeping the file magic, block magic,
   and all compressed window blocks untouched). Readers expose gene-level numeric and text columns
   transparently after variant-level columns for `--where`, `--mask-where`, `--mask`, `query`,
   `fields`, `inspect`, and `gene-test --gene-priors`.

A dictionary is a `varint` count of values, then each value as `varint` length and UTF-8 bytes. Values
are not empty and strictly ascend by their bytes, so a text is found by binary search.

## Block

1. `u32` length and the encoded sites of the window at the time of the import, as in
   `alleles.wmeta` version 3: the digest of the allele list, then positions and alleles.
2. Per site a `varint`: 0 if the input did not have the allele, otherwise 1 + the number of genes.
3. Per gene of each annotated site, two `varint`: index of the gene and index of the effect.
4. Per numeric column, one `f32` per site: the number of the allele that counts by the rule of the column over all
   its genes, or NaN if there is none. A missing number is never zero.
5. From version 2, per numeric column, the genes of part 3 whose number is not that of part 4:
   1. `varint` count;
   2. one `varint` per gene: how many genes of part 3 lie between it and the previous one of this list, or
      before it for the first;
   3. one `f32` per gene, which counts less than that of part 4, or NaN if this gene has no number.
6. From version 2, per text field:
   1. the dictionary of the block, if the header does not have it;
   2. one `varint` per slot: the number of its values;
   3. the values of all slots, each a `varint` index into the dictionary, strictly ascending within a slot.

   Each annotated site has one slot for the allele as such, then one per gene in the order of part 3.
   A site that the input did not have has no slot.

Because a block repeats the sites, a layer stays valid when later samples add alleles: a reader
compares the digest with that of the current site list and, if they differ, matches position, `REF`
and `ALT`. Alleles added since have no annotation until the next import. Erasing a subject removes the
alleles that only this subject carried from every layer, with their numbers, texts and all dictionary entries
that no other allele uses.

## Matching

Input alleles are trimmed in the same way as on ingest (shared suffix, then shared prefix, keeping one
base) and matched by contig, position, `REF` and `ALT`. Symbolic alleles such as `<DEL>` also need the same end, from
`END` or else `SVLEN`, because a store can have several of one type at a position. Tables do not state it, so their
symbolic alleles are left out and counted, as are those that VEP names only by type in records with several
alternate alleles without `ALLELE_NUM`. An effect belongs to one allele and one gene:

- `CSQ`: by `ALLELE_NUM` if present, otherwise by the allele name of VEP, which leaves out the first
  base of insertions and deletions.
- `ANN`: by the allele name of `SnpEff`, which is the `ALT` text.

Transcripts of the same gene are united: highest impact, highest confidence, all terms. Numbers that
differ between transcripts or records of a gene, or that one cell joins by `&`, give the one that counts by the rule of the field.

## Numeric fields

Numbers belong to an allele or to an allele and gene in the same way as texts (see below): those of `CSQ`,
`ANN` and tables that name genes to the gene of their entry, also if the entry has no gene, and those of
`INFO` and of other tables to the allele, for each of its genes. A gene has the one of the two that counts, and no
number if neither exists, whatever its neighbours have.

Most numbers are the same for all genes of an allele, so a column stays one array per window, and only the
genes that differ are listed beside it. A column in which none does takes one byte more per window.

**Rules.** `--fields NAME:max`, `NAME:min` and `NAME:abs` choose the largest number, the smallest, and the one
nearest to zero. Without it, the parts of the name between characters other than letters and digits decide, without
regard to case. The first row that fits holds:

| Part of the name | Rule |
|---|---|
| `rankscore`, `converted`, `mkl`, `xf` | largest |
| `sift`, `sift4g`, `provean`, `fathmm`, `esm1b`, `loeuf`, `oe` | smallest: low values stand for damage or constraint |
| `distance` | nearest to zero |
| any other | largest |

A number can follow a word in brackets, as in `tolerated(0.2)`.

## Text fields

**Place of the dictionary.** A field has one dictionary in the header if it has at most 4096 distinct
values of together at most 256 KiB, and otherwise one per block. Classifications, prediction words and the
like fall under the limit: a filter turns a text into an index once, before it reads any block, and can
list the known values to report a misspelt one. Values that are nearly unique, such as `HGVSp` or rs
numbers of a genome, would make a header of gigabytes that every command had to read. In the blocks
they are compressed and read only with their window, and a filter looks the text up once per block. The
known values of such a field cannot be listed without reading the layer. The choice and the order depend on
the values alone, not on the order of the input. Alleles that the store does not have add no value.

**Allele or gene.** A text from `CSQ`, `ANN` or a table that names genes belongs to the allele *and* the
gene of its entry, as `HGVSp` does. An entry without a gene, such as one of a regulatory region, is kept
as a gene without a name, and its texts are not given to the other genes. A text from `INFO`, or from a table
without the columns `GENE` and `GENE_ID`, belongs to the allele as such and holds for each of its genes.
The two are in different slots. A value that the allele has as such is not repeated for its genes. The
values of a gene are those of both slots. Transcripts and records of the same gene are united.

**Terms.** A text is divided before it is stored:

| Field | Separators |
|---|---|
| classification: `CLNSIG`, `CLIN_SIG`, `ONC`, `SCI`, also as `<source>_CLNSIG`, `<source>_CLIN_SIG` | `&` `\|` `/` `,` `;` |
| other fields of ClinVar, whose name or its last part begins with `CLN`, such as `CLNDN` | `\|` and those of the next rows |
| of `CSQ` or `ANN` | `&` |
| of `INFO` | `,` unless `_` follows |
| of a table | `&` |

- Names are compared without regard to case. The last part of a name is what follows its last character
  other than a letter or digit.
- `Pathogenic/Likely_pathogenic` gives `Pathogenic` and `Likely_pathogenic`. A term is never divided at `_`,
  so `Conflicting_interpretations_of_pathogenicity` is one term and is not `Pathogenic`.
- ClinVar writes `_` for a space. Its `,_` divides a classification, and `_` at the beginning of a term
  is removed: `Pathogenic,_low_penetrance` gives `Pathogenic` and `low_penetrance`. In other fields of `INFO`
  it is part of the text, as in `Deafness,_autosomal_recessive`.
- `SIFT` and `PolyPhen` give the word without the score: `tolerated(0.2)` gives `tolerated`.
- Spaces around a term are removed. Empty terms and `.` are missing, as is a text of only `-`.
- In a `VCF`, `%3A %3B %3D %25 %2C %0D %0A %09` are decoded once, after the division. Other percent signs
  stay. Tables have no escapes.
- Case is kept: VEP writes `pathogenic`, ClinVar `Pathogenic`.

**Values per allele in `INFO`.** With `Number=A` or `R` each allele gets its own value, and another number
of values is an error. With `Number=1` or another fixed number, all alleles of the record get the text. With
`Number=.` or `G`, this holds for records with one alternate allele and for single values; a list at a record
with several alternate alleles is an error, as it does not say which allele each value is about.

**Tables.** `query --mode summary` writes a field as one column. A number is written once if all genes have
the same, and otherwise one per gene, separated by `;` in the order of `GENE`, with `NA` for none. In a text
field, values are sorted and separated by
`,`, genes in the same way. If all genes have the same values, they are written once. `NA` stands
for no value. In a value, `%`, `,`, `;` and control characters are written as `%` and two hexadecimal digits
per byte, and the value `NA` as `%4EA`.

## Importing again

`annotate --refresh --name NAME` repeats the import with what the header has: the files, the names of the
numeric and text fields, the rules, and the transcript filter. It is needed after alleles were added to the store, and
for numbers of version 1. The rules of versions 1 and 2 are those of the names.

- Each file is read from its `path`, or from one of the files given with `--input`, whose name and order
  do not matter. Its SHA-256 must be the recorded one, before and after it is read. Another file is
  refused, and the message has the options for an ordinary import of it.
- A layer of an older version has only the name of the file, which the message shows, so `--input` is needed
  once. After that the path is known.
- The new layer replaces the old one in one step. If anything fails, the old one stays.
- The path is only in the layer and in `inspect`; `--run-record` leaves it out.
- `alleles_in_store` stays as it is when alleles are erased, so the number of alleles added since, which
  `fields` and `inspect` show, can then be too small.

## Additive variant-score merge (`--merge`)

`warptile annotate --merge --name NAME --input FILE... --fields ... [--text-fields ...]` merges new
or updated variant-level numeric/text columns onto an existing `.wann` layer window-by-window in
bounded streaming RAM without altering existing transcripts, consequences, genes, untouched variant
columns, gene-level columns (`GFLD`), or VEP provenance (`origin.vep`). Overwriting an existing
column preserves existing values at sites absent from the merge input or with missing incoming
values. Changing the aggregation rule of an existing numeric field during `--merge` is refused so
untouched windows cannot drift out of sync with the header rule. Variant text dictionaries follow
the same shared-vs-per-window threshold (`<= 4096` distinct values and `<= 256 KiB`). Legacy v1
(`has_united_numbers`) and v2 (`ignores_rules`) layers must be refreshed via `annotate --refresh`
before merging. Repeating `--vep` on a merged layer requires `--full-refresh` (and re-applying
`--merge` afterward). Alleles added to the store after the base annotation import are not indexed in
the target `.wann` layer and are reported via `skipped_unindexed_alleles` (re-import or `--refresh`
first to include them). Merged provenance entries (including `added_fields` / `added_text_fields`)
are appended to `origin.merged`, and the replacement `.wann` file is committed atomically via temp
file + `fsync` + rename while preserving file permissions.
