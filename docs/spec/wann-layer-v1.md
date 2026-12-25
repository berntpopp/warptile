# Annotation layer (`.wann`), version 1

A layer holds what an annotator (VEP, `SnpEff`, or a table) says about the alleles of a store. It is
one file, `warptile_meta/annotations/<name>.wann`, and refers to alleles only: importing again
replaces the file and changes no genotype. A store can have any number of layers.

Integers are little-endian. `varint` is LEB128; `str` is a `u32` length and UTF-8 bytes.

## File

| Part | Content |
|---|---|
| magic | `WANL\x01\0\0\0` |
| `u32` | header length |
| `u32` | CRC32 of the header |
| header | see below |
| magic | `WANB\x01\0\0\0` |
| `u32`, `u32` | length and CRC32 of the directory |
| directory | per window: contig `u16`, window `u32`, sites `u32`, raw length `u32`, packed length `u32`, CRC32 of the packed block `u32` |
| blocks | one Zstd frame per window, in directory order |

The directory and block frame are those of `alleles.wmeta` version 3, so a reader can fetch single
windows. Windows without an annotated allele are left out.

## Header

1. `str`: JSON with the provenance: name, SHA-256 and format of every input file, the version lines of
   the annotator, the transcript filter, and the version of Warptile.
2. `varint` count of genes, each `str` symbol and `str` stable identifier.
3. `varint` count of effects, each `u8` impact (0 unknown, 1 modifier, 2 low, 3 moderate, 4 high),
   `u8` loss-of-function confidence (0 none, 1 low, 2 high), and `str` Sequence Ontology terms, sorted
   and joined by `&`.
4. `varint` count of numeric columns, each `str` name.

## Block

1. `u32` length and the encoded sites of the window at the time of the import, as in
   `alleles.wmeta` version 3: the digest of the allele list, then positions and alleles.
2. Per site a `varint`: 0 if the input did not have the allele, otherwise 1 + the number of genes.
3. Per gene of each annotated site, two `varint`: index of the gene and index of the effect.
4. Per numeric column, one `f32` per site; NaN if there is no number. A missing number is never zero.

Because a block repeats the sites, a layer stays valid when later samples add alleles: a reader
compares the digest with that of the current site list and, if they differ, matches position, `REF`
and `ALT`. Alleles added since have no annotation until the next import. Erasing a subject removes the
alleles that only this subject carried from every layer.

## Matching

Input alleles are trimmed in the same way as on ingest (shared suffix, then shared prefix, keeping one
base) and matched by contig, position, `REF` and `ALT`. An effect belongs to one allele and one gene:

- `CSQ`: by `ALLELE_NUM` if present, otherwise by the allele name of VEP, which leaves out the first
  base of insertions and deletions.
- `ANN`: by the allele name of `SnpEff`, which is the `ALT` text.

Transcripts of the same gene are united: highest impact, highest confidence, all terms. Numbers that
differ between transcripts or records give the largest.
