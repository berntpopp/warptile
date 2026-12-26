# Region set (`.wreg`), version 1

A region set is a named list of regions, such as the targets of a capture kit, that filters refer to with
`in_bed(NAME)`. It is one file, `warptile_meta/regions/<name>.wreg`, written by `warptile regions`. Adding a
set under the same name replaces the file. A set refers to no sample, so erasing a subject leaves it alone.

Integers are little-endian. `varint` is LEB128; `str` is a `u32` length and UTF-8 bytes.

| Part | Content |
|---|---|
| magic | `WREG\x01\0\0\0` |
| `u64` | length of the body |
| body | see below |
| `u32` | CRC32 of the body |

## Body

1. `str`: JSON with `warptile` (version of the writer), `file` and `sha256` (name and SHA-256 of the input) and
   optionally `unknown_contigs`: number of intervals left out per contig that the store did not know.
2. `varint` count of contigs. Per contig, ascending:
   - `u16`: number of the contig in `contigs.json`,
   - `varint` count of regions,
   - per region two `varint`: the distance from the end of the previous region (the first one: from 0), and
     the length. Regions ascend, are 0-based and half-open, and have at least one base between them:
     intervals of the input that overlap or touch are merged.

## Use

An allele is in a set if any base of its `REF` is in a region. Padding is not stored; a reader widens the
regions and merges them again. Alleles are stored in the `64 kb` window of their first base, so a reader that
skips windows must also visit those from which the longest `REF` can reach into a region.
