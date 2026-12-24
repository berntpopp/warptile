# Phase in `.wtl` Super-Tiles (`WPHS`) v1

Site planes say how many copies of an allele a subject carries and whether the call is phased.
The phase block of a section adds what is needed to write each genotype as the source did:
`0|1` or `1|0`, `1|2` or `2|1`, `0|0` or `0/0`, `.|1` or `1|.`, `*|1` or `1|*`.
Counts never depend on it. Queries that count do not fetch or decode it.

## 1. Place

`FLAG_PHASE` (`0x0008`) in the tile header flags says that at least one section has a block. The
block starts where the `WSEC` sub-TOC says that the section payload ends (`tail_off + tail_len`)
and reaches to the end of the section. A section without a block ends there.

- Tile without `FLAG_PHASE`, or section without a block: genotypes are unphased and in ascending
  allele order, except that the site planes of a tile written before this format can flag calls as
  phased. The order of such calls is unknown, so they are exported unphased too.
- A reader that does not know `FLAG_PHASE` rejects the tile because of the unknown flag.

## 2. Block

Varints are unsigned LEB128, integers little-endian.

`"WPHS" | version: u8 (1) | lists_len: varint | lists (flagged Zstd) | order bits`

`lists`, after decompression:

1. `run_count: varint`, then for each run in ascending order of `(kind, start, end)`:
   `kind: u8 | start: varint | end - start: varint | subjects: varint-len Portable Roaring`.
   Positions are offsets in the window. The runs of one subject and kind do not overlap.

   | `kind` | Meaning for the subjects' calls in `start..end` that carry no `ALT` |
   | --- | --- |
   | `1` | Called genotypes are phased: `0\|0`, `0\|*` |
   | `2` | Genotypes without a called copy are phased: `.\|.` |
   | `3` | The called copy of a half-call is written first: `0/.` |

   Two kinds tell how genotypes with exactly one called copy are written, with or without an `ALT`:

   | `kind` | Meaning |
   | --- | --- |
   | `4` | Haploid: `1`. Ingest extends the run over the whole window |
   | `5` | Half-call: `./1`. Exact positions; overrides kind `4` |

   Where neither applies, as in tiles written before these kinds, the karyotype decides.

2. Order of unphased calls: `count: varint`, then `count` sets
   `key gap: varint | n: varint | n x subject gap: varint`. The key is the `allele_idx`; its gap is
   counted from the key after the previous one. The first subject is absolute, later ones are
   differences. The set lists carriers of one copy that is the first allele of the genotype, as in
   `1/0`, or as allele 1 in `1/2`.
3. The same for single explicit `*` copies, phased or not. The key is the window offset.

A run says nothing about callability. It may cover positions without a call and calls with an `ALT`;
the latter have their phase in the site planes. Ingest extends a phased run up to the next unphased
hom-ref call, or to the edge of the window. A fully phased file has one run per section.

## 3. Order Bits

One bit per carrier that is phased and has one copy, in ascending order of `allele_idx`, then of
subject: `1` if that copy is the first allele. Bits are coded with an adaptive binary range coder
in contexts that come from neighbouring haplotypes.

**Haplotype order.** With `n` = highest carrier of the section plus one, haplotype `s` is the first
one of subject `s` and `n + s` the second one. The initial order is `0..2n`. After each site with at
least 16 carriers, haplotypes without the allele move before those with it; both groups keep their
order. An unphased single copy counts as the second haplotype here.

**Context.** While the bits of a site are read, all its phased single-copy carriers not yet decoded
are unresolved. The score of a haplotype is the sum over both sides of its nearest resolved
neighbour in the order, among the 8 next ones: `+1` with the allele, `-1` without, `0` if there is
none. The context is `score(s) - score(n + s)` (`-4..=4`) combined with the class of the site's
carrier count (below 16, 128, 1024, or more).

**Range coder.** As in `LZMA`: 32-bit range, 12-bit probability of a `0` starting at 2048,
adaptation shift 5, renormalisation below `2^24`. The constant first byte and trailing zero bytes
are left out; a reader takes missing bytes as zero.

## 4. What Is Not Kept

- **Phase sets** (`PS`, `PSL`) are only in capsules. Two phased genotypes of a subject in a cohort
  export are written with `|` even if the source put them in different phase sets. A profile
  without capsules (`locus-bcf`, `locus-gt`) does not keep phase sets at all.
- A `*` that Warptile infers from an upstream deletion has no haplotype.
- One state is kept per subject and position. When two source lines share a position and disagree
  about a subject that carries neither allele, as with `0|0` and `0/0`, phased wins.
- The order of three or more copies is kept only as far as "this allele is written first".
- `.` and `./.` are the same no-call; the exported number of copies follows the karyotype.
