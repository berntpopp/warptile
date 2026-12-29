# `WPHS` Phase Block of `.wtl` Sections (v1)

The site planes of a [`.wtl` section](wtl-supertile-v1.md) say how many copies of an allele a
subject has and whether the call is phased. The `WPHS` block adds which copy is written first, and
which calls without a stored allele are phased. Code: `warptile-codec/src/phase_plane.rs`,
`phase_plane/order.rs`, `phase_plane/range_coder.rs`, and `warptile-stripe/src/section_phase.rs`.

## 1. Placement

A tile with header flag `FLAG_PHASE` (`0x0008`) may append one block to every germline section,
directly behind the payload that its `WSEC` sub-TOC describes. The flag is set if at least one
section of the tile has a block. A section without a block in such a tile, or in a tile without the
flag, states nothing: its calls are written `0/1` unless a site plane flags them as phased. A
phased heterozygote without a block has an unknown order, because older tiles did not keep it.

Readers that only count need neither the block nor its length. Releases without support for the
flag reject the tile.

## 2. Layout

Integers are little-endian; `varint` is unsigned LEB128.

`"WPHS" | version: u8 = 1 | lists_len: varint | lists (lists_len B) | order_bits (to the end)`

`lists` is `0x00 | raw` or `0x01 | raw_len: u32 | Zstd frame`, with at most 256 MiB of raw data:

`run_count: varint | run_count x run | unphased_first: sets | star_first: sets`

- `run`: `kind: u8 | start: varint | length: varint (> 0) | bitmap_len: varint | subjects: Portable
  Roaring (not empty)`. It covers the window offsets `start..start + length`. Kinds:

| `kind` | Meaning for the subjects that carry no stored allele there |
| --- | --- |
| `1` | Called genotypes are phased (`0\|0`) |
| `2` | Uncalled genotypes are phased (`.\|.`) |
| `3` | The called copy of a half-call is written first (`0/.`) |

  Two more kinds tell how genotypes with exactly one called copy are written, whether or not that
  copy is a stored allele. Without them, as in older tiles, the karyotype decides:

| `kind` | Meaning |
| --- | --- |
| `4` | Haploid (`1`). Ingest covers the whole window with one run |
| `5` | Half of a longer genotype (`./1`), at exact positions; overrides kind `4` |

- `sets`: `count: varint | count x (key_gap: varint | n: varint | n x subject_gap: varint)`. Keys
  ascend; `key_gap` is the key for the first set, then `key - previous key - 1`. Subjects ascend; the
  first is absolute, then the difference to the previous one (`> 0`). No set is empty.
- `unphased_first`: by allele index, the unphased single-copy carriers whose allele is written first
  (`1/0`, or allele 1 of `1/2`).
- `star_first`: by window offset, the subjects whose single explicit `*` is written first.

All other single copies are written last, unless `order_bits` says otherwise.

## 3. Order Bits

`order_bits` holds one bit for each phased heterozygote (carrier, not hom-alt, flagged phased): `1`
if the first haplotype carries the allele. Sites follow in ascending allele index and subjects in
ascending order within a site. The bits are entropy-coded with a prediction from the site planes, so
those must be decoded first.

**State.** `S` is the highest carrier of any site plus 1. Haplotype `s` is the first and `S + s` the
second of subject `s`. `sorted` is a permutation of `0..2S`, at first the identity. There are 4 x 9
probabilities `p`, all `2048` at first.

**For each site**, with `k` carriers (sites with `k < 16` and no phased heterozygote are skipped):

0. The haplotypes of a site of [section 6](#6-sites-stored-as-haplotypes) are known. It has no bits, and only
   step 3 applies. Behind the last site with bits nothing has to be done.
1. Set the alleles that are known: both haplotypes of a hom-alt subject carry the allele; an unphased
   single copy lies on the second haplotype; subjects that are not carriers have none. Both
   haplotypes of a phased heterozygote are unresolved.
2. For each phased heterozygote `s`, let `score(h)` be the sum over both sides of `h` in `sorted` of
   `+1` if the nearest resolved haplotype carries the allele and `-1` if not. Only the 8 nearest
   haplotypes of a side are looked at; a side without a resolved one adds `0`. Code the bit with the
   probability `p[r][4 + score(s) - score(S + s)]`, where `r` is `0` for `k < 16`, `1` for `k < 128`,
   `2` for `k < 1024` and `3` otherwise. Both haplotypes of `s` are resolved from then on.
3. If `k >= 16`, stably move the haplotypes without the allele before those with it in `sorted`.

**Range coder.** The binary coder of LZMA: `p` is the probability of a `0` in units of `1/4096`,
`bound = (range >> 12) * p`; a `0` keeps the lower part `bound` and `p += (4096 - p) >> 5`; a `1` keeps
the upper part and `p -= p >> 5`; `range` starts at `2^32 - 1` and is scaled by 256 while it is below
`2^24`. Unlike in LZMA, the constant first byte of the stream and all trailing zero bytes are left
out. The decoder starts with the first 4 bytes, reads zeros past the end, and rejects a stream with
more than 4 unread bytes.

## 4. Validity

A reader rejects an unknown version or run kind, empty runs or sets, trailing bytes, subjects outside
the stripe, and `unphased_first` entries for unknown alleles or for calls that are not unphased
heterozygotes. Scrubbing a subject removes it from all lists and codes the order bits again.

## 5. What Is Not Kept

- Phase sets (`PS`, `PSL`, `PID`) are only in [capsules](warp-phase-sets.md), so profiles without capsules drop them. Two phased
  calls of a subject in different phase sets are both written with `|`.
- A `*` inferred from an upstream deletion has no haplotype.
- There is one state per subject and position. If two lines at a position disagree about a subject
  without either allele, as with `0|0` and `0/0`, phased wins.
- Of three or more copies only "this allele is written first" is kept.
- `.` and `./.` are the same no-call; the exported number of copies follows the karyotype.

## 6. Sites Stored as Haplotypes

If most carriers of the common sites of a `WCMP` block are phased, the block stores the haplotypes
that carry the allele. This takes less space than carriers with order bits, and both needed a sorted
order of the haplotypes. The tile then has the header flag `FLAG_HAPLOTYPES` (`0x0040`), so releases
that do not know such blocks reject it.

All sites of such a block have the encoding `3`. The payload is that of `PbwtRle` with
`inline_hom_alt = 1`, and the columns are the true haplotypes: column `s` is the first one of subject
`s`, and `universe + s` the second. An unphased `0/1` lies on the second and `1/0` on the first. So

- carriers have the allele on any of both, and hom-alt subjects on both;
- the subjects with the allele on the first one alone are those of which the `WPHS` block tells for
  other sites that their allele is written first.

The `WPHS` block has neither order bits nor `unphased_first` entries for these sites. The subset planes
`PHASE` and `PASS` follow as usual, and no `HOM_ALT` plane.

## 7. Production `WSYL` 64-Site Haplotype Syllables (`FLAG_WSYL`)

Current writers encode majority-phased GQ-less site blocks (`k_stripe >= 16`, up to 64 sites per
block, adaptively split to 32 sites when unique haplotypes exceed `WSYL_SPLIT_DICT_LIMIT = 4,096`)
as `WSYL` v1 blocks inside `WSTP` (`FLAG_WSYL = 0x08` in `WSTP`, `FLAG_WSYL = 0x0100` and
`FLAG_HAPLOTYPES = 0x0040` in `SuperTileHeader`). Each diploid subject stores two syllable
dictionary indices `(h0_syl[s], h1_syl[s])` bit-packed at `bits_per_id = ceil(log2(dict_len))` bits
per haplotype inside a flagged-Zstd stream alongside a Gray-rank ordered, XOR-delta flagged-Zstd
dictionary (`dict[0] == 0`), plus varint-counted sparse `(site_bit, local)` lists for unphased
carriers and optional non-PASS carriers (`WSYL_FLAG_PASS_FAIL = 0x01`, omitted at zero bytes when
all carriers PASS).

Like Section 6, `WPHS` omits order bits and `unphased_first` entries for sites stored in `WSYL`.
Readers support both `WSYL` and legacy `WCMP` encoding 3 / `WPHS` tiles transparently (including
mixed-part `United` views).
