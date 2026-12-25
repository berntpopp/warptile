# Packed Allele Directory, `WSD2` Star Plane and `WBS5` Callability

Part of the [`.wtl` Super-Tile format](wtl-supertile-v1.md). Tiles written before these forms
existed stay readable. Releases without support for them reject new tiles: the directory by its
`WTOC` flag, the planes by their tags.

## 1. Bit Streams

Bits fill each byte from the least significant one, and the last byte is padded with zeros.

- `u(n)`: `n` bits, least significant first.
- `eg`: Exp-Golomb. For `v + 1` with `e + 1` binary digits: `e` zeros, a one, the low `e` digits.
- `rice(k)`: `v >> k` zeros, a one, the low `k` bits of `v`.
- `set(U)`, subjects below the universe `U`: `inverted: u(1) | n: eg | k: u(4) if n > 0 |
  n x rice(k)`. The numbers are the distance from the previous subject minus 1, the first one the
  subject itself. If `inverted` is set, the subjects listed are the ones that are missing.

## 2. Packed Allele Directory

Used with `toc_flags = 0x000B` (`TOC_PACKED_ALLELES = 0x0008` with `TOC_UNIFORM_COORD` and
`TOC_POS_SORTED`; no other combination with `0x0008` is valid). The writer keeps the columns of
[Section 4](wtl-supertile-v1.md) if the alleles have several coordinate systems, are not in ascending
position, or do not all start in the window.

`coord_system: [u8; 24] | k: u8 (0..=15) | bit stream`, with `allele_count` times:

`rice(k): position - previous position | label: u(4) | extra`

The first position counts from the start of the window. Bases are numbered `A C G T = 0..=3`.

| `label` | `extra` | Allele |
| --- | --- | --- |
| `0..=11` | none | SNV: `REF = label / 3`; `ALT` is the `label % 3`-th of the other bases |
| `12` | `u(5)`: `b + 4 x a + 16 x deletion` | `a > ab`, or `ab > a` for a deletion |
| `13` | `ref_len: eg`, digest: 24 x `u(8)` | Other alleles with a linear sort key |
| `14` | sort key: 16 x `u(8)`, digest: 24 x `u(8)` | Everything else |

For labels up to `12` a reader calculates sort key and digest with `AlleleUid::compute`, only for the
alleles it is asked for. The writer finds the label by calculating the digest of the candidates, so
a label is used only if it gives exactly the identifier of the allele.

## 3. `WSD2` Star Plane

`"WSD2" | U: varint (1..=65536) | change_count: varint (> 0) | bit stream`

It holds the same planes as `WSDP`. Each change has an offset and one set per plane, `star_het` first,
of the subjects whose state flips there. The state before offset `0` is empty, and checkpoints are
derived. Per change:

`offset - previous offset - 1: eg (the first one absolute) | 2 x (present: u(1) | set if present)`

and for each present set:

`reference: eg | set(U)`. With `reference = 0` that is the set itself, otherwise its symmetric
difference to the `reference`-th most recent present set, at most the 64th. No present set is empty.

The carriers of a deletion flip at its start and again at its end, so most sets refer to an earlier
one. A subject may never be in both planes, as in `WSDP`.

## 4. `WBS5` Callability

`WBS5` is `WBS4` with a third kind of sub-block body: `2: u8 | bit stream`. The writer uses the tag
only if at least one body gets smaller that way; in other tags a body starting with `2` is invalid.

```text
partly_covered: u(1) | covered offsets: set(4096) if partly_covered |
is_complement[0]: u(1) | is_complement[1]: u(1) | U: eg (0..=65536) | n: eg (0..=4095) |
state | n x (gap - 1: eg | state)
state = plane 1 | same: u(1) | plane 0 if not same
plane = reference: eg | set(U)
```

The first state is `stored[0]`, `stored[1]` of [`WBS4`](wtl-supertile-v1.md). The state after a
transition is the one before it with the deltas XORed on, in the same polarity. With `reference = 0` a
plane is the set itself, otherwise its symmetric difference to the same plane `reference` states
earlier, at most 8. Every transition must change the state, and offsets must stay in the sub-block.

`WBS4` stores the change between neighbouring sites, which lists the no-calls of both. If no-calls
differ from site to site, the set itself is about half as long.

## Deleted callsets

Deleting a germline callset clears its bit in `active_by_modality` and writes `RetireCallset` to the log, plus
`TombstoneSubject` if the subject has no other callset. Its facts stay in the tiles and in the log. Readers must therefore
skip every germline fact, except covers, whose subject is tombstoned or not active for that modality. Compaction drops them.

A writer that gives such a slot a new callset must first retract the old facts, or leave them out when it rewrites the
tiles. Stores written before this rule hold a retraction per fact instead, which readers fold as before. Versions of Warptile
from before this rule read new stores correctly, but must not add a callset to a slot whose callset was deleted.

Somatic callsets have no active bit, so deleting one still writes a retraction per fact.
