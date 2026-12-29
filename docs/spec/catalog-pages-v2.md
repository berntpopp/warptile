# Compact Catalog Pages (`WKVP\x02`, manifest `WMNF\x04`, `WMNF\x05` and `WMNF\x08`)

Pages `cs/`, `subj/` and `pack/` of the [catalog](catalog-manifest-v1.md) have one record per callset,
subject or capsule. Since manifest version 4 they hold columns instead of JSON, and since version 8
the pages `vec/` do too.

## Frame

`WKVP\x02\x00\x00\x00 | body_len: u64 | body | crc32(body): u32`. The body is one Zstd frame of
`kind: u8 | content`. `varint` is LEB128. `near(e)` is the varint of the zigzag-coded difference
(modulo 2^64) between a value and the expected value `e`. Columns stand one after another, each with
one value per entry.

## Callsets (kind 1)

`partitions.callsets` of the manifest maps `callset_id >> 16` to the key of a page
(`cs/p{page:08}/...`), so a page has the callsets of 65,536 ids. A **run** is a sequence of callsets
with ascending ids that are equal, except that

- the subject ascends by 1,
- the place `64 * pack + slot` ascends by 1,
- the callset that replaced each one ascends by 1.

A cohort file read at once is therefore one run per page. Runs are as long as possible.

| Field | Coding |
| --- | --- |
| page number | varint |
| header templates | varint count, then 32 bytes each, ascending |
| number of runs `n` | varint |
| gap after the run before | varint, `n` times |
| length | varint, `n` times |
| subject of the first callset | `near(subject after the run before)`, 0 at first |
| flags | `u8`: bits 0-2 modality, bit 3 somatic, bit 4 has a place |
| status | `u8`: 0 active, 1 replaced, 2 kept, 3 deleted, 4 shredded |
| header template | varint: 0 for none, otherwise its number from 1 |
| ingest rules | varint |
| place | `near(place after the run before)`, only for runs with a place |
| replaced by | `near(id of the first callset)`, only for status 1 |

## Karyotypes (kind 2)

A page per subject stripe: varint count of subjects, up to the last known one, then a `u8` each:
0 unknown, 1 `XX`, 2 `XY`, 3 `XO`, 4 `XXY`, 5 `XYY`.

## Packs (kind 3)

A page per 256 packs. Varint number of packs; pack ids as `near(id before + 1)`; object keys as
`u32` length and UTF-8; lengths of the objects (varint); numbers of slots (varint). Then for all slots
of all packs: callset as `near(callset before + 1)`, offset as `near(end of the slot before)` (0 at the
start of a pack), length (varint), CRC32 (`u32`).

## Index of the subjects (kind 4)

`partitions.subjects` of the manifest maps `subject >> 16` to the key of a page (`cs/i{stripe:010}/...`)
that says which callsets the subjects of the stripe have, in any status. A **run** is a sequence of
subjects ascending by 1 whose callsets ascend by 1 and are in one page of callsets. Runs ascend by
subject, then by callset; a subject with several callsets is in several runs.

| Field | Coding |
| --- | --- |
| subject stripe | varint |
| number of runs `n` | varint |
| first subject | varint, minus that of the run before; at first minus `stripe << 16`; `n` times |
| length | varint, `n` times |
| first callset | `near(callset after the run before)`, 0 at first, `n` times |

A page changes when a callset of its subjects is added, not when a status changes. If a manifest has
callsets but no such page, there is no index; the next commit writes all of it.

A command that concerns few people reads the page of the callsets that it asks for, by their id or by
the index, and the last page for a new id. It reads the page of a pack to find a capsule or to replace
the pack, and the last page for a new pack. The counts of the manifest replace a look at the others,
and a commit compares only the pages of packs that it writes with those before.
A page that cannot be read fails the command before it commits or removes anything.

## Versions

- A manifest is written as `WMNF\x04` once the catalog has such a page. Older releases refuse it and
  say that a newer Warptile wrote it.
- With an index of the subjects it is written as `WMNF\x05`, since a release that does not know the
  index would leave it outdated.
- Stores of older releases stay readable. They have callsets in `partitions.cs`, in JSON pages by
  `callset_id >> 10`. The next commit replaces all of these by compact pages and leaves `partitions.cs`
  empty. JSON pages of karyotypes and packs are replaced when their content changes; the magic of each
  page tells which kind it is.
- The first commit to such a store reads and writes the records of all callsets once.

## Memory

An opened engine keeps runs, not callsets, and with an index only those of the pages it needed. Runs are shared between the committed and the staged state;
a change copies the page it concerns. Reading pages takes time and memory in proportion to the runs.
- With pages of the vectors of 256 stripes it is written as `WMNF\x08`, since older releases would find
  no vectors. Every store gets them with its next commit.

## Vectors of subject stripes (kind 7)

`partitions.vectors` of the manifest maps `stripe >> 8` to the key of a page (`vec/g{group:08}/...`)
with the records of up to 256 subject stripes: which subjects are registered and which are removed.
A store of 1 billion people has 60 such pages.

| Field | Coding |
| --- | --- |
| group, `stripe >> 8` | varint |
| number of stripes `n` | varint |
| then `n` times, ascending by stripe: | |
| stripe | varint, minus `group << 8` |
| generation | varint |
| last folded log sequence number | varint |
| place of the vector | `u8` 0: `u32` length and the bytes; 1: `u32` length and object key, then the length of the object (varint) |

Up to version 7, `partitions.vec` maps each stripe to a JSON page of its own (`vec/s{stripe:010}/...`).
Readers accept both. The next commit writes all vectors as pages of this kind and empties `vec`.

Opening a store reads the pages of the vectors and none of the karyotypes: the page of a stripe
(kind 2) is read when a question concerns a sex chromosome or a person of the stripe.
