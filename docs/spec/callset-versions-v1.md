# Kept Callsets v1

A slot is a subject, a modality and a partition (germline or somatic). It has at most one callset
that is current (`Active`) per domain, see section 7. Others can be stored beside it. Only current callsets
have facts in tiles, WAL deltas, MVCC vectors and window summaries.

In the profiles `clinical-dual` and `biobank-dual` every callset has a `.warp` capsule. The locus-only
profiles `locus-bcf` and `locus-gt` keep the tiles of current callsets and nothing else, until a person
has a second callset; section 5 describes the capsules that they then get.

## 1. States

| `CallsetStatus` | Current | Capsule | Origin |
| --- | --- | --- | --- |
| `Active` | yes | yes; in locus-only profiles only if it was `Kept` before | ingest, `replace`, use |
| `Kept` | no | yes | stored beside the current one, or set aside |
| `Replaced { superseded_by }` | no | yes; in locus-only profiles only if it was `Kept` before | `replace` |
| `Deleted` | no | erased if it was not current when deleted | `delete` |
| `Shredded` | no | erased | erasure of the subject |

`Kept` and `Replaced` callsets with a capsule can become current. The new facts are derived from the
capsule by the rules of the running release, whatever release stored it, and only the difference to
the former callset is written. `ingest_rules` of the descriptor stays that of the ingest. In locus-only
profiles the capsule has the facts themselves, so neither newer rules nor a `min_dp` that the policy got
since the ingest apply, as for a callset that has always been current.

## 2. Versions of the catalog files

Layouts are those of version 2 in [`catalog-manifest-v1.md`](catalog-manifest-v1.md), section 11, and
[`blob-pack-and-wal-v1.md`](blob-pack-and-wal-v1.md), section 9. Version 3 only makes older releases refuse what they would
misread: they report an invalid magic header. From this release on, the message for any catalog file
with a known magic and a higher version byte says that a newer Warptile wrote the store, and which
format is needed.

| File | Magic | Written if | Addition |
| --- | --- | --- | --- |
| Manifest | `WMNF\x03\x00\x00\x00` | a callset is `Kept` | `counts.kept_callsets` (`u64`) |
| WAL segment | `WWAL\x03\x00\x00\x00` | it has a record of section 3 | those records |

Without them, version 2 is written, so older releases can open the store again when no callset is
`Kept` and the WAL is flushed. All versions are read.

## 3. WAL records

| Record | Meaning |
| --- | --- |
| `RegisterCallset` with `kept: true` | Stores a callset and its capsule without making it current |
| `UseCallset { callset_id, sets_aside }` | Makes a stored callset current; `sets_aside` was current and becomes `Kept` |
| `RetireReason::SetAside` | The current callset becomes `Kept` without a successor |
| `AttachCapsule { callset_id, subject, location, unsealed_capsule }` | A current callset without a capsule gets one, because the batch sets it aside; `location` and `unsealed_capsule` are those of `RegisterCallset` |

Such a record and the deltas of the change are one atomic batch.

A change of many callsets, or one with more facts than the WAL may hold, writes no records. The new
facts are exchanged while the tiles of the stripe are compacted, and one manifest commits the tiles
and the status of all these callsets. After a crash either all of them have changed or none. In
locus-only profiles the capsules of the callsets that are set aside are stored before that manifest, which
also names their location, in place of `AttachCapsule`.

## 4. Pending record (`warptile_meta/pending_erasure.bin`)

Written before the engine commits and removed after the metadata files follow. While it exists,
readers refuse the store, and the next writer finishes the change. `WPER\x01` is written if none of
the following fields is used. `WPER\x02\x00\x00\x00` appends them to the body of version 1:

| Field | Encoding |
| --- | --- |
| Change of current callsets | `u8` flag; if `1`: varint count and `u64` identifiers of the callsets that become current; varint count and `AlleleUid`s (64 B) that their files name; the same for alleles that the store did not list before |
| Callset to erase | `u8` flag, `u64` identifier |
| Alleles it carried | the format of `alleles.wmeta` version 3, to the end |

`WPER\x03\x00\x00\x00` appends one more field to that of version 2: a varint count and `u64` identifiers
of the callsets that are set aside. It is written if there are any in a locus-only store.

The site index (`alleles.wmeta`) lists the alleles that files of current callsets name. Site lists of
bulk loads and annotations are kept while a stored callset needs the list. Site lists lose an allele
only when the last callset that carries it is erased.

## 5. Capsules of locus-only profiles

A callset is given a capsule when it is stored beside the current one, or in the batch that sets it
aside. It holds exactly what the tiles had: with `locus-gt` no qualities, for example. It is stored in
`.blob` packs like a `.warp` capsule, encrypted with the key of the subject if the store has keys, and
erased like one. It stays when the callset becomes current again, so that the next change does not
write it once more. A frame as in the catalog files with the magic `WFCT\x01\x00\x00\x00` holds:

| Field | Encoding |
| --- | --- |
| Site list | `u8`: `0` and a list of its own (`u32` length, `.wslt` format), or `1` and the `u64` number of a list in `warptile_meta/site_names/` |
| Unlisted sites | `u32` length, format of `alleles.wmeta` version 3: alleles of the file that the list cannot name, such as symbolic ones |
| Alleles by line | varint count, `u32` length, Zstd frame: line numbers of the list from `0`, ascending, each a varint difference to the one before |
| Further alleles | varint count, `AlleleUid`s (64 B) |
| Facts | to the end, see below |

The lists in `site_names/` have the format of those of bulk loads, which stay in `site_lists/` and which no
such capsule refers to. In `locus-bcf` those tell which calls without an allele have few reads of it, for as
long as a stored callset of the load is left. Witnesses are among the facts, so that filters on `ad` answer as
before when a callset becomes current again. `ingest` with `--keep-current` or `--make-current` records no
reads beyond the witnesses, like an ingest without `--bulk-load`.

A list has one `ALT` per line here. A line that a capsule refers to is not erased, and lines keep their
number when others are. Facts refer to an allele by its place among the alleles by line, followed by the
further ones.

The facts are `format: u8` (`1`), `columns: u8` (`12`), then for each column `raw_len: u32`, `packed_len:
u32` and the bytes: a Zstd frame, or the raw bytes if `packed_len` is `0`. The columns, their numbers and
flags are listed at `Column` in `warptile-catalog/src/stored_facts.rs`. Subject, modality and partition
are those of the descriptor and not repeated.

### Site index

Tiles tell who carries an allele, but not which file named one that nobody carries. When a callset is set
aside, an allele leaves the index unless

- a site list or capsule of another current callset names it, or
- a person of a current callset whose file is not known this way has a genotype at its position. The
  file may have named it then. Such an allele can stay listed with `AC=0` longer than in a new store.

Everything that leaves is named by a capsule or site list of the callsets that are set aside, so that
making them current again restores it. Callsets of one file share a list, which is made when the first of
them is set aside. Erasing a callset erases the alleles that only it carried, with their annotations, unless a capsule or list
of another current callset names them.

## 6. Alleles without a carrier after an erasure

A file can have a line for an allele without a genotype of a person whose position is called by another
line or a reference block. The tile then holds an own-record call (flag `0x20` of the ploidy entries, see
[`.wtl`](wtl-supertile-v1.md), section 5), and `AN` of this allele leaves the person out. Erasing the only
carrier must not change that: a store made from the same file without the column of the erased person says the same.

This holds for `delete --shred-subject`, too: the calls of the others at a line that only the erased person
carried stay in the tiles of every profile, so the position can still be seen. A store without it has to be made
from a file without the line ([CLI guide](../cli-guide.md#files-with-several-people)).

- In profiles with capsules the capsule of the other person has the line, so the call stays in the tile. In
  `clinical-dual` without a bulk load it has the whole line, with the erased allele.
  For a bulk load the site list keeps the bare position of the line, without `REF`, `ALT`, `ID` and the other
  fields ([`.warp`](warp-capsule-v1.md), section 4.1). It shows that some person of the file had an allele
  there, not which one. It stays also if nobody else has a call at the position, because that would take
  reading all capsules of the load, and goes with the list when the last callset of the load does.
- In locus-only profiles nothing else names the allele, and its site list loses the `ALT`. The answer itself
  would tell that the file had the allele, because `AN` differs from that of any other allele at the position.
  Therefore the calls on the records of an allele that no current callset of any stripe carries are removed
  from tiles and WAL together with the `ALT`. From then on the allele is answered like one that no file
  names, by the call at its position. A callset with a capsule brings its own calls back when it is used.

## 7. Several domains in one slot

`--modality sv-rd` and `sv-sr` store a callset in the slot of `srs-wes`, with the domain `SvReadDepth` or
`SvSplitRead` in its descriptor. Each domain can have a current callset. Facts do not record a domain,
and a fact that two callsets share is stored once, so those of one callset cannot be taken out alone.

Before facts of a further callset are stored with those of the others, they are settled for each allele:

1. The record of the allele decides what a callset says; without one, the call at its position, which can be a
   reference block.
2. From the lowest to the highest: no call (`./.`), a half call without the allele (`0/.`), a complete call without it
   (`0/0`, `0`), a half call with it (`./1`), a complete call with it (`0/1`, `1/1`, `1`). The highest stays, and the
   facts of a lower one on this allele are not stored. So an allele that a current callset carries is carried.
3. If both are equally high, the facts of both are stored: homozygous if one of them is.

A position has one number of copies and one mark for half calls, whatever alleles its lines have. So where several
callsets call a position and one of them has a haploid call there, of whichever allele, the position is haploid for all
alleles afterwards: `./1` and `0/1` become `1`, `0/.` and `0/0` become `0`.

So the order of the imports does not matter, except for a half-called `*` if a third callset is haploid there. This is the rule of version `3` of `ingest_rules`.

When one of several current callsets in a slot is replaced, deleted, set aside or exchanged for another:

- In profiles with capsules, all facts of the slot are exchanged for those of the callsets that are current
  afterwards. They are derived from the capsules by the rules of the running release, as in section 1. This
  is always one compaction and one manifest without WAL records. If the capsule of a callset that stays is
  quantized, its `GQ` and `DP` are the rounded ones from then on.
- Locus-only profiles refuse, because there is nothing to derive the facts of the others from. Erasing the
  person is possible, as it removes all of them.
