# Kept Callsets v1

A slot is a subject, a modality and a partition (germline or somatic). It has at most one callset
that is current (`Active`). Others can be stored beside it in stores whose profile keeps capsules
(`clinical-dual`, `biobank-dual`). Only current callsets have facts in tiles, WAL deltas, MVCC vectors
and window summaries.

## 1. States

| `CallsetStatus` | Current | Capsule | Origin |
| --- | --- | --- | --- |
| `Active` | yes | yes, except in locus-only profiles | ingest, `replace`, use |
| `Kept` | no | yes | stored beside the current one, or set aside |
| `Replaced { superseded_by }` | no | yes, except in locus-only profiles | `replace` |
| `Deleted` | no | erased if it was not current when deleted | `delete` |
| `Shredded` | no | erased | erasure of the subject |

`Kept` and `Replaced` callsets with a capsule can become current. The new facts are derived from the
capsule by the rules of the running release, whatever release stored it, and only the difference to
the former callset is written. `ingest_rules` of the descriptor stays that of the ingest.

## 2. Versions of the catalog files

Layouts are those of version 2 in [`.wtl`](wtl-supertile-v1.md), section 11, and
[`.warp`](warp-capsule-v1.md), section 9. Version 3 only makes older releases refuse what they would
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

Such a record and the deltas of the change are one atomic batch.

A change of many callsets, or one with more facts than the WAL may hold, writes no records. The new
facts are exchanged while the tiles of the stripe are compacted, and one manifest commits the tiles
and the status of all these callsets. After a crash either all of them have changed or none.

## 4. Pending record (`warptile_meta/pending_erasure.bin`)

Written before the engine commits and removed after the metadata files follow. While it exists,
readers refuse the store, and the next writer finishes the change. `WPER\x01` is written if none of
the following fields is used. `WPER\x02\x00\x00\x00` appends them to the body of version 1:

| Field | Encoding |
| --- | --- |
| Change of current callsets | `u8` flag; if `1`: varint count and `u64` identifiers of the callsets that become current; varint count and `AlleleUid`s (64 B) that their files name; the same for alleles that the store did not list before |
| Callset to erase | `u8` flag, `u64` identifier |
| Alleles it carried | the format of `alleles.wmeta`, to the end |

The site index (`alleles.wmeta`) lists the alleles that files of current callsets name. Site lists of
bulk loads and annotations are kept while a stored callset needs the list. Site lists lose an allele
only when the last callset that carries it is erased.
