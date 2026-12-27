# Tiles divided into parts, version 1

A window and stripe usually has one `.wtl` tile (`wtl-supertile-v1.md`) with an optional `.wtl.col` sidecar. An import of a few new people
may leave that tile as it is and add a tile with these people alone, a *part*. Each part is a complete tile with its own allele directory.

## Reference

`StripeStateRef` in the pages of tiles describes the oldest tile as before. The others follow in `parts`, in the order in which they were
written. The field is absent if there are none, so that a store without parts has the same bytes as before.

| Field of a part | Meaning |
| --- | --- |
| `object_key`, `aux_column_key`, `byte_len`, `aux_needed_for_an` | as in `StripeStateRef` |
| `people` | people that the imports of this part added to the stripe; decides when parts are united |
| `has_sidecar` | the profile keeps sidecars, so a part without one has nothing to tell there |

`generation` and `folded_lsn` belong to the whole. The manifest counts the divided tiles in `counts.divided_tiles` (absent if zero). While
there are any, its magic is `WMNF\x06\0\0\0`; when all are united it is again the one from before. Stores with [packed objects](packed-objects-v1.md)
have `WMNF\x07\0\0\0` or a later one.

## Rules

1. **Parts do not share people**, whatever the modality. A writer adds a part only if nobody of the import was known to the stripe, no
   callset of the stripe was deleted since its last compaction, and the log has nothing for the window. Otherwise it writes one tile.
   The same holds when a full log is folded into the tiles: its people get a part if all of them were registered in this log and nobody of
   the stripe was deleted.
2. **All parts can be united**: they are in the current form (whole callability planes, phase as planes, sidecar with the origin of every
   `*`). The first tile is checked when it gets its first part.
3. A reader that finds rule 1 or 2 broken reports an error.
4. Whatever rewrites a tile for another reason (compaction on request, replacing, erasing, purging) unites all parts and writes one tile. So nothing of an erased person is
   left in any part once the old objects are deleted.

## When parts are united

An import with `n` new people in the stripe goes through the parts from the newest to the oldest, and unites each with the new people while

- it is at most 64 KiB, or
- it has less than twice the people united so far, or
- there would be more than 4 tiles, as each costs readers another request and another decoding.

A person is thus rewritten at most about `log2(65,536 / n)` times, and not once per import.

## Reading

- Counts at one locus are read from each part and added. The qualities of an allele with at least 512 carriers in all parts together are left
  out in a profile without a sidecar, as one tile would not have them either.
- Everything else sees the union: one allele directory in the order of `AlleleUid`, and sections that are united when they are decoded. The result is
  that of the single tile, without encoding it.
- Digests in window summaries (`wsum-v4.md`) name the data by the object keys of all tiles, joined by `+` from the oldest on.
- After an import of new people, the last tile holds all of them. Only it is read to add them to a summary.
