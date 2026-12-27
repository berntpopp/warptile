# Packed objects, version 1 (manifest `WMNF\x07`)

The tiles (`.wtl`), sidecars (`.wtl.col`), window summaries (`.wsum`) and annotation tables (`.wtl.ann`) of a store are pieces of larger
immutable objects, so that a change writes hundreds of objects and not some for each window. The formats of the pieces do not change.

## Keys

Wherever the catalog had the key of an object (`object_key`, `aux_column_key`), it may have the key of a piece:

    <object>#<offset>-<length>[-<id>]

- `offset` and `length` are decimal bytes. Readers fetch the piece, or parts of it, with range requests. They may fetch neighbouring pieces
  with one request. A length beyond the piece is an error, even if the object goes on.
- `id` names the data of a tile, `<16 hex digits>.<number>`. It stays when the tile is copied to another object. The digests in summaries
  and all caches use it where they used the key of the tile.
- A key without `#` is that of a whole object. All stores of older versions have these, and may keep them next to pieces.

## Objects

| Object | Pieces | Order |
| --- | --- | --- |
| `data/tiles/s<stripe>_gen<generation>_<length>_<uid>.wtls` | tiles that one compaction or import wrote, each followed by its sidecar | window |
| `data/tiles/m_<stripe>_<length>_<uid>.wtls` | tiles copied from other objects of the stripe | window |
| `data/summaries/<length>_<uid>.wsums` | summaries | window |
| `data/annotations/<length>_<uid>.wanns` | annotation tables | window |

An object has no header and no gaps: each piece starts with its own magic and has its own checksums. `length` is the size of the object, by
which one can tell how much of it is still used. Tiles of different stripes never share an object. A writer completes an object
when it has 16 MiB, or 4 to 16 MiB when it writes several stripes at the same time.

## Pages

Tiles and annotation tables are listed in compact pages (`WKVP\x02`, see [catalog pages](catalog-pages-v2.md)) of many windows:

| Page | Key in the manifest | Content |
| --- | --- | --- |
| `tile/p<contig>_<windows>_<stripes>/…` | `partitions.tiles` | kind 5: tiles with `window >> 8 = windows` and `stripe >> 4 = stripes` |
| `ann/p<contig>_<windows>/…` | `partitions.annotations` | kind 6: annotation tables with `window >> 8 = windows` |

After its kind, a page has two lists of names (count, then each as `u32` length and UTF-8): objects, and names in identifiers. Then come the
number of entries and the entries, ascending by window and stripe. Readers refuse a page whose
entries are in another order or belong to another page, and a piece beyond the `length` of its object. *Near x* is the difference to x as a zigzag varint; x starts at 0.

- **Tile**: contig (near the one before), window (near the one before + 1), stripe, generation and `folded_lsn` (each near the one before),
  a *file* whose further flag tells that there is a summary, then the summary if so (key, length), the number of parts, and for each part a
  file (further flag: `has_sidecar`) and `people`.
- **File**: flags (`u8`: bit 0 has a sidecar; bits 1-2 `aux_needed_for_an`: 0 unknown, 1 no, 2 yes; bit 3 the further flag), key, `byte_len`,
  and the key of the sidecar if there is one.
- **Key**: `object << 1 | is_piece`; for a piece its offset (near the end of the last piece named in this object), its length, and
  0 without an identifier or `(name + 1) << 1 | has_number`, followed by the number (near the last one + 1).
- **Annotation table**: contig, window, key, `byte_len`, `allele_count`.

All numbers are varints unless stated otherwise. The first commit of this version replaces the pages of one window each (`partitions.tile`,
`partitions.ann`) by these. The manifest then has the magic `WMNF\x07\0\0\0` or a later one, and older releases refuse the store.

## Unused space

A change leaves the objects as they are, and pieces that were replaced remain in them. After a change, the program copies the pieces that are
still used

- of objects of which less than half is used, and
- of all objects below 4 MiB of a stripe, of the summaries, or of the annotation tables, if there are more than 64 of them,

to new objects, commits their new places, and deletes the old objects like other outdated files ([cleanup](cleanup-v1.md)). Fewer
bytes are copied than become free, except when small objects are merged. A crash leaves either the old or the new state, and at most
objects that nothing refers to.

Erasing a person, or a callset for good, copies the used pieces of **every** object that has an unused one, and deletes the old
objects at once. So no replaced tile, summary or table is left anywhere in the store.
