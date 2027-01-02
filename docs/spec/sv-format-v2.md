# Copy numbers and read counts of structural variants (`sv_format.wsv`), version 2

`warptile_meta/sv_format.wsv` has the `FORMAT` values `CN`, `QS`, `NP`, `PE` and `SR` of carriers of a structural
variant. `cn`, `qs`, `np`, `pe` and `sr` in `--where` read them
(`docs/spec/filter-language.md`). A store without such values has no file.

## File

Integers and floats are little-endian. The first five bytes say what follows:

| Magic | Content | Written by |
| --- | --- | --- |
| `WTSV\x01` | `Zstd` frame | v0.6.2, entries name the person |
| `WTSV\x02` | encrypted `Zstd` frame | the same, encrypted stores |
| `WTSV\x03` | `u32` IEEE CRC32 of the rest, list of callsets, `Zstd` frame | this version, entries name the callset |
| `WTSV\x04` | list of callsets, encrypted `Zstd` frame | this version, encrypted stores |

The list has a `u32` number of callsets and their `u64` numbers in ascending order: all that own an entry.
It lets a command see without unpacking the frame whether there is something to remove.

The encryption is that of the store's keyring for the reserved subject `2^64 - 3`. The additional data is
`warptile:sv_format:v1`, in `WTSV\x04` followed by the bytes of the list.
Releases that know only the first two magics refuse the others with "invalid magic".

The frame holds a `u32` number of entries, and the entries in ascending order of allele and owner:

| Type | Content |
| --- | --- |
| `[u8; 64]` | `AlleleUid`: `coord_system[24]`, `anchor_sort_key[16]`, `vrs_digest[24]` |
| `u64` | owner: the callset, in files of older releases the person |
| `u8` | which values follow: bit 0 `CN`, 1 `QS`, 2 `NP`, 3 `PE`, 4 `SR` |
| `f32`, `f32`, `u32`, `u32`, `u32` | the values whose bit is set, in this order |

A reader stops at 1,024 times the size of the frame.

## Reading and writing

- Only entries of callsets that are current count.
- A command writes the entries of new callsets before it commits these. After a crash the file can have
  entries of callsets that the store does not have. Every command that stores new callsets removes them
  first, because their numbers are given again. If all callsets of the list are stored and there are no
  new entries, it leaves the file as it is.
- `delete` removes the entries of all callsets that are no longer stored, also those of a person erased with
  `--shred-subject`, and the file with the last entry.
- An entry of an old file belongs to the last structural variant callset of its person, or to the last one
  of any kind. Entries of persons without a callset are dropped. The next change writes the new version.
