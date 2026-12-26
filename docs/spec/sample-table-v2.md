# Sample Table (`samples.json` format 2, `WSMP\x01`)

Names, karyotypes and attributes of the samples are in `warptile_meta/`, not encrypted, in one file per
65,536 subjects. A command reads the files of the subjects that it needs, and a change writes only the
files whose samples changed.

## Directory `samples.json`

Two lines of UTF-8:

1. A JSON string that says that a newer Warptile wrote the file. Older releases expect a JSON list
   here. They stop and show this text.
2. A JSON object: `format` (2), `shard_bits` (16) and `shards`, a list of
   - `shard`: `subject_id >> 16`,
   - `file`: name in `warptile_meta/samples/`,
   - `samples`: number of samples,
   - `names`: first and last name in byte order. A search by name reads only the files whose range
     contains the name.

A reader refuses a higher `format`. A file whose first character is `[` is the list of all samples of
an older release (`subject_id`, `sample_name`, `karyotype`, `attributes`). It is read as a whole and
divided at the next change.

## Files `samples/s{shard:010}-{hash}.wsmp`

`hash` is the first 32 hexadecimal digits of the SHA-256 of the file.

`WSMP\x01\x00\x00\x00 | body_len: u64 | body | crc32(body): u32`. The body is one Zstd frame of columns
for `n` samples with ascending subjects:

| Field | Coding |
| --- | --- |
| `n`, first subject of the shard | varint each |
| subject | varint distance from the subject before + 1 |
| karyotype | `u8`: 0 unknown, 1 `XX`, 2 `XY`, 3 `XO`, 4 `XXY`, 5 `XYY` |
| name | varint number of bytes it shares with the start of the name before; then the lengths (varint) and the bytes of all rests |
| number of attributes | varint |

Then for every attribute, by name: length and bytes of the name, `u8` kind, and

- kind 0: `u8` per sample whether it has a value, then the lengths and the bytes of these values;
- kind 1: varint number of different values, their lengths and bytes, then per sample a varint: 0 for no
  value, otherwise the number of the value from 1.

## Changes

A writer holds the write lock. It writes the new files under new names, then replaces the directory
atomically, then deletes all files in `samples/` that the directory does not have. An interruption
leaves the state before or after, and perhaps files without use, which the next change deletes. The
name of an erased subject is therefore in no file when the erasure ends: the pending record
(see [kept callsets](callset-versions-v1.md)) is removed after that.

Readers take no lock for these files. If a file is gone, the reader starts again from the new
directory, so that it never mixes two states.
