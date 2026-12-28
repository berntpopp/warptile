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
     contains the name,
   - `tags`: the tags of its samples. Optional; older releases drop it. An export of samples by name then
     has to read all files, as one of the names could be a tag.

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

## Tags

A tag is a name that a person has or has not, such as a cohort; a person can have many. It is stored as an
attribute called `tag:NAME` with the value `1`, so the format is the same: older releases open the store, show
such a column and keep it. Warptile shows tags apart from attributes and refuses `tag:` in the name of an
attribute. In the tables of `samples --input`, `samples --out` and `--sample-info`, the column `tags` has the
tags of a person between commas. It replaces all tags of the listed persons; an empty cell or `NA` removes them.

Names of new tags and saved groups have letters, digits, `_`, `-` and `.`. Tags, attributes and saved groups
share one namespace, which excludes words of the filter language, `everyone`, `cases`, `controls`, `tested` and
the like, and names of samples in the store. A clash is an error that says what has the name.

**Neither names nor tags are encrypted**, and a run record shows the tags that a command used. Do not put a
diagnosis or anything else into a tag name that readers of the store's files must not learn. **Tags are not
access control**: everyone who can read the store can read all persons. An erasure removes the tags of the person;
a tag that nobody else has is then gone, but its name stays in saved groups that use it.

## Saved groups (`groups.json`)

`{"format": 1, "groups": [{"name": ..., "where": ...}]}` in `warptile_meta/`, not encrypted. `where` is a condition
on the sample table in the [filter language](filter-language.md) and can use the groups before it. It is
evaluated at each use: **a tag is a fixed list, a saved group follows the data.** A reader refuses a higher
`format`. Older releases ignore the file in a local store. A store in a bucket that shares its names lists the
file, and older releases then stop and say that a newer version is needed.

## Values given at import (`pending_values.wmeta`)

`ingest` and `replace` take `--tag`, `--set` and `--sample-info`. They check everything first and then write the
values of all persons of the file with the callset ids to
`WSPV\x01\x00\x00\x00 | body_len: u64 | JSON | crc32(JSON): u32`, before any callset is committed. After the commits
the values of the persons whose callset is stored go into the sample table and the file is deleted. If the command
is interrupted, readers add these values in memory, and the next command that changes the store completes the
change. So a person has the values if and only if the callset is stored. An older release does not know this
file: finish an interrupted import with the release that began it.

## Changes

A writer holds the write lock. It writes the new files under new names, then replaces the directory
atomically, then deletes all files in `samples/` that the directory does not have. An interruption
leaves the state before or after, and perhaps files without use, which the next change deletes. The
name of an erased subject is therefore in no file when the erasure ends: the pending record
(see [kept callsets](callset-versions-v1.md)) is removed after that.

Readers take no lock for these files. If a file is gone, the reader starts again from the new
directory, so that it never mixes two states.
