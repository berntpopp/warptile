# Shared State of a Bucket Store v1

A store in a bucket (`gs://`) has files that are not part of the catalog, in `warptile_meta/` below
the state directory of each machine. Without the list of alleles a query silently leaves out
genotypes. This is how machines agree on these files. A local store has one copy of them and the
lock on it; nothing of this applies to it.

## 1. What is shared

| Files | In the bucket |
| --- | --- |
| `contigs.json`, `alleles.wmeta`, `alleles/`, `annotations/`, `coverage/`, `regions/`, `site_lists/`, `site_names/` | yes |
| `samples.json`, `samples/`, `headers.whdr`, `callsets.wmeta` (names of input files), `pending_erasure.bin`, `groups.json`, `pending_values.wmeta` | only a random identifier, unless the store shares its names |
| `keyring.wkey` | never; only the SHA-256 of a keyring with keys |
| anything else | never |

`alleles.wmeta` lists the files in `alleles/`, which are named by their content and never changed. A
change writes and uploads only those with changed sites, before the list. Older releases stop at
these names and say that they cannot read them.

Files that are shared lose what can name a person before they are uploaded: the names and paths of
input files of annotations, coverage and regions, and the command lines of annotators. Their SHA-256
stays. The local file is changed in the same way. So `annotate --refresh` needs `--input` for such
a store. The names that a user gave to an annotation or a
region set are visible. So are alleles, subject numbers and coverage, as the tiles are, which are not
encrypted either.

## 2. Objects

- `meta/files/{sha256}`: a part of a file, up to 8 MiB, named by its digest. Never changed.
- `meta/HEAD`: `WSTH\x01\0\0\0`, length, JSON, CRC32. It is replaced only by a conditional write upon
  the version that the writer has read.
- `meta/lease`: `WLSE\x01\0\0\0`, length, JSON, CRC32, with the fields `owner` (random; empty if
  nobody holds it), `ttl_ms` and `renewals`.

| Field of `HEAD` | Meaning |
| --- | --- |
| `revision` | One more with every write |
| `store_id` | Random name of the store, so that a state directory is not used for another one |
| `publish_id` | Random; new when anything below but `covers_snapshot` changes |
| `covers_snapshot` | The files have everything that the manifests up to this one refer to |
| `files` | By name: `bytes` and `parts`, the digests in order |
| `names` | `id`: random, new after every change of the files with names. `blank`: there is no name yet. `shared`: optional, `encrypted` and `files` |
| `keyring` | SHA-256 of `warptile keyring\n` and the keyring file |
| `erasing` | Subject whose erasure has begun and not ended |

Shared names are encrypted with `WARPENC1` under the key of the subject `2^64 - 1` in the keyring,
with `store_id`, name and number of the part as additional data. In a store written with
`--plaintext` they are not encrypted.

`warptile_meta/.shared.json` is what a machine knows: which state its files have, and size, time,
inode and digests of each. It is copied together with the files.

## 3. A command that changes the store

1. It takes the local lock, then the lease. If another process holds the lease, it waits, for 600
   seconds unless `--wait-for-writer` says otherwise. The holder renews it three times within
   `ttl_ms` (60 seconds, or `WARPTILE_LEASE_SECONDS`). Who has seen the same content for `ttl_ms` by
   its own clock takes it over. A process that ended on the same state directory is not waited for.
2. It reads `HEAD` and downloads what differs. Local changes that were never published are dropped:
   nobody has seen a change of the store that needs them. It stops if its files with names, or its
   keyring, are not the latest ones.
3. Before every manifest commit, after it has read the manifest that it builds upon, it uploads
   changed files and writes `HEAD`, even without a change. Before every WAL segment it does the same
   if a file changed. So `HEAD` covers whatever a reader can see.
4. At the end it writes `HEAD` once more if files changed, and gives the lease back.

The lease only saves work. What protects the store is that a process which slept through its lease
finds another version of `HEAD` or another manifest at its next write, and stops. If the new holder
has only read `HEAD`, the late commit of the former one is still complete, and the new holder is the
one that finds a changed `HEAD` or manifest.

After each write of `HEAD` the parts that only the former one needed are deleted. An erasure and
`warptile cleanup` also list `meta/files/` and delete what no `HEAD` refers to, such as uploads of a
crashed command. They write `HEAD` before that, so that nobody can refer to a deleted part later.

## 4. A command that reads

It reads `HEAD`, downloads what differs, and then opens the catalog. If the manifest is newer than
`covers_snapshot`, or the store has an open WAL and `HEAD` changed in the meantime, or a part was
deleted, it starts again. Without the latest files with names it answers what needs none, and stops
otherwise. It refuses a store whose erasure was committed and has not ended.

## 5. Stores of older releases

These have no `HEAD`, or one that does not cover the latest manifest, if an older release wrote after
a newer one. The next command that changes the store reads all tiles once and compares: every allele
with a carrier must be in the site index of this machine, and every subject in its sample table.
Otherwise it stops and changes nothing. Older releases ignore `HEAD` and the lease; all machines that
change a store should have a release that knows them.
